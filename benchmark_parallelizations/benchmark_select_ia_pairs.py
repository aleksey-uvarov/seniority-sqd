"""
benchmark_select_ia_pairs.py
============================
Benchmarks the original (serial) vs parallel implementation of
select_ia_pairs_for_CSF_E0_with_sym_CSF across a range of worker counts.

Usage
-----
    python benchmark_select_ia_pairs.py \\
        --fcidump hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP \\
        --max-seniority 4 \\
        --n-parallel 1 2 4 8 16 32 64 \\
        --lowest-mo-csf 0 --highest-mo-csf 9 \\
        --lowest-mo-ucsf 0 --highest-mo-ucsf 9 \\
        --output-csv benchmark_results.csv

Notes
-----
* --max-seniority controls how many CSFs are generated (higher = longer).
  Use 4 for a quick test (~466 CSFs), 6 for the real-size problem (~1516).
* --n-parallel is a list; the serial baseline is always run with nparal=1
  using the original code path (no Pool at all).
* Results are printed as a table and optionally saved to CSV.
* Run this on the login node or in an interactive job — it will use as many
  cores as you give it via --n-parallel.
"""

import argparse
import csv
import sys
import time
import os
import numpy as np

# ── Path setup ────────────────────────────────────────────────────────────────
# Adjust these sys.path inserts to match your project layout.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

from utilcsf import (
    construct_Hmat_CSFs,
    construct_Hmat_CSFs_paral_triu,
    get_ground_state,
    prepare_mp2_amplitudes_actmo,
    sort_mp2_amplitudes,
    remove_mp2_amplitudes,
    group_mp2_amplitudes,
)
from select_ia_pairs_parallel import select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel

# The original serial implementation, extracted out of utilcsf.py (where it had
# become dead code, shadowed by a bottom-of-file reassignment to the parallel
# version) into legacy_serial_implementations.py precisely so this benchmark
# has a real baseline to compare against.
from legacy_serial_implementations import select_ia_pairs_for_CSF_E0_with_sym_CSF as _original_select
from main import (
    load_molecular_data,
    CSFs,
)


# ── Helpers ───────────────────────────────────────────────────────────────────

def prepare_inputs(fcidump_path, lowest_mo_csf, highest_mo_csf,
                   lowest_mo_ucsf, highest_mo_ucsf, max_seniority,
                   mp2_ampld_thrsh=0.0):
    """Load FCIDUMP and build all inputs needed by select_ia_pairs_*."""
    print(f"\nLoading molecular data from {fcidump_path} ...")
    fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial = \
        load_molecular_data(fcidump_path)
    n_spatial_mo = obt_spatial.shape[0]
    print(f"  nelec={nelec}, n_spatial_mo={n_spatial_mo}, Enuc={Enuc:.6f}")

    print(f"Generating CSFs with max_seniority={max_seniority} ...")
    list_CSF, list_SOMO_DMO = CSFs(
        n_spatialmo   = n_spatial_mo,
        nelec         = nelec,
        actmo_start   = lowest_mo_csf,
        actmo_end     = highest_mo_csf,
        max_seniority = max_seniority,
        l_pair_ex     = False,
    )
    print(f"  Total CSFs: {len(list_CSF)}")

    # Build MP2 ia-pair list (same as UCSFs_from_pair_amplitudes)
    list_act_orb = list(range(lowest_mo_csf, highest_mo_csf + 1))
    mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
        hole_upbound   = highest_mo_csf,
        part_lowbound  = lowest_mo_csf,
        orbene         = orbene,
        tbt            = tbt,
        l_no_sym       = True,
        debug          = False,
    )
    sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr = sort_mp2_amplitudes(
        mp2_ampld_list, mp2_Ecorr_list, ia_pair_list, False)
    remove_mp2_amplitudes(
        sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr,
        mp2_ampld_thrsh, list_act_orb=list_act_orb, l_remove_actorb_pair=False)
    _, group_mp2_iapair, __ = group_mp2_amplitudes(
        sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr, l_no_groupping=True)
    print(f"  MP2 ia-pair groups: {len(group_mp2_iapair)}")

    no_external_pairs   = (lowest_mo_csf == lowest_mo_ucsf and
                           highest_mo_csf == highest_mo_ucsf)
    l_include_ia_in_CAS = not no_external_pairs

    excluded_mo = (list(range(lowest_mo_ucsf)) +
                   list(range(highest_mo_ucsf + 1, n_spatial_mo)))

    return dict(
        list_CSF            = list_CSF,
        list_SOMO_DMO       = list_SOMO_DMO,
        grouped_ia_pairs    = group_mp2_iapair,
        Enuc                = Enuc,
        obt                 = obt,
        tbt                 = tbt,
        l_include_ia_in_CAS = l_include_ia_in_CAS,
        actmo_start         = lowest_mo_csf,
        actmo_end           = highest_mo_csf,
        excluded_mo         = excluded_mo,
        n_csf               = len(list_CSF),
        n_ia_pairs          = len(group_mp2_iapair),
    )


def run_original(inputs, nparal):
    """Run the original serial implementation."""
    t0 = time.perf_counter()
    result = _original_select(
        list_CSF            = inputs['list_CSF'],
        list_SOMO_DMO       = inputs['list_SOMO_DMO'],
        grouped_ia_pairs    = inputs['grouped_ia_pairs'],
        Enuc                = inputs['Enuc'],
        obt                 = inputs['obt'],
        tbt                 = inputs['tbt'],
        l_include_ia_in_CAS = inputs['l_include_ia_in_CAS'],
        actmo_start         = inputs['actmo_start'],
        actmo_end           = inputs['actmo_end'],
        l_axial_sym         = False,
        list_sym_sign       = [],
        Ethrsh              = 0.0,
        list_mo_exclud      = inputs['excluded_mo'],
        nparal              = nparal,
        debug               = False,
    )
    elapsed = time.perf_counter() - t0
    return elapsed, result


def run_parallel(inputs, nparal):
    """Run the new parallel implementation."""
    t0 = time.perf_counter()
    result = select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel(
        list_CSF            = inputs['list_CSF'],
        list_SOMO_DMO       = inputs['list_SOMO_DMO'],
        grouped_ia_pairs    = inputs['grouped_ia_pairs'],
        Enuc                = inputs['Enuc'],
        obt                 = inputs['obt'],
        tbt                 = inputs['tbt'],
        l_include_ia_in_CAS = inputs['l_include_ia_in_CAS'],
        actmo_start         = inputs['actmo_start'],
        actmo_end           = inputs['actmo_end'],
        l_axial_sym         = False,
        list_sym_sign       = [],
        Ethrsh              = 0.0,
        list_mo_exclud      = inputs['excluded_mo'],
        nparal              = nparal,
        debug               = False,
    )
    elapsed = time.perf_counter() - t0
    return elapsed, result


def results_match(r1, r2, tol=1e-10):
    """
    Check that two select_ia_pairs results are equivalent.
    Returns (match: bool, details: str).
    Compares list lengths and sym_CSF_vec arrays numerically.
    """
    ex1, ia1, gm1, sv1 = r1
    ex2, ia2, gm2, sv2 = r2

    if len(ex1) != len(ex2):
        return False, f"ex_space length mismatch: {len(ex1)} vs {len(ex2)}"
    if len(ia1) != len(ia2):
        return False, f"ia_pair length mismatch: {len(ia1)} vs {len(ia2)}"
    if len(gm1) != len(gm2):
        return False, f"genmat length mismatch: {len(gm1)} vs {len(gm2)}"
    if len(sv1) != len(sv2):
        return False, f"sym_CSF_vec length mismatch: {len(sv1)} vs {len(sv2)}"

    for i, (v1, v2) in enumerate(zip(sv1, sv2)):
        if not np.allclose(v1, v2, atol=tol):
            return False, f"sym_CSF_vec[{i}] mismatch: max_diff={np.max(np.abs(v1-v2)):.2e}"

    for i, (s1, s2) in enumerate(zip(ex1, ex2)):
        if len(s1) != len(s2):
            return False, f"ex_space[{i}] length mismatch: {len(s1)} vs {len(s2)}"

    return True, "OK"


def print_table(rows, serial_time):
    """Pretty-print benchmark results."""
    header = f"{'Implementation':<22} {'nparal':>8} {'Time (s)':>12} {'Speedup':>10} {'vs serial':>12}"
    print("\n" + "=" * len(header))
    print(header)
    print("=" * len(header))
    for r in rows:
        speedup_vs_serial = serial_time / r['time'] if r['time'] > 0 else float('nan')
        print(f"{r['impl']:<22} {r['nparal']:>8} {r['time']:>12.2f} "
              f"{r['speedup_vs_self']:>10.2f}x {speedup_vs_serial:>11.2f}x")
    print("=" * len(header))


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Benchmark serial vs parallel select_ia_pairs_for_CSF_E0_with_sym_CSF"
    )
    parser.add_argument("--fcidump",         required=True,
                        help="Path to FCIDUMP file")
    parser.add_argument("--max-seniority",   type=int, default=4,
                        help="Max seniority for CSF generation (4=fast, 6=real size)")
    parser.add_argument("--lowest-mo-csf",   type=int, default=0)
    parser.add_argument("--highest-mo-csf",  type=int, default=9)
    parser.add_argument("--lowest-mo-ucsf",  type=int, default=0)
    parser.add_argument("--highest-mo-ucsf", type=int, default=9)
    parser.add_argument("--mp2-ampld-thrsh", type=float, default=0.0)
    parser.add_argument("--n-parallel",      type=int, nargs="+",
                        default=[1, 2, 4, 8, 16],
                        help="Worker counts to benchmark for the parallel impl")
    parser.add_argument("--skip-original",   action="store_true",
                        help="Skip the original serial run (saves time for large systems)")
    parser.add_argument("--output-csv",      default=None,
                        help="Optional path to write results CSV")
    parser.add_argument("--verify",          action="store_true", default=True,
                        help="Verify parallel results match serial (default: True)")
    parser.add_argument("--no-verify",       action="store_true",
                        help="Skip result verification")
    args = parser.parse_args()

    do_verify = args.verify and not args.no_verify

    # ── Prepare inputs ────────────────────────────────────────────────────────
    inputs = prepare_inputs(
        fcidump_path   = args.fcidump,
        lowest_mo_csf  = args.lowest_mo_csf,
        highest_mo_csf = args.highest_mo_csf,
        lowest_mo_ucsf = args.lowest_mo_ucsf,
        highest_mo_ucsf= args.highest_mo_ucsf,
        max_seniority  = args.max_seniority,
        mp2_ampld_thrsh= args.mp2_ampld_thrsh,
    )
    print(f"\nBenchmark config:")
    print(f"  n_csf      = {inputs['n_csf']}")
    print(f"  n_ia_pairs = {inputs['n_ia_pairs']}")
    print(f"  total iterations (serial) = {inputs['n_csf'] * inputs['n_ia_pairs']}")

    rows = []
    serial_time = None
    serial_result = None

    # ── Original (serial outer loop, nparal only affects sub-H builds) ────────
    if not args.skip_original:
        nparal_orig = 1   # nparal=1 → pure serial, fairest baseline
        print(f"\n[original / serial] nparal={nparal_orig} ...")
        t, result = run_original(inputs, nparal_orig)
        serial_time   = t
        serial_result = result
        print(f"  Done in {t:.2f}s")
        rows.append(dict(impl="original (serial)", nparal=nparal_orig,
                         time=t, speedup_vs_self=1.0))

        # Also run original with sub-H parallelism to show it doesn't help much
        for np_orig in [n for n in args.n_parallel if n > 1]:
            print(f"\n[original / sub-H parallel] nparal={np_orig} ...")
            t, _ = run_original(inputs, np_orig)
            speedup = serial_time / t
            print(f"  Done in {t:.2f}s  (speedup vs serial: {speedup:.2f}x)")
            rows.append(dict(impl="original (sub-H par)", nparal=np_orig,
                             time=t, speedup_vs_self=speedup))

    # ── New parallel implementation ───────────────────────────────────────────
    first_parallel_time = None
    for nparal in args.n_parallel:
        print(f"\n[parallel / outer-CSF] nparal={nparal} ...")
        t, result = run_parallel(inputs, nparal)
        if first_parallel_time is None:
            first_parallel_time = t
        speedup_vs_self = first_parallel_time / t
        print(f"  Done in {t:.2f}s  (speedup vs nparal=1: {speedup_vs_self:.2f}x)")

        # Verify correctness vs serial result
        if do_verify and serial_result is not None:
            match, detail = results_match(serial_result, result)
            status = "✓ match" if match else f"✗ MISMATCH ({detail})"
            print(f"  Correctness check: {status}")
        elif do_verify and nparal == args.n_parallel[0]:
            # No serial result to compare; stash first parallel result
            serial_result = result

        rows.append(dict(impl="parallel (outer-CSF)", nparal=nparal,
                         time=t, speedup_vs_self=speedup_vs_self))

    # ── Print summary table ───────────────────────────────────────────────────
    if serial_time is None:
        serial_time = first_parallel_time  # use nparal=1 parallel as baseline

    print_table(rows, serial_time)

    # ── Projected walltime savings ────────────────────────────────────────────
    if serial_time is not None and len(rows) > 1:
        print("\nProjected walltime for full sen=6 job (1516 CSFs, extrapolated):")
        scale = 1516 / inputs['n_csf']
        for r in rows:
            projected = r['time'] * scale / 3600
            print(f"  {r['impl']:<22} nparal={r['nparal']:>4}  →  ~{projected:.1f}h")

    # ── Write CSV ─────────────────────────────────────────────────────────────
    if args.output_csv:
        fieldnames = ["impl", "nparal", "time_s", "speedup_vs_self",
                      "speedup_vs_serial", "n_csf", "n_ia_pairs", "max_seniority"]
        with open(args.output_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for r in rows:
                sv_serial = serial_time / r['time'] if serial_time else None
                writer.writerow(dict(
                    impl             = r['impl'],
                    nparal           = r['nparal'],
                    time_s           = round(r['time'], 3),
                    speedup_vs_self  = round(r['speedup_vs_self'], 3),
                    speedup_vs_serial= round(sv_serial, 3) if sv_serial else "",
                    n_csf            = inputs['n_csf'],
                    n_ia_pairs       = inputs['n_ia_pairs'],
                    max_seniority    = args.max_seniority,
                ))
        print(f"\nResults written to: {args.output_csv}")


if __name__ == "__main__":
    main()