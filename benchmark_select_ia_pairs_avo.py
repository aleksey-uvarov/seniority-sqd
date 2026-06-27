"""
benchmark_select_ia_pairs_AVO.py
================================
Benchmarks the original (serial) `select_ia_pairs_AVO_1by1` against the
parallel `select_ia_pairs_AVO_1by1_parallel` across a range of worker counts.

This is the AVO counterpart of `benchmark_select_ia_pairs.py` (the PT/MP2
benchmark).  Same CLI shape, same table/CSV output; the verification step is
adapted to AVO outputs (greedy-selected ia pairs, optimised angles, and the
final per-CSF UCSF energy).

Usage
-----
    python benchmark_select_ia_pairs_AVO.py \\
        --fcidump hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP \\
        --max-seniority 4 \\
        --n-parallel 1 2 4 8 16 32 \\
        --lowest-mo-csf 0 --highest-mo-csf 9 \\
        --output-csv bench_avo_sen4.csv

For the full-size problem (long serial baseline), split across processes /
nodes and skip the serial reference, exactly as you did for PT:

    python benchmark_select_ia_pairs_AVO.py \\
        --fcidump hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP \\
        --max-seniority 6 --lowest-mo-csf 0 --highest-mo-csf 9 \\
        --skip-original --no-verify --n-parallel 4 8 \\
        --output-csv bench_avo_sen6_inst1.csv

Notes
-----
* --max-seniority controls CSF count (4 ~ quick, 6 ~ real size).
* --n-parallel is a list of worker counts for the OUTER CSF loop.  Including 1
  runs the parallel routine's serial fallback — useful to measure the pure
  refactor overhead vs. the original.
* The serial reference is the ORIGINAL `select_ia_pairs_AVO_1by1` (skip with
  --skip-original).  Speedups are reported vs. that reference if present, else
  vs. the smallest nparal that was run.
* AVO per-CSF cost (greedy BFGS) is much higher than PT's, so good parallel
  efficiency is expected even at sen=4.  Benchmark sen=4 AND sen=6 to confirm.
* Thread caps default to 1 (set BEFORE numpy import below) so BLAS does not
  oversubscribe against the outer Pool — the same oversubscription that tanked
  the PT benchmark at high nparal.  Override by exporting OMP_NUM_THREADS etc.
  before launching.  Budget: n_jobs x nparal x OMP <= cores_on_node.
"""

import os
# ── Thread caps FIRST, before numpy/pyscf import, so they actually take hold ──
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import sys
import time
import numpy as np

# ── Path setup (adjust to your layout if needed) ──────────────────────────────
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

from util_CSF_and_UCSF_2 import (
    select_ia_pairs_AVO_1by1,        # original (serial reference)
    Helm_between_CSFs,               # for energy verification
)
from select_ia_pairs_avo_parallel import (
    select_ia_pairs_AVO_1by1_parallel,   # new (parallel over CSFs)
)
from utilcsf import (
    prepare_mp2_amplitudes_actmo,
    sort_mp2_amplitudes,
    remove_mp2_amplitudes,
    group_mp2_amplitudes,
)
from main import load_molecular_data, CSFs


# ── Input preparation ─────────────────────────────────────────────────────────

def prepare_avo_inputs(fcidump_path, mo_energy_file, orbene_source,
                       lowest_mo_csf, highest_mo_csf, max_seniority,
                       mp2_ampld_thrsh=0.0):
    """
    Build the exact inputs `select_ia_pairs_AVO_1by1` consumes, replicating the
    setup inside `ucsfs_from_avo` (main.py).  The CSF active-space bounds double
    as the MP2 actmo bounds, as in the production call.
    """
    print(f"Loading molecular data from {fcidump_path} ...")
    (fcidump_data, Enuc, obt, tbt, orbene,
     nelec, obt_spatial) = load_molecular_data(
        fcidump_path, mo_energy_file=mo_energy_file, orbene_source=orbene_source)

    n_spatial = obt_spatial.shape[0]
    print(f"  nelec={nelec}, n_spatial_mo={n_spatial}, Enuc={Enuc:.6f}")

    print(f"Generating CSFs with max_seniority={max_seniority} ...")
    list_CSF, list_SOMO_DMO = CSFs(
        n_spatial, nelec, lowest_mo_csf, highest_mo_csf,
        max_seniority, l_pair_ex=False)

    # Deduplicate by (SOMO, DMO) set — identical to main.py's filtering.
    seen = set()
    filtered_CSFs = []
    for i, sd in enumerate(list_SOMO_DMO):
        key = (sd[0], sd[1])
        if key not in seen:
            seen.add(key)
            filtered_CSFs.append(list_CSF[i])
    print(f"  Total CSFs (after dedup): {len(filtered_CSFs)}")

    # ── MP2 ia-pair pool (same recipe as ucsfs_from_avo) ─────────────────────
    actmo_start, actmo_end = lowest_mo_csf, highest_mo_csf
    list_act_orb = list(range(actmo_start, actmo_end + 1))

    mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
        hole_upbound=actmo_end,
        part_lowbound=actmo_start,
        orbene=orbene,
        tbt=tbt,
        l_no_sym=True,
        debug=False)

    sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr = sort_mp2_amplitudes(
        mp2_ampld_list, mp2_Ecorr_list, ia_pair_list, False)

    remove_mp2_amplitudes(
        sorted_ampld_list=sorted_mp2_ampld,
        sorted_ia_pair_list=sorted_ia_pair,
        sorted_Ecorr_list=sorted_mp2_Ecorr,
        small_thrsh=mp2_ampld_thrsh,
        list_mo_exclud=[],
        list_act_orb=list_act_orb,
        l_remove_actorb_pair=False)

    group_mp2_ampld, group_mp2_iapair, group_mp2_Ecorr = group_mp2_amplitudes(
        sorted_mp2_ampld, sorted_ia_pair, sorted_mp2_Ecorr, l_no_groupping=True)

    print(f"  MP2 ia-pair pool size: {len(group_mp2_iapair)}")

    return {
        "list_CSF": filtered_CSFs,
        "group_mp2_iapair": group_mp2_iapair,
        "group_mp2_ampld": group_mp2_ampld,
        "Enuc": Enuc, "obt": obt, "tbt": tbt,
    }


# ── Verification ──────────────────────────────────────────────────────────────

def verify_against_reference(ref, test, Enuc, obt, tbt,
                             atol_theta=1e-5, atol_energy=1e-8):
    """
    Compare a (test) AVO result against the serial (ref) result.

    Returns (ok: bool, message: str).  Checks, per CSF:
      1. same number of selected ia pairs,
      2. identical selected pairs in the same greedy order,
      3. optimised angles match within atol_theta,
      4. final UCSF energy <U|H|U> matches within atol_energy (physical check).
    """
    (ref_ex, ref_grp, ref_gen, ref_theta, ref_sym, ref_ucsf) = ref
    (tst_ex, tst_grp, tst_gen, tst_theta, tst_sym, tst_ucsf) = test

    if len(ref_grp) != len(tst_grp):
        return False, (f"CSF count differs: ref={len(ref_grp)} test={len(tst_grp)}")

    for i in range(len(ref_grp)):
        if ref_grp[i] != tst_grp[i]:
            return False, (f"CSF {i}: selected pair groups differ\n"
                           f"    ref ={ref_grp[i]}\n    test={tst_grp[i]}")

        rt = np.asarray(ref_theta[i], dtype=float)
        tt = np.asarray(tst_theta[i], dtype=float)
        if rt.shape != tt.shape:
            return False, (f"CSF {i}: theta count differs "
                           f"({rt.shape} vs {tt.shape})")
        if rt.size and not np.allclose(rt, tt, atol=atol_theta):
            return False, (f"CSF {i}: thetas differ beyond {atol_theta}\n"
                           f"    max|Δθ|={np.max(np.abs(rt - tt)):.3e}")

        e_ref = Helm_between_CSFs(Enuc, obt, tbt, ref_ucsf[i], ref_ucsf[i])
        e_tst = Helm_between_CSFs(Enuc, obt, tbt, tst_ucsf[i], tst_ucsf[i])
        if not np.isclose(e_ref, e_tst, atol=atol_energy):
            return False, (f"CSF {i}: final UCSF energy differs by "
                           f"{abs(e_ref - e_tst):.3e} (> {atol_energy})")

    return True, f"OK ({len(ref_grp)} CSFs match)"


# ── Single timed run ──────────────────────────────────────────────────────────

def run_avo(func, inp, nparal, ethrsh, lazy, repeats=1):
    """Run `func` `repeats` times; return (best_time, last_result)."""
    best = float("inf")
    result = None
    for _ in range(repeats):
        t0 = time.perf_counter()
        result = func(
            list_CSF=inp["list_CSF"],
            group_mp2_iapair=inp["group_mp2_iapair"],
            group_mp2_ampld=inp["group_mp2_ampld"],
            Enuc=inp["Enuc"], obt=inp["obt"], tbt=inp["tbt"],
            Ethrsh=ethrsh,
            nparal=nparal,
            debug=False,
            lazy_eval_of_pair_excitations=lazy,
        )
        best = min(best, time.perf_counter() - t0)
    return best, result


# ── Main ──────────────────────────────────────────────────────────────────────

CSV_FIELDS = ["implementation", "nparal", "time_s", "speedup_vs_base",
              "verify", "n_csf", "max_seniority", "ethrsh", "lazy_eval"]


def open_incremental_csv(path):
    """
    Open `path` for writing, emit the header, and force it to disk.

    Returns (file_handle, csv_writer).  Caller appends rows with
    `append_csv_row` so each completed run survives a crash mid-benchmark
    (e.g. a laptop dying after a 2.5h serial run).
    """
    d = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(d, exist_ok=True)
    f = open(path, "w", newline="")
    w = csv.writer(f)
    w.writerow(CSV_FIELDS)
    f.flush()
    os.fsync(f.fileno())
    return f, w


def append_csv_row(f, w, row):
    """Append one row and fsync, so it's on disk before the next run starts."""
    w.writerow(row)
    f.flush()
    os.fsync(f.fileno())


def main():
    ap = argparse.ArgumentParser(description="Benchmark serial vs parallel AVO 1-by-1.")
    ap.add_argument("--fcidump", required=True)
    ap.add_argument("--max-seniority", type=int, required=True)
    ap.add_argument("--n-parallel", type=int, nargs="+", required=True,
                    help="Worker counts for the outer CSF loop, e.g. 1 2 4 8 16")
    ap.add_argument("--lowest-mo-csf", type=int, default=0)
    ap.add_argument("--highest-mo-csf", type=int, default=9)
    ap.add_argument("--mp2-ampld-thrsh", type=float, default=0.0)
    ap.add_argument("--ethrsh", type=float, default=1e-6,
                    help="Energy threshold for AVO selection (matches ucsfs_from_avo).")
    ap.add_argument("--mo-energy-file", default=None)
    ap.add_argument("--orbene-source", default="auto",
                    choices=["auto", "sidecar", "recompute", "diag_h1", "broken"])
    ap.add_argument("--no-lazy", action="store_true",
                    help="Disable lazy_eval_of_pair_excitations.")
    ap.add_argument("--repeats", type=int, default=1,
                    help="Timed repeats per nparal (best time kept).")
    ap.add_argument("--skip-original", action="store_true",
                    help="Skip the original-serial reference run.")
    ap.add_argument("--no-verify", action="store_true",
                    help="Skip correctness verification of parallel results.")
    ap.add_argument("--output-csv", default=None)
    args = ap.parse_args()

    lazy = not args.no_lazy

    inp = prepare_avo_inputs(
        args.fcidump, args.mo_energy_file, args.orbene_source,
        args.lowest_mo_csf, args.highest_mo_csf, args.max_seniority,
        args.mp2_ampld_thrsh)

    n_csf = len(inp["list_CSF"])
    print("\nBenchmark config:")
    print(f"  n_csf      = {n_csf}")
    print(f"  n_ia_pool  = {len(inp['group_mp2_iapair'])}")
    print(f"  ethrsh     = {args.ethrsh}")
    print(f"  lazy_eval  = {lazy}")
    print(f"  repeats    = {args.repeats}")

    rows = []          # (impl, nparal, time_s)
    reference = None
    serial_time = None

    # ── Incremental CSV: rows are flushed to disk the moment each run ends ────
    csv_file = csv_writer = None
    if args.output_csv:
        csv_file, csv_writer = open_incremental_csv(args.output_csv)
        print(f"\nWriting results incrementally to: {args.output_csv}")

    def emit_row(impl, nparal, t, verify_status):
        """Record a result in `rows` and immediately persist it to the CSV."""
        rows.append((impl, nparal, t))
        if csv_writer is None:
            return
        # Denominator: serial time if we ran it, else the first row recorded.
        base = serial_time if serial_time is not None else rows[0][2]
        sp = (base / t) if base else ""
        append_csv_row(csv_file, csv_writer,
                       [impl, nparal, f"{t:.4f}",
                        f"{sp:.4f}" if sp != "" else "", verify_status,
                        n_csf, args.max_seniority, args.ethrsh, lazy])

    # ── Serial reference (original routine) ──────────────────────────────────
    if not args.skip_original:
        print("\n[original / serial] nparal=1 ...")
        serial_time, reference = run_avo(
            select_ia_pairs_AVO_1by1, inp, 1, args.ethrsh, lazy, args.repeats)
        print(f"  Done in {serial_time:.2f}s")
        emit_row("original (serial)", 1, serial_time, "reference")

    # ── Parallel runs ────────────────────────────────────────────────────────
    for nparal in args.n_parallel:
        print(f"\n[parallel / outer-CSF] nparal={nparal} ...")
        t, result = run_avo(
            select_ia_pairs_AVO_1by1_parallel, inp, nparal,
            args.ethrsh, lazy, args.repeats)

        # speedup reference: serial if available, else first parallel time
        base = serial_time if serial_time is not None else (
            rows[0][2] if rows else None)
        speed = f"{base / t:.2f}x" if base else "n/a"
        print(f"  Done in {t:.2f}s  (speedup: {speed})")

        verify_status = "skipped"
        if not args.no_verify and reference is not None:
            ok, msg = verify_against_reference(
                reference, result, inp["Enuc"], inp["obt"], inp["tbt"])
            verify_status = "PASS" if ok else "FAIL"
            print(f"  verify: {verify_status} — {msg}")
            if not ok:
                print("  WARNING: parallel result does NOT match serial reference!")

        emit_row("parallel (outer-CSF)", nparal, t, verify_status)

    # ── Summary table ────────────────────────────────────────────────────────
    base_time = serial_time if serial_time is not None else min(
        (r[2] for r in rows), default=None)
    print("\n" + "=" * 68)
    print(f"{'Implementation':<24}{'nparal':>8}{'Time (s)':>12}{'Speedup':>11}")
    print("=" * 68)
    for impl, nparal, t in rows:
        sp = f"{base_time / t:.2f}x" if base_time else "n/a"
        print(f"{impl:<24}{nparal:>8}{t:>12.2f}{sp:>11}")
    print("=" * 68)

    # ── Close incremental CSV ────────────────────────────────────────────────
    if csv_file is not None:
        csv_file.close()
        print(f"Results written to: {args.output_csv}")


if __name__ == "__main__":
    main()