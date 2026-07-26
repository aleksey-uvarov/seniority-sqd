"""
benchmark_csf_generation.py
============================
Benchmarks the CSF-generation pipeline (`main.CSFs` / `utilcsf.generate_CASCI_space`)
before vs. after the two optimizations described in the CSF/UCSF generation plan:

  1. l_single_spin_coupling=True — generate only the first genealogically-coupled
     spin function per SOMO/DMO orbital pattern, instead of generating all f(s)
     (Catalan-related) prototypes and discarding f(s)-1 of them via a post-hoc
     `unique_somo_dmo_sets` filter (the historical main.py behavior).
  2. seniorities=[...] — generate only the requested seniorities directly,
     instead of always generating the full contiguous range 0..max_seniority
     (needed even when only a single high seniority, e.g. 10, is wanted).

Three variants are timed and cross-verified for each target seniority `s`:
  OLD-FULL       : generate seniorities 0..s with l_single_spin_coupling=False,
                    then apply the historical unique_somo_dmo_sets filter.
                    This is exactly what `main.py --max_seniority s` used to do.
  TARGETED-ONLY  : generate only seniority s (seniorities=[s]) with
                    l_single_spin_coupling=False + the same post-hoc filter.
                    Isolates the benefit of seniority targeting alone.
  NEW-FULL       : generate only seniority s with l_single_spin_coupling=True.
                    Both optimizations combined — what main.py does today.

A separate microbenchmark isolates the third, smaller fix: materializing every
DMO (doubly-occupied-orbital) combination via `list(combinations(...))` when
only the first (`l_pair_ex=False`, the case for every live caller) is ever used,
vs. lazily fetching just that first one via `next(combinations(...))`.

Usage
-----
    python benchmark_csf_generation.py \\
        --n-spatialmo 12 --nelec 10 \\
        --lowest-mo-csf 0 --highest-mo-csf 11 \\
        --seniorities 4 6 8 10 \\
        --output-csv bench_csf_gen.csv

    # or derive n_spatialmo/nelec from an FCIDUMP, matching the other benchmarks:
    python benchmark_csf_generation.py \\
        --fcidump hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP \\
        --lowest-mo-csf 0 --highest-mo-csf 9 \\
        --seniorities 4 6 8 10

Notes
-----
* OLD-FULL cost grows like C(nactorb, s) * f(s) for the *largest* requested
  seniority s (plus every smaller seniority too) — f(8)=14, f(10)=42. Keep
  --n-spatialmo modest (e.g. <= 12-14 active orbitals) when including
  seniority 8/10 in --seniorities, or OLD-FULL may take a long time.
* Every row is cross-verified against NEW-FULL (same final CSF content, not
  just the same count) so a "PASS" means the optimizations are provably
  equivalent to the historical behavior, not just faster.
"""

import argparse
import csv
import itertools
import os
import sys
import time

import numpy as np

# ── Path setup (adjust to your layout if needed) ──────────────────────────────
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

from main import CSFs, load_molecular_data, seniority as seniority_of


# ── Historical post-hoc filter (main.py's old unique_somo_dmo_sets logic) ─────

def dedupe_by_somo_dmo(list_csf, list_somo_dmo):
    seen = set()
    kept_csf, kept_somo_dmo = [], []
    for csf, somo_dmo in zip(list_csf, list_somo_dmo):
        key = (somo_dmo[0], somo_dmo[1])
        if key not in seen:
            seen.add(key)
            kept_csf.append(csf)
            kept_somo_dmo.append(somo_dmo)
    return kept_csf, kept_somo_dmo


# ── The three variants ──────────────────────────────────────────────────────

def run_old_full(n_spatialmo, nelec, actmo_start, actmo_end, s):
    """Historical behavior: main.py --max_seniority s (contiguous 0..s,
    generate-all-prototypes, filter afterward)."""
    t0 = time.perf_counter()
    list_csf_raw, list_somo_dmo_raw = CSFs(
        n_spatialmo, nelec, actmo_start, actmo_end,
        max_seniority=s, l_pair_ex=False, l_single_spin_coupling=False)
    n_raw = len(list_csf_raw)
    list_csf, list_somo_dmo = dedupe_by_somo_dmo(list_csf_raw, list_somo_dmo_raw)
    elapsed = time.perf_counter() - t0
    return elapsed, n_raw, list_csf, list_somo_dmo


def run_targeted_only(n_spatialmo, nelec, actmo_start, actmo_end, s):
    """Seniority targeting alone: only seniority s, but still generating (and
    discarding) every genealogical spin-coupling prototype."""
    t0 = time.perf_counter()
    list_csf_raw, list_somo_dmo_raw = CSFs(
        n_spatialmo, nelec, actmo_start, actmo_end,
        max_seniority=s, seniorities=[s], l_pair_ex=False,
        l_single_spin_coupling=False)
    n_raw = len(list_csf_raw)
    list_csf, list_somo_dmo = dedupe_by_somo_dmo(list_csf_raw, list_somo_dmo_raw)
    elapsed = time.perf_counter() - t0
    return elapsed, n_raw, list_csf, list_somo_dmo


def run_new_full(n_spatialmo, nelec, actmo_start, actmo_end, s):
    """Both optimizations combined — what main.py does today."""
    t0 = time.perf_counter()
    list_csf, list_somo_dmo = CSFs(
        n_spatialmo, nelec, actmo_start, actmo_end,
        max_seniority=s, seniorities=[s], l_pair_ex=False,
        l_single_spin_coupling=True)
    elapsed = time.perf_counter() - t0
    return elapsed, len(list_csf), list_csf, list_somo_dmo


# ── Correctness verification ───────────────────────────────────────────────

def verify_equivalent(list_csf_a, list_somo_dmo_a, list_csf_b, list_somo_dmo_b):
    """Same SOMO/DMO keys in the same order, same CSF occupation vectors."""
    keys_a = [(sd[0], sd[1]) for sd in list_somo_dmo_a]
    keys_b = [(sd[0], sd[1]) for sd in list_somo_dmo_b]
    if keys_a != keys_b:
        return False, f"SOMO/DMO keys differ ({len(keys_a)} vs {len(keys_b)})"
    if len(list_csf_a) != len(list_csf_b):
        return False, f"CSF count differs ({len(list_csf_a)} vs {len(list_csf_b)})"
    for csf_a, csf_b in zip(list_csf_a, list_csf_b):
        if len(csf_a[0]) != len(csf_b[0]):
            return False, "determinant-count mismatch within a CSF"
        for on_a, on_b in zip(csf_a[0], csf_b[0]):
            if not np.array_equal(on_a, on_b):
                return False, "occupation-vector mismatch"
    return True, f"OK ({len(list_csf_a)} CSFs match)"


# ── DMO materialization microbenchmark ──────────────────────────────────────

def bench_dmo_materialization(nactorb, s, nactel, repeats=3):
    """Compare list(combinations(...)) (old) vs next(combinations(...)) (new)
    for the (list_left_orb_size, Ndmo) sizes that arise at seniority s."""
    n_left = nactorb - s
    ndmo = (nactel - s) // 2
    if n_left < 0 or ndmo < 0 or ndmo > n_left:
        return None
    left_orb = list(range(n_left))

    t_old = min(
        _time_once(lambda: list(itertools.combinations(left_orb, ndmo)))
        for _ in range(repeats)
    )
    t_new = min(
        _time_once(lambda: next(itertools.combinations(left_orb, ndmo)))
        for _ in range(repeats)
    )
    from math import comb
    n_combos = comb(n_left, ndmo)
    return {
        "n_left": n_left, "ndmo": ndmo, "n_combos": n_combos,
        "t_old": t_old, "t_new": t_new,
    }


def _time_once(fn):
    t0 = time.perf_counter()
    fn()
    return time.perf_counter() - t0


# ── CSV ──────────────────────────────────────────────────────────────────────

CSV_FIELDS = ["seniority", "variant", "n_csf_raw", "n_csf_final",
              "time_s", "speedup_vs_old_full", "verify"]


def open_incremental_csv(path):
    d = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(d, exist_ok=True)
    f = open(path, "w", newline="")
    w = csv.writer(f)
    w.writerow(CSV_FIELDS)
    f.flush()
    os.fsync(f.fileno())
    return f, w


def append_csv_row(f, w, row):
    w.writerow(row)
    f.flush()
    os.fsync(f.fileno())


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Benchmark lean vs. historical CSF generation (main.CSFs).")
    ap.add_argument("--fcidump", default=None,
                    help="Optional FCIDUMP to derive --n-spatialmo/--nelec from.")
    ap.add_argument("--n-spatialmo", type=int, default=None)
    ap.add_argument("--nelec", type=int, default=None)
    ap.add_argument("--lowest-mo-csf", type=int, default=0)
    ap.add_argument("--highest-mo-csf", type=int, required=True)
    ap.add_argument("--seniorities", type=int, nargs="+", required=True,
                    help="Target seniorities to benchmark, e.g. 4 6 8 10")
    ap.add_argument("--output-csv", default=None)
    args = ap.parse_args()

    if args.fcidump:
        _, _, _, _, _, nelec, obt_spatial = load_molecular_data(args.fcidump)
        n_spatialmo = obt_spatial.shape[0]
    else:
        if args.n_spatialmo is None or args.nelec is None:
            ap.error("either --fcidump or both --n-spatialmo and --nelec are required")
        n_spatialmo, nelec = args.n_spatialmo, args.nelec

    actmo_start, actmo_end = args.lowest_mo_csf, args.highest_mo_csf
    nactorb = actmo_end - actmo_start + 1
    nactel = nelec - actmo_start * 2

    print(f"n_spatialmo={n_spatialmo}, nelec={nelec}, "
          f"active window=[{actmo_start},{actmo_end}] (nactorb={nactorb}, nactel={nactel})")

    csv_file = csv_writer = None
    if args.output_csv:
        csv_file, csv_writer = open_incremental_csv(args.output_csv)
        print(f"Writing results incrementally to: {args.output_csv}")

    rows = []  # (seniority, variant, n_raw, n_final, t, verify)

    for s in sorted(args.seniorities):
        print(f"\n{'='*70}\nSeniority {s}\n{'='*70}")

        print("  [OLD-FULL]      generating 0.." + str(s) + " (all spin couplings) ...")
        t_old, n_raw_old, csf_old, somo_dmo_old = run_old_full(
            n_spatialmo, nelec, actmo_start, actmo_end, s)
        # Keep only the seniority-s slice for a fair per-seniority comparison
        # (OLD-FULL necessarily also built 0..s-2 along the way).
        idx_s = [i for i, csf in enumerate(csf_old) if seniority_of(csf[0][0]) == s]
        csf_old_s = [csf_old[i] for i in idx_s]
        somo_dmo_old_s = [somo_dmo_old[i] for i in idx_s]
        print(f"    time={t_old:.4f}s  n_raw(all sen)={n_raw_old}  n_final(sen={s})={len(csf_old_s)}")
        rows.append((s, "OLD-FULL", n_raw_old, len(csf_old_s), t_old, "reference"))
        if csv_writer:
            append_csv_row(csv_file, csv_writer,
                           [s, "OLD-FULL", n_raw_old, len(csf_old_s), f"{t_old:.4f}", "1.00x", "reference"])

        print("  [TARGETED-ONLY] generating seniority", s, "only (all spin couplings) ...")
        t_tgt, n_raw_tgt, csf_tgt, somo_dmo_tgt = run_targeted_only(
            n_spatialmo, nelec, actmo_start, actmo_end, s)
        ok, msg = verify_equivalent(csf_old_s, somo_dmo_old_s, csf_tgt, somo_dmo_tgt)
        print(f"    time={t_tgt:.4f}s  n_raw={n_raw_tgt}  n_final={len(csf_tgt)}  "
              f"speedup={t_old / t_tgt:.2f}x  verify={'PASS' if ok else 'FAIL: ' + msg}")
        rows.append((s, "TARGETED-ONLY", n_raw_tgt, len(csf_tgt), t_tgt, "PASS" if ok else "FAIL"))
        if csv_writer:
            append_csv_row(csv_file, csv_writer,
                           [s, "TARGETED-ONLY", n_raw_tgt, len(csf_tgt), f"{t_tgt:.4f}",
                            f"{t_old / t_tgt:.2f}x", "PASS" if ok else "FAIL"])

        print("  [NEW-FULL]      generating seniority", s, "only (single spin coupling) ...")
        t_new, n_raw_new, csf_new, somo_dmo_new = run_new_full(
            n_spatialmo, nelec, actmo_start, actmo_end, s)
        ok, msg = verify_equivalent(csf_old_s, somo_dmo_old_s, csf_new, somo_dmo_new)
        print(f"    time={t_new:.4f}s  n_raw=n_final={n_raw_new}  "
              f"speedup={t_old / t_new:.2f}x  verify={'PASS' if ok else 'FAIL: ' + msg}")
        rows.append((s, "NEW-FULL", n_raw_new, len(csf_new), t_new, "PASS" if ok else "FAIL"))
        if csv_writer:
            append_csv_row(csv_file, csv_writer,
                           [s, "NEW-FULL", n_raw_new, len(csf_new), f"{t_new:.4f}",
                            f"{t_old / t_new:.2f}x", "PASS" if ok else "FAIL"])

    # ── Summary table ────────────────────────────────────────────────────────
    print("\n" + "=" * 96)
    print(f"{'Sen':>4}{'Variant':>18}{'n_raw':>12}{'n_final':>10}{'Time (s)':>12}{'Speedup':>11}{'Verify':>10}")
    print("=" * 96)
    by_sen = {}
    for s, variant, n_raw, n_final, t, verify in rows:
        by_sen.setdefault(s, {})[variant] = t
    for s, variant, n_raw, n_final, t, verify in rows:
        base = by_sen[s].get("OLD-FULL")
        sp = f"{base / t:.2f}x" if base else "n/a"
        print(f"{s:>4}{variant:>18}{n_raw:>12}{n_final:>10}{t:>12.4f}{sp:>11}{verify:>10}")
    print("=" * 96)

    if csv_file is not None:
        csv_file.close()
        print(f"Results written to: {args.output_csv}")

    # ── DMO materialization microbenchmark (isolated, small fix #3) ──────────
    print("\n" + "=" * 70)
    print("DMO materialization: list(combinations(...)) vs next(combinations(...))")
    print("=" * 70)
    print(f"{'Sen':>4}{'n_left':>8}{'Ndmo':>6}{'n_combos':>10}{'t_old(s)':>12}{'t_new(s)':>12}{'speedup':>10}")
    for s in sorted(args.seniorities):
        res = bench_dmo_materialization(nactorb, s, nactel)
        if res is None:
            continue
        sp = f"{res['t_old'] / res['t_new']:.1f}x" if res["t_new"] > 0 else "n/a"
        print(f"{s:>4}{res['n_left']:>8}{res['ndmo']:>6}{res['n_combos']:>10}"
              f"{res['t_old']:>12.6f}{res['t_new']:>12.8f}{sp:>10}")


if __name__ == "__main__":
    main()
