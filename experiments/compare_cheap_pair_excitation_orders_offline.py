"""Offline comparison of the UCSF pair-excitation orders against today's (R0) for every pool (Phase 2 of
docs/handoff_2026-11-15_cheap_pair_excitation_orders.md; design in the data directory's DECLARED_DESIGN.md).

For each (family, cap, geometry) the cache entries the warm-ups built (experiments/run_cheap_pair_excitation_orders.py) are found
by their key fields. Per rule against the reference (R0's entry; without the CSF-span screen R0-exact-fast's, which reproduces R0
where R0 exists):
- order agreement per CSF: the fraction of CSFs with the identical pair order, and Kendall tau over CSFs with >= 2 pairs;
- per label: the UCSF overlap |<U_rule|U_ref>|^2 and the total-variation distance (1/2) sum_d | |U_rule(d)|^2 - |U_ref(d)|^2 |;
- summary: overlap min / median / count below 0.99, TV max / median, and whether the determinant lists are identical;
- the warm-up's wall time (s) and peak memory footprint (GB) from /usr/bin/time -l in its log.

Outputs (--out, default the data directory's offline/): per_label/<family>__<cap>__<geometry>__<rule>.csv, summary.csv (one row per pool and rule),
order_agreement.csv, near_ties.csv (CSFs whose order differs from R0's while R0's own lowerings at the first difference are
within NEAR_TIE_HA of each other).

Usage: .venv/bin/python experiments/compare_cheap_pair_excitation_orders_offline.py --families n2_10o fe2s2_10o --caps quarter_pi fifth_pi
"""
from __future__ import annotations

import argparse
import csv
import json
import pickle
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
from scipy.stats import kendalltau

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments"))
from run_cheap_pair_excitation_orders import DATA, FAMILIES, arm_name  # noqa: E402

REFERENCE = "global_energy_lowering"
FAST_REFERENCE = "global_energy_lowering_from_secular_equation"
# R0's order between two pairs whose lowerings differ by less than this is decided by its eigensolver's noise (ARPACK, ~1e-13
# Ha) against the 1e-10 Ha tie tolerance; only reported
NEAR_TIE_HA = 1e-9
MOLECULE_STEMS = {"1.10": "n2_1_10", "1.50": "n2_1_50", "2.50": "n2_2_50", "fe2s2": "fe2s2_10e10o_casscf"}


def entries(cache_dir: Path) -> List[dict]:
    out = []
    for manifest in cache_dir.glob("ucsf__*/manifest.json"):
        fields = json.loads(manifest.read_text())["key_fields"]
        out.append(dict(path=manifest.parent, fields=fields))
    return out


def find_entry(cache_dir: Path, geometry: str, cap: str, rule: str, seed: Optional[int], screened: bool) -> Optional[Path]:
    stem = MOLECULE_STEMS[geometry]
    hits = []
    for entry in entries(cache_dir):
        f = entry["fields"]
        if not entry["path"].name.startswith(f"ucsf__{stem}"):
            continue
        if f.get("seniority_spec") not in (["max", 10], ("max", 10)):
            continue
        if (f.get("en_csf_angle_cap_magnitude") or "quarter_pi") != cap:
            continue
        if (f.get("ucsf_pair_excitation_order") or REFERENCE) != rule or f.get("ucsf_pair_excitation_order_seed") != seed:
            continue
        if ("csf_span_weight_threshold" in f) != screened:
            continue
        hits.append(entry["path"])
    if len(hits) > 1:
        raise RuntimeError(f"{len(hits)} cache entries match {geometry} {cap} {rule} {seed}: {hits}")
    return hits[0] if hits else None


def load_states(entry: Path) -> List[Dict[int, float]]:
    manifest = json.loads((entry / "manifest.json").read_text())
    coefficients = np.load(entry / "coeffs.npy")
    decimals = manifest["decimals"]
    offsets = manifest["offsets"]
    return [dict(zip(map(int, decimals[offsets[i]:offsets[i + 1]]), coefficients[offsets[i]:offsets[i + 1]]))
            for i in range(len(offsets) - 1)]


def label_metrics(state: Dict[int, float], reference: Dict[int, float]) -> dict:
    keys = set(state) | set(reference)
    a = np.array([state.get(k, 0.0) for k in keys])
    b = np.array([reference.get(k, 0.0) for k in keys])
    a /= np.linalg.norm(a)
    b /= np.linalg.norm(b)
    return dict(n_dets=len(reference), same_determinants=set(state) == set(reference),
                overlap=float(np.dot(a, b) ** 2), tv_distance=float(0.5 * np.abs(a ** 2 - b ** 2).sum()))


def warmup_cost(arm: str, geometry: str) -> dict:
    log = DATA / "logs" / "warmups" / f"{arm}__{geometry}.log"
    if not log.is_file():
        return {}
    text = log.read_text(errors="replace")
    wall = re.findall(r"\[runner\] exit (\d+) after (\d+) s", text)
    peak = re.findall(r"(\d+)\s+peak memory footprint", text)
    return dict(warmup_exit=int(wall[-1][0]) if wall else None, warmup_wall_s=int(wall[-1][1]) if wall else None,
                warmup_peak_memory_GB=round(int(peak[-1]) / 2 ** 30, 2) if peak else None)


def order_agreement(selection: dict, reference: dict) -> tuple:
    taus, identical, rows = [], 0, []
    for k, (pairs, ref_pairs) in enumerate(zip(selection["list_list_ia"], reference["list_list_ia"])):
        pairs = [tuple(map(tuple, g)) for g in pairs]
        ref_pairs = [tuple(map(tuple, g)) for g in ref_pairs]
        if sorted(pairs) != sorted(ref_pairs):
            raise RuntimeError(f"CSF {k}: the pair sets differ")
        same = pairs == ref_pairs
        identical += same
        if len(pairs) >= 2:
            position = {p: j for j, p in enumerate(pairs)}
            taus.append(kendalltau([position[p] for p in ref_pairs], range(len(ref_pairs))).statistic)
        rows.append(dict(csf=k, n_pairs=len(pairs), identical_order=same))
    taus = np.array(taus) if taus else np.array([1.0])
    n = len(selection["list_list_ia"])
    return dict(n_csf=n, n_csf_identical_order=identical, fraction_identical_order=identical / n,
                kendall_tau_median=float(np.median(taus)), kendall_tau_min=float(np.min(taus))), rows


def pool_order(selection: dict, k: int) -> list:
    """CSF k's pairs in pool order (the order ordered_pairs' per-pair keys are aligned with): the pool's pair list (sorted_ia,
    grouped one pair per group) restricted to the CSF's pairs."""
    kept = {tuple(map(tuple, g)) for g in selection["list_list_ia"][k]}
    return [((int(i), int(a)),) for i, a in selection["sorted_ia"] if ((int(i), int(a)),) in kept]


def near_ties(selection: dict, reference_selection: dict, secular_selection: dict) -> List[dict]:
    """Every CSF whose order differs from the reference's, with the exact lowerings (the secular-equation entry's keys) of the
    two pairs at the first difference: a gap below NEAR_TIE_HA means R0's own order there is decided by its solver's noise."""
    record = secular_selection["pair_order_record"]
    out = []
    for k, (pairs, ref_pairs) in enumerate(zip(selection["list_list_ia"], reference_selection["list_list_ia"])):
        pairs = [tuple(map(tuple, g)) for g in pairs]
        ref_pairs = [tuple(map(tuple, g)) for g in ref_pairs]
        if pairs == ref_pairs:
            continue
        lowering = {g: -float(x) for g, x in zip(pool_order(secular_selection, k), record["pair_keys"][k])}
        first = next(j for j, (p, q) in enumerate(zip(pairs, ref_pairs)) if p != q)
        gap = abs(lowering[pairs[first]] - lowering[ref_pairs[first]])
        out.append(dict(csf=k, n_pairs=len(pairs), first_difference=first, pair_rule=str(pairs[first]),
                        pair_reference=str(ref_pairs[first]), lowering_rule_Ha=lowering[pairs[first]],
                        lowering_reference_Ha=lowering[ref_pairs[first]], lowering_gap_Ha=gap, near_tie=bool(gap < NEAR_TIE_HA)))
    return out


def write(path: Path, rows: List[dict], append: bool = False) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    new = not path.is_file() or not append
    with path.open("a" if append else "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        if new:
            writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--families", nargs="+", required=True, choices=list(FAMILIES))
    parser.add_argument("--caps", nargs="+", required=True)
    parser.add_argument("--rules", nargs="+", default=[FAST_REFERENCE, "two_state_lowering_vs_pool_ground_state",
                                                        "diagonal_energy_gap", "fermi_level_distance", "uniform_random",
                                                        "two_state_lowering_vs_angle_reference"])
    parser.add_argument("--random-seeds", nargs="*", type=int, default=[1, 2, 3, 4, 5])
    parser.add_argument("--out", type=Path, default=DATA / "offline",
                        help="output directory (default: the data directory's offline/); a later round of orders writes its own")
    args = parser.parse_args()
    out = args.out
    summary, agreements, ties = [], [], []
    for family in args.families:
        spec = FAMILIES[family]
        screened = family == "n2_14o_screened"      # the 10o pools never used the screen
        cache_dir = DATA / spec["cache"]
        for cap in args.caps:
            for geometry in spec["groups"]:
                reference_rule = FAST_REFERENCE if family == "n2_14o_unscreened" else REFERENCE
                reference_entry = find_entry(cache_dir, geometry, cap, reference_rule, None, screened)
                if reference_entry is None:
                    print(f"{family} {cap} {geometry}: no {reference_rule} entry; skipped", flush=True)
                    continue
                reference_states = load_states(reference_entry)
                reference_selection = pickle.load(open(reference_entry / "pair_selection.pkl", "rb"))
                fast_entry = find_entry(cache_dir, geometry, cap, FAST_REFERENCE, None, screened)
                fast_selection = pickle.load(open(fast_entry / "pair_selection.pkl", "rb")) if fast_entry else None
                for rule in args.rules:
                    if rule == reference_rule or (rule == "fermi_level_distance" and family.startswith("fe2s2")):
                        continue
                    for seed in (args.random_seeds if rule == "uniform_random" else [None]):
                        entry = find_entry(cache_dir, geometry, cap, rule, seed, screened)
                        arm = arm_name(family, cap, rule, seed)
                        if entry is None:
                            print(f"{arm} {geometry}: no cache entry; skipped", flush=True)
                            continue
                        states = load_states(entry)
                        selection = pickle.load(open(entry / "pair_selection.pkl", "rb"))
                        rows = [dict(label=k, **label_metrics(s, r)) for k, (s, r) in enumerate(zip(states, reference_states))]
                        write(out / "per_label" / f"{family}__{cap}__{geometry}__{rule}" f"{'' if seed is None else f'__seed{seed}'}.csv", rows)
                        overlaps = np.array([r["overlap"] for r in rows])
                        tvs = np.array([r["tv_distance"] for r in rows])
                        agreement, _ = order_agreement(selection, reference_selection)
                        record = selection.get("pair_order_record", {})
                        row = dict(family=family, cap=cap, geometry=geometry, rule=rule, seed=seed, reference=reference_rule,
                                   n_labels=len(rows), all_determinant_lists_identical=all(r["same_determinants"] for r in rows),
                                   overlap_min=float(overlaps.min()), overlap_median=float(np.median(overlaps)),
                                   n_overlap_below_0p99=int((overlaps < 0.99).sum()), tv_max=float(tvs.max()),
                                   tv_median=float(np.median(tvs)), **agreement,
                                   pair_order_s=round(sum(record.get("timings_s", {}).values()), 2) if record else None,
                                   **warmup_cost(arm, geometry))
                        row["passes_state_gate"] = bool(row["overlap_min"] >= 0.99 and row["overlap_median"] >= 0.999)
                        summary.append(row)
                        agreements.append(dict(family=family, cap=cap, geometry=geometry, rule=rule, seed=seed, **agreement))
                        if fast_selection is not None and rule in (FAST_REFERENCE, "two_state_lowering_vs_pool_ground_state"):
                            for tie in near_ties(selection, reference_selection, fast_selection):
                                ties.append(dict(family=family, cap=cap, geometry=geometry, rule=rule, **tie))
                        print(f"{arm} {geometry}: identical order {agreement['n_csf_identical_order']}/{agreement['n_csf']}, "
                              f"overlap min {row['overlap_min']:.6f} median {row['overlap_median']:.6f} "
                              f"below 0.99: {row['n_overlap_below_0p99']}", flush=True)
    write(out / "summary.csv", summary)
    write(out / "order_agreement.csv", agreements)
    write(out / "near_ties.csv", ties)


if __name__ == "__main__":
    main()
