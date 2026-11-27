"""Per-cell checks of the UCJ-SQD rows in the span of the sampled determinants against their split-spin partners (NOTES.md section 8).

A cell is (system, replicate = seed, shots >= 1e3), UCJ reps 3. The partner is the table's ucj_sqd row (A x B, split spins on); its sample
(ucj_sampled_determinants/, reproduced exactly by ucj_alpha_beta_string_counts.py) gives the distinct sampled determinants D. Checks,
every violation printed:
  1. the row ran (status success);
  2. the same sample: its dimension (SDs_final) is the number of distinct sampled determinants |D|, which is also the partner's
     SDs_pre_split;
  3. its dimension is at most the partner's |A| x |B|;
  4. its energy is at least the partner's - 1e-9 Ha (span(D) lies inside A x B). For the stored N2 partners (replicates 1-5 at 1e4-1e7,
     one-root solves, bug ledger O-48) the same comparison is also made against today's rerun of that partner
     (ucj_reproduction_check/<system>/replicate_<k>), which solves the same space for eight roots;
  5. where |D| <= DENSE_MAX, its energy is the lowest eigenvalue of H in span(D) by dense diagonalization (pyscf, independent of PyCI);
  6. [2Fe-2S]: the stored and this morning's [2Fe-2S] calls already ran split spins off (reps 1-3): the row must equal that row exactly.
Writes ucj_sampled_determinants_only_cell_checks.csv beside this script.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_sampled_determinants_only_cell_checks.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyscf.ao2mo
import pyscf.tools.fcidump
from pyscf.fci import direct_spin1, selected_ci

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ucj_pooled_cell_checks import FCIDUMP  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DENSE_MAX = 3000
SPAN_ROOTS = ["ucj_sqd_sampled_determinants_only_sweep_root_n2", "ucj_sqd_sampled_determinants_only_sweep_root_fe2s2"]
PRODUCT_CALLS_WITH_SPLIT_SPINS_OFF = [   # [2Fe-2S] calls that ran split spins false beside true
    REPO / "experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd_"
           "tol1e-08_pprot-none",
    *sorted((HERE / "ucj_sqd_sweep_root_fe2s2").glob("*"))]


def latest_records(experiment):
    latest = {}
    for line in (experiment / "sweep_manifest.jsonl").read_text().splitlines():
        rec = json.loads(line)
        if rec.get("stage") == "ucj":
            latest[rec["output"]] = rec
    return [r for r in latest.values() if r.get("exit_code") in (0, 1)]


def csv_of(output):
    (csv,) = Path(output).glob("Results_*_stretch/standard_sqd_results_*.csv")
    return csv


def sample_determinants(sample_file):
    dets = [[int(c) for c in line.strip().strip("[]").split()] for line in (REPO / sample_file).read_text().splitlines() if line.strip()]
    alpha = np.array([sum(1 << p for p, b in enumerate(d[0::2]) if b) for d in dets], dtype=np.int64)
    beta = np.array([sum(1 << p for p, b in enumerate(d[1::2]) if b) for d in dets], dtype=np.int64)
    return alpha, beta


_HAM = {}


def dense_span_lowest(system, conf_a, conf_b):
    if system not in _HAM:
        data = pyscf.tools.fcidump.read(str(REPO / FCIDUMP[system]))
        _HAM[system] = (data, pyscf.ao2mo.restore(1, data["H2"], data["NORB"]))
    data, eri = _HAM[system]
    norb, nelec = data["NORB"], (data["NELEC"] // 2, data["NELEC"] // 2)
    strs_a, strs_b = np.unique(conf_a), np.unique(conf_b)
    flat = np.searchsorted(strs_a, conf_a) * len(strs_b) + np.searchsorted(strs_b, conf_b)
    cs = (strs_a, strs_b)
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)
    link = selected_ci._all_linkstr_index(cs, norb, nelec)
    ham = np.empty((len(flat), len(flat)))
    for j, f in enumerate(flat):
        unit = np.zeros(len(strs_a) * len(strs_b))
        unit[f] = 1.0
        ham[:, j] = np.asarray(selected_ci.contract_2e(h2e, selected_ci._as_SCIvector(unit.reshape(len(strs_a), -1), cs), norb, nelec,
                                                       link)).ravel()[flat]
    assert np.allclose(ham, ham.T, atol=1e-10)
    return float(np.linalg.eigvalsh(ham)[0] + data["ECORE"])


def main():
    table = pd.read_csv(HERE / "baseline_runs.csv", dtype={"system": str})
    partners = table[table.baseline == "ucj_sqd"].merge(
        pd.read_csv(HERE / "ucj_alpha_beta_string_counts.csv", dtype={"system": str})[["source_file", "shots", "sample_file",
                                                                                         "n_sampled_determinants"]],
        on=["source_file", "shots"], validate="one_to_one")
    span = []
    for root in SPAN_ROOTS:
        for experiment in (HERE / root).glob("*"):
            for rec in latest_records(experiment):
                df = pd.read_csv(csv_of(rec["output"]))
                assert set(df.reps) == {3} and set(df.split_spins) == {False}
                for _, r in df.iterrows():
                    span.append(dict(system=Path(rec["output"]).parent.name, replicate=int(Path(rec["output"]).name.removeprefix("replicate_")),
                                     seed=int(r.seed), shots=int(r.shots), status=r.status, span_dim=r.SDs_final, span_energy=r.E,
                                     error_text=None if r.status == "success" else str(r.stderr).strip().splitlines()[-1]))
    span = pd.DataFrame(span)
    rerun = {}                    # today's eight-root reruns of the stored N2 partners
    for path in (HERE / "ucj_reproduction_check").glob("*/replicate_*/Results_*_stretch/standard_sqd_results_*.csv"):
        df = pd.read_csv(path)
        for _, r in df[(df.reps == 3) & (df.split_spins == True)].iterrows():       # noqa: E712
            rerun[(path.parents[2].name, int(path.parents[1].name.removeprefix("replicate_")), int(r.shots))] = r.E
    earlier_off = {}              # [2Fe-2S] split-spins-off rows of the product calls
    for experiment in PRODUCT_CALLS_WITH_SPLIT_SPINS_OFF:
        for rec in latest_records(experiment):
            df = pd.read_csv(csv_of(rec["output"]))
            for _, r in df[(df.reps == 3) & (df.split_spins == False) & (df.status == "success")].iterrows():      # noqa: E712
                earlier_off[(int(rec["replicate"]), int(r.shots))] = (r.E, r.SDs_final)
    cells = span.merge(partners, on=["system", "replicate", "seed", "shots"], how="left", validate="one_to_one")
    out = []
    for _, c in cells.iterrows():
        conf_a, conf_b = sample_determinants(c.sample_file)
        row = dict(system=c.system, replicate=c.replicate, seed=c.seed, shots=c.shots, status=c.status, span_dim=c.span_dim,
                   n_sampled_determinants=len(conf_a), product_dim=c.dim, span_energy=c.span_energy, product_energy=c.energy,
                   error_text=c.error_text)
        row["same_sample"] = c.span_dim == len(conf_a) == c.n_sampled_determinants
        row["dim_not_above_product"] = c.span_dim <= c.dim
        row["energy_minus_product"] = c.span_energy - c.energy
        row["energy_not_below_product"] = c.span_energy >= c.energy - 1e-9
        e_rerun = rerun.get((c.system, c.replicate, c.shots), np.nan) if c.system != "fe2s2" else np.nan
        row["product_energy_rerun_eight_roots"] = e_rerun
        row["energy_minus_product_rerun"] = c.span_energy - e_rerun
        row["dense_lowest"] = dense_span_lowest(c.system, conf_a, conf_b) if len(conf_a) <= DENSE_MAX else np.nan
        row["energy_minus_dense"] = c.span_energy - row["dense_lowest"]
        e_off, dim_off = earlier_off.get((c.replicate, c.shots), (np.nan, np.nan)) if c.system == "fe2s2" else (np.nan, np.nan)
        row["earlier_split_spins_off_energy"], row["earlier_split_spins_off_dim"] = e_off, dim_off
        out.append(row)
    out = pd.DataFrame(out)
    out.to_csv(HERE / "ucj_sampled_determinants_only_cell_checks.csv", index=False, float_format="%.15g")
    ran = out[out.status == "success"]
    print(f"{len(out)} cells; success {len(ran)}, failed {len(out) - len(ran)}")
    for _, r in out[out.status != "success"].iterrows():
        print(f"  FAILED {r.system} replicate {r.replicate} shots {r.shots}: {r.error_text}")
    for name in ("same_sample", "dim_not_above_product", "energy_not_below_product"):
        bad = ran[~ran[name].astype(bool)]
        print(f"{name}: holds in {len(ran) - len(bad)} of {len(ran)}")
        for _, r in bad.iterrows():
            print(f"  VIOLATION {r.system} replicate {r.replicate} shots {r.shots}: span dim {r.span_dim} (sampled {r.n_sampled_determinants}),"
                  f" product dim {r.product_dim}; E_span - E_product = {r.energy_minus_product:+.3e} Ha; against today's 8-root rerun of "
                  f"the product row: {r.energy_minus_product_rerun:+.3e} Ha")
    against_rerun = ran[ran.product_energy_rerun_eight_roots.notna()]
    print(f"against today's 8-root reruns of the stored N2 partners ({len(against_rerun)} cells): E_span >= E_rerun - 1e-9 in "
          f"{int((against_rerun.energy_minus_product_rerun >= -1e-9).sum())}")
    dense = ran[ran.dense_lowest.notna()]
    print(f"dense check (|D| <= {DENSE_MAX}): {len(dense)} rows; max |E_span - E_dense| = {dense.energy_minus_dense.abs().max():.2e} Ha; "
          f"rows above 1e-8: {int((dense.energy_minus_dense.abs() > 1e-8).sum())}")
    for _, r in dense[dense.energy_minus_dense.abs() > 1e-8].iterrows():
        print(f"  {r.system} replicate {r.replicate} shots {r.shots}: E_span - E_dense = {r.energy_minus_dense:+.3e} Ha")
    fe = ran[ran.system == "fe2s2"]
    same = (fe.span_energy == fe.earlier_split_spins_off_energy) & (fe.span_dim == fe.earlier_split_spins_off_dim)
    print(f"[2Fe-2S]: {len(fe)} rows; equal (energy bit for bit, dimension) to the earlier split-spins-off rows in {int(same.sum())} "
          f"(max |dE| {(fe.span_energy - fe.earlier_split_spins_off_energy).abs().max():.1e} Ha)")
    print(f"E_span - E_product: min {ran.energy_minus_product.min():+.3e}, max {ran.energy_minus_product.max():+.3e} Ha")


if __name__ == "__main__":
    main()
