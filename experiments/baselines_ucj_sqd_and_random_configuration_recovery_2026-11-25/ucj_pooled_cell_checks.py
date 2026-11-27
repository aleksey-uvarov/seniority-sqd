"""Per-cell checks of the pooled UCJ-SQD rows against their unpooled partners (NOTES.md section 7).

A cell is (system, replicate = seed, shots), UCJ reps 3, split spins on. The unpooled partner is the table's ucj_sqd row
(baseline_runs.csv); its sample (ucj_sampled_determinants/, reproduced exactly by ucj_alpha_beta_string_counts.py) gives the alpha strings A,
the beta strings B and U = A | B. Checks, every violation printed:
  1. the pooled row ran (status success); a failed row is listed with its error;
  2. it drew the same sample: its distinct sampled determinants (SDs_pre_split) equal the partner's;
  3. its dimension is |U|^2, and at least the partner's |A| x |B|;
  4. its energy is at most the partner's + 1e-9 Ha (U x U contains A x B);
  5. where |U|^2 <= DENSE_MAX, its energy is the lowest eigenvalue of H in U x U by dense diagonalization (pyscf's selected_ci
     contract_2e on every unit vector; |difference| printed); for a failed row, the dense lowest root is printed instead.
Writes ucj_pooled_cell_checks.csv (one row per cell) beside this script.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_pooled_cell_checks.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyscf.ao2mo
import pyscf.tools.fcidump
from pyscf.fci import direct_spin1, selected_ci

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DENSE_MAX = 2500
FCIDUMP = {"1.10": "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP",
           "1.50": "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_50_ccpvdz_10o10e_FCIDUMP",
           "2.50": "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_2_50_ccpvdz_10o10e_FCIDUMP",
           "fe2s2": "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP"}


def bits_to_int(bits):
    return sum(1 << p for p, b in enumerate(bits) if b)


def sample_strings(sample_file):
    """A, B of a --sample_only file (one interleaved occupation a0 b0 a1 b1 ... per distinct determinant)."""
    dets = [[int(c) for c in line.strip().strip("[]").split()] for line in (REPO / sample_file).read_text().splitlines() if line.strip()]
    return {bits_to_int(d[0::2]) for d in dets}, {bits_to_int(d[1::2]) for d in dets}, len(dets)


_HAMILTONIANS = {}


def dense_lowest(system, strings):
    if system not in _HAMILTONIANS:
        data = pyscf.tools.fcidump.read(str(REPO / FCIDUMP[system]))
        _HAMILTONIANS[system] = (data, pyscf.ao2mo.restore(1, data["H2"], data["NORB"]))
    data, eri = _HAMILTONIANS[system]
    norb, nelec = data["NORB"], (data["NELEC"] // 2, data["NELEC"] // 2)
    ci_strs = (np.asarray(strings, dtype=np.int64), np.asarray(strings, dtype=np.int64))
    h2e = direct_spin1.absorb_h1e(data["H1"], eri, norb, nelec, 0.5)
    link = selected_ci._all_linkstr_index(ci_strs, norb, nelec)
    n = len(strings) ** 2
    ham = np.empty((n, n))
    for i in range(n):
        unit = np.zeros(n)
        unit[i] = 1.0
        ham[:, i] = selected_ci.contract_2e(h2e, selected_ci._as_SCIvector(unit.reshape(len(strings), -1), ci_strs), norb, nelec,
                                            link).ravel()
    assert np.allclose(ham, ham.T, atol=1e-10)
    return float(np.linalg.eigvalsh(ham)[0] + data["ECORE"])


def pooled_rows():
    rows = []
    for root in ("ucj_sqd_pooled_sweep_root_n2", "ucj_sqd_pooled_sweep_root_fe2s2"):
        for manifest in (HERE / root).glob("*/sweep_manifest.jsonl"):
            latest = {}
            for line in manifest.read_text().splitlines():
                rec = json.loads(line)
                if rec.get("stage") == "ucj":
                    latest[rec["output"]] = rec
            for out, rec in latest.items():
                if rec.get("exit_code") not in (0, 1):
                    continue
                (csv,) = Path(out).glob("Results_*_stretch/standard_sqd_results_*.csv")
                df = pd.read_csv(csv)
                assert set(df.pool_alpha_and_beta_strings) == {True} and set(df.reps) == {3} and set(df.split_spins) == {True}
                for _, r in df.iterrows():
                    rows.append(dict(system=Path(out).parent.name, replicate=int(Path(out).name.removeprefix("replicate_")),
                                     seed=int(r.seed), shots=int(r.shots), status=r.status, pooled_dim=r.SDs_final,
                                     pooled_sampled=r.SDs_pre_split, pooled_energy=r.E, pooled_wall_seconds=r.execution_time,
                                     error_text=None if r.status == "success" else str(r.stderr).strip().splitlines()[-1],
                                     pooled_source_file=str(csv.relative_to(REPO))))
    return pd.DataFrame(rows)


def main():
    table = pd.read_csv(HERE / "baseline_runs.csv", dtype={"system": str})
    unpooled = table[table.baseline == "ucj_sqd"]
    counts = pd.read_csv(HERE / "ucj_alpha_beta_string_counts.csv", dtype={"system": str})
    cells = unpooled.merge(counts[["source_file", "shots", "sample_file", "n_sampled_determinants"]], on=["source_file", "shots"],
                           validate="one_to_one").merge(pooled_rows(), on=["system", "replicate", "seed", "shots"], how="left",
                                                        validate="one_to_one")
    out = []
    for _, c in cells.iterrows():
        a, b, n_dets = sample_strings(c.sample_file)
        u = sorted(a | b)
        row = dict(system=c.system, replicate=c.replicate, seed=c.seed, shots=c.shots, n_alpha=len(a), n_beta=len(b), n_union=len(u),
                   unpooled_dim=c.dim, unpooled_energy=c.energy, status=c.status, pooled_dim=c.pooled_dim, pooled_energy=c.pooled_energy,
                   error_text=c.error_text)
        row["same_sample"] = c.pooled_sampled == n_dets == c.n_sampled_determinants
        row["dim_is_union_squared"] = c.pooled_dim == len(u) ** 2
        row["dim_not_below_unpooled"] = c.pooled_dim >= c.dim
        row["energy_minus_unpooled"] = c.pooled_energy - c.energy
        row["energy_not_above_unpooled"] = c.pooled_energy <= c.energy + 1e-9
        row["dense_lowest"] = dense_lowest(c.system, u) if len(u) ** 2 <= DENSE_MAX else np.nan
        row["energy_minus_dense"] = c.pooled_energy - row["dense_lowest"]
        row["pooled_source_file"] = c.pooled_source_file
        out.append(row)
    out = pd.DataFrame(out)
    out.to_csv(HERE / "ucj_pooled_cell_checks.csv", index=False, float_format="%.15g")
    ran = out[out.status == "success"]
    print(f"{len(out)} cells; pooled rows present {out.status.notna().sum()}, success {len(ran)}, failed {(out.status == 'failed').sum()}")
    for _, r in out[out.status != "success"].iterrows():
        print(f"  FAILED {r.system} replicate {r.replicate} shots {r.shots}: |U| = {r.n_union} ({r.n_union ** 2} dets): {r.error_text}; "
              f"dense lowest root {r.dense_lowest:.10f} Ha, unpooled energy {r.unpooled_energy:.10f} Ha")
    for name in ("same_sample", "dim_is_union_squared", "dim_not_below_unpooled", "energy_not_above_unpooled"):
        bad = ran[~ran[name].astype(bool)]
        print(f"{name}: holds in {len(ran) - len(bad)} of {len(ran)}")
        for _, r in bad.iterrows():
            print(f"  VIOLATION {r.system} replicate {r.replicate} shots {r.shots}: pooled dim {r.pooled_dim} (|U|^2 {r.n_union ** 2}, "
                  f"unpooled {r.unpooled_dim}), E_pooled - E_unpooled = {r.energy_minus_unpooled:+.3e} Ha")
    dense = ran[ran.dense_lowest.notna()]
    print(f"dense check (|U|^2 <= {DENSE_MAX}): {len(dense)} successful rows; max |E_pooled - E_dense| = "
          f"{dense.energy_minus_dense.abs().max():.2e} Ha; rows above 1e-8: {int((dense.energy_minus_dense.abs() > 1e-8).sum())}")
    for _, r in dense[dense.energy_minus_dense.abs() > 1e-8].iterrows():
        print(f"  {r.system} replicate {r.replicate} shots {r.shots}: E_pooled - E_dense = {r.energy_minus_dense:+.3e} Ha")
    print(f"E_pooled - E_unpooled over the successful cells: min {ran.energy_minus_unpooled.min():+.3e}, "
          f"max {ran.energy_minus_unpooled.max():+.3e} Ha")


if __name__ == "__main__":
    main()
