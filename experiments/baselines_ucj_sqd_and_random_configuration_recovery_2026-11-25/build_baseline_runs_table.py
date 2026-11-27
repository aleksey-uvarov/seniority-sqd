"""Build baseline_runs.csv and readout_baselines.md (TASK.md section 7) from the raw outputs beside them and the stored UCJ-SQD runs.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/build_baseline_runs_table.py

Rows (every one solved under the soft singlet penalty, lambda = 0.2 Ha, since 2026-11-26; a file of another lambda is refused):
  random_cr, random_cr_pooled_alpha_and_beta_strings, random_cr_sampled_determinants_only: one row per run and recovery iteration, from
    soft_singlet_penalty_0.2/<arm>/raw/<system>/replicate_<k>/random_cr_shots<S>.csv, each run's manifest record checked (exit code 0,
    seed, shots); wall_seconds = the summed `seconds` of iterations 0..k of that run (recovery + solve; the FCIDUMP read, the draws and the
    interpreter start are not in it; the run's whole wall time is in the manifest). The span arm (100 to 100,000 draws): n_alpha /
    n_beta_strings the distinct strings of the configurations, dim the configurations.
  ucj_sqd: UCJ repetitions 3, split spins on, A x B, replicates 1-7 at 1e2-1e7 shots, from ucj_sqd_soft_singlet_penalty_2026-11-26/
    sweep_root_a_times_b (the stored seeds rerun under the penalty); n_alpha_strings, n_beta_strings from ucj_alpha_beta_string_counts.csv
    (the UCJ CSVs record neither; ucj_alpha_beta_string_counts.py reproduces each row's sample); wall_seconds = the row's execution_time
    (the whole standard_sqd.py process: UCJ state, sampling, solve).
  ucj_sqd_pooled_alpha_and_beta_strings (NOTES.md section 7): the same cells and samples solved in U x U (standard_sqd.py
    --pool_alpha_and_beta_strings), from ucj_sqd_soft_singlet_penalty_2026-11-26/sweep_root_pooled; a failed row is left out and listed in
    the read-out; n_alpha_strings = n_beta_strings = |U| = sqrt(dim).
  ucj_sqd_sampled_determinants_only (NOTES.md section 8): the same samples at 1e3-1e7 shots, split spins off: the span of the distinct sampled
    determinants, from the replays ucj_sqd_sampled_determinants_only_sweep_root_*/*_softsingletpenalty0.2; dim the determinants.
  error = energy - E_ref, the exact singlet energy of the grid reports (Ha); the lowest M_S = 0 root of every system is that singlet
  (verification/exact_energies_any_spin_output.txt), so the error is >= 0 up to the solver tolerance.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
E_REF = {"1.10": -109.0482316438802, "1.50": -108.92301971830987, "2.50": -108.75703369194126, "fe2s2": -116.51718030417176}
FRAME = {"1.10": "HF", "1.50": "HF", "2.50": "HF", "fe2s2": "reopt"}
# every baseline is solved under the soft singlet constraint since 2026-11-26 (owner: "benchmarks should enforce singlet baseline");
# the any-spin runs were deleted, and a file of another lambda is refused
SOFT_SINGLET_PENALTY = 0.2
# the penalized random-CR arms, one folder each under soft_singlet_penalty_0.2/ (launch_the_three_arms.sh there)
RANDOM_CR_ARMS = {"random_cr": HERE / "soft_singlet_penalty_0.2" / "random_cr",
                  "random_cr_pooled_alpha_and_beta_strings": HERE / "soft_singlet_penalty_0.2" / "random_cr_pooled_alpha_and_beta_strings",
                  # the span of the configurations, no product (--diagonalize_in_the_span_of_the_configurations_only; NOTES.md section 8)
                  "random_cr_sampled_determinants_only": HERE / "soft_singlet_penalty_0.2" / "random_cr_sampled_determinants_only"}
SINGLET_RERUN = HERE / "ucj_sqd_soft_singlet_penalty_2026-11-26"
UCJ_SOURCES = [SINGLET_RERUN / "sweep_root_a_times_b"]       # experiment folders: every system directory and replicate_<k> under them
# the pooled UCJ-SQD rows (standard_sqd.py --pool_alpha_and_beta_strings, U x U; NOTES.md section 7): their own baseline, never mixed
UCJ_POOLED_SOURCES = [SINGLET_RERUN / "sweep_root_pooled"]
# UCJ-SQD in the span of the sampled determinants (standard_sqd.py without --split_spins; NOTES.md section 8): reps 3, 1e3-1e7 shots
UCJ_SPAN_SOURCES = [p for root in ("n2", "fe2s2") for p in sorted((HERE / f"ucj_sqd_sampled_determinants_only_sweep_root_{root}").glob(
    f"*_softsingletpenalty{SOFT_SINGLET_PENALTY}")) if p.is_dir()]
POOLED_ROWS_THAT_FAILED = []      # pooled table rows whose solve failed (not in the table; listed in the read-out)
CALLS_WITH_A_FAILED_ROW = []      # UCJ driver calls with exit 1: which of their rows failed (printed, and listed in the read-out)
COLUMNS = ["baseline", "system", "frame", "replicate", "seed", "shots", "ucj_repetitions", "recovery_iteration",
           "is_last_recovery_iteration", "n_alpha_strings", "n_beta_strings", "dim", "energy", "error", "wall_seconds", "source_file",
           "soft_singlet_penalty", "S2"]


def checked_penalty(df, where):
    """Refuse a file not solved under SOFT_SINGLET_PENALTY (an any-spin run, or another lambda)."""
    if "soft_singlet_penalty" not in df or not np.allclose(pd.to_numeric(df.soft_singlet_penalty, errors="coerce"), SOFT_SINGLET_PENALTY):
        raise ValueError(f"{where}: not solved under the soft singlet penalty {SOFT_SINGLET_PENALTY}")


def spin_columns(s2):
    """The run's lambda and the <S^2> of its root (sqdlab.benchmark_curves counts the spin-contaminated ones)."""
    return dict(soft_singlet_penalty=SOFT_SINGLET_PENALTY, S2=float(s2))


def rel(path):
    return str(Path(path).resolve().relative_to(REPO))


def random_cr_rows(baseline, root):
    manifest = root / "runs_manifest.jsonl"
    if not manifest.exists():
        return []
    latest = {}
    for line in manifest.read_text().splitlines():
        rec = json.loads(line)
        latest[rec["output"]] = rec
    rows = []
    for output, rec in sorted(latest.items()):
        if rec["exit_code"] != 0:
            continue
        df = pd.read_csv(output)
        if len(df) != df.cr_iterations.iloc[0] + 1 or list(df.iteration) != list(range(len(df))):
            raise ValueError(f"{output}: not one row per iteration 0..cr_iterations")
        if set(df.seed) != {rec["seed"]} or set(df.shots) != {rec["shots"]}:
            raise ValueError(f"{output}: seed or shots differ from its manifest record")
        n_a, n_b = zip(*(map(int, s.split()) for s in df.SDs_pre_split))
        span = "diagonalize_in_the_span_of_the_configurations_only" in df
        checked_penalty(df, output)
        if (baseline == "random_cr_sampled_determinants_only") != span:
            raise ValueError(f"{output}: the span option does not match the arm {baseline}")
        if span and not (df.SDs_final == df.SDs_recovered).all():
            raise ValueError(f"{output}: the span dimension is not the number of configurations")
        if not span and not np.array_equal(np.array(n_a) * np.array(n_b), df.SDs_final.to_numpy()):
            raise ValueError(f"{output}: SDs_final is not n_alpha x n_beta")
        error = df.E - E_REF[rec["system"]]
        if not np.allclose(error, df.error, rtol=0, atol=1e-12):
            raise ValueError(f"{output}: the error column was not taken against E_ref")
        last = df.cr_iterations.iloc[0]
        for i, r in df.iterrows():
            rows.append(dict(baseline=baseline, system=rec["system"], frame=rec["frame"], replicate=rec["replicate"], seed=rec["seed"],
                             shots=int(r.shots), ucj_repetitions=None, recovery_iteration=int(r.iteration),
                             is_last_recovery_iteration=bool(r.iteration == last), n_alpha_strings=n_a[i], n_beta_strings=n_b[i],
                             dim=int(r.SDs_final), energy=float(r.E), error=float(error[i]),
                             wall_seconds=float(df.seconds.iloc[: i + 1].sum()), source_file=rel(output), **spin_columns(r.S2)))
    return rows


def ucj_rows(with_string_counts=True, pooled=False, span=False):
    """The UCJ-SQD rows of the table: ``pooled`` False, the A x B rows (baseline ucj_sqd; their string counts from
    ucj_alpha_beta_string_counts.csv); True, the U x U rows (baseline ucj_sqd_pooled_alpha_and_beta_strings; n_alpha = n_beta = |U| =
    the square root of the dimension, which standard_sqd.py prints as |U| |U|). A record without the pool_alpha_and_beta_strings field
    ran A x B. ``span`` True: the rows in the span of the sampled determinants (split spins off; baseline
    ucj_sqd_sampled_determinants_only; their string counts are those of the same sample, taken from the split-spin partner's)."""
    counts = None
    if with_string_counts and not pooled:
        counts = pd.read_csv(HERE / "ucj_alpha_beta_string_counts.csv", dtype={"system": str})
        if not counts.reproduced.all():
            raise ValueError("ucj_alpha_beta_string_counts.csv: a row whose sample was not reproduced")
        counts = counts.set_index(["system", "replicate", "shots"])      # the samples of the stored runs, which the reruns repeat
    rows = []
    for experiment in (UCJ_POOLED_SOURCES if pooled else UCJ_SPAN_SOURCES if span else UCJ_SOURCES):
        manifest = experiment / "sweep_manifest.jsonl"
        latest = {}
        for line in manifest.read_text().splitlines():
            rec = json.loads(line)
            if rec.get("stage") == "ucj":
                latest[str(Path(rec["output"]).resolve())] = rec
        for out, rec in sorted(latest.items()):
            # exit 1: the driver ran every configuration and wrote the CSV, but one of them failed (2026-11-25: N2 1.10, UCJ reps 1,
            # 1e3 shots, a 4 x 4 product space whose 8-root Davidson did not converge, in 4 of 7 replicates); the rows read here must
            # then all have succeeded. exit None: an interrupted or invalidated attempt, never read.
            if rec.get("exit_code") not in (0, 1):
                continue
            out = Path(out)
            system, replicate = out.parent.name, int(out.name.removeprefix("replicate_"))
            frame = FRAME[system]
            (csv,) = out.glob("Results_*_stretch/standard_sqd_results_*.csv")
            df = pd.read_csv(csv)
            if "pool_alpha_and_beta_strings" not in df:
                df["pool_alpha_and_beta_strings"] = False
            if set(df.pool_alpha_and_beta_strings.astype(bool)) != {pooled}:
                raise ValueError(f"{csv}: pool_alpha_and_beta_strings is not {pooled} in every row")
            checked_penalty(df, csv)
            if rec["exit_code"] == 1 and pooled:      # the pooled experiments ran the table's rows only: a failed one is listed, not read
                failed = df[df.status != "success"]
                POOLED_ROWS_THAT_FAILED.extend(f"{rel(csv)}: shots {r.shots}: {str(r.stderr).strip().splitlines()[-1]}" for _, r in failed.iterrows())
                df = df[df.status == "success"]
            elif rec["exit_code"] == 1:
                failed = df[df.status != "success"]
                CALLS_WITH_A_FAILED_ROW.append(f"{rel(csv)}: " + "; ".join(
                    f"shots {r.shots}, reps {r.reps}, split spins {r.split_spins}: {str(r.stderr).strip().splitlines()[-1]}"
                    for _, r in failed.iterrows()))
            df = df[(df.reps == 3) & (df.split_spins == (not span))]
            # the replays' manifests (2026-11-26) carry the seed in argv only
            seed = rec["seed"] if "seed" in rec else int(rec["argv"][rec["argv"].index("--seed") + 1])
            if (df.status != "success").any() or set(df.seed) != {seed}:
                raise ValueError(f"{csv}: a failed row or a seed other than the manifest's")
            for _, r in df.iterrows():
                n_a = n_b = None
                if pooled:
                    n_a = n_b = int(round(np.sqrt(r.SDs_final)))
                    if n_a * n_a != r.SDs_final:
                        raise ValueError(f"{csv}, shots {r.shots}: a pooled dimension that is not a square")
                if counts is not None and span:
                    c = counts.loc[(system, replicate, int(r.shots))]
                    if c.n_sampled_determinants != r.SDs_final or c.seed != r.seed:
                        raise ValueError(f"{csv}, shots {r.shots}: not the sample of its split-spin partner")
                    n_a, n_b = int(c.n_alpha_strings), int(c.n_beta_strings)
                elif counts is not None:
                    c = counts.loc[(system, replicate, int(r.shots))]
                    if c.n_alpha_strings * c.n_beta_strings != r.SDs_final or c.seed != r.seed:
                        raise ValueError(f"{csv}, shots {r.shots}: string counts do not match the row")
                    n_a, n_b = int(c.n_alpha_strings), int(c.n_beta_strings)
                rows.append(dict(baseline=("ucj_sqd_pooled_alpha_and_beta_strings" if pooled else "ucj_sqd_sampled_determinants_only"
                                           if span else "ucj_sqd"), system=system, frame=frame, replicate=replicate, seed=int(r.seed),
                                 shots=int(r.shots), ucj_repetitions=3, recovery_iteration=None, is_last_recovery_iteration=None,
                                 n_alpha_strings=n_a, n_beta_strings=n_b, dim=int(r.SDs_final),
                                 energy=float(r.E), error=float(r.E) - E_REF[system], wall_seconds=float(r.execution_time),
                                 source_file=rel(csv), **spin_columns(r.S2)))
    return rows


def readout(table):
    lines = ["# Baselines at 10 orbitals: read-out of baseline_runs.csv",
             "",
             "Generated by `build_baseline_runs_table.py`; do not edit. Per baseline, system and shot level: the mean and one SD over the",
             "seeds of the diagonalized dimension (determinants) and of the error (Ha, above the exact singlet energy E_ref of the grid",
             "reports), and the number of seeds. random-CR: the last recovery iteration (the benchmark curve); every iteration is in the CSV.",
             "Every row is solved under the soft singlet penalty, lambda = 0.2 Ha (bug ledger O-52; owner, 2026-11-26): the lowest root of",
             "H + lambda (P S^2 P)^2 in the solved space, its <H> reported; S2 is its <S^2>, and a seed with <S^2> > 0.1 counts as spin-contaminated.",
             "UCJ-SQD: 3 UCJ repetitions, split spins on, A x B, replicates 1-7 at 1e2-1e7 shots, the stored seeds rerun on 2026-11-26",
             "(ucj_sqd_soft_singlet_penalty_2026-11-26/sweep_root_a_times_b). SD with ddof = 1.",
             "ucj_sqd_pooled_alpha_and_beta_strings: the same UCJ samples (same seeds) diagonalized in U x U, U = the alpha and beta strings",
             "pooled (standard_sqd.py --pool_alpha_and_beta_strings; ucj_sqd_soft_singlet_penalty_2026-11-26/sweep_root_pooled).",
             "ucj_sqd_sampled_determinants_only, random_cr_sampled_determinants_only: the span of the sampled (or recovered) determinants",
             "themselves, no product of strings (standard_sqd.py without --split_spins, the replays *_softsingletpenalty0.2; random_cr_sqd.py",
             "--diagonalize_in_the_span_of_the_configurations_only), every other setting and seed as their product arms.",
             "random-CR, every arm: soft_singlet_penalty_0.2/<arm>/ (2026-11-26, the any-spin arms' seeds and shot levels).",
             ""]
    picked = table[table.baseline.str.startswith("ucj_sqd") | (table.is_last_recovery_iteration == True)]      # noqa: E712
    if POOLED_ROWS_THAT_FAILED:
        lines += ["Pooled UCJ-SQD rows whose solve failed (not in the table; their cells have fewer seeds):", "",
                  *[f"- `{line}`" for line in POOLED_ROWS_THAT_FAILED], ""]
    if CALLS_WITH_A_FAILED_ROW:
        lines += ["UCJ-SQD driver calls in which a row outside the table failed (its other rows are read):", "",
                  *[f"- `{line}`" for line in CALLS_WITH_A_FAILED_ROW], ""]
    for baseline, g in picked.groupby("baseline", sort=False):
        lines += [f"## {baseline}", "",
                  "| system | frame | shots | seeds | dim mean | dim SD | error mean (Ha) | error SD (Ha) | largest <S^2> | seeds <S^2> > 0.1 |",
                  "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for (system, frame, shots), c in g.groupby(["system", "frame", "shots"]):
            lines.append(f"| {system} | {frame} | {shots} | {c.seed.nunique()} | {c.dim.mean():.1f} | {c.dim.std(ddof=1):.1f} | "
                         f"{c.error.mean():.3e} | {c.error.std(ddof=1):.3e} | {c.S2.max():.3g} | {c[c.S2 > 0.1].seed.nunique()} |")
        lines.append("")
    return "\n".join(lines)


def main(output_dir: Path = HERE) -> None:
    rows = ([r for baseline, root in RANDOM_CR_ARMS.items() for r in random_cr_rows(baseline, root)] + ucj_rows()
            + ucj_rows(pooled=True) + ucj_rows(span=True))
    table = pd.DataFrame(rows, columns=COLUMNS)
    key = ["baseline", "system", "frame", "replicate", "shots", "recovery_iteration"]
    if table.duplicated(key).any():
        raise ValueError(f"duplicate rows: {table[table.duplicated(key, keep=False)][key]}")
    table = table.sort_values(["baseline", "system", "shots", "replicate", "recovery_iteration"], na_position="first",
                              kind="stable").reset_index(drop=True)
    table["ucj_repetitions"] = table.ucj_repetitions.astype("Int64")
    table["recovery_iteration"] = table.recovery_iteration.astype("Int64")
    table.to_csv(output_dir / "baseline_runs.csv", index=False, float_format="%.15g")
    (output_dir / "readout_baselines.md").write_text(readout(table))
    print(table.groupby(["baseline", "system"]).size().to_string())
    for line in CALLS_WITH_A_FAILED_ROW:
        print("UCJ call with a failed row (not read):", line)
    print(f"{len(table)} rows -> {output_dir / 'baseline_runs.csv'}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Build baseline_runs.csv and readout_baselines.md.")
    parser.add_argument("--output_dir", type=Path, default=HERE, help="where both files go (this folder unless given, e.g. a check)")
    main(parser.parse_args().output_dir)
