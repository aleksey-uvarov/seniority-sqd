#!/usr/bin/env python3
"""
Generate Fe₂S₂ LaTeX tables from the rotated-orbital CSV.

Usage:
    python generate_fe2s2_tables.py [path_to_rotated_csv] [output_tex]

Tables produced:
    A — Headline dual-axis  (oracle EN, three seniority sets, both axes + UCJ)
    B — Scorer comparison   (all scorers at full seniority, fixed R and W)
    C — Round-count effect   (R₁ vs R₂, oracle EN, three seniority sets)
    D — Window-size effect   (W₁ vs W₂, oracle-free scorers, two seniority sets)
"""

import sys
import numpy as np
import pandas as pd
from pathlib import Path
from io import StringIO

# ═══════════════════════════════════════════════════════════════════════
# USER-CONFIGURABLE DEFAULTS
# ═══════════════════════════════════════════════════════════════════════

# Which conditions appear in Tables A, B, and the oracle-free columns of D
# R=3/9 (not 4/12) since notebooks/fe2s2_0-9_dmrg_rotated.ipynb's rotated
# basis is the DMRG-cost-optimized rotation (attempt5), swept at rounds
# {3, 9} -- the earlier FCI-cost rotation's {4, 12} grid doesn't apply here.
DEFAULT_N_ROUNDS   = 3      # R used for the "main" tables (A, B, D)
DEFAULT_WINDOW     = 3      # W used for oracle-free scorers in Tables B and D

# Round-count comparison (Table C): the R values to contrast, ascending --
# the first is the reference every ratio column is computed against. Table C
# scales to any number of values here (2, 3, ...).
ROUND_COMPARE      = (3, 9, 15)

# Window-size comparison (Table D): the two W values to contrast
WINDOW_COMPARE     = (1, 3)

# Shot budgets that define the rows of every table. Keep in sync with
# MIN_SHOTS_TO_ANALYZE in fe2s2_0-9_dmrg_rotated.ipynb's Configuration cell:
# that notebook's summary CSV simply won't have rows below its floor, and
# without the matching filter here, row_at() would return None for those
# shot values and print a table row full of "---" placeholders instead of
# cleanly omitting it.
MIN_SHOTS_TO_ANALYZE = 10_000  # matches the notebook's Configuration cell
SHOTS              = [s for s in [1_000, 10_000, 100_000, 1_000_000, 10_000_000]
                      if s >= MIN_SHOTS_TO_ANALYZE]

# Reference constants
CHEM_ACC_MHA       = 1.6
HILBERT_DIM        = 63_504

CSV_DEFAULT        = "Fe2S2_Adaptive_Sampling_rotated.csv"
OUT_DEFAULT        = "fe2s2_all_tables.tex"


# ═══════════════════════════════════════════════════════════════════════
# Helpers
# ═══════════════════════════════════════════════════════════════════════

def _approx_geom_sem(row: pd.Series, mean_col="arith_mean",
                     std_col="std", count_col="n") -> float:
    """Fallback: approximate geometric SEM from arithmetic summary stats."""
    mean_val, std_val, count = row[mean_col], row[std_col], row[count_col]
    if mean_val <= 0 or std_val <= 0 or count < 2:
        return 1.0
    coeff_var = std_val / mean_val
    return float(np.exp(np.sqrt(np.log(1 + coeff_var**2)) / np.sqrt(count)))


def load_and_prepare(csv_path: str) -> pd.DataFrame:
    df = pd.read_csv(csv_path)

    # Use the exact geom_sem_factor column if the notebook wrote it;
    # otherwise fall back to the log-normal approximation from arith stats.
    if "geom_sem_factor" in df.columns:
        df["sg"] = df["geom_sem_factor"]
        print("  Using geom_sem_factor column directly (exact)")
    else:
        df["sg"] = df.apply(_approx_geom_sem, axis=1)
        print("  geom_sem_factor column absent — using CV approximation")

    if "ucj_geom_sem_factor" in df.columns:
        df["ucj_sg"] = df["ucj_geom_sem_factor"]
    else:
        df["ucj_sg"] = df.apply(
            lambda row: _approx_geom_sem(row, "ucj_arith_mean", "ucj_std", "ucj_n"),
            axis=1)

    return df


def fmt_energy(geom_mean_ha: float, sem_factor: float, underline: bool = True) -> str:
    """Format energy as  value\\,($\\times$sg)  with optional \\underline."""
    mha_value = geom_mean_ha * 1000.0
    if mha_value >= 100:
        value_str = f"{mha_value:.0f}"
    elif mha_value >= 10:
        value_str = f"{mha_value:.1f}"
    else:
        value_str = f"{mha_value:.2f}"
    if underline and mha_value < CHEM_ACC_MHA:
        value_str = "\\underline{" + value_str + "}"
    return f"{value_str}\\,($\\times${sem_factor:.2f})"


def fmt_dim(mean_d: float, std_d: float) -> str:
    mean_int = int(round(mean_d))
    std_int = int(round(std_d))
    mean_str = f"{mean_int:,}".replace(",", "\\,")
    return f"${mean_str} \\pm {std_int}$"


def shots_label(n_shots: int) -> str:
    return f"$10^{{{int(round(np.log10(n_shots)))}}}$"


def select(df, scorer=None, n_rounds=None, window=None, sen=None, adaptive=None):
    mask = pd.Series(True, index=df.index)
    if adaptive is not None:
        mask &= df["adaptive_sampling"] == adaptive
    if scorer is not None:
        mask &= df["adaptive_sampling_scorer"] == scorer
    if n_rounds is not None:
        mask &= df["adaptive_n_rounds"] == n_rounds
    if window is not None:
        mask &= df["en_bandit_window"] == window
    if sen is not None:
        mask &= df["seniorities"] == sen
    return df[mask].sort_values("shots")


def row_at(sub: pd.DataFrame, shots: int):
    row = sub[sub["shots"] == shots]
    return row.iloc[0] if len(row) > 0 else None


def replicate_count_str(subset: pd.DataFrame, col: str) -> str:
    """Format the actual replicate count(s) found in subset[col] for a
    caption -- '$5$' when uniform across every row, '$3$--$5$' when it
    varies -- so captions reflect what the data actually contains instead
    of a stale hand-written number (replicate counts change as sweeps
    grow; a hardcoded "3" silently goes wrong the moment they don't)."""
    vals = sorted(int(v) for v in subset[col].dropna().unique())
    if not vals:
        return "?"
    if len(vals) == 1:
        return f"${vals[0]}$"
    return f"${vals[0]}$--${vals[-1]}$"


# ═══════════════════════════════════════════════════════════════════════
# Table A : Headline dual-axis
# ═══════════════════════════════════════════════════════════════════════

def table_A(df: pd.DataFrame) -> str:
    n_rounds = DEFAULT_N_ROUNDS
    sen_labels = {
        "0-2-4-6-8-10": r"$\{0,2,\!\dots\!,10\}$",
        "6-8-10":       r"$\{6,8,10\}$",
        "8-10":         r"$\{8,10\}$",
    }
    _headline_sub = select(df, scorer="en", n_rounds=n_rounds)
    _headline_sub = _headline_sub[_headline_sub["seniorities"].isin(sen_labels)]
    adapt_n_str = replicate_count_str(_headline_sub, "n")
    ucj_n_str   = replicate_count_str(_headline_sub, "ucj_n")

    # First pass: collect every row's fold values so the caption can report
    # the actual observed range instead of a per-row column -- the table
    # body only shows |Delta E| and D directly now.
    _fold_e_vals, _fold_d_vals = [], []
    for sen_tag in sen_labels:
        sub = select(df, scorer="en", n_rounds=n_rounds, sen=sen_tag)
        if sub.empty:
            continue
        for shots in SHOTS:
            row = row_at(sub, shots)
            if row is None:
                continue
            _fold_e_vals.append(row["ucj_geom_mean"] / row["geom_mean"])
            _fold_d_vals.append(row["mean_sds"] / row["ucj_mean_sds"])

    def _fold_range_str(vals):
        lo, hi = min(vals), max(vals)
        fmt = lambda v: f"{v:,.0f}" if v >= 1000 else f"{v:.0f}"
        return f"{fmt(lo)}\\text{{--}}{fmt(hi)}" if lo != hi else fmt(lo)

    fold_e_range = _fold_range_str(_fold_e_vals)
    fold_d_range = _fold_range_str(_fold_d_vals)

    buf = StringIO()
    write_line = lambda line: buf.write(line + "\n")

    write_line(r"\begin{table}[htbp]")
    write_line(r"\centering")
    write_line(r"\caption{[2Fe--2S] (10e,10o, seniority-rotated orbitals, sidecar orbital")
    write_line(r"energies, Exact PT scorer $R{=}" + str(n_rounds) + r"$): adaptive QSENSE vs.\ UCJ-SQD on both")
    write_line(r"cost axes, by seniority target set. $|\Delta E|$ is the geometric mean")
    write_line(r"of the absolute energy error in mHa; the parenthesized factor is the")
    write_line(rf"geometric SEM ({adapt_n_str} replicates for adaptive, {ucj_n_str} for UCJ) --- the")
    write_line(r"one-sigma interval is $[\,|\Delta E|/s_g,\;|\Delta E|\cdot s_g\,]$.")
    write_line(r"$D$ is the arithmetic mean $\pm$ standard deviation of unique sampled SDs")
    write_line(r"(full Hilbert space $= 63{,}504$).")
    write_line(rf"Across the shot budgets and seniority sets shown, adaptive QSENSE's energy")
    write_line(rf"error is $\mathrm{{Fold}}_E = |\Delta E|_{{\mathrm{{UCJ}}}}/|\Delta E|_{{\mathrm{{adapt}}}} = "
               rf"{fold_e_range}\times$ lower than UCJ-SQD's, at a diagonalized-subspace size")
    write_line(rf"$\mathrm{{Fold}}_D = D_{{\mathrm{{adapt}}}}/D_{{\mathrm{{UCJ}}}} = {fold_d_range}\times$ larger.")
    write_line(r"\textbf{UCJ-SQD is always in the unrotated CASSCF basis.}")
    write_line(r"Underlined entries are below chemical accuracy ($1.6$~mHa).}")
    write_line(r"\label{tab:fe2s2-rotated-headline}")
    write_line(r"\footnotesize")
    write_line(r"\setlength{\tabcolsep}{2.5pt}")
    write_line(r"\renewcommand{\arraystretch}{0.93}")
    write_line(r"\begin{tabular}{@{}lc rl rl@{}}")
    write_line(r"\toprule")
    write_line(r" & & \multicolumn{2}{c}{Adaptive (oracle EN, $R{=}" + str(n_rounds) + r"$)}"
      r" & \multicolumn{2}{c}{UCJ-SQD (reps$=$3)} \\")
    write_line(r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}")
    write_line(r"Sen.\ set & $N$ & $|\Delta E|$ (mHa) & $D$"
      r" & $|\Delta E|$ (mHa) & $D$ \\")
    write_line(r"\midrule")

    first_block = True
    for sen_tag, sen_tex in sen_labels.items():
        sub = select(df, scorer="en", n_rounds=n_rounds, sen=sen_tag)
        if sub.empty:
            continue
        if not first_block:
            write_line(r"\cmidrule(lr){1-6}")
        first_block = False

        for shot_idx, shots in enumerate(SHOTS):
            row = row_at(sub, shots)
            if row is None:
                continue
            energy_adaptive = fmt_energy(row["geom_mean"], row["sg"])
            dim_adaptive    = fmt_dim(row["mean_sds"], row["std_sds"])
            energy_ucj      = fmt_energy(row["ucj_geom_mean"], row["ucj_sg"], underline=False)
            dim_ucj         = fmt_dim(row["ucj_mean_sds"], row["ucj_std_sds"])
            label = (r"\multirow{" + str(len(SHOTS)) + r"}{*}{" + sen_tex + r"}"
                     if shot_idx == 0 else "")
            write_line(f" {label}")
            write_line(f" & {shots_label(shots)}"
              f" & {energy_adaptive} & {dim_adaptive}"
              f" & {energy_ucj} & {dim_ucj} \\\\")

    write_line(r"\bottomrule")
    write_line(r"\end{tabular}")
    write_line(r"\end{table}")
    return buf.getvalue()


# ═══════════════════════════════════════════════════════════════════════
# Table B : Scorer comparison (full seniority)
# ═══════════════════════════════════════════════════════════════════════

def table_B(df: pd.DataFrame) -> str:
    n_rounds = DEFAULT_N_ROUNDS
    window = DEFAULT_WINDOW
    SEN = "0-2-4-6-8-10"

    configs = [
        ("Uniform",       select(df, adaptive=False, sen=SEN)),
        ("Exact PT",     select(df, scorer="en", n_rounds=n_rounds, sen=SEN)),
        (r"\shortstack{Full Batch Leave-out\\rediagonalization}",
                          select(df, scorer="en_bandit_block", n_rounds=n_rounds, window=window, sen=SEN)),
        (r"\shortstack{deflated PT\\estimator}",
                          select(df, scorer="en_bandit_loo",   n_rounds=n_rounds, window=window, sen=SEN)),
    ]
    _configs_n_str = replicate_count_str(
        pd.concat([sub for _, sub in configs], ignore_index=True), "n")

    buf = StringIO()
    write_line = lambda line: buf.write(line + "\n")

    write_line(r"\begin{table}[htbp]")
    write_line(r"\centering")
    write_line(r"\caption{[2Fe--2S], rotated orbitals, full seniority")
    write_line(r"$\Omega\in\{0,2,\dots,10\}$, $R{=}" + str(n_rounds) + r"$: absolute energy error $|\Delta E|$")
    write_line(rf"(mHa, geometric mean, {_configs_n_str} replicates) with geometric SEM factor, and")
    write_line(r"mean subspace size $D \pm$ std, for every sampling strategy. Underlined")
    write_line(r"entries are below chemical accuracy ($1.6$~mHa). The oracle-free scorers")
    write_line(r"use $W{=}" + str(window) + r"$, $\beta{=}0$.}")
    write_line(r"\label{tab:fe2s2-rotated-scorers}")
    write_line(r"\footnotesize")
    write_line(r"\setlength{\tabcolsep}{2pt}")
    write_line(r"\renewcommand{\arraystretch}{0.93}")
    write_line(r"\begin{tabular}{@{}c" + " rl" * len(configs) + r" r@{}}")
    write_line(r"\toprule")

    hdr = " & ".join(rf"\multicolumn{{2}}{{c}}{{{label}}}" for label, _ in configs)
    write_line(f" & {hdr} & \\\\")
    cmr = " ".join(rf"\cmidrule(lr){{{2*idx+2}-{2*idx+3}}}" for idx in range(len(configs)))
    write_line(cmr)
    sub_hdr = " & ".join(r"$|\Delta E|$ & $D$" for _ in configs)
    write_line(f"$N$ & {sub_hdr} & UCJ \\\\")
    write_line(r"\midrule")

    for shots in SHOTS:
        parts = [shots_label(shots)]
        for _, sub_df in configs:
            row = row_at(sub_df, shots)
            if row is not None:
                parts.append(fmt_energy(row["geom_mean"], row["sg"]))
                parts.append(fmt_dim(row["mean_sds"], row["std_sds"]))
            else:
                parts.extend(["---", "---"])
        ucj_sub = configs[1][1]
        row_ucj = row_at(ucj_sub, shots)
        parts.append(f"{row_ucj['ucj_geom_mean']*1000:.0f}" if row_ucj is not None else "---")
        write_line(" & ".join(parts) + r" \\")

    write_line(r"\bottomrule")
    write_line(r"\end{tabular}")
    write_line(r"\end{table}")
    return buf.getvalue()


# ═══════════════════════════════════════════════════════════════════════
# Table C : Round-count effect (oracle EN)
# ═══════════════════════════════════════════════════════════════════════

def table_C(df: pd.DataFrame) -> str:
    """N-way round-count comparison (N = len(ROUND_COMPARE), ascending).
    The lowest round count is the reference every ratio column is computed
    against -- scales to any N >= 2, not just a pair."""
    rounds_list = list(ROUND_COMPARE)
    r_ref = rounds_list[0]
    r_others = rounds_list[1:]
    n_rounds = len(rounds_list)
    n_ratio = len(r_others)

    sen_labels = {
        "0-2-4-6-8-10": r"$\{0,\!\dots\!,10\}$",
        "6-8-10":       r"$\{6,8,10\}$",
        "8-10":         r"$\{8,10\}$",
    }

    buf = StringIO()
    write_line = lambda line: buf.write(line + "\n")

    write_line(r"\begin{table}[htbp]")
    write_line(r"\centering")
    write_line(r"\caption{Effect of round count on the Exact PT scorer for [2Fe--2S]")
    write_line(r"(rotated orbitals). $|\Delta E|$ in mHa (geometric mean, $\times\!s_g$);")
    write_line(r"$D$ is arithmetic mean $\pm$ std.")
    _ratio_terms = ", ".join(rf"$R{{=}}{r}$" for r in r_others)
    write_line(rf"Ratio columns are $|\Delta E|_R/|\Delta E|_{{R={r_ref}}}$ for {_ratio_terms};")
    write_line(r"values $\le 1$ mean more rounds help or are neutral.}")
    write_line(r"\label{tab:fe2s2-round-scaling}")
    write_line(r"\footnotesize")
    write_line(r"\setlength{\tabcolsep}{2pt}")
    write_line(r"\renewcommand{\arraystretch}{0.90}")

    col_spec = "lc" + " rl" * n_rounds + " c" * n_ratio
    write_line(r"\begin{tabular}{@{}" + col_spec + r"@{}}")
    write_line(r"\toprule")

    group_hdr = " & ".join(rf"\multicolumn{{2}}{{c}}{{$R{{=}}{r}$}}" for r in rounds_list)
    if n_ratio:
        group_hdr += rf" & \multicolumn{{{n_ratio}}}{{c}}{{Ratio (vs.\ $R{{=}}{r_ref}$)}}"
    write_line(r" & & " + group_hdr + r" \\")

    col = 3
    cmidrules = []
    for _ in rounds_list:
        cmidrules.append(rf"\cmidrule(lr){{{col}-{col + 1}}}")
        col += 2
    if n_ratio:
        cmidrules.append(rf"\cmidrule(lr){{{col}-{col + n_ratio - 1}}}")
    write_line("".join(cmidrules))

    de_hdr = " & ".join(r"$|\Delta E|$ & $D$" for _ in rounds_list)
    ratio_hdr = " & ".join(rf"$R{{=}}{r}$" for r in r_others)
    write_line(r"Sen.\ set & $N$ & " + de_hdr + (r" & " + ratio_hdr if n_ratio else "") + r" \\")
    write_line(r"\midrule")

    n_cols_total = 2 + 2 * n_rounds + n_ratio
    first_block = True
    for sen_tag, sen_tex in sen_labels.items():
        subs = [select(df, scorer="en", n_rounds=r, sen=sen_tag) for r in rounds_list]
        if any(s.empty for s in subs):
            continue
        if not first_block:
            write_line(rf"\cmidrule(lr){{1-{n_cols_total}}}")
        first_block = False

        for shot_idx, shots in enumerate(SHOTS):
            rows = [row_at(s, shots) for s in subs]
            if any(r is None for r in rows):
                continue
            ref_row = rows[0]
            de_parts = []
            for r in rows:
                de_parts.append(fmt_energy(r["geom_mean"], r["sg"]))
                de_parts.append(fmt_dim(r["mean_sds"], r["std_sds"]))
            ratio_parts = [
                f"{(r['geom_mean'] / ref_row['geom_mean']) if ref_row['geom_mean'] > 0 else 0.0:.2f}"
                for r in rows[1:]
            ]
            label = (r"\multirow{" + str(len(SHOTS)) + r"}{*}{" + sen_tex + r"}"
                     if shot_idx == 0 else "")
            write_line(f" {label}")
            line = f" & {shots_label(shots)} & " + " & ".join(de_parts)
            if ratio_parts:
                line += " & " + " & ".join(ratio_parts)
            write_line(line + r" \\")

    write_line(r"\bottomrule")
    write_line(r"\end{tabular}")
    write_line(r"\end{table}")
    return buf.getvalue()


# ═══════════════════════════════════════════════════════════════════════
# Table D : Window-size effect
# ═══════════════════════════════════════════════════════════════════════

def table_D(df: pd.DataFrame) -> str:
    n_rounds = DEFAULT_N_ROUNDS
    window_a, window_b = WINDOW_COMPARE

    scorer_specs = [
        ("en_bandit_block", r"Full Batch\\Leave-out\\rediagonalization"),
        ("en_bandit_loo",   r"deflated PT\\estimator"),
    ]
    sen_specs = [
        ("0-2-4-6-8-10", r"$\{0,\!\dots\!,10\}$"),
        ("6-8-10",       r"$\{6,8,10\}$"),
    ]

    buf = StringIO()
    write_line = lambda line: buf.write(line + "\n")

    write_line(r"\begin{table}[htbp]")
    write_line(r"\centering")
    write_line(r"\caption{Window-size effect ($W{=}" + str(window_a) + r"$ vs.\ $W{=}" + str(window_b) + r"$)")
    write_line(r"on oracle-free scorers for [2Fe--2S] (rotated orbitals, $R{=}" + str(n_rounds) + r"$, $\beta{=}0$).")
    write_line(r"$|\Delta E|$ in mHa (geometric mean, $\times\!s_g$); $D$ is arithmetic")
    write_line(r"mean $\pm$ std. Ratio $= |\Delta E|_{W=" + str(window_b) + r"}/|\Delta E|_{W=" + str(window_a) + r"}$")
    write_line(r"($<1$: $W{=}" + str(window_b) + r"$ more accurate). The $\{8,10\}$ set is omitted ---")
    write_line(r"all methods saturate at ${\sim}3.3$~mHa regardless of $W$.}")
    write_line(r"\label{tab:fe2s2-window-size}")
    write_line(r"\footnotesize")
    write_line(r"\setlength{\tabcolsep}{2pt}")
    write_line(r"\renewcommand{\arraystretch}{0.90}")
    write_line(r"\begin{tabular}{@{}ll c rl rl c@{}}")
    write_line(r"\toprule")
    write_line(r" & & & \multicolumn{2}{c}{$W{=}" + str(window_a) + r"$}"
      r" & \multicolumn{2}{c}{$W{=}" + str(window_b) + r"$} & \\")
    write_line(r"\cmidrule(lr){4-5}\cmidrule(lr){6-7}")
    write_line(r"Scorer & Sen.\ set & $N$"
      r" & $|\Delta E|$ & $D$"
      r" & $|\Delta E|$ & $D$ & Ratio \\")
    write_line(r"\midrule")

    first_block = True
    for scorer_key, scorer_tex in scorer_specs:
        for sen_tag, sen_tex in sen_specs:
            sub_a = select(df, scorer=scorer_key, n_rounds=n_rounds, window=window_a, sen=sen_tag)
            sub_b = select(df, scorer=scorer_key, n_rounds=n_rounds, window=window_b, sen=sen_tag)
            if sub_a.empty or sub_b.empty:
                continue
            if not first_block:
                write_line(r"\cmidrule(lr){1-8}")
            first_block = False

            for shot_idx, shots in enumerate(SHOTS):
                row_a = row_at(sub_a, shots)
                row_b = row_at(sub_b, shots)
                if row_a is None or row_b is None:
                    continue
                ratio = row_b["geom_mean"] / row_a["geom_mean"] if row_a["geom_mean"] > 0 else 0.0
                scorer_label = (r"\multirow{" + str(len(SHOTS))
                            + r"}{*}{\shortstack[l]{"
                            + scorer_tex + r"}}" if shot_idx == 0 else "")
                seniority_label = (r"\multirow{" + str(len(SHOTS))
                            + r"}{*}{" + sen_tex + r"}" if shot_idx == 0 else "")
                write_line(f" {scorer_label}")
                write_line(f" & {seniority_label}")
                write_line(f" & {shots_label(shots)}"
                  f" & {fmt_energy(row_a['geom_mean'], row_a['sg'])}"
                  f" & {fmt_dim(row_a['mean_sds'], row_a['std_sds'])}"
                  f" & {fmt_energy(row_b['geom_mean'], row_b['sg'])}"
                  f" & {fmt_dim(row_b['mean_sds'], row_b['std_sds'])}"
                  f" & {ratio:.2f} \\\\")

    write_line(r"\bottomrule")
    write_line(r"\end{tabular}")
    write_line(r"\end{table}")
    return buf.getvalue()


# ═══════════════════════════════════════════════════════════════════════
# main
# ═══════════════════════════════════════════════════════════════════════

def main():
    csv_path = sys.argv[1] if len(sys.argv) > 1 else CSV_DEFAULT
    out_path = sys.argv[2] if len(sys.argv) > 2 else OUT_DEFAULT

    if not Path(csv_path).exists():
        print(f"ERROR: CSV not found at {csv_path}", file=sys.stderr)
        sys.exit(1)

    df = load_and_prepare(csv_path)
    print(f"Loaded {len(df)} rows from {csv_path}")
    print(f"Config: DEFAULT_N_ROUNDS={DEFAULT_N_ROUNDS}, "
          f"DEFAULT_WINDOW={DEFAULT_WINDOW}, "
          f"ROUND_COMPARE={ROUND_COMPARE}, "
          f"WINDOW_COMPARE={WINDOW_COMPARE}")

    sections = [
        ("A — Headline dual-axis",  table_A),
        ("B — Scorer comparison",   table_B),
        ("C — Round-count effect",  table_C),
        ("D — Window-size effect",  table_D),
    ]

    with open(out_path, "w") as tex_file:
        tex_file.write("% Auto-generated by generate_fe2s2_tables.py\n")
        tex_file.write(f"% Source: {csv_path}\n")
        tex_file.write(f"% Config: R={DEFAULT_N_ROUNDS}, W={DEFAULT_WINDOW}, "
                f"ROUND_COMPARE={ROUND_COMPARE}, WINDOW_COMPARE={WINDOW_COMPARE}\n")
        tex_file.write("% Requires: booktabs, multirow, amsmath\n\n")

        for title, func in sections:
            tex_file.write(f"\n% {'='*70}\n")
            tex_file.write(f"% TABLE {title}\n")
            tex_file.write(f"% {'='*70}\n\n")
            tex_file.write(func(df))
            tex_file.write("\n\n")

    print(f"Wrote {out_path}  ({Path(out_path).stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
