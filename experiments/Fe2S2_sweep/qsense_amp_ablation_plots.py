#!/usr/bin/env python3
"""
Fe2S2 qsense-amplitude-access ablation -- plots.

Reads every dir in SWEEP_DIRS and writes, under experiments/Figures_Fe2S2_qsense_amp_ablation/:
  1. energy_error_vs_shots / energy_error_vs_dim -- |E - FCI| vs shots / vs final subspace
     dimension, one panel per seniority set (rounds compared as linestyles within a panel).
     Needs the pp step's diagonalized (--from-samples) JSONL rows.
  2. bandit_energy_error_vs_shots / _vs_dim -- same, for the EN-bandit window x skip-unfunded
     ablation, referenced against Exact PT / Uniform.
  3. zero_scoring_states_per_round_shots<N> / zero_new_dets_per_round_shots<N> -- number of
     "en"-scorer states scoring exactly 0, and number revealing 0 new determinants, per round
     (see utils_sample_reallocation_optimized.py), plus bandit_* counterparts. Only needs the
     sample-only step's round_history_*.csv files.

Set EXPORT_RAW_DATAFRAME to also dump the full harvested energy dataframe to a
self-describing, timestamped CSV.

Style/analysis conventions follow notebooks/fe2s2_adaptive_scorer_investigation.ipynb,
notebooks/fe2s2_CASSCF_adaptive_round_scores.ipynb and notebooks/fe2s2_CASSCF_EN_orbenes_pp_rot.ipynb.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

from experiments.analyze_param_sweep_results import (  # noqa: E402
    find_result_jsonl_files, load_and_solve_fci, CB_VERMIL, CB_BLUE, CB_GREEN, CB_PURPLE,
)
from plot_style import panel_label, CHEM_ACCURACY_HA  # noqa: E402

# ══════════════════════════════════════════════════════════════════════════════
#  Constants
# ══════════════════════════════════════════════════════════════════════════════

# One entry today; append more paths here to pool additional conditions into the same figures.
SWEEP_DIRS = [
    REPO_ROOT / "experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_qsense_amp_ablation_sample-only",
    REPO_ROOT / "experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only",
]
MOLECULE = REPO_ROOT / "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"
FIGURE_DIR = REPO_ROOT / "experiments/Figures_Fe2S2_qsense_amp_ablation"
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

SD_COL = "Total SDs (pre-split-spins)"  # this ablation always runs --split-spins false
ZERO_SCORING_SHOTS = 1_000_000  # extremes are uninformative: 10k stays flat at 0, 10M is
# already ~half-exhausted by round 2 -- 1M shows the gradual trend.

# "8-10" was dropped from the explicit branch's --seniorities-sets after some cells had
# already run; its round_history/pp rows are still on disk but stale -- excluded, not deleted.
EXCLUDED_SENSETS = {"8-10"}

# Rotation is out of scope for this ablation (covered separately in fe2s2_CASSCF_EN_orbenes_pp_rot.ipynb).
EXCLUDE_ROTATION = True

# Narrow which of the swept en_bandit_window / en_bandit_skip_unfunded values get plotted.
SLIDING_WINDOWS_TO_PLOT = (1, 3)
SKIP_UNFUNDED_VALS_TO_PLOT = (True, False)

# Dump the full harvested energy dataframe (every raw config column, not just what the plots
# use) to a self-describing CSV -- useful for ad hoc re-analysis without re-parsing JSONL.
EXPORT_RAW_DATAFRAME = True

JSONL_RUN_TAG_PATTERN = re.compile(r"(\d{10})\.jsonl$")  # trailing YYYYMMDDHH main.py stamps on results files
ROUND_HISTORY_FILENAME_PATTERN = re.compile(
    r"round_history_.+?_sen(?P<sen>[\w-]+)_shots(?P<shots>\d+)"
    r"_uniform_adaptive_scorer(?P<scorer>[a-z_]+)_expl[\d.]+_adapt[\d.]+"
    r"_rounds(?P<rounds>\d+)"
    r"(?:_tol(?P<tol>[\d.eE+-]+))?"  # any adaptive scorer, when --eigensolver-tol is set
    r"(?:_window(?P<window>\d+)_beta(?P<beta>[\d.]+)(?P<skipunfunded>_skipunfunded)?)?"  # en_bandit_* only
    r"(?P<noqsense>_noqsenseamp)?\.csv$"  # 'en' only
)

# Raw scorer/method identifiers, as they appear in main.py's JSONL 'config.adaptive_sampling_scorer'
# (or 'uniform', filled in here when that field is absent) -> the label shown in legends/titles.
SCORER_DISPLAY_NAMES = {
    "en": "Exact PT",
    "uniform": "Uniform",
    "en_bandit_loo": "Deflated PT MLE estimator",
    "en_bandit_loo_goodturing": "Deflated PT Good-Turing estimator",
}
BANDIT_SCORERS = ["en_bandit_loo", "en_bandit_loo_goodturing"]
KNOWN_ADAPTIVE_SCORERS = {"en", *BANDIT_SCORERS}  # scorer is None for uniform rows -- accepted separately

AMPLITUDE_ACCESS_COLOUR = {True: CB_VERMIL, False: CB_BLUE}
AMPLITUDE_ACCESS_LABEL = {True: "amplitude access", False: "no amplitude access"}
ROTATION_LABEL = {False: "no rotation", True: "rotated"}
ROUNDS_LINESTYLE_CYCLE = ["-", "--", ":", "-."]  # assigned to sorted adaptive_n_rounds values, cycling if >4
UNIFORM_COLOUR = "0.4"

BANDIT_SCORER_COLOUR = {"en_bandit_loo": CB_GREEN, "en_bandit_loo_goodturing": CB_PURPLE}
WINDOW_LINESTYLE = {1: "-", 3: "--"}
SKIP_UNFUNDED_MARKER = {False: "o", True: "^"}

PANEL_LETTERS = "abcdefghijklmnopqrstuvwxyz"  # panel_label() index -- good for up to 26 panels


# ══════════════════════════════════════════════════════════════════════════════
#  Shared helpers
# ══════════════════════════════════════════════════════════════════════════════

def _sanitize(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "", text)


def _senset_label(seniorities) -> str:
    """seniorities is a JSON-decoded list for the 'explicit' branch, NaN/None/missing
    for 'all_sectors' (main.py's --seniorities-sets was never passed for that branch)."""
    if isinstance(seniorities, (list, tuple)) and len(seniorities) > 0:
        return "-".join(str(int(each_seniority)) for each_seniority in sorted(seniorities))
    return "full (0-10)"


def _fmt_rounds(rounds) -> str:
    return str(int(rounds)) if float(rounds).is_integer() else str(rounds)


def _rounds_linestyle(rounds_vals) -> dict:
    return {rounds: ROUNDS_LINESTYLE_CYCLE[i % len(ROUNDS_LINESTYLE_CYCLE)] for i, rounds in enumerate(sorted(rounds_vals))}


def _legend_handles(specs, marker) -> list:
    """specs: iterable of (colour, linestyle, label) -> list of Line2D legend handles."""
    return [Line2D([], [], color=colour, linestyle=linestyle, marker=marker, label=label)
            for colour, linestyle, label in specs]


QSENSE_ONLY_LEGEND = _legend_handles([(AMPLITUDE_ACCESS_COLOUR[q], "-", AMPLITUDE_ACCESS_LABEL[q]) for q in (True, False)], marker="o")


def _panel_grid(df, row_col, col_col, sharey):
    distinct_rows, distinct_cols = sorted(df[row_col].unique()), sorted(df[col_col].unique())
    fig, axes = plt.subplots(len(distinct_rows), len(distinct_cols), squeeze=False, sharex=True, sharey=sharey,
                              figsize=(4.2 * len(distinct_cols), 3.6 * len(distinct_rows)))
    return fig, axes, distinct_rows, distinct_cols


def _panel_label_at(ax, index: int) -> None:
    panel_label(ax, PANEL_LETTERS[index])


def _save_fig(fig, stem: str, n_rows: int) -> None:
    fig.tight_layout()
    fig.savefig(FIGURE_DIR / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIGURE_DIR / f"{stem}.png", dpi=200, bbox_inches="tight")
    print(f"Saved {stem}.pdf/.png ({n_rows} rows)")


def _iter_result_jsonl_files():
    for sweep_dir in SWEEP_DIRS:
        yield from find_result_jsonl_files(sweep_dir)


def _iter_round_history_files():
    for sweep_dir in SWEEP_DIRS:
        yield from sweep_dir.rglob("round_history_*.csv")


# ══════════════════════════════════════════════════════════════════════════════
#  1. Energy error vs shots / vs subspace dimension
# ══════════════════════════════════════════════════════════════════════════════

def load_energy_df() -> pd.DataFrame:
    """Diagonalized ('en'/en_bandit_* scorers + 'uniform' baseline, pp step) rows.

    calculated_ground_state_energy is ALWAYS the pre-rotation energy (main.py reports
    rotation_info['E_before']/['E_after'] separately, and E_before == that field) --
    identical whether the row's own rotate_orbitals was False or True. So the unrotated
    point comes only from rotate_orbitals=False rows and the rotated point only from
    rotate_orbitals=True rows' rotation_info['E_after'], to avoid double-counting.
    """
    harvested_rows = []
    for logbook in _iter_result_jsonl_files():
        for line_number, raw_line in enumerate(logbook.read_text().splitlines(), start=1):
            if not raw_line.strip():
                continue
            logbook_entry = json.loads(raw_line)
            cfg = logbook_entry.get("config", {})
            energy = logbook_entry.get("calculated_ground_state_energy")
            scorer = cfg.get("adaptive_sampling_scorer")
            if logbook_entry.get("status") != "success":
                print(f"Skipping {logbook} line {line_number}: status={logbook_entry.get('status')!r}")
                continue
            if energy is None or (scorer is not None and scorer not in KNOWN_ADAPTIVE_SCORERS):
                continue
            senset = _senset_label(cfg.get("seniorities"))
            if senset in EXCLUDED_SENSETS:
                continue

            is_bandit = scorer in BANDIT_SCORERS
            shared_fields = dict(
                senset=senset, shots=cfg["shots"], method="uniform" if scorer is None else scorer,
                adaptive_n_rounds=cfg.get("adaptive_n_rounds"),
                amplitude_vision=bool(cfg["explicit_access_to_qsense_amplitudes"]) if scorer == "en" else None,
                en_bandit_window=cfg.get("en_bandit_window") if is_bandit else None,
                en_bandit_skip_unfunded=bool(cfg.get("en_bandit_skip_unfunded")) if is_bandit else None,
                dim=float(logbook_entry[SD_COL]) if logbook_entry.get(SD_COL) is not None else np.nan,
            )
            if cfg.get("rotate_orbitals"):
                energy_after_rotation = (logbook_entry.get("rotation_info") or {}).get("E_after")
                if energy_after_rotation is None:
                    print(f"Skipping {logbook} line {line_number}: rotate_orbitals=True but no rotation_info.E_after")
                    continue
                harvested_rows.append(dict(shared_fields, post_sampling_orbital_rotations=True, energy=energy_after_rotation))
            else:
                harvested_rows.append(dict(shared_fields, post_sampling_orbital_rotations=False, energy=energy))
    return pd.DataFrame(harvested_rows)


def export_raw_dataframe(df: pd.DataFrame) -> None:
    """Dump df to CSV under FIGURE_DIR, named with the run-timestamp range (parsed from the
    pp JSONL filenames) and every condition tested, so a stray copy is self-describing."""
    if df.empty:
        return
    run_tags = sorted(match.group(1) for f in _iter_result_jsonl_files()
                       if (match := JSONL_RUN_TAG_PATTERN.search(f.name)))
    date_range = f"{run_tags[0][:8]}-{run_tags[-1][:8]}" if run_tags else "unknown-dates"

    def _tag(col: str) -> str:
        values = sorted(df[col].dropna().unique(), key=str)
        return "-".join(_sanitize(str(int(v) if isinstance(v, float) and v.is_integer() else v)) for v in values)

    conditions = (
        f"senset-{_tag('senset')}_shots-{_tag('shots')}_rounds-{_tag('adaptive_n_rounds')}"
        f"_method-{_tag('method')}_amplitudevision-{_tag('amplitude_vision')}"
        f"_banditwindow-{_tag('en_bandit_window')}_banditskipunfunded-{_tag('en_bandit_skip_unfunded')}"
        f"_rotation-{_tag('post_sampling_orbital_rotations')}"
    )
    filename = f"qsense_amp_ablation_raw_{date_range}_{conditions}.csv"
    if len(filename) > 200:  # stay well under the OS filename limit (255 bytes on macOS/Linux)
        digest = hashlib.sha256(conditions.encode()).hexdigest()[:8]
        filename = f"qsense_amp_ablation_raw_{date_range}_{conditions[:150]}_{digest}.csv"
    df.to_csv(FIGURE_DIR / filename, index=False)
    print(f"Saved raw dataframe to {filename} ({len(df)} rows)")


def _errorbar_group(ax, data_morsel: pd.DataFrame, fci_energy: float, x_mode: str, fmt: str, colour: str) -> None:
    agg = data_morsel.groupby("shots").agg(e_mean=("energy", "mean"), e_std=("energy", "std"), dim_mean=("dim", "mean"))
    x_axis_stops = agg.index if x_mode == "shots" else agg["dim_mean"]
    ax.errorbar(x_axis_stops, np.abs(agg["e_mean"] - fci_energy), yerr=agg["e_std"].fillna(0.0),
                fmt=fmt, capsize=3, color=colour)


def _energy_legend_handles(rounds_vals) -> list:
    """Rotation is fixed off (EXCLUDE_ROTATION) throughout, so linestyle encodes
    adaptive_n_rounds instead; a text-only entry still names the fixed rotation setting."""
    rounds_ls = _rounds_linestyle(rounds_vals)
    en_specs = [(AMPLITUDE_ACCESS_COLOUR[q], rounds_ls[rounds], f"{AMPLITUDE_ACCESS_LABEL[q]}, rounds={_fmt_rounds(rounds)}")
                for q in (True, False) for rounds in sorted(rounds_vals)]
    handles = _legend_handles(en_specs, marker="o")
    handles += _legend_handles([(UNIFORM_COLOUR, "-", SCORER_DISPLAY_NAMES["uniform"])], marker="s")
    handles.append(Line2D([], [], color="none", label=f"orbital rotation: {ROTATION_LABEL[False]} (all curves)"))
    return handles


def _plot_energy_vs(df: pd.DataFrame, fci_energy: float, x_mode: str, stem: str) -> None:
    if df.empty:
        print("No diagonalized (pp) energies found yet -- run "
              "run_fe2s2_CASSCF_orbitals_en_per_csf_orbene_qsense_amp_ablation_pp.sh first.")
        return
    en_rows, uniform_rows = df[df["method"] == "en"], df[df["method"] == "uniform"]
    sensets = sorted(en_rows["senset"].unique())
    rounds_vals = sorted(en_rows["adaptive_n_rounds"].dropna().unique())
    rounds_ls = _rounds_linestyle(rounds_vals)
    fig, axes = plt.subplots(1, len(sensets), squeeze=False, sharey=True, figsize=(4.2 * len(sensets), 3.6))
    for col, senset in enumerate(sensets):
        ax = axes[0][col]
        for rounds in rounds_vals:
            panel_en = en_rows[(en_rows["adaptive_n_rounds"] == rounds) & (en_rows["senset"] == senset)]
            for q in (True, False):
                data_morsel = panel_en[panel_en["amplitude_vision"] == q]
                if not data_morsel.empty:
                    _errorbar_group(ax, data_morsel, fci_energy, x_mode, f"o{rounds_ls[rounds]}", AMPLITUDE_ACCESS_COLOUR[q])
        panel_uniform = uniform_rows[(uniform_rows["senset"] == senset) & ~uniform_rows["post_sampling_orbital_rotations"]]
        if not panel_uniform.empty:
            _errorbar_group(ax, panel_uniform, fci_energy, x_mode, "s-", UNIFORM_COLOUR)
        ax.axhline(CHEM_ACCURACY_HA, color="grey", ls="--", lw=0.6)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(f"senset={senset}", fontsize=10)
        ax.set_xlabel("Shots" if x_mode == "shots" else "Final problem size (total SDs)")
        if col == 0:
            ax.set_ylabel("Abs. energy error (Ha)")
        _panel_label_at(ax, col)
    fig.legend(handles=_energy_legend_handles(rounds_vals), loc="lower center", bbox_to_anchor=(0.5, -0.15),
               ncol=2, fontsize=9, frameon=False)
    fig.suptitle(f"Fe$_2$S$_2$ {SCORER_DISPLAY_NAMES['en']} vs. {SCORER_DISPLAY_NAMES['uniform']} baseline "
                 "-- qsense-amplitude access vs. final energy error", y=1.02)
    _save_fig(fig, stem, len(df))


def plot_energy_error(df: pd.DataFrame, fci_energy: float) -> None:
    _plot_energy_vs(df, fci_energy, "shots", "energy_error_vs_shots")


def plot_energy_error_vs_dim(df: pd.DataFrame, fci_energy: float) -> None:
    _plot_energy_vs(df, fci_energy, "dim", "energy_error_vs_dim")


# ── EN-bandit (LOO / LOO-Good-Turing) window x skip-unfunded ablation, vs. Exact PT / Uniform ──
# Separate figure from the qsense-amplitude-access one above: 8 bandit curves (2 scorers x 2
# window x 2 skip_unfunded) plus 2 references would be unreadable crammed into those panels.
# color = scorer identity, linestyle = en_bandit_window, marker = en_bandit_skip_unfunded.

def _bandit_energy_legend_handles() -> list:
    handles = [
        Line2D([], [], color=BANDIT_SCORER_COLOUR[scorer], linestyle=WINDOW_LINESTYLE[window], marker=SKIP_UNFUNDED_MARKER[skip],
               label=f"{SCORER_DISPLAY_NAMES[scorer]}, window={window}, skip_unfunded={skip}")
        for scorer in BANDIT_SCORERS for window in SLIDING_WINDOWS_TO_PLOT for skip in SKIP_UNFUNDED_VALS_TO_PLOT
    ]
    handles += [Line2D([], [], color=AMPLITUDE_ACCESS_COLOUR[q], linestyle="-", marker="D",
                        label=f"{SCORER_DISPLAY_NAMES['en']}, {AMPLITUDE_ACCESS_LABEL[q]}") for q in (True, False)]
    handles.append(Line2D([], [], color=UNIFORM_COLOUR, linestyle="-", marker="s", label=SCORER_DISPLAY_NAMES["uniform"]))
    if EXCLUDE_ROTATION:
        handles.append(Line2D([], [], color="none", label=f"orbital rotation: {ROTATION_LABEL[False]} (all curves)"))
    return handles


def _bandit_energy_series(panel_bandit: pd.DataFrame, panel_en_ref: pd.DataFrame, panel_uniform_ref: pd.DataFrame) -> list:
    series = [(panel_bandit[(panel_bandit["method"] == scorer) & (panel_bandit["en_bandit_window"] == window)
                             & (panel_bandit["en_bandit_skip_unfunded"] == skip)],
               f"{SKIP_UNFUNDED_MARKER[skip]}{WINDOW_LINESTYLE[window]}", BANDIT_SCORER_COLOUR[scorer])
              for scorer in BANDIT_SCORERS for window in SLIDING_WINDOWS_TO_PLOT for skip in SKIP_UNFUNDED_VALS_TO_PLOT]
    series += [(panel_en_ref[panel_en_ref["amplitude_vision"] == q], "D-", AMPLITUDE_ACCESS_COLOUR[q]) for q in (True, False)]
    series.append((panel_uniform_ref, "s-", UNIFORM_COLOUR))
    return series


def _plot_bandit_energy_vs(df: pd.DataFrame, fci_energy: float, x_mode: str, stem: str) -> None:
    bandit_rows = df[df["method"].isin(BANDIT_SCORERS)
                      & df["en_bandit_window"].isin(SLIDING_WINDOWS_TO_PLOT)
                      & df["en_bandit_skip_unfunded"].isin(SKIP_UNFUNDED_VALS_TO_PLOT)]
    en_rows = df[df["method"] == "en"]  # both amplitude_vision values
    uniform_rows = df[df["method"] == "uniform"]
    if EXCLUDE_ROTATION:
        bandit_rows = bandit_rows[~bandit_rows["post_sampling_orbital_rotations"]]
        en_rows = en_rows[~en_rows["post_sampling_orbital_rotations"]]
        uniform_rows = uniform_rows[~uniform_rows["post_sampling_orbital_rotations"]]
    if bandit_rows.empty:
        print("No en_bandit_loo*/goodturing energies found -- run the bandit-goodturing pp sweep first.")
        return
    # Grid spans bandit UNION en rows (not bandit alone): the two scorer families come from
    # separate SWEEP_DIRS entries and aren't guaranteed to cover the same (senset, rounds) set,
    # so scoping the grid to bandit_rows only could silently drop a panel the en reference has.
    fig, axes, rounds_vals, sensets = _panel_grid(pd.concat([bandit_rows, en_rows]), "adaptive_n_rounds", "senset", sharey=True)
    for shelf_row, rounds in enumerate(rounds_vals):
        for shelf_col, senset in enumerate(sensets):
            ax = axes[shelf_row][shelf_col]
            panel_bandit = bandit_rows[(bandit_rows["adaptive_n_rounds"] == rounds) & (bandit_rows["senset"] == senset)]
            panel_en_ref = en_rows[(en_rows["adaptive_n_rounds"] == rounds) & (en_rows["senset"] == senset)]
            panel_uniform_ref = uniform_rows[uniform_rows["senset"] == senset]  # no adaptive_n_rounds of its own
            for data_morsel, fmt, colour in _bandit_energy_series(panel_bandit, panel_en_ref, panel_uniform_ref):
                if not data_morsel.empty:
                    _errorbar_group(ax, data_morsel, fci_energy, x_mode, fmt, colour)
            ax.axhline(CHEM_ACCURACY_HA, color="grey", ls="--", lw=0.6)
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_title(f"senset={senset}, rounds={_fmt_rounds(rounds)}", fontsize=10)
            if shelf_row == len(rounds_vals) - 1:
                ax.set_xlabel("Shots" if x_mode == "shots" else "Final problem size (total SDs)")
            if shelf_col == 0:
                ax.set_ylabel("Abs. energy error (Ha)")
            _panel_label_at(ax, shelf_row * len(sensets) + shelf_col)
    fig.legend(handles=_bandit_energy_legend_handles(), loc="lower center", bbox_to_anchor=(0.5, -0.22),
               ncol=3, fontsize=8, frameon=False)
    fig.suptitle("Fe$_2$S$_2$ EN-bandit scorers -- window x skip-unfunded ablation "
                 f"vs. {SCORER_DISPLAY_NAMES['en']} / {SCORER_DISPLAY_NAMES['uniform']}", y=1.02)
    _save_fig(fig, stem, len(bandit_rows))


def plot_bandit_energy_error(df: pd.DataFrame, fci_energy: float) -> None:
    _plot_bandit_energy_vs(df, fci_energy, "shots", "bandit_energy_error_vs_shots")


def plot_bandit_energy_error_vs_dim(df: pd.DataFrame, fci_energy: float) -> None:
    _plot_bandit_energy_vs(df, fci_energy, "dim", "bandit_energy_error_vs_dim")


# ══════════════════════════════════════════════════════════════════════════════
#  2. Zero-scoring states / states revealing 0 new determinants, per round
# ══════════════════════════════════════════════════════════════════════════════

def load_round_history_df() -> pd.DataFrame:
    """Per-(file, round): count of states scoring exactly 0 (n_zero_score, round 1 excluded --
    no score yet) and count revealing 0 new determinants (n_zero_new_dets, all rounds), plus
    each file's total candidate-state count (constant across its own rounds -- reference
    ceiling line). Covers 'en' (amplitude_vision) and the en_bandit_* scorers (en_bandit_window/
    en_bandit_skip_unfunded, filtered to SLIDING_WINDOWS_TO_PLOT/SKIP_UNFUNDED_VALS_TO_PLOT) --
    fields that don't apply to a given row's scorer are None, same convention as load_energy_df.
    """
    rows = []
    for round_history_file in _iter_round_history_files():
        filename_fingerprint = ROUND_HISTORY_FILENAME_PATTERN.search(round_history_file.name)
        if not filename_fingerprint:
            print(f"Skipping {round_history_file.name}: doesn't match ROUND_HISTORY_FILENAME_PATTERN")
            continue
        scorer = filename_fingerprint.group("scorer")
        if scorer not in KNOWN_ADAPTIVE_SCORERS:
            continue
        senset = _senset_label(None) if filename_fingerprint.group("sen") == "10" else filename_fingerprint.group("sen")
        if senset in EXCLUDED_SENSETS:
            continue

        is_bandit = scorer in BANDIT_SCORERS
        window = int(filename_fingerprint.group("window")) if filename_fingerprint.group("window") else None
        skip_unfunded = (filename_fingerprint.group("skipunfunded") is not None) if is_bandit else None
        if is_bandit and (window not in SLIDING_WINDOWS_TO_PLOT or skip_unfunded not in SKIP_UNFUNDED_VALS_TO_PLOT):
            continue

        round_history_table = pd.read_csv(round_history_file)
        n_states = round_history_table["uid"].nunique()
        n_zero_score = (round_history_table[round_history_table["round"] > 1]
                         .groupby("round")["score"].apply(lambda scores: (scores == 0).sum()))
        n_zero_new_dets = round_history_table.groupby("round")["new_dets_this_round"].apply(lambda counts: (counts == 0).sum())
        for round_number in n_zero_new_dets.index:
            rows.append(dict(
                senset=senset, shots=int(filename_fingerprint.group("shots")),
                rounds_total=int(filename_fingerprint.group("rounds")), method=scorer,
                amplitude_vision=(filename_fingerprint.group("noqsense") is None) if scorer == "en" else None,
                en_bandit_window=window, en_bandit_skip_unfunded=skip_unfunded,
                round=int(round_number),
                n_zero_score=int(n_zero_score[round_number]) if round_number in n_zero_score.index else np.nan,
                n_zero_new_dets=int(n_zero_new_dets[round_number]),
                n_states=int(n_states),
            ))
    return pd.DataFrame(rows)


def _draw_en_round_series(ax, sub: pd.DataFrame, value_col: str) -> None:
    for amplitude_vision in (True, False):
        data_morsel = sub[(sub["method"] == "en") & (sub["amplitude_vision"] == amplitude_vision) & sub[value_col].notna()]
        if data_morsel.empty:
            continue
        agg = data_morsel.groupby("round")[value_col].agg(["mean", "std"])
        ax.errorbar(agg.index, agg["mean"], yerr=agg["std"].fillna(0.0),
                    fmt="o-", capsize=3, color=AMPLITUDE_ACCESS_COLOUR[amplitude_vision])


def _draw_bandit_round_series(ax, sub: pd.DataFrame, value_col: str) -> None:
    for scorer in BANDIT_SCORERS:
        for window in SLIDING_WINDOWS_TO_PLOT:
            for skip in SKIP_UNFUNDED_VALS_TO_PLOT:
                data_morsel = sub[(sub["method"] == scorer) & (sub["en_bandit_window"] == window)
                                   & (sub["en_bandit_skip_unfunded"] == skip) & sub[value_col].notna()]
                if data_morsel.empty:
                    continue
                agg = data_morsel.groupby("round")[value_col].agg(["mean", "std"])
                ax.errorbar(agg.index, agg["mean"], yerr=agg["std"].fillna(0.0),
                            fmt=f"{SKIP_UNFUNDED_MARKER[skip]}{WINDOW_LINESTYLE[window]}",
                            capsize=3, color=BANDIT_SCORER_COLOUR[scorer])


def _plot_round_metric(dshots: pd.DataFrame, value_col: str, y_label: str, title: str, stem: str,
                        draw_series, legend_handles: list, empty_msg: str) -> None:
    if dshots.empty:
        print(empty_msg)
        return
    fig, axes, rounds_vals, sensets = _panel_grid(dshots, "rounds_total", "senset", sharey=True)
    for shelf_row, rounds in enumerate(rounds_vals):
        for shelf_col, senset in enumerate(sensets):
            ax = axes[shelf_row][shelf_col]
            sub = dshots[(dshots["rounds_total"] == rounds) & (dshots["senset"] == senset)]
            draw_series(ax, sub, value_col)
            total_states = sub["n_states"].iloc[0] if not sub.empty else None
            if total_states is not None:
                ax.axhline(total_states, color="grey", ls=":", lw=0.8)
            ax.set_title(f"senset={senset} (N={total_states}), rounds={rounds}", fontsize=10)
            if shelf_row == len(rounds_vals) - 1:
                ax.set_xlabel("Round")
            if shelf_col == 0:
                ax.set_ylabel(y_label)
            _panel_label_at(ax, shelf_row * len(sensets) + shelf_col)
    fig.legend(handles=legend_handles + [Line2D([], [], color="grey", ls=":", lw=0.8, label="total states")],
               loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8.5, frameon=False)
    fig.suptitle(f"{title} (shots={ZERO_SCORING_SHOTS:,})", y=1.02)
    _save_fig(fig, stem, len(dshots))


def plot_zero_scoring(df: pd.DataFrame) -> None:
    dshots = df[(df["shots"] == ZERO_SCORING_SHOTS) & (df["method"] == "en")]
    _plot_round_metric(dshots, "n_zero_score", "# zero-scoring states",
                        f"Fe$_2$S$_2$ {SCORER_DISPLAY_NAMES['en']} -- zero-scoring (blind) states per round",
                        f"zero_scoring_states_per_round_shots{ZERO_SCORING_SHOTS}",
                        _draw_en_round_series, QSENSE_ONLY_LEGEND,
                        "No round_history_*.csv files found for the 'en' scorer.")


def plot_zero_new_dets(df: pd.DataFrame) -> None:
    dshots = df[(df["shots"] == ZERO_SCORING_SHOTS) & (df["method"] == "en")]
    _plot_round_metric(dshots, "n_zero_new_dets", "# states with 0 new determinants",
                        f"Fe$_2$S$_2$ {SCORER_DISPLAY_NAMES['en']} -- states revealing 0 new determinants per round",
                        f"zero_new_dets_per_round_shots{ZERO_SCORING_SHOTS}",
                        _draw_en_round_series, QSENSE_ONLY_LEGEND,
                        "No round_history_*.csv files found for the 'en' scorer.")


def _bandit_round_dshots(df: pd.DataFrame) -> pd.DataFrame:
    bandit_shots = df[(df["shots"] == ZERO_SCORING_SHOTS) & df["method"].isin(BANDIT_SCORERS)
                       & df["en_bandit_window"].isin(SLIDING_WINDOWS_TO_PLOT) & df["en_bandit_skip_unfunded"].isin(SKIP_UNFUNDED_VALS_TO_PLOT)]
    en_shots = df[(df["shots"] == ZERO_SCORING_SHOTS) & (df["method"] == "en")]
    return bandit_shots if bandit_shots.empty else pd.concat([bandit_shots, en_shots], ignore_index=True)


def _bandit_round_legend_handles() -> list:
    handles = [
        Line2D([], [], color=BANDIT_SCORER_COLOUR[scorer], linestyle=WINDOW_LINESTYLE[window], marker=SKIP_UNFUNDED_MARKER[skip],
               label=f"{SCORER_DISPLAY_NAMES[scorer]}, window={window}, skip_unfunded={skip}")
        for scorer in BANDIT_SCORERS for window in SLIDING_WINDOWS_TO_PLOT for skip in SKIP_UNFUNDED_VALS_TO_PLOT
    ]
    handles += [Line2D([], [], color=AMPLITUDE_ACCESS_COLOUR[q], linestyle="-", marker="D",
                        label=f"{SCORER_DISPLAY_NAMES['en']}, {AMPLITUDE_ACCESS_LABEL[q]}") for q in (True, False)]
    return handles


def _draw_bandit_and_en_round_series(ax, sub: pd.DataFrame, value_col: str) -> None:
    _draw_bandit_round_series(ax, sub, value_col)
    _draw_en_round_series(ax, sub, value_col)


def plot_bandit_zero_scoring(df: pd.DataFrame) -> None:
    _plot_round_metric(_bandit_round_dshots(df), "n_zero_score", "# zero-scoring states",
                        "Fe$_2$S$_2$ EN-bandit scorers -- zero-scoring (blind) states per round",
                        f"bandit_zero_scoring_states_per_round_shots{ZERO_SCORING_SHOTS}",
                        _draw_bandit_and_en_round_series, _bandit_round_legend_handles(),
                        "No en_bandit_loo*/goodturing round_history data found -- run the bandit-goodturing sample-only sweep first.")


def plot_bandit_zero_new_dets(df: pd.DataFrame) -> None:
    _plot_round_metric(_bandit_round_dshots(df), "n_zero_new_dets", "# states with 0 new determinants",
                        "Fe$_2$S$_2$ EN-bandit scorers -- states revealing 0 new determinants per round",
                        f"bandit_zero_new_dets_per_round_shots{ZERO_SCORING_SHOTS}",
                        _draw_bandit_and_en_round_series, _bandit_round_legend_handles(),
                        "No en_bandit_loo*/goodturing round_history data found -- run the bandit-goodturing sample-only sweep first.")


if __name__ == "__main__":
    print("Solving exact FCI reference energy (same FCIDUMP, full determinant space)...")
    fci_energy, _ = load_and_solve_fci(str(MOLECULE), (5, 5))

    energy_df = load_energy_df()
    plot_energy_error(energy_df, fci_energy)
    plot_energy_error_vs_dim(energy_df, fci_energy)
    plot_bandit_energy_error(energy_df, fci_energy)
    plot_bandit_energy_error_vs_dim(energy_df, fci_energy)
    if EXPORT_RAW_DATAFRAME:
        export_raw_dataframe(energy_df)

    round_history_df = load_round_history_df()
    plot_zero_scoring(round_history_df)
    plot_zero_new_dets(round_history_df)
    plot_bandit_zero_scoring(round_history_df)
    plot_bandit_zero_new_dets(round_history_df)
