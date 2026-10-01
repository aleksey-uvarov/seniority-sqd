#!/usr/bin/env python3
"""
N2 qsense-amplitude-access ablation -- plots.

Reads every dir in SWEEP_DIRS and writes, under experiments/Figures_N2_qsense_amp_ablation/:
  1. energy_error_vs_shots / energy_error_vs_dim -- |E - FCI| vs shots / vs final subspace
     dimension, one panel per geometry (rounds compared as linestyles within a panel),
     sen0 and MP2 reference conditions overlaid on the same panels (one figure total).
     Needs the pp step's diagonalized (--from-samples) JSONL rows.
  2. bandit_energy_error_vs_shots / _vs_dim -- same, for the EN-bandit window ablation,
     referenced against Exact PT / Uniform.
  3. zero_scoring_states_per_round_shots<N> / zero_new_dets_per_round_shots<N> -- number of
     "en"-scorer states scoring exactly 0, and number revealing 0 new determinants, per round,
     plus bandit_* counterparts.

Adapted from experiments/Fe2S2_sweep/qsense_amp_ablation_plots.py for N2's multi-geometry,
multi-reference-condition structure.
"""
import functools
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

from experiments.analyze_param_sweep_results import (  # noqa: E402
    find_result_jsonl_files, load_and_solve_fci, CB_VERMIL, CB_BLUE, CB_GREEN, CB_PURPLE, CB_ORANGE,
)
from plot_style import panel_label, CHEM_ACCURACY_HA  # noqa: E402

# ══════════════════════════════════════════════════════════════════════════════
#  Constants
# ══════════════════════════════════════════════════════════════════════════════

HAM_DIR = REPO_ROOT / "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"
GEOMETRIES = {
    "n2_1_10": {"fcidump": HAM_DIR / "n2_1_10_ccpvdz_10o10e_FCIDUMP", "label": "N$_2$ 1.10 Å"},
    "n2_1_50": {"fcidump": HAM_DIR / "n2_1_50_ccpvdz_10o10e_FCIDUMP", "label": "N$_2$ 1.50 Å"},
    "n2_2_50": {"fcidump": HAM_DIR / "n2_2_50_ccpvdz_10o10e_FCIDUMP", "label": "N$_2$ 2.50 Å"},
}
OCCS = (5, 5)  # 10e in 10o

REF_CONDITIONS = {
    "sen0": {
        "sweep_dir": "HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only",
        #"bandit": "HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation-sample-only",
        "title_tag": "sen-0 diag ref",
    },
    #"MP2": {
    #    "sweep_dir": "HF_orbitals_sample-only",
    #    "title_tag": "MP2",
        # main.py's default pair_amplitude_source (no en-csf psi_ref at all), so the
        # qsense-amplitude-access ablation (--explicit_access_to_qsense_amplitudes)
        # was never swept for this condition -- every "en"-scorer row here has that
        # config key entirely absent, not False. See _has_amplitude_vision.
    #    "has_amplitude_vision": False,
    #},
    "all_pi/4": {
        "sweep_dir": "HF_orbitals_uniform_angles_ablation_sample-only",
        "title_tag": "all $\pi/4$",
        "has_amplitude_vision": True,  
    },
}
SWEEP_BASE = REPO_ROOT / "experiments/N2_sweep"

FIGURE_DIR = REPO_ROOT / "experiments/Figures_N2_qsense_amp_ablation_fixed_3"
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

SD_COL = "Total SDs (pre-split-spins)"
ZERO_SCORING_SHOTS = 1_000_000

EXCLUDE_ROTATION = False
SLIDING_WINDOWS_TO_PLOT = (1, 3)
ROUNDS = (9,)  # e.g. (3, 9) to restrict which "rounds" values are shown; None = show all
EXPORT_RAW_DATAFRAME = True

JSONL_RUN_TAG_PATTERN = re.compile(r"(\d{10})\.jsonl$")
ROUND_HISTORY_FILENAME_PATTERN = re.compile(
    r"round_history_.+?_sen(?P<sen>[\w-]+)_shots(?P<shots>\d+)"
    r"_uniform_adaptive_scorer(?P<scorer>[a-z_]+)_expl[\d.]+_adapt[\d.]+"
    r"_rounds(?P<rounds>\d+)"
    r"(?:_tol(?P<tol>[\d.eE+-]+))?"
    r"(?:_window(?P<window>\d+)_beta(?P<beta>[\d.]+)(?P<skipunfunded>_skipunfunded)?)?"
    r"(?P<noqsense>_noqsenseamp)?\.csv$"
)

SCORER_DISPLAY_NAMES = {
    "en": "Exact PT",
    "uniform": "Uniform",
    "en_bandit_loo": "Deflated PT MLE estimator",
    "en_bandit_loo_goodturing": "Deflated PT Good-Turing estimator",
}
BANDIT_SCORERS = ["en_bandit_loo", "en_bandit_loo_goodturing"]
KNOWN_ADAPTIVE_SCORERS = {"en", *BANDIT_SCORERS}

AMPLITUDE_ACCESS_COLOUR = {True: CB_VERMIL, False: CB_BLUE}
AMPLITUDE_ACCESS_LABEL = {True: "amplitude access", False: "no amplitude access"}
# For a ref_cond with no qsense-amplitude-access ablation at all (MP2 -- see
# _has_amplitude_vision), the "en" scorer gets ONE curve, not a True/False split.
# Distinct from AMPLITUDE_ACCESS_COLOUR (vermil/blue), BANDIT_SCORER_COLOUR
# (green/purple) and UNIFORM_COLOUR (grey) so it never clashes when they all
# appear together in the bandit-comparison plots.
NO_AV_EN_COLOUR = CB_ORANGE
ROTATION_LABEL = {False: "no rotation", True: "rotated"}
ROUNDS_LINESTYLE_CYCLE = ["-", "--", ":", "-."]
UNIFORM_COLOUR = "0.4"

BANDIT_SCORER_COLOUR = {"en_bandit_loo": CB_GREEN, "en_bandit_loo_goodturing": CB_PURPLE}
WINDOW_LINESTYLE = {1: "-", 3: "--"}

REF_CONDITION_COLOUR_CYCLE = (CB_BLUE, CB_ORANGE, CB_GREEN, CB_VERMIL, CB_PURPLE)
REF_CONDITION_BASE_COLOUR = {
    ref_cond: REF_CONDITION_COLOUR_CYCLE[index % len(REF_CONDITION_COLOUR_CYCLE)]
    for index, ref_cond in enumerate(REF_CONDITIONS)
}


def _mix_colour(colour: str, target: str, amount: float) -> tuple[float, float, float]:
    source_rgb = to_rgb(colour)
    target_rgb = to_rgb(target)
    return tuple(source + (destination - source) * amount
                 for source, destination in zip(source_rgb, target_rgb))


ENERGY_SERIES_COLOUR = {
    (ref_cond, "en", amplitude_vision): (
        _mix_colour(base_colour, "white", 0.32) if amplitude_vision is False else base_colour
    )
    for ref_cond, config in REF_CONDITIONS.items()
    for base_colour in [REF_CONDITION_BASE_COLOUR[ref_cond]]
    for amplitude_vision in ((True, False) if config.get("has_amplitude_vision", True) else (None,))
}
ENERGY_SERIES_COLOUR.update({
    (ref_cond, "uniform", None): _mix_colour(base_colour, "black", 0.25)
    for ref_cond, base_colour in REF_CONDITION_BASE_COLOUR.items()
})

PANEL_LETTERS = "abcdefghijklmnopqrstuvwxyz"


# ══════════════════════════════════════════════════════════════════════════════
#  Shared helpers
# ══════════════════════════════════════════════════════════════════════════════

def _sanitize(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "", text)


def _fmt_rounds(rounds) -> str:
    return str(int(rounds)) if float(rounds).is_integer() else str(rounds)


def _filter_rounds(rounds_vals: list) -> list:
    return [r for r in rounds_vals if r in ROUNDS] if ROUNDS is not None else rounds_vals


def _rounds_linestyle(rounds_vals) -> dict:
    return {rounds: ROUNDS_LINESTYLE_CYCLE[i % len(ROUNDS_LINESTYLE_CYCLE)] for i, rounds in enumerate(sorted(rounds_vals))}


def _legend_handles(specs, marker) -> list:
    return [Line2D([], [], color=colour, linestyle=linestyle, marker=marker, label=label)
            for colour, linestyle, label in specs]


def _en_only_legend(has_av: bool, ref_tag: str | None = None) -> list:
    prefix = f"{ref_tag}: " if ref_tag else ""
    if has_av:
        return _legend_handles([(AMPLITUDE_ACCESS_COLOUR[q], "-", f"{prefix}{AMPLITUDE_ACCESS_LABEL[q]}") for q in (True, False)], marker="o")
    return _legend_handles([(NO_AV_EN_COLOUR, "-", f"{prefix}{SCORER_DISPLAY_NAMES['en']}")], marker="o")


def _panel_label_at(ax, index: int) -> None:
    panel_label(ax, PANEL_LETTERS[index])


def _save_fig(fig, stem: str, n_rows: int) -> None:
    fig.tight_layout()
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", stem).strip("_")
    fig.savefig(FIGURE_DIR / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIGURE_DIR / f"{stem}.png", dpi=200, bbox_inches="tight")
    print(f"Saved {stem}.pdf/.png ({n_rows} rows)")


def _sweep_dirs_for_ref(ref_cond: str) -> list[Path]:
    cfg = REF_CONDITIONS[ref_cond]
    dirs = [SWEEP_BASE / cfg["sweep_dir"]]
    if "bandit" in cfg:
        dirs.append(SWEEP_BASE / cfg["bandit"])
    return dirs


def _has_amplitude_vision(ref_cond: str) -> bool:
    """Whether this ref_cond's 'en' scorer swept --explicit_access_to_qsense_amplitudes.

    True for every en-csf condition (the whole point of the qsense_amp_ablation sweeps).
    False for MP2 (per_amplitude_source=mp2 has no en-csf psi_ref, so this axis was never
    swept there -- see REF_CONDITIONS['MP2']). Default True so existing ref_conds that
    don't set the key keep their current behaviour unchanged.
    """
    return REF_CONDITIONS[ref_cond].get("has_amplitude_vision", True)


def _iter_result_jsonl_files(ref_cond: str):
    for sweep_dir in _sweep_dirs_for_ref(ref_cond):
        yield from find_result_jsonl_files(sweep_dir)


def _iter_round_history_files(ref_cond: str):
    for sweep_dir in _sweep_dirs_for_ref(ref_cond):
        yield from sweep_dir.rglob("round_history_*.csv")


def _geometry_from_path(path: Path) -> str | None:
    for geom in GEOMETRIES:
        if f"/{geom}/" in str(path):
            return geom
    return None


# ══════════════════════════════════════════════════════════════════════════════
#  1. Energy error vs shots / vs subspace dimension
# ══════════════════════════════════════════════════════════════════════════════

def load_energy_df(ref_cond: str) -> pd.DataFrame:
    has_av = _has_amplitude_vision(ref_cond)
    harvested_rows = []
    for logbook in _iter_result_jsonl_files(ref_cond):
        geom = _geometry_from_path(logbook)
        if geom is None:
            continue
        for line_number, raw_line in enumerate(logbook.read_text().splitlines(), start=1):
            if not raw_line.strip():
                continue
            logbook_entry = json.loads(raw_line)
            cfg = logbook_entry.get("config", {})
            energy = logbook_entry.get("calculated_ground_state_energy")
            scorer = cfg.get("adaptive_sampling_scorer")
            if logbook_entry.get("status") != "success":
                continue
            if energy is None or (scorer is not None and scorer not in KNOWN_ADAPTIVE_SCORERS):
                continue

            is_bandit = scorer in BANDIT_SCORERS
            # .get, not cfg[...]: a ref_cond without the qsense-access ablation (MP2 --
            # see _has_amplitude_vision) never passed --explicit_access_to_qsense_amplitudes
            # at all, so the key is genuinely absent from its config, not False.
            av_raw = cfg.get("explicit_access_to_qsense_amplitudes")
            shared_fields = dict(
                geometry=geom, shots=cfg["shots"], method="uniform" if scorer is None else scorer,
                adaptive_n_rounds=cfg.get("adaptive_n_rounds"),
                amplitude_vision=(bool(av_raw) if scorer == "en" and has_av and av_raw is not None else None),
                en_bandit_window=cfg.get("en_bandit_window") if is_bandit else None,
                en_bandit_skip_unfunded=bool(cfg.get("en_bandit_skip_unfunded")) if is_bandit else None,
                dim=float(logbook_entry[SD_COL]) if logbook_entry.get(SD_COL) is not None else np.nan,
                seed=cfg.get("seed"),
            )
            if cfg.get("rotate_orbitals"):
                rotation_info = logbook_entry.get("rotation_info") or {}
                energy_after_rotation = rotation_info.get("E_after")
                energy_before_rotation = rotation_info.get("E_before", energy)
                if energy_after_rotation is None:
                    continue
                # ONE row per JSONL entry, not two: post_sampling_orbital_rotations is
                # the run's actual ground truth, energy is what the pipeline reports
                # (post-rotation when rotated), and energy_before_rotation is kept
                # alongside it so EXCLUDE_ROTATION can substitute the pre-rotation value
                # in place rather than needing a synthetic duplicate row to filter down
                # to -- emitting both rows here made EXCLUDE_ROTATION=False silently
                # average E_after and E_before together as if they were independent
                # replicates of the same condition.
                harvested_rows.append(dict(shared_fields, post_sampling_orbital_rotations=True,
                                            energy=energy_after_rotation, energy_before_rotation=energy_before_rotation))
            else:
                harvested_rows.append(dict(shared_fields, post_sampling_orbital_rotations=False,
                                            energy=energy, energy_before_rotation=energy))
    return _dedupe_rotation_variants(pd.DataFrame(harvested_rows))


_SAMPLE_IDENTITY_COLS = ["geometry", "shots", "method", "adaptive_n_rounds", "amplitude_vision",
                          "en_bandit_window", "en_bandit_skip_unfunded", "seed"]


def _dedupe_rotation_variants(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse re-processings of the SAME sampled determinant set -- same seed and
    sweep config, differing only in whether/how post-sampling orbital rotation was
    applied -- down to exactly one row per unique sample.

    Some sweeps (MP2) reprocessed a given seed both without rotation and (sometimes
    more than once, landing in different local optima since rotation_info's n_macro
    cap is hit before convergence) with it; sen0's unrotated pass never succeeded, so
    it only ever has the rotated row. Left uncollapsed, a seed reprocessed both ways
    contributes to the errorbar aggregate twice (or more) and mixes pre-/post-rotation
    energies within the same point -- something the sen0 curve never suffered from, so
    the two ref_conds' curves weren't actually comparable. This collapse always prefers
    the rotated pass (taking whichever attempt has the lowest, i.e. best-optimized,
    E_after) when one exists, matching how a single rotated JSONL row is already
    handled above; EXCLUDE_ROTATION / _rotation_adjusted then decides E_before vs.
    E_after for whatever row survives, uniformly across ref_conds.
    """
    if df.empty or "seed" not in df.columns:
        return df
    has_seed = df["seed"].notna()
    keyed, unkeyed = df[has_seed], df[~has_seed]
    if keyed.empty:
        return df

    # Sort so that, within each identity group, a rotated row always sorts before an
    # unrotated one, and among rotated rows the lowest (best-optimized) energy sorts
    # first -- then keep only the first row per group. drop_duplicates (unlike
    # groupby) treats NaN as equal to NaN in the subset columns, which several
    # identity columns legitimately carry (e.g. amplitude_vision, en_bandit_window).
    ranked = keyed.assign(_unrotated=~keyed["post_sampling_orbital_rotations"])
    ranked = ranked.sort_values(_SAMPLE_IDENTITY_COLS + ["_unrotated", "energy"])
    deduped = ranked.drop_duplicates(subset=_SAMPLE_IDENTITY_COLS, keep="first").drop(columns="_unrotated")
    return pd.concat([deduped, unkeyed], ignore_index=True) if not unkeyed.empty else deduped.reset_index(drop=True)


def _rotation_adjusted(df: pd.DataFrame) -> pd.DataFrame:
    """When EXCLUDE_ROTATION, substitute each rotated row's pre-rotation energy in
    place instead of dropping rotated rows outright -- a sweep condition where EVERY
    run used --rotate_orbitals would otherwise have nothing left to plot. A no-op for
    unrotated rows, whose energy_before_rotation already equals energy."""
    if not EXCLUDE_ROTATION:
        return df
    df = df.copy()
    df["energy"] = df["energy_before_rotation"]
    return df


def _rotation_legend_label(df: pd.DataFrame) -> str:
    """What to call the energy convention in effect for a legend's "orbital
    rotation: ..." annotation. EXCLUDE_ROTATION forces every row to its
    pre-rotation energy (see _rotation_adjusted), so that state is always
    uniform; without it "energy" is each row's own ground truth (E_after
    where rotated, plain energy otherwise), which is only safe to summarize
    as a single "(all curves)" label if the underlying rows actually agree --
    check rather than assume, since a future ref_cond could mix rotated and
    unrotated runs within the same plot."""
    if EXCLUDE_ROTATION:
        return f"{ROTATION_LABEL[False]} (all curves)"
    is_rotated = df["post_sampling_orbital_rotations"]
    if is_rotated.all():
        return f"{ROTATION_LABEL[True]} (all curves)"
    if not is_rotated.any():
        return f"{ROTATION_LABEL[False]} (all curves)"
    return "mixed across curves -- see raw CSV's post_sampling_orbital_rotations column"


def export_raw_dataframe(df: pd.DataFrame, ref_cond: str) -> None:
    if df.empty:
        return
    run_tags = sorted(match.group(1) for f in _iter_result_jsonl_files(ref_cond)
                       if (match := JSONL_RUN_TAG_PATTERN.search(f.name)))
    date_range = f"{run_tags[0][:8]}-{run_tags[-1][:8]}" if run_tags else "unknown-dates"

    def _tag(col: str) -> str:
        values = sorted(df[col].dropna().unique(), key=str)
        return "-".join(_sanitize(str(int(v) if isinstance(v, float) and v.is_integer() else v)) for v in values)

    conditions = (
        f"ref-{ref_cond}_geom-{_tag('geometry')}_shots-{_tag('shots')}_rounds-{_tag('adaptive_n_rounds')}"
        f"_method-{_tag('method')}_amplitudevision-{_tag('amplitude_vision')}"
        f"_banditwindow-{_tag('en_bandit_window')}"
        f"_rotation-{_tag('post_sampling_orbital_rotations')}"
    )
    filename = f"n2_qsense_amp_ablation_raw_{date_range}_{conditions}.csv"
    if len(filename) > 200:
        digest = hashlib.sha256(conditions.encode()).hexdigest()[:8]
        filename = f"n2_qsense_amp_ablation_raw_{date_range}_{conditions[:150]}_{digest}.csv"
    if not Path(f"{FIGURE_DIR / filename}").exists():
        # create
        (FIGURE_DIR / filename).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(FIGURE_DIR / filename, index=False)
    print(f"Saved raw dataframe to {filename} ({len(df)} rows)")


def _log_sem_bars(values: pd.Series) -> tuple:
    """Geometric mean and asymmetric log-SEM bounds for a set of strictly-positive
    values that get plotted on a log axis -- same convention as geom_sem_bars in
    notebooks/sweep_loading.py (std(log(v))/sqrt(n), mapped back through exp so the
    bar is symmetric in log-space rather than linear-space). Returns
    (center, lower_err, upper_err) in the (yerr/xerr)-ready form matplotlib wants."""
    v = values.dropna().to_numpy()
    v = v[v > 0]
    if len(v) == 0:
        return np.nan, 0.0, 0.0
    if len(v) == 1:
        return float(v[0]), 0.0, 0.0
    log_v = np.log(v)
    log_mean = log_v.mean()
    sem_log = log_v.std(ddof=1) / np.sqrt(len(log_v))
    center = np.exp(log_mean)
    return center, center - np.exp(log_mean - sem_log), np.exp(log_mean + sem_log) - center


def _errorbar_group(ax, data_morsel: pd.DataFrame, fci_energy: float, x_mode: str, fmt: str, colour: str) -> None:
    work = data_morsel.copy()
    work["abs_err"] = (work["energy"] - fci_energy).abs()
    rows = []
    for shots, group in work.groupby("shots"):
        e_center, e_lo, e_hi = _log_sem_bars(group["abs_err"])
        d_center, d_lo, d_hi = _log_sem_bars(group["dim"])
        rows.append((shots, e_center, e_lo, e_hi, d_center, d_lo, d_hi))
    agg = pd.DataFrame(rows, columns=["shots", "e_center", "e_lo", "e_hi", "d_center", "d_lo", "d_hi"]).set_index("shots")
    x_axis_stops = agg.index if x_mode == "shots" else agg["d_center"]
    # dim (final subspace size) is itself a measured, replicate-dependent quantity --
    # unlike shots, which is a fixed sweep knob -- so only the vs-dim panels get a
    # horizontal error bar; shots never gets one since there's no spread to show.
    xerr = [agg["d_lo"].to_numpy(), agg["d_hi"].to_numpy()] if x_mode == "dim" else None
    yerr = [agg["e_lo"].to_numpy(), agg["e_hi"].to_numpy()]
    ax.errorbar(x_axis_stops, agg["e_center"], yerr=yerr, xerr=xerr, fmt=fmt, capsize=3, color=colour)


def _energy_legend_handles(ref_conds: list[str], rounds_by_ref: dict, rotation_df: pd.DataFrame) -> list:
    handles = []
    for ref_cond in ref_conds:
        has_av = _has_amplitude_vision(ref_cond)
        ref_tag = REF_CONDITIONS[ref_cond]["title_tag"]
        rounds_vals = rounds_by_ref[ref_cond]
        rounds_ls = _rounds_linestyle(rounds_vals)
        if has_av:
            en_specs = [(ENERGY_SERIES_COLOUR[(ref_cond, "en", q)], rounds_ls[rounds],
                         f"{ref_tag}: {AMPLITUDE_ACCESS_LABEL[q]}, rounds={_fmt_rounds(rounds)}")
                        for q in (True, False) for rounds in sorted(rounds_vals)]
        else:
            en_specs = [(ENERGY_SERIES_COLOUR[(ref_cond, "en", None)], rounds_ls[rounds],
                         f"{ref_tag}: {SCORER_DISPLAY_NAMES['en']}, rounds={_fmt_rounds(rounds)}")
                        for rounds in sorted(rounds_vals)]
        handles += _legend_handles(en_specs, marker="o")
    for ref_cond in ref_conds:
        ref_tag = REF_CONDITIONS[ref_cond]["title_tag"]
        colour = ENERGY_SERIES_COLOUR[(ref_cond, "uniform", None)]
        handles += _legend_handles([(colour, "-", f"{SCORER_DISPLAY_NAMES['uniform']} ({ref_tag})")], marker="s")
    handles.append(Line2D([], [], color="none", label=f"orbital rotation: {_rotation_legend_label(rotation_df)}"))
    return handles


def _plot_energy_vs(dfs: dict[str, pd.DataFrame], fci_energies: dict, x_mode: str, stem: str) -> None:
    ref_conds = [rc for rc in dfs if not dfs[rc].empty]
    if not ref_conds:
        print("No diagonalized (pp) energies found for sen0/MP2.")
        return
    geom_order = [g for g in GEOMETRIES if any(g in dfs[rc]["geometry"].unique() for rc in ref_conds)]
    rounds_by_ref: dict = {}
    rotation_frames = []
    total_rows = 0
    fig, axes = plt.subplots(1, len(geom_order), squeeze=False, sharey=True,
                              figsize=(4.2 * len(geom_order), 3.6))
    for col, geom in enumerate(geom_order):
        ax = axes[0][col]
        fci_e = fci_energies[geom]
        for ref_idx, ref_cond in enumerate(ref_conds):
            df = dfs[ref_cond]
            has_av = _has_amplitude_vision(ref_cond)
            en_rows = _rotation_adjusted(df[df["method"] == "en"])
            uniform_rows = _rotation_adjusted(df[df["method"] == "uniform"])
            if col == 0:
                total_rows += len(df)
                rotation_frames.append(pd.concat([en_rows, uniform_rows]))
            rounds_vals = _filter_rounds(sorted(en_rows["adaptive_n_rounds"].dropna().unique()))
            rounds_by_ref[ref_cond] = rounds_vals
            rounds_ls = _rounds_linestyle(rounds_vals)
            for rounds in rounds_vals:
                panel_en = en_rows[(en_rows["adaptive_n_rounds"] == rounds) & (en_rows["geometry"] == geom)]
                if has_av:
                    for q in (True, False):
                        data_morsel = panel_en[panel_en["amplitude_vision"] == q]
                        if not data_morsel.empty:
                            colour = ENERGY_SERIES_COLOUR[(ref_cond, "en", q)]
                            _errorbar_group(ax, data_morsel, fci_e, x_mode, f"o{rounds_ls[rounds]}", colour)
                elif not panel_en.empty:
                    colour = ENERGY_SERIES_COLOUR[(ref_cond, "en", None)]
                    _errorbar_group(ax, panel_en, fci_e, x_mode, f"o{rounds_ls[rounds]}", colour)
            panel_uniform = uniform_rows[uniform_rows["geometry"] == geom]
            if not panel_uniform.empty:
                colour = ENERGY_SERIES_COLOUR[(ref_cond, "uniform", None)]
                _errorbar_group(ax, panel_uniform, fci_e, x_mode, "s-", colour)
        ax.axhline(CHEM_ACCURACY_HA, color="grey", ls="--", lw=0.6)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(GEOMETRIES[geom]["label"], fontsize=10)
        ax.set_xlabel("Shots" if x_mode == "shots" else "Final problem size (total SDs)")
        if col == 0:
            ax.set_ylabel("Abs. energy error (Ha)")
        _panel_label_at(ax, col)
    rotation_df = pd.concat(rotation_frames) if rotation_frames else pd.DataFrame()
    fig.legend(handles=_energy_legend_handles(ref_conds, rounds_by_ref, rotation_df), loc="lower center",
               bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=9, frameon=False)
    ref_tags = " vs. ".join(REF_CONDITIONS[rc]["title_tag"] for rc in ref_conds)
    fig.suptitle(f"N$_2$ ({ref_tags}) {SCORER_DISPLAY_NAMES['en']} vs. {SCORER_DISPLAY_NAMES['uniform']} "
                 f"-- final energy error", y=1.02)
    _save_fig(fig, f"{stem}_{'-'.join(ref_conds)}", total_rows)


def plot_energy_error(dfs: dict[str, pd.DataFrame], fci_energies: dict) -> None:
    _plot_energy_vs(dfs, fci_energies, "shots", "energy_error_vs_shots")


def plot_energy_error_vs_dim(dfs: dict[str, pd.DataFrame], fci_energies: dict) -> None:
    _plot_energy_vs(dfs, fci_energies, "dim", "energy_error_vs_dim")


# ── EN-bandit window ablation, vs. Exact PT / Uniform ──

def _bandit_energy_legend_handles(rotation_df: pd.DataFrame, has_av: bool) -> list:
    handles = [
        Line2D([], [], color=BANDIT_SCORER_COLOUR[scorer], linestyle=WINDOW_LINESTYLE[window], marker="o",
               label=f"{SCORER_DISPLAY_NAMES[scorer]}, window={window}")
        for scorer in BANDIT_SCORERS for window in SLIDING_WINDOWS_TO_PLOT
    ]
    if has_av:
        handles += [Line2D([], [], color=AMPLITUDE_ACCESS_COLOUR[q], linestyle="-", marker="D",
                            label=f"{SCORER_DISPLAY_NAMES['en']}, {AMPLITUDE_ACCESS_LABEL[q]}") for q in (True, False)]
    else:
        handles.append(Line2D([], [], color=NO_AV_EN_COLOUR, linestyle="-", marker="D",
                               label=SCORER_DISPLAY_NAMES["en"]))
    handles.append(Line2D([], [], color=UNIFORM_COLOUR, linestyle="-", marker="s", label=SCORER_DISPLAY_NAMES["uniform"]))
    handles.append(Line2D([], [], color="none", label=f"orbital rotation: {_rotation_legend_label(rotation_df)}"))
    return handles


def _bandit_energy_series(panel_bandit, panel_en_ref, panel_uniform_ref, has_av: bool) -> list:
    series = [(panel_bandit[(panel_bandit["method"] == scorer) & (panel_bandit["en_bandit_window"] == window)],
               f"o{WINDOW_LINESTYLE[window]}", BANDIT_SCORER_COLOUR[scorer])
              for scorer in BANDIT_SCORERS for window in SLIDING_WINDOWS_TO_PLOT]
    if has_av:
        series += [(panel_en_ref[panel_en_ref["amplitude_vision"] == q], "D-", AMPLITUDE_ACCESS_COLOUR[q]) for q in (True, False)]
    else:
        series.append((panel_en_ref, "D-", NO_AV_EN_COLOUR))
    series.append((panel_uniform_ref, "s-", UNIFORM_COLOUR))
    return series


def _plot_bandit_energy_vs(df: pd.DataFrame, fci_energies: dict, x_mode: str, stem: str, ref_cond: str) -> None:
    has_av = _has_amplitude_vision(ref_cond)
    bandit_rows = _rotation_adjusted(df[df["method"].isin(BANDIT_SCORERS)
                      & df["en_bandit_window"].isin(SLIDING_WINDOWS_TO_PLOT)])
    en_rows = _rotation_adjusted(df[df["method"] == "en"])
    uniform_rows = _rotation_adjusted(df[df["method"] == "uniform"])
    if bandit_rows.empty:
        print(f"No en_bandit energies found for {ref_cond}.")
        return

    combined = pd.concat([bandit_rows, en_rows])
    rotation_df = pd.concat([bandit_rows, en_rows, uniform_rows])
    geom_order = [g for g in GEOMETRIES if g in combined["geometry"].unique()]
    rounds_vals = _filter_rounds(sorted(combined["adaptive_n_rounds"].dropna().unique()))
    fig, axes = plt.subplots(len(rounds_vals), len(geom_order), squeeze=False, sharex=True, sharey=True,
                              figsize=(4.2 * len(geom_order), 3.6 * len(rounds_vals)))
    for shelf_row, rounds in enumerate(rounds_vals):
        for shelf_col, geom in enumerate(geom_order):
            ax = axes[shelf_row][shelf_col]
            fci_e = fci_energies[geom]
            panel_bandit = bandit_rows[(bandit_rows["adaptive_n_rounds"] == rounds) & (bandit_rows["geometry"] == geom)]
            panel_en_ref = en_rows[(en_rows["adaptive_n_rounds"] == rounds) & (en_rows["geometry"] == geom)]
            panel_uniform_ref = uniform_rows[uniform_rows["geometry"] == geom]
            for data_morsel, fmt, colour in _bandit_energy_series(panel_bandit, panel_en_ref, panel_uniform_ref, has_av):
                if not data_morsel.empty:
                    _errorbar_group(ax, data_morsel, fci_e, x_mode, fmt, colour)
            ax.axhline(CHEM_ACCURACY_HA, color="grey", ls="--", lw=0.6)
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_title(f"{GEOMETRIES[geom]['label']}, rounds={_fmt_rounds(rounds)}", fontsize=10)
            if shelf_row == len(rounds_vals) - 1:
                ax.set_xlabel("Shots" if x_mode == "shots" else "Final problem size (total SDs)")
            if shelf_col == 0:
                ax.set_ylabel("Abs. energy error (Ha)")
            _panel_label_at(ax, shelf_row * len(geom_order) + shelf_col)
    ref_tag = REF_CONDITIONS[ref_cond]["title_tag"]
    fig.legend(handles=_bandit_energy_legend_handles(rotation_df, has_av), loc="lower center", bbox_to_anchor=(0.5, -0.22),
               ncol=3, fontsize=8, frameon=False)
    fig.suptitle(f"N$_2$ ({ref_tag}) EN-bandit scorers -- window ablation "
                 f"vs. {SCORER_DISPLAY_NAMES['en']} / {SCORER_DISPLAY_NAMES['uniform']}", y=1.02)
    _save_fig(fig, f"{stem}_{ref_cond}", len(bandit_rows))


def plot_bandit_energy_error(df: pd.DataFrame, fci_energies: dict, ref_cond: str) -> None:
    _plot_bandit_energy_vs(df, fci_energies, "shots", "bandit_energy_error_vs_shots", ref_cond)


def plot_bandit_energy_error_vs_dim(df: pd.DataFrame, fci_energies: dict, ref_cond: str) -> None:
    _plot_bandit_energy_vs(df, fci_energies, "dim", "bandit_energy_error_vs_dim", ref_cond)


# ══════════════════════════════════════════════════════════════════════════════
#  2. Zero-scoring states / states revealing 0 new determinants, per round
# ══════════════════════════════════════════════════════════════════════════════

def load_round_history_df(ref_cond: str) -> pd.DataFrame:
    has_av = _has_amplitude_vision(ref_cond)
    rows = []
    for round_history_file in _iter_round_history_files(ref_cond):
        filename_fingerprint = ROUND_HISTORY_FILENAME_PATTERN.search(round_history_file.name)
        if not filename_fingerprint:
            continue
        scorer = filename_fingerprint.group("scorer")
        if scorer not in KNOWN_ADAPTIVE_SCORERS:
            continue
        geom = _geometry_from_path(round_history_file)
        if geom is None:
            continue

        is_bandit = scorer in BANDIT_SCORERS
        window = int(filename_fingerprint.group("window")) if filename_fingerprint.group("window") else None
        skip_unfunded = (filename_fingerprint.group("skipunfunded") is not None) if is_bandit else None
        if is_bandit and window not in SLIDING_WINDOWS_TO_PLOT:
            continue

        round_history_table = pd.read_csv(round_history_file)
        n_states = round_history_table["uid"].nunique()
        n_zero_score = (round_history_table[round_history_table["round"] > 1]
                         .groupby("round")["score"].apply(lambda scores: (scores == 0).sum()))
        # new_dets_this_round is missing from MP2's round_history CSVs (an older export
        # format, predating that column -- see e.g. HF_orbitals_sample-only's 2026-08-26
        # files vs. the en-csf sweeps' newer ones). Degrade to NaN for those rather than
        # crashing outright: n_zero_score (from the "score" column, present in both) still
        # plots fine even where n_zero_new_dets can't.
        has_new_dets_col = "new_dets_this_round" in round_history_table.columns
        n_zero_new_dets = (round_history_table.groupby("round")["new_dets_this_round"]
                            .apply(lambda counts: (counts == 0).sum()) if has_new_dets_col else None)
        for round_number in sorted(round_history_table["round"].unique()):
            # filename_fingerprint's "noqsense" group is only meaningful for a ref_cond
            # that actually swept --explicit_access_to_qsense_amplitudes (see
            # _has_amplitude_vision) -- without that check, MP2's round_history files
            # (which never carry a "_noqsenseamp" suffix, having never swept this at
            # all) would all silently read as "amplitude access=True" by coincidence.
            rows.append(dict(
                geometry=geom, shots=int(filename_fingerprint.group("shots")),
                rounds_total=int(filename_fingerprint.group("rounds")), method=scorer,
                amplitude_vision=((filename_fingerprint.group("noqsense") is None)
                                   if scorer == "en" and has_av else None),
                en_bandit_window=window, en_bandit_skip_unfunded=skip_unfunded,
                round=int(round_number),
                n_zero_score=int(n_zero_score[round_number]) if round_number in n_zero_score.index else np.nan,
                n_zero_new_dets=(int(n_zero_new_dets[round_number])
                                  if has_new_dets_col and round_number in n_zero_new_dets.index else np.nan),
                n_states=int(n_states),
            ))
    return pd.DataFrame(rows)


def _draw_en_round_series(ax, sub: pd.DataFrame, value_col: str, has_av: bool = True) -> None:
    if not has_av:
        data_morsel = sub[(sub["method"] == "en") & sub[value_col].notna()]
        if data_morsel.empty:
            return
        agg = data_morsel.groupby("round")[value_col].agg(["mean", "std"])
        ax.errorbar(agg.index, agg["mean"], yerr=agg["std"].fillna(0.0),
                    fmt="o-", capsize=3, color=NO_AV_EN_COLOUR)
        return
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
            data_morsel = sub[(sub["method"] == scorer) & (sub["en_bandit_window"] == window) & sub[value_col].notna()]
            if data_morsel.empty:
                continue
            agg = data_morsel.groupby("round")[value_col].agg(["mean", "std"])
            ax.errorbar(agg.index, agg["mean"], yerr=agg["std"].fillna(0.0),
                        fmt=f"o{WINDOW_LINESTYLE[window]}",
                        capsize=3, color=BANDIT_SCORER_COLOUR[scorer])


def _plot_round_metric(dshots_by_ref: dict[str, pd.DataFrame], value_col: str, y_label: str, title: str,
                        stem: str, empty_msg: str) -> None:
    ref_conds = [rc for rc, dshots in dshots_by_ref.items() if not dshots.empty]
    if not ref_conds:
        print(empty_msg)
        return
    geom_order = [g for g in GEOMETRIES if any(g in dshots_by_ref[rc]["geometry"].unique() for rc in ref_conds)]
    rounds_vals = _filter_rounds(sorted(set().union(*(dshots_by_ref[rc]["rounds_total"].unique() for rc in ref_conds))))
    total_rows = sum(len(dshots_by_ref[rc]) for rc in ref_conds)
    fig, axes = plt.subplots(len(rounds_vals), len(geom_order), squeeze=False, sharex=True, sharey=True,
                              figsize=(4.2 * len(geom_order), 3.6 * len(rounds_vals)))
    for shelf_row, rounds in enumerate(rounds_vals):
        for shelf_col, geom in enumerate(geom_order):
            ax = axes[shelf_row][shelf_col]
            total_states = None
            for ref_cond in ref_conds:
                sub = dshots_by_ref[ref_cond]
                sub = sub[(sub["rounds_total"] == rounds) & (sub["geometry"] == geom)]
                _draw_en_round_series(ax, sub, value_col, has_av=_has_amplitude_vision(ref_cond))
                if total_states is None and not sub.empty:
                    total_states = sub["n_states"].iloc[0]
            if total_states is not None:
                ax.axhline(total_states, color="grey", ls=":", lw=0.8)
            ax.set_title(f"{GEOMETRIES[geom]['label']} (N={total_states}), rounds={rounds}", fontsize=10)
            if shelf_row == len(rounds_vals) - 1:
                ax.set_xlabel("Round")
            if shelf_col == 0:
                ax.set_ylabel(y_label)
            _panel_label_at(ax, shelf_row * len(geom_order) + shelf_col)
    legend_handles = [h for ref_cond in ref_conds
                       for h in _en_only_legend(_has_amplitude_vision(ref_cond), REF_CONDITIONS[ref_cond]["title_tag"])]
    legend_handles.append(Line2D([], [], color="grey", ls=":", lw=0.8, label="total states"))
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8.5, frameon=False)
    ref_tags = " vs. ".join(REF_CONDITIONS[rc]["title_tag"] for rc in ref_conds)
    fig.suptitle(f"{title} ({ref_tags}, shots={ZERO_SCORING_SHOTS:,})", y=1.02)
    # A ref_cond can have rows (it ran) but zero non-NaN values for this particular
    # value_col -- e.g. MP2's round_history CSVs predate the new_dets_this_round
    # column entirely, so n_zero_new_dets is NaN everywhere and its curve silently
    # disappears. Say so explicitly instead of leaving a legend entry with no line.
    no_data_ref_conds = [rc for rc in ref_conds if not dshots_by_ref[rc][value_col].notna().any()]
    if no_data_ref_conds:
        missing_tags = ", ".join(REF_CONDITIONS[rc]["title_tag"] for rc in no_data_ref_conds)
        fig.text(0.5, 1.06, f"No {value_col} data available for {missing_tags} (missing from that sweep's round_history export)",
                  ha="center", va="bottom", fontsize=8, style="italic", color="0.35")
    _save_fig(fig, f"{stem}_{'-'.join(ref_conds)}", total_rows)


def _zero_scoring_dshots(dfs: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    return {rc: df[(df["shots"] == ZERO_SCORING_SHOTS) & (df["method"] == "en")] for rc, df in dfs.items()}


def plot_zero_scoring(dfs: dict[str, pd.DataFrame]) -> None:
    _plot_round_metric(_zero_scoring_dshots(dfs), "n_zero_score", "# zero-scoring states",
                        f"N$_2$ {SCORER_DISPLAY_NAMES['en']} -- zero-scoring (blind) states per round",
                        f"zero_scoring_states_per_round_shots{ZERO_SCORING_SHOTS}",
                        "No round_history_*.csv files found for the 'en' scorer.")


def plot_zero_new_dets(dfs: dict[str, pd.DataFrame]) -> None:
    _plot_round_metric(_zero_scoring_dshots(dfs), "n_zero_new_dets", "# states with 0 new determinants",
                        f"N$_2$ {SCORER_DISPLAY_NAMES['en']} -- states revealing 0 new determinants per round",
                        f"zero_new_dets_per_round_shots{ZERO_SCORING_SHOTS}",
                        "No round_history_*.csv files found for the 'en' scorer.")


def _bandit_round_dshots(df: pd.DataFrame) -> pd.DataFrame:
    bandit_shots = df[(df["shots"] == ZERO_SCORING_SHOTS) & df["method"].isin(BANDIT_SCORERS)
                       & df["en_bandit_window"].isin(SLIDING_WINDOWS_TO_PLOT)]
    en_shots = df[(df["shots"] == ZERO_SCORING_SHOTS) & (df["method"] == "en")]
    return bandit_shots if bandit_shots.empty else pd.concat([bandit_shots, en_shots], ignore_index=True)


def _bandit_round_legend_handles(has_av: bool) -> list:
    handles = [
        Line2D([], [], color=BANDIT_SCORER_COLOUR[scorer], linestyle=WINDOW_LINESTYLE[window], marker="o",
               label=f"{SCORER_DISPLAY_NAMES[scorer]}, window={window}")
        for scorer in BANDIT_SCORERS for window in SLIDING_WINDOWS_TO_PLOT
    ]
    if has_av:
        handles += [Line2D([], [], color=AMPLITUDE_ACCESS_COLOUR[q], linestyle="-", marker="D",
                            label=f"{SCORER_DISPLAY_NAMES['en']}, {AMPLITUDE_ACCESS_LABEL[q]}") for q in (True, False)]
    else:
        handles.append(Line2D([], [], color=NO_AV_EN_COLOUR, linestyle="-", marker="D",
                               label=SCORER_DISPLAY_NAMES["en"]))
    return handles


def _draw_bandit_and_en_round_series(ax, sub: pd.DataFrame, value_col: str, has_av: bool = True) -> None:
    _draw_bandit_round_series(ax, sub, value_col)
    _draw_en_round_series(ax, sub, value_col, has_av=has_av)


def _plot_bandit_round_metric(dshots: pd.DataFrame, value_col: str, y_label: str, title: str, stem: str,
                               draw_series, legend_handles: list, empty_msg: str, ref_cond: str) -> None:
    if dshots.empty:
        print(empty_msg)
        return
    geom_order = sorted(dshots["geometry"].unique(), key=lambda g: list(GEOMETRIES).index(g))
    rounds_vals = _filter_rounds(sorted(dshots["rounds_total"].unique()))
    fig, axes = plt.subplots(len(rounds_vals), len(geom_order), squeeze=False, sharex=True, sharey=True,
                              figsize=(4.2 * len(geom_order), 3.6 * len(rounds_vals)))
    for shelf_row, rounds in enumerate(rounds_vals):
        for shelf_col, geom in enumerate(geom_order):
            ax = axes[shelf_row][shelf_col]
            sub = dshots[(dshots["rounds_total"] == rounds) & (dshots["geometry"] == geom)]
            draw_series(ax, sub, value_col)
            total_states = sub["n_states"].iloc[0] if not sub.empty else None
            if total_states is not None:
                ax.axhline(total_states, color="grey", ls=":", lw=0.8)
            ax.set_title(f"{GEOMETRIES[geom]['label']} (N={total_states}), rounds={rounds}", fontsize=10)
            if shelf_row == len(rounds_vals) - 1:
                ax.set_xlabel("Round")
            if shelf_col == 0:
                ax.set_ylabel(y_label)
            _panel_label_at(ax, shelf_row * len(geom_order) + shelf_col)
    fig.legend(handles=legend_handles + [Line2D([], [], color="grey", ls=":", lw=0.8, label="total states")],
               loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8.5, frameon=False)
    ref_tag = REF_CONDITIONS[ref_cond]["title_tag"]
    fig.suptitle(f"{title} ({ref_tag}, shots={ZERO_SCORING_SHOTS:,})", y=1.02)
    _save_fig(fig, f"{stem}_{ref_cond}", len(dshots))


def plot_bandit_zero_scoring(df: pd.DataFrame, ref_cond: str) -> None:
    has_av = _has_amplitude_vision(ref_cond)
    _plot_bandit_round_metric(_bandit_round_dshots(df), "n_zero_score", "# zero-scoring states",
                               "N$_2$ EN-bandit scorers -- zero-scoring (blind) states per round",
                               f"bandit_zero_scoring_states_per_round_shots{ZERO_SCORING_SHOTS}",
                               functools.partial(_draw_bandit_and_en_round_series, has_av=has_av),
                               _bandit_round_legend_handles(has_av),
                               "No en_bandit round_history data found.",
                               ref_cond)


def plot_bandit_zero_new_dets(df: pd.DataFrame, ref_cond: str) -> None:
    has_av = _has_amplitude_vision(ref_cond)
    _plot_bandit_round_metric(_bandit_round_dshots(df), "n_zero_new_dets", "# states with 0 new determinants",
                               "N$_2$ EN-bandit scorers -- states revealing 0 new determinants per round",
                               f"bandit_zero_new_dets_per_round_shots{ZERO_SCORING_SHOTS}",
                               functools.partial(_draw_bandit_and_en_round_series, has_av=has_av),
                               _bandit_round_legend_handles(has_av),
                               "No en_bandit round_history data found.",
                               ref_cond)


if __name__ == "__main__":
    print("Solving exact FCI reference energies per geometry...")
    fci_energies = {}
    for geom, info in GEOMETRIES.items():
        fci_e, _ = load_and_solve_fci(str(info["fcidump"]), OCCS)
        fci_energies[geom] = fci_e


    energy_dfs = {}
    round_history_dfs = {}
    for ref_cond in REF_CONDITIONS:
        print(f"\n{'='*60}\n  Processing: {ref_cond}\n{'='*60}")
        energy_df = load_energy_df(ref_cond)
        energy_dfs[ref_cond] = energy_df
        plot_bandit_energy_error(energy_df, fci_energies, ref_cond)
        plot_bandit_energy_error_vs_dim(energy_df, fci_energies, ref_cond)
        if EXPORT_RAW_DATAFRAME:
            export_raw_dataframe(energy_df, ref_cond)

        round_history_df = load_round_history_df(ref_cond)
        round_history_dfs[ref_cond] = round_history_df
        plot_bandit_zero_scoring(round_history_df, ref_cond)
        plot_bandit_zero_new_dets(round_history_df, ref_cond)

    plot_energy_error(energy_dfs, fci_energies)
    plot_energy_error_vs_dim(energy_dfs, fci_energies)
    plot_zero_scoring(round_history_dfs)
    plot_zero_new_dets(round_history_dfs)
