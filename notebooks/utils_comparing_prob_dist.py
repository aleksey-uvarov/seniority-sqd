# Format FCI data in the same way as QSENSE and UCJ
from dataclasses import dataclass
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from typing import List, Dict, Tuple, Union
from pathlib import Path
import pyci
from typing import NewType
import sys, os as _os
sys.path.insert(0, _os.path.abspath(_os.path.join(_os.path.dirname(__file__), "..")))

# ============================================================================
# STYLE GUIDE BOILERPLATE — apply once at import time
# ============================================================================
import scienceplots  # noqa: F401

plt.style.use(["science", "no-latex"])
plt.rcParams.update({
    # ── Typography ──
    "font.family":          "serif",
    "font.size":            10,
    "axes.titlesize":       12,
    "axes.labelsize":       12,
    "xtick.labelsize":      10,
    "ytick.labelsize":      10,
    "legend.fontsize":      8.5,
    "figure.titlesize":     14,
    # ── Lines & markers ──
    "lines.linewidth":      1.2,
    "lines.markersize":     5,
    # ── Axes ──
    "axes.linewidth":       0.6,
    "axes.grid":            False,
    "axes.spines.top":      False,
    "axes.spines.right":    False,
    # ── Ticks ──
    "xtick.direction":      "in",
    "ytick.direction":      "in",
    "xtick.major.width":    0.6,
    "ytick.major.width":    0.6,
    "xtick.minor.visible":  True,
    "ytick.minor.visible":  True,
    "xtick.top":            False,
    "ytick.right":          False,
    "xtick.minor.top":      False,
    "ytick.minor.right":    False,
    # ── Save ──
    "savefig.dpi":          300,
    "savefig.bbox":         "tight",
    "savefig.pad_inches":   0.05,
    "figure.dpi":           150,
})

# ── Wong (2011) colorblind-safe palette ──
CB_BLUE   = "#0072B2"
CB_ORANGE = "#E69F00"
CB_GREEN  = "#009E73"
CB_VERMIL = "#D55E00"
CB_PURPLE = "#CC79A7"
CB_SKY    = "#56B4E9"
CB_YELLOW = "#F0E442"

# ── Semantic color mapping for this notebook ──
# FCI = black (reference), QSENSE = blue, UCJ = orange
COLOR_FCI    = "k"
COLOR_QSENSE = CB_BLUE
COLOR_UCJ    = CB_ORANGE

MARKER_FCI    = "o"
MARKER_QSENSE = "s"
MARKER_UCJ    = "D"

# ── Helpers ──

def _panel_label(ax, label, x=-0.12, y=1.06):
    ax.text(x, y, f"({label})", transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="top", ha="left")


def _save_figure(fig, stem, save_dir=None):
    """Save both PDF (vector) and PNG (raster) at 300 dpi."""
    if save_dir is None:
        return
    save_dir = Path(save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(save_dir / f"{stem}.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(save_dir / f"{stem}.png", dpi=300, bbox_inches="tight")


def _method_legend_kwargs():
    """Standard per-axis legend kwargs."""
    return dict(
        fontsize=8,
        frameon=True,
        framealpha=0.85,
        edgecolor="none",
        handlelength=1.5,
        borderpad=0.4,
        labelspacing=0.3,
    )


# ============================================================================
# DATA PROCESSING UTILITIES (unchanged logic, minor SWE cleanup)
# ============================================================================

def ab_bitstrings_to_spinorb(a_str, b_str, norb):
    """Convert (α_int, β_int) bitstrings back to full spin–orbital occupation vector."""
    occ_a = np.array([(a_str >> i) & 1 for i in range(norb)], dtype=int)
    occ_b = np.array([(b_str >> i) & 1 for i in range(norb)], dtype=int)
    sd = np.empty(2 * norb, dtype=int)
    sd[0::2] = occ_a
    sd[1::2] = occ_b
    return sd


slater_determinant_bitstring = NewType('slater_determinant_bitstring', np.ndarray)
slater_determinant_int = NewType('slater_determinant_int', int)
coefficient = NewType('coefficient', float)


def spinorb_to_ab_bitstrings(sd):
    """Convert full spin–orbital occupation vector to (α_int, β_int) bitstrings."""
    norb = len(sd) // 2
    occ_a = sd[0::2]
    occ_b = sd[1::2]
    mask = (1 << np.arange(norb, dtype=np.uint64))
    return int(mask @ occ_a), int(mask @ occ_b)


def format_fci_as_dataframe(wfn_fci, eigvecs, geometry_idx=0):
    """Format FCI wavefunction into same DataFrame structure as QSENSE/UCJ."""
    gs_vec = eigvecs[-1] if eigvecs.ndim == 2 else eigvecs
    probabilities = np.abs(gs_vec) ** 2

    all_dets = wfn_fci.to_occ_array()

    def occ_array_to_bitstring(occ_array):
        bitstring = 0
        for orb in occ_array:
            bitstring |= (1 << orb)
        return bitstring

    spin_up_list = [occ_array_to_bitstring(det[0]) for det in all_dets]
    spin_down_list = [occ_array_to_bitstring(det[1]) for det in all_dets]

    fci_df = pd.DataFrame({
        'spin-up': spin_up_list,
        'spin-down': spin_down_list,
        'probability': probabilities,
    })
    fci_df['both spins'] = fci_df['spin-up'] + fci_df['spin-down']

    print(f"\nFCI Geometry {geometry_idx} Statistics:")
    print(f"Total probability: {fci_df['probability'].sum():.10f}")
    print(f"Number of determinants: {len(fci_df)}")
    print(f"Max probability: {fci_df['probability'].max():.6e}")
    print(f"Number with prob > 1e-4: {(fci_df['probability'] > 1e-4).sum()}")

    return fci_df


# ============================================================================
# DATACLASSES
# ============================================================================

@dataclass
class Determinant:
    """Represents a single Slater determinant with its FCI probability."""
    config: Tuple[int, int]
    fci_probability: float

    def __eq__(self, other):
        if not isinstance(other, Determinant):
            return NotImplemented
        return self.config == other.config


@dataclass
class QSENSEState:
    """Represents a QSENSE state with its determinant distribution."""
    state_id: int
    determinants_pmf: Dict[Tuple[int, int], float]
    determinants_amplitudes: Dict[Tuple[int, int], float]
    overlap_with_important: List[Tuple[Determinant, float, float]]
    n_spin_orbitals: int
    csf_format: List[Union[List[slater_determinant_bitstring],
                           List[slater_determinant_int],
                           List[coefficient]]] = None

    def __post_init__(self):
        determinants = [
            ab_bitstrings_to_spinorb(su, sd, self.n_spin_orbitals)
            for su, sd in self.determinants_pmf.keys()
        ]
        coefficients = list(self.determinants_amplitudes.values())
        self.csf_format = [determinants, [], coefficients]

    def get_total_overlap(self) -> float:
        return sum(qp for _, qp, _ in self.overlap_with_important)

    def get_fci_overlap_mass(self) -> float:
        return sum(fp for _, _, fp in self.overlap_with_important)


# ============================================================================
# ANALYZER CLASSES
# ============================================================================

class FCIAnalyzer:
    """Main class for FCI analysis."""

    def __init__(self, fcidump_path: str, occs: Tuple[int, int] = (5, 5)):
        self.fcidump_path = fcidump_path
        self.occs = occs
        self.fci_ground_energy = None
        self.wfn_fci = None
        self.eigvecs = None
        self.df_fci = None
        self.important_determinants = []

    def load_and_solve_fci(self, num_eigenvalues: int = 1, tol: float = 1e-10):
        print(f"Loading FCIDUMP from: {self.fcidump_path}")
        hamiltonian = pyci.hamiltonian(self.fcidump_path)
        self.wfn_fci = pyci.fullci_wfn(hamiltonian.nbasis, *self.occs)
        self.wfn_fci.add_all_dets()

        print(f"System: {hamiltonian.nbasis} orbitals, {self.occs} electrons")
        print(f"Total determinants: {len(self.wfn_fci)}")
        print("Solving FCI...")

        op = pyci.sparse_op(hamiltonian, self.wfn_fci)
        eigvals, eigvecs = op.solve(n=num_eigenvalues, tol=tol)

        self.eigvals = eigvals
        self.fci_ground_energy = eigvals[-1]
        self.eigvecs = eigvecs

        for i, e in enumerate(eigvals):
            label = "GS" if i == len(eigvals) - 1 else f"S{len(eigvals) - 1 - i}"
            print(f"FCI Energy[{i}] ({label}): {e:.8f}")

        return eigvals, eigvecs

    def wavefunction_to_dataframe(self):
        print("Converting wavefunction to DataFrame...")
        self.df_fci = format_fci_as_dataframe(self.wfn_fci, self.eigvecs, geometry_idx=0)
        self.df_fci = self.df_fci.sort_values('probability', ascending=False).reset_index(drop=True)
        self.df_fci['cumulative_probability'] = self.df_fci['probability'].cumsum()
        return self.df_fci

    def extract_important_determinants(self, cutoff: float = 1e-4):
        print(f"\nExtracting determinants with probability > {cutoff}")
        important_mask = self.df_fci['probability'] > cutoff
        important_df = self.df_fci[important_mask].copy()

        self.important_determinants = [
            Determinant(config=(row['spin-up'], row['spin-down']),
                        fci_probability=row['probability'])
            for _, row in important_df.iterrows()
        ]

        total_prob = important_df['probability'].sum()
        print(f"Found {len(self.important_determinants)} important determinants")
        print(f"Total probability captured: {total_prob:.6f}")
        return self.important_determinants


class QSENSEAnalyzer:
    """Separate class for QSENSE state analysis."""

    def __init__(self):
        self.qsense_states: Dict[int, QSENSEState] = {}
        self.qsense_states_with_overlap: Dict[int, QSENSEState] = {}
        self.df_qsense = None

    def load_qsense_states(self, data_folder: Path, n_spin_orbitals: int,
                           important_determinants: List[Determinant] = None):
        print(f"\nLoading QSENSE states from {data_folder}")
        state_files = [f for f in data_folder.iterdir()
                       if "state" in f.name and "sds" in f.name]
        n_states = len(state_files)
        print(f"Number of states: {n_states}")

        all_qsense_dets = []

        for ucsf_file in state_files:
            state_id = int(ucsf_file.stem.replace("state_", "").replace("_sds", ""))
            pdf_file = data_folder / f"state_{state_id}_pdf.txt"
            amplitudes_file = data_folder / f"state_{state_id}_amplitudes.txt"

            sds = pd.read_csv(ucsf_file, sep=r'\s+', header=None,
                              names=["spin-up", "spin-down"])
            probabilities = np.loadtxt(pdf_file)
            amplitudes = np.loadtxt(amplitudes_file)

            det_distribution = {}
            for idx, row in sds.iterrows():
                config = (row['spin-up'], row['spin-down'])
                det_distribution[config] = probabilities[idx]
                all_qsense_dets.append({
                    'spin-up': row['spin-up'],
                    'spin-down': row['spin-down'],
                    'probability': probabilities[idx] / n_states,
                    'amplitude': amplitudes[idx],
                    'state_id': state_id,
                })

            overlaps = []
            if important_determinants is not None:
                important_configs = {det.config: det for det in important_determinants}
                for config, qsense_prob in det_distribution.items():
                    if config in important_configs:
                        fci_det = important_configs[config]
                        overlaps.append((fci_det, qsense_prob, fci_det.fci_probability))

            qsense_state = QSENSEState(
                state_id=state_id,
                determinants_pmf=det_distribution,
                determinants_amplitudes={
                    config: amplitudes[idx]
                    for idx, config in enumerate(det_distribution.keys())
                },
                overlap_with_important=overlaps,
                n_spin_orbitals=n_spin_orbitals,
            )
            self.qsense_states[state_id] = qsense_state

            if important_determinants is not None:
                print(f"  State {state_id}: {len(overlaps)} overlapping determinants, "
                      f"total overlap: {qsense_state.get_total_overlap():.4f}")

        self.df_qsense = pd.DataFrame(all_qsense_dets)
        self.df_qsense['both spins'] = (self.df_qsense['spin-up']
                                        + self.df_qsense['spin-down'])

        duplicates = self.df_qsense.duplicated(subset=['spin-up', 'spin-down'], keep=False)
        if duplicates.any():
            print(f"Warning: Found {duplicates.sum()} duplicate determinants across states")
        else:
            print("No duplicate determinants found")

        print(f"\nQSENSE DataFrame created with {len(self.df_qsense)} determinants")
        print(f"Total probability: {self.df_qsense['probability'].sum():.10f}")
        return self.qsense_states, self.df_qsense

    def compute_overlap_with_fci(self, important_determinants: List[Determinant]):
        print("\nComputing overlap with FCI important determinants...")
        important_configs = {det.config: det for det in important_determinants}
        overlapping_states = {}

        for state_id, state in self.qsense_states.items():
            overlaps = []
            for config, qsense_prob in state.determinants_pmf.items():
                if config in important_configs:
                    fci_det = important_configs[config]
                    overlaps.append((fci_det, qsense_prob, fci_det.fci_probability))

            state.overlap_with_important = overlaps
            if overlaps:
                overlapping_states[state_id] = state
                print(f"  State {state_id}: {len(overlaps)} overlapping determinants, "
                      f"total overlap: {state.get_total_overlap():.4f}")

        self.qsense_states_with_overlap = overlapping_states
        return overlapping_states


# ============================================================================
# VISUALIZATION FUNCTIONS  (refactored to thesis style guide)
# ============================================================================

def extract_molecule_info(fcidump_path):
    """Extract molecule name, stretch distance, and basis set from FCIDUMP filename."""
    filename = Path(fcidump_path).name
    parts = filename.split('_')

    if len(parts) >= 4 and parts[0].lower() in ['n2', 'h2', 'lih', 'h2o', 'co', 'nh3']:
        molecule = parts[0].upper()
        if len(parts) >= 3:
            stretch_str = f"{parts[1]}.{parts[2]}"
            basis_set = parts[3] if len(parts) > 3 else "unknown"
            try:
                stretch_float = float(stretch_str)
                return molecule, stretch_str, stretch_float, basis_set
            except ValueError:
                pass

    return filename, "unknown", None, "unknown"


def compare_probability_distributions(qsense_df, ucj_df, fci_df,
                                      threshold=1e-8, save_dir=None, suffix=""):
    """
    Two-row, three-column comparison of probability distributions.

    Row 1: sorted log-scale probability for each method.
    Row 2: cumulative probability for each method.
    """
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 5.0))

    # Filter and sort
    dfs = {}
    for name, df in [('QSENSE', qsense_df), ('UCJ', ucj_df), ('FCI', fci_df)]:
        filtered = df[df['probability'] > threshold].copy()
        dfs[name] = filtered.sort_values('probability', ascending=False).reset_index(drop=True)

    methods = [
        ('QSENSE', dfs['QSENSE'], COLOR_QSENSE, MARKER_QSENSE),
        ('UCJ',    dfs['UCJ'],    COLOR_UCJ,    MARKER_UCJ),
        ('FCI',    dfs['FCI'],    COLOR_FCI,    MARKER_FCI),
    ]

    # Row 1: log-scale probability
    for idx, (name, df, color, marker) in enumerate(methods):
        ax = axes[0, idx]
        _panel_label(ax, chr(ord('a') + idx))
        ax.plot(df['probability'].values, marker=marker, color=color,
                alpha=0.85, markersize=2, linewidth=1, label=name)
        ax.set_yscale('log')
        ax.set_xlabel("Determinant index (sorted)")
        ax.set_ylabel("Probability")
        # Move the title higher to avoid overlap with panel label
        ax.set_title(f"{name} ({len(df)} dets > {threshold:.0e})", y=1.18)

    # Row 2: cumulative probability
    for idx, (name, df, color, marker) in enumerate(methods):
        ax = axes[1, idx]
        _panel_label(ax, chr(ord('d') + idx))
        cumsum = np.cumsum(df['probability'].values)
        ax.plot(cumsum, color=color, linewidth=1.5)
        ax.axhline(y=0.95, color="grey", linestyle="--", linewidth=0.6, label="95 %")
        ax.axhline(y=0.99, color="grey", linestyle=":",  linewidth=0.6, label="99 %")
        ax.set_xlabel("Number of determinants")
        ax.set_ylabel("Cumulative probability")
        # Move the title higher to avoid overlap with panel label
        ax.set_title(f"{name} cumulative", y=1.18)
        ax.legend(**_method_legend_kwargs(), loc="lower right")

        # Annotation: N for 95 % and 99 %
        n_95 = int(np.argmax(cumsum >= 0.95)) + 1
        n_99 = int(np.argmax(cumsum >= 0.99)) + 1
        ax.text(0.1, 0.60, f"N(95 %) = {n_95}\nN(99 %) = {n_99}",
                transform=ax.transAxes, fontsize=8, va="center")

    fig.tight_layout()
    _save_figure(fig, f"pmfs_qsense_fci_ucj_{suffix}", save_dir)
    return fig


def compare_top_determinants(qsense_df, ucj_df, fci_df, n_top=20):
    """Compare the top N determinants across methods.  (No plotting — data only.)"""
    qsense_top = set(zip(qsense_df.nlargest(n_top, 'probability')['spin-up'],
                         qsense_df.nlargest(n_top, 'probability')['spin-down']))
    ucj_top = set(zip(ucj_df.nlargest(n_top, 'probability')['spin-up'],
                      ucj_df.nlargest(n_top, 'probability')['spin-down']))
    fci_top = set(zip(fci_df.nlargest(n_top, 'probability')['spin-up'],
                      fci_df.nlargest(n_top, 'probability')['spin-down']))

    all_dets = qsense_top | ucj_top | fci_top
    comparison_data = []
    for det in all_dets:
        comparison_data.append({
            'spin-up': det[0], 'spin-down': det[1],
            'in_QSENSE': det in qsense_top,
            'in_UCJ': det in ucj_top,
            'in_FCI': det in fci_top,
            'prob_QSENSE': qsense_df.loc[
                (qsense_df['spin-up'] == det[0]) & (qsense_df['spin-down'] == det[1]),
                'probability'].values[0] if det in qsense_top else 0,
            'prob_UCJ': ucj_df.loc[
                (ucj_df['spin-up'] == det[0]) & (ucj_df['spin-down'] == det[1]),
                'probability'].values[0] if det in ucj_top else 0,
            'prob_FCI': fci_df.loc[
                (fci_df['spin-up'] == det[0]) & (fci_df['spin-down'] == det[1]),
                'probability'].values[0] if det in fci_top else 0,
        })

    comparison_df = pd.DataFrame(comparison_data)

    print(f"\n=== Top {n_top} Determinant Overlap ===")
    print(f"QSENSE ∩ UCJ: {len(qsense_top & ucj_top)}")
    print(f"QSENSE ∩ FCI: {len(qsense_top & fci_top)}")
    print(f"UCJ ∩ FCI: {len(ucj_top & fci_top)}")
    print(f"All three: {len(qsense_top & ucj_top & fci_top)}")
    print(f"Total unique: {len(all_dets)}")
    return comparison_df


def plot_determinant_probabilities(comparison_df, save_dir=None):
    """Single-panel log-scale comparison of important determinant probabilities."""
    fig, ax = plt.subplots(figsize=(3.5, 3.0))
    x = np.arange(len(comparison_df))

    ax.plot(x, comparison_df['prob_FCI'].values,
            marker=MARKER_FCI, color=COLOR_FCI, alpha=0.85,
            markersize=4, linewidth=1.5, label="FCI")
    ax.plot(x, comparison_df['prob_QSENSE'].values,
            marker=MARKER_QSENSE, color=COLOR_QSENSE, alpha=0.85,
            markersize=3, linewidth=1.2, label="QSENSE")
    ax.plot(x, comparison_df['prob_UCJ'].values,
            marker=MARKER_UCJ, color=COLOR_UCJ, alpha=0.85,
            markersize=3, linewidth=1.2, label="UCJ")

    ax.set_yscale('log')
    ax.set_xlabel("Important FCI determinant index (sorted)")
    ax.set_ylabel("Probability")
    ax.legend(**_method_legend_kwargs(), loc="upper right")

    fig.tight_layout()
    _save_figure(fig, "det_probabilities", save_dir)
    return fig


def superimpose_probability_distributions(qsense_df, ucj_df, fci_df,
                                          epsilon=1e-4, epsilon_2=0.0,
                                          log_scale=True,
                                          methods_to_plot=None,
                                          save_dir=None,
                                          suffix=""):
    """
    Superimpose probability distributions from multiple ansätze.

    Single-panel figure; determinants sorted by FCI probability (descending).
    """
    if methods_to_plot is None:
        methods_to_plot = ['QSENSE', 'UCJ', 'FCI']

    # Ensure 'both spins' column
    for df in (qsense_df, ucj_df, fci_df):
        if 'both spins' not in df.columns:
            df['both spins'] = df['spin-up'] + df['spin-down']

    # Filter FCI to important determinants
    important_fci = (fci_df[fci_df['probability'] > epsilon]
                     .sort_values('probability', ascending=False)
                     .reset_index(drop=True))
    n_important = len(important_fci)
    total_prob_captured = important_fci['probability'].sum()

    qsense_prob_dict = dict(zip(qsense_df['both spins'], qsense_df['probability']))
    ucj_prob_dict    = dict(zip(ucj_df['both spins'],    ucj_df['probability']))

    comparison_data = []
    for _, row in important_fci.iterrows():
        bs = row['both spins']
        comparison_data.append({
            'both spins': bs,
            'prob_FCI':    row['probability'],
            'prob_QSENSE': qsense_prob_dict.get(bs, 0.0),
            'prob_UCJ':    ucj_prob_dict.get(bs, 0.0),
        })
    comparison_df = pd.DataFrame(comparison_data)

    # ── Plot ──
    fig, ax = plt.subplots(figsize=(5, 3.0))
    x = np.arange(n_important)

    style_cfg = {
        'FCI':    dict(color=COLOR_FCI,    marker=MARKER_FCI,    markersize=2, linewidth=1.2, alpha=0.85),
        'QSENSE': dict(color=COLOR_QSENSE, marker=MARKER_QSENSE, markersize=1.5, linewidth=0.9, alpha=0.85),
        'UCJ':    dict(color=COLOR_UCJ,    marker=MARKER_UCJ,    markersize=2, linewidth=1, alpha=0.85),
    }

    for method in methods_to_plot:
        col = f'prob_{method}'
        if col in comparison_df.columns:
            s = style_cfg[method]
            ax.plot(x, comparison_df[col].values, label=method, **s)

    if log_scale:
        ax.set_yscale('log')

    ax.set_xlabel("Important FCI determinant index (sorted)")
    ax.set_ylabel("Probability")
    #fig.suptitle(
    #    f"{n_important} FCI dets with prob > {epsilon:.0e} "
    #    f"({100 * total_prob_captured:.1f} % captured)"
    #)
    ax.legend(**_method_legend_kwargs(), loc="upper right", bbox_to_anchor=(1.25, 1.0))

    fig.tight_layout()
    _save_figure(fig, f"superimposed_pmfs_qsense_fci_ucj_eps{epsilon:.0e}_{suffix}", save_dir)
    return fig, comparison_df


# ── Half-determinant analysis (data only, unchanged logic) ──

def compute_half_determinant_cartesian_product_space(fci_df, epsilon=1e-4):
    """Compute the half-determinant Cartesian product space."""
    important_fci = fci_df[fci_df['probability'] > epsilon].copy()
    spin_up_configs  = set(important_fci['spin-up'].unique())
    spin_down_configs = set(important_fci['spin-down'].unique())
    original_dets = set(zip(important_fci['spin-up'], important_fci['spin-down']))
    cartesian_size = len(spin_up_configs) * len(spin_down_configs)

    result = {
        'spin_up_configs': spin_up_configs,
        'spin_down_configs': spin_down_configs,
        'cartesian_product_size': cartesian_size,
        'original_determinants': original_dets,
        'n_original': len(original_dets),
        'coverage_ratio': len(original_dets) / cartesian_size if cartesian_size > 0 else 0,
    }

    print(f"\n{'=' * 60}")
    print(f"HALF-DETERMINANT CARTESIAN PRODUCT SPACE (epsilon = {epsilon:.0e})")
    print(f"{'=' * 60}")
    print(f"Unique spin-up configurations:   {len(spin_up_configs)}")
    print(f"Unique spin-down configurations: {len(spin_down_configs)}")
    print(f"Cartesian product space size:    {cartesian_size}")
    print(f"Original FCI determinants:       {len(original_dets)}")
    print(f"Coverage ratio:                  {100 * result['coverage_ratio']:.2f} %")
    print(f"Sparsity (unused combinations):  {cartesian_size - len(original_dets)}")
    return result


def compare_cartesian_product_coverage(qsense_df, ucj_df, fci_df,
                                       epsilon=1e-4, epsilon_2=0.0):
    """Compare half-determinant Cartesian product space coverage."""
    fci_space = compute_half_determinant_cartesian_product_space(fci_df, epsilon)

    fci_spin_up  = fci_space['spin_up_configs']
    fci_spin_down = fci_space['spin_down_configs']
    fci_dets      = fci_space['original_determinants']

    qsense_filt = qsense_df[qsense_df['probability'] > epsilon_2]
    ucj_filt    = ucj_df[ucj_df['probability'] > epsilon_2]

    qsense_spin_up  = set(qsense_filt['spin-up'].unique())
    qsense_spin_down = set(qsense_filt['spin-down'].unique())
    qsense_dets      = set(zip(qsense_filt['spin-up'], qsense_filt['spin-down']))

    ucj_spin_up  = set(ucj_filt['spin-up'].unique())
    ucj_spin_down = set(ucj_filt['spin-down'].unique())
    ucj_dets      = set(zip(ucj_filt['spin-up'], ucj_filt['spin-down']))

    results = {
        'fci': {
            'n_spin_up': len(fci_spin_up),
            'n_spin_down': len(fci_spin_down),
            'cartesian_size': fci_space['cartesian_product_size'],
            'n_determinants': len(fci_dets),
        },
        'qsense': {
            'spin_up_coverage': len(fci_spin_up & qsense_spin_up) / len(fci_spin_up),
            'spin_down_coverage': len(fci_spin_down & qsense_spin_down) / len(fci_spin_down),
            'determinant_coverage': len(fci_dets & qsense_dets) / len(fci_dets),
            'missing_spin_up': fci_spin_up - qsense_spin_up,
            'missing_spin_down': fci_spin_down - qsense_spin_down,
            'missing_determinants': fci_dets - qsense_dets,
        },
        'ucj': {
            'spin_up_coverage': len(fci_spin_up & ucj_spin_up) / len(fci_spin_up),
            'spin_down_coverage': len(fci_spin_down & ucj_spin_down) / len(fci_spin_down),
            'determinant_coverage': len(fci_dets & ucj_dets) / len(fci_dets),
            'missing_spin_up': fci_spin_up - ucj_spin_up,
            'missing_spin_down': fci_spin_down - ucj_spin_down,
            'missing_determinants': fci_dets - ucj_dets,
        },
    }

    print(f"\n{'=' * 70}")
    print("CARTESIAN PRODUCT SPACE COVERAGE ANALYSIS")
    print(f"FCI threshold: epsilon = {epsilon:.0e}, "
          f"QSENSE/UCJ threshold: epsilon_2 = {epsilon_2:.0e}")
    print(f"{'=' * 70}")
    print(f"\nFCI defines the target space:")
    print(f"  {len(fci_spin_up)} spin-up x {len(fci_spin_down)} spin-down = "
          f"{fci_space['cartesian_product_size']} possible combinations")
    print(f"  Actual FCI determinants: {len(fci_dets)}")

    for method, data in [('QSENSE', results['qsense']), ('UCJ', results['ucj'])]:
        print(f"\n{method} coverage (using dets with prob > {epsilon_2:.0e}):")
        print(f"  Spin-up half-dets:   {100 * data['spin_up_coverage']:.1f} % "
              f"({len(fci_spin_up) - len(data['missing_spin_up'])}/{len(fci_spin_up)})")
        print(f"  Spin-down half-dets: {100 * data['spin_down_coverage']:.1f} % "
              f"({len(fci_spin_down) - len(data['missing_spin_down'])}/{len(fci_spin_down)})")
        print(f"  Full determinants:   {100 * data['determinant_coverage']:.1f} % "
              f"({len(fci_dets) - len(data['missing_determinants'])}/{len(fci_dets)})")

    return results


def plot_cartesian_product_coverage(qsense_df, ucj_df, fci_df,
                                    epsilon=1e-4, epsilon_2=0.0,
                                    save_dir=None, suffix=""):
    """Bar chart of half-determinant Cartesian product space coverage."""
    coverage_data = compare_cartesian_product_coverage(
        qsense_df, ucj_df, fci_df, epsilon, epsilon_2)

    fig, ax = plt.subplots(figsize=(3.5, 3.0))

    categories = ['Spin-up\nhalf-dets', 'Spin-down\nhalf-dets', 'Full\ndeterminants']
    qsense_cov = [coverage_data['qsense'][k] * 100
                   for k in ('spin_up_coverage', 'spin_down_coverage', 'determinant_coverage')]
    ucj_cov = [coverage_data['ucj'][k] * 100
               for k in ('spin_up_coverage', 'spin_down_coverage', 'determinant_coverage')]

    x = np.arange(len(categories))
    width = 0.32

    bars_q = ax.bar(x - width / 2, qsense_cov, width,
                    color=COLOR_QSENSE, alpha=0.85, label="QSENSE",
                    edgecolor=COLOR_QSENSE, linewidth=0.5)
    bars_u = ax.bar(x + width / 2, ucj_cov, width,
                    color=COLOR_UCJ, alpha=0.85, label="UCJ",
                    edgecolor=COLOR_UCJ, linewidth=0.5, hatch="//")

    ax.set_ylabel("Coverage (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(categories)
    ax.set_ylim(0, 110)
    ax.axhline(y=100, color="grey", linestyle="--", linewidth=0.6)
    legend = ax.legend(**_method_legend_kwargs(), bbox_to_anchor=(1.05, 1.0))

    title_eps = f"FCI $\\varepsilon = ${epsilon:.0e}"
    if epsilon_2 > 0:
        title_eps += f", $\\varepsilon_2 = ${epsilon_2:.0e}"

    # Place the title_eps annotation just below and aligned with the legend
    # The legend is at (1.05, 1.0) in axes coordinates, so place the text just below (e.g., y=0.93)
    ax.text(1.05, 0.93, title_eps, transform=ax.transAxes, fontsize=7,
            va="top", ha="right", alpha=0.85)
    #fig.suptitle(f"Half-determinant space coverage ({title_eps})")

    # Percentage labels
    for bar in list(bars_q) + list(bars_u):
        h = bar.get_height()
        ax.annotate(f'{h:.0f} %', xy=(bar.get_x() + bar.get_width() / 2, h),
                    xytext=(0, 2), textcoords="offset points",
                    ha='center', va='bottom', fontsize=7)

    fig.tight_layout()
    _save_figure(fig, f"cartesian_coverage_{suffix}", save_dir)
    return fig


def superimpose_marginal_distributions(qsense_df, ucj_df, fci_df,
                                       epsilon=1e-4, epsilon_2=0.0,
                                       log_scale=True, save_dir=None, suffix=""):
    """
    Two-panel figure: spin-up and spin-down marginal probability distributions.
    """

    def _compute_marginals(df, threshold=0.0):
        filtered = df[df['probability'] > threshold]
        up   = filtered.groupby('spin-up')['probability'].sum()
        down = filtered.groupby('spin-down')['probability'].sum()
        return up, down

    fci_up, fci_down         = _compute_marginals(fci_df, epsilon)
    qsense_up, qsense_down  = _compute_marginals(qsense_df, epsilon_2)
    ucj_up, ucj_down         = _compute_marginals(ucj_df, epsilon_2)

    fci_up_configs  = set(fci_up.index)
    fci_down_configs = set(fci_down.index)

    # Build comparison DataFrames
    def _build_comparison(fci_marg, qsense_marg, ucj_marg):
        rows = []
        for cfg in sorted(fci_marg.index, key=lambda c: fci_marg.get(c, 0), reverse=True):
            rows.append({
                'config': cfg,
                'prob_FCI':    fci_marg.get(cfg, 0.0),
                'prob_QSENSE': qsense_marg.get(cfg, 0.0),
                'prob_UCJ':    ucj_marg.get(cfg, 0.0),
            })
        return pd.DataFrame(rows)

    spin_up_comparison   = _build_comparison(fci_up, qsense_up, ucj_up)
    spin_down_comparison = _build_comparison(fci_down, qsense_down, ucj_down)

    # ── Figure ──
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.2))
    _panel_label(ax1, "a")
    _panel_label(ax2, "b")

    style_cfg = {
        'FCI':    dict(color=COLOR_FCI,    marker=MARKER_FCI,    markersize=4, linewidth=1.5, alpha=0.85),
        'QSENSE': dict(color=COLOR_QSENSE, marker=MARKER_QSENSE, markersize=3, linewidth=1.2, alpha=0.85),
        'UCJ':    dict(color=COLOR_UCJ,    marker=MARKER_UCJ,    markersize=3, linewidth=1.2, alpha=0.85),
    }

    for method in ['FCI', 'QSENSE', 'UCJ']:
        s = style_cfg[method]
        x_up = np.arange(len(spin_up_comparison))
        ax1.plot(x_up, spin_up_comparison[f'prob_{method}'].values,
                 label=method, **s)

        x_down = np.arange(len(spin_down_comparison))
        ax2.plot(x_down, spin_down_comparison[f'prob_{method}'].values,
                 label=method, **s)

    for ax, label, n_cfgs in [
        (ax1, "Spin-up config index (sorted)", len(fci_up_configs)),
        (ax2, "Spin-down config index (sorted)", len(fci_down_configs)),
    ]:
        if log_scale:
            ax.set_yscale('log')
        ax.set_xlabel(label)
        ax.set_ylabel("Marginal probability")
        ax.legend(**_method_legend_kwargs(), loc="upper right")

    # Coverage annotations
    n_up_q = (spin_up_comparison['prob_QSENSE'] > 0).sum()
    n_up_u = (spin_up_comparison['prob_UCJ'] > 0).sum()
    ax1.text(0.97, 0.97,
             f"QSENSE {n_up_q}/{len(fci_up_configs)}\nUCJ {n_up_u}/{len(fci_up_configs)}",
             transform=ax1.transAxes, fontsize=7, va="top", ha="right")

    n_dn_q = (spin_down_comparison['prob_QSENSE'] > 0).sum()
    n_dn_u = (spin_down_comparison['prob_UCJ'] > 0).sum()
    ax2.text(0.97, 0.97,
             f"QSENSE {n_dn_q}/{len(fci_down_configs)}\nUCJ {n_dn_u}/{len(fci_down_configs)}",
             transform=ax2.transAxes, fontsize=7, va="top", ha="right")

    title = f"Half-determinant marginal distributions (FCI $\\varepsilon = ${epsilon:.0e}"
    if epsilon_2 > 0:
        title += f", $\\varepsilon_2 = ${epsilon_2:.0e}"
    title += ")"
    fig.suptitle(title)
    fig.tight_layout()
    _save_figure(fig, f"marginal_distributions_{suffix}", save_dir)

    # Console summary
    print(f"\n{'=' * 70}")
    print("MARGINAL DISTRIBUTION ANALYSIS")
    print(f"FCI threshold: epsilon = {epsilon:.0e}, "
          f"QSENSE/UCJ threshold: epsilon_2 = {epsilon_2:.0e}")
    print(f"{'=' * 70}")
    print(f"\nSpin-Up Marginals ({len(fci_up_configs)} FCI configs):")
    print(f"  QSENSE coverage: {n_up_q}/{len(fci_up_configs)} "
          f"({100 * n_up_q / len(fci_up_configs):.1f} %)")
    print(f"  UCJ coverage:    {n_up_u}/{len(fci_up_configs)} "
          f"({100 * n_up_u / len(fci_up_configs):.1f} %)")

    covered_up = spin_up_comparison[spin_up_comparison['prob_QSENSE'] > 0]
    if len(covered_up) > 0:
        ratio_up = (covered_up['prob_QSENSE'] / covered_up['prob_FCI'].replace(0, np.nan)).mean()
        print(f"  Avg QSENSE/FCI ratio (covered): {ratio_up:.2f}x")

    print(f"\nSpin-Down Marginals ({len(fci_down_configs)} FCI configs):")
    print(f"  QSENSE coverage: {n_dn_q}/{len(fci_down_configs)} "
          f"({100 * n_dn_q / len(fci_down_configs):.1f} %)")
    print(f"  UCJ coverage:    {n_dn_u}/{len(fci_down_configs)} "
          f"({100 * n_dn_u / len(fci_down_configs):.1f} %)")

    covered_dn = spin_down_comparison[spin_down_comparison['prob_QSENSE'] > 0]
    if len(covered_dn) > 0:
        ratio_dn = (covered_dn['prob_QSENSE'] / covered_dn['prob_FCI'].replace(0, np.nan)).mean()
        print(f"  Avg QSENSE/FCI ratio (covered): {ratio_dn:.2f}x")

    return fig, spin_up_comparison, spin_down_comparison


def analyze_tail_amplification(qsense_df, ucj_df, fci_df, epsilon=1e-4, save_dir=None, suffix=""):
    """Analyze whether QSENSE/UCJ amplify the exponentially small FCI tail."""

    def _marginals(df):
        return (df.groupby('spin-up')['probability'].sum(),
                df.groupby('spin-down')['probability'].sum())

    important_fci = fci_df[fci_df['probability'] > epsilon]
    fci_up_imp, fci_down_imp = _marginals(important_fci)
    fci_up, fci_down         = _marginals(fci_df)
    qsense_up, qsense_down  = _marginals(qsense_df)
    ucj_up, ucj_down         = _marginals(ucj_df)

    def _ratios(target_marg, method_marg, fci_full_marg):
        ratios = []
        for cfg in target_marg.index:
            fp = fci_full_marg.get(cfg, 0)
            mp = method_marg.get(cfg, 0)
            if fp > 0 and mp > 0:
                ratios.append(mp / fp)
        return np.array(ratios)

    results = {}
    for spin, target, fci_full, q_marg, u_marg in [
        ('spin_up',   fci_up_imp,   fci_up,   qsense_up,   ucj_up),
        ('spin_down', fci_down_imp, fci_down, qsense_down, ucj_down),
    ]:
        results[spin] = {
            'qsense_ratios': _ratios(target, q_marg, fci_full),
            'ucj_ratios':    _ratios(target, u_marg, fci_full),
            'n_fci_configs': len(target),
        }

    print(f"\n{'=' * 70}")
    print(f"TAIL AMPLIFICATION ANALYSIS (epsilon = {epsilon:.0e})")
    print(f"{'=' * 70}")
    print("Ratio > 1 means the ansatz gives MORE weight to that half-det than FCI")

    for spin, data in results.items():
        print(f"\n{spin.replace('_', '-').title()} half-determinants:")
        print(f"  FCI configs: {data['n_fci_configs']}")
        for tag, arr in [("QSENSE", data['qsense_ratios']), ("UCJ", data['ucj_ratios'])]:
            if len(arr) > 0:
                print(f"  {tag:7s} - mean: {arr.mean():.2f}, "
                      f"median: {np.median(arr):.2f}, max: {arr.max():.2f}")
                print(f"           configs with ratio > 1: {(arr > 1).sum()}")

    return results


# ============================================================================
# PROPOSED EXTENSIONS — epsilon parameter-space sweeps
# ============================================================================

def analyze_coverage_vs_epsilon(qsense_df, ucj_df, fci_df,
                                epsilon_values, epsilon_2=1e-6):
    """Sweep FCI threshold and record coverage metrics.

    Parameters
    ----------
    qsense_df, ucj_df, fci_df : pd.DataFrame
        Probability DataFrames for each method.
    epsilon_values : list[float]
        FCI probability thresholds to sweep.
    epsilon_2 : float
        Fixed ansatz-side threshold forwarded to
        :func:`compare_cartesian_product_coverage`.

    Returns
    -------
    dict  with keys ``epsilon``, ``qsense_spin_up``, … ready for plotting.
    """
    results = {
        'epsilon': epsilon_values,
        'qsense_spin_up': [], 'qsense_spin_down': [], 'qsense_determinants': [],
        'ucj_spin_up': [],    'ucj_spin_down': [],    'ucj_determinants': [],
        'fci_determinants': [], 'total_probability': [],
    }
    for eps in epsilon_values:
        cov = compare_cartesian_product_coverage(
            qsense_df, ucj_df, fci_df, epsilon=eps, epsilon_2=epsilon_2)

        results['qsense_spin_up'].append(cov['qsense']['spin_up_coverage'] * 100)
        results['qsense_spin_down'].append(cov['qsense']['spin_down_coverage'] * 100)
        results['qsense_determinants'].append(cov['qsense']['determinant_coverage'] * 100)
        results['ucj_spin_up'].append(cov['ucj']['spin_up_coverage'] * 100)
        results['ucj_spin_down'].append(cov['ucj']['spin_down_coverage'] * 100)
        results['ucj_determinants'].append(cov['ucj']['determinant_coverage'] * 100)

        fci_imp = fci_df[fci_df['probability'] > eps]
        results['fci_determinants'].append(len(fci_imp))
        results['total_probability'].append(fci_imp['probability'].sum() * 100)
    return results


def plot_coverage_vs_epsilon(coverage_results, label,
                             save_dir=None, suffix=""):
    """Four-panel figure summarising a coverage-vs-ε sweep.

    Parameters
    ----------
    coverage_results : dict
        Output of :func:`analyze_coverage_vs_epsilon`.
    label : str
        System label (e.g. ``"1.10"``).
    """
    from matplotlib.colors import TwoSlopeNorm  # local import for safety

    cr = coverage_results
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(7.0, 5.5))
    _panel_label(ax1, "a"); _panel_label(ax2, "b")
    _panel_label(ax3, "c"); _panel_label(ax4, "d")

    eps = cr['epsilon']

    # (a) Coverage percentages
    ax1.semilogx(eps, cr['qsense_spin_up'],
                 color=COLOR_QSENSE, linestyle="-", marker="o", markersize=4,
                 label="QSENSE spin-up")
    ax1.semilogx(eps, cr['qsense_spin_down'],
                 color=COLOR_QSENSE, linestyle="--", marker="s", markersize=4,
                 label="QSENSE spin-down")
    ax1.semilogx(eps, cr['qsense_determinants'],
                 color=COLOR_QSENSE, linestyle=":", marker="D", markersize=4,
                 label="QSENSE full dets")
    ax1.semilogx(eps, cr['ucj_spin_up'],
                 color=COLOR_UCJ, linestyle="-", marker="o", markersize=4,
                 label="UCJ spin-up")
    ax1.semilogx(eps, cr['ucj_spin_down'],
                 color=COLOR_UCJ, linestyle="--", marker="s", markersize=4,
                 label="UCJ spin-down")
    ax1.semilogx(eps, cr['ucj_determinants'],
                 color=COLOR_UCJ, linestyle=":", marker="D", markersize=4,
                 label="UCJ full dets")
    ax1.set_xlabel(r"FCI threshold ($\varepsilon$)")
    ax1.set_ylabel("Coverage (%)")
    ax1.legend(**_method_legend_kwargs(), loc="lower left", ncol=2)

    # (b) FCI determinant count
    ax2.loglog(eps, cr['fci_determinants'],
               color=COLOR_FCI, marker=MARKER_FCI, markersize=4, linewidth=1.2,
               label="FCI dets")
    ax2.set_xlabel(r"FCI threshold ($\varepsilon$)")
    ax2.set_ylabel("Number of determinants")
    ax2.legend(**_method_legend_kwargs(), loc="upper right")

    # (c) Probability captured
    ax3.semilogx(eps, cr['total_probability'],
                 color=CB_PURPLE, marker="o", linewidth=1.2,
                 label="Total probability")
    ax3.set_xlabel(r"FCI threshold ($\varepsilon$)")
    ax3.set_ylabel("Probability captured (%)")
    ax3.legend(**_method_legend_kwargs(), loc="lower left")

    # (d) Coverage efficiency
    eff_q = np.array(cr['qsense_determinants']) / np.array(cr['fci_determinants'])
    eff_u = np.array(cr['ucj_determinants']) / np.array(cr['fci_determinants'])
    ax4.semilogx(eps, eff_q,
                 color=COLOR_QSENSE, marker=MARKER_QSENSE, markersize=4,
                 linewidth=1.2, label="QSENSE")
    ax4.semilogx(eps, eff_u,
                 color=COLOR_UCJ, marker=MARKER_UCJ, markersize=4,
                 linewidth=1.2, linestyle="--", label="UCJ")
    ax4.set_xlabel(r"FCI threshold ($\varepsilon$)")
    ax4.set_ylabel("Coverage per FCI determinant")
    ax4.legend(**_method_legend_kwargs(), loc="upper right")

    fig.suptitle(f"Coverage vs FCI threshold — r = {label}")
    fig.tight_layout()
    _save_figure(fig, f"coverage_vs_epsilon_{suffix}", save_dir)

    print(f"[r = {label}] Key observations:")
    print(f"  eps=1e-4: QSENSE covers {cr['qsense_determinants'][2]:.1f} %")
    print(f"  eps=1e-8: QSENSE covers {cr['qsense_determinants'][-1]:.1f} %")
    print(f"  FCI det count range: "
          f"{min(cr['fci_determinants'])} – {max(cr['fci_determinants'])}")
    return fig


# ── Two-parameter grid search ──────────────────────────────────────────────

def grid_search_coverage(qsense_df, ucj_df, fci_df,
                         epsilon_values, epsilon_2_values):
    """Grid search over (ε, ε₂) parameter space.

    Returns
    -------
    dict  with 2-D arrays ``qsense_coverage``, ``ucj_coverage`` and 1-D
    ``fci_size``.
    """
    n_eps  = len(epsilon_values)
    n_eps2 = len(epsilon_2_values)
    results = {
        'epsilon': epsilon_values,
        'epsilon_2': epsilon_2_values,
        'qsense_coverage': np.zeros((n_eps, n_eps2)),
        'ucj_coverage':    np.zeros((n_eps, n_eps2)),
        'fci_size':        np.zeros(n_eps),
    }
    for i, ep in enumerate(epsilon_values):
        results['fci_size'][i] = len(fci_df[fci_df['probability'] > ep])
        for j, ep2 in enumerate(epsilon_2_values):
            cov = compare_cartesian_product_coverage(
                qsense_df, ucj_df, fci_df, epsilon=ep, epsilon_2=ep2)
            results['qsense_coverage'][i, j] = cov['qsense']['determinant_coverage'] * 100
            results['ucj_coverage'][i, j]    = cov['ucj']['determinant_coverage'] * 100
    return results


def plot_grid_search_coverage(grid_results, label,
                              epsilon_grid, epsilon_2_grid,
                              save_dir=None, suffix=""):
    """Three-panel heatmap of the 2-D threshold sweep."""
    from matplotlib.colors import TwoSlopeNorm

    gr = grid_results
    eps_labels  = [f"1e{int(np.log10(e))}" for e in epsilon_grid]
    eps2_labels = ["0"] + [f"1e{int(np.log10(e))}" for e in epsilon_2_grid[1:]]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.0, 2.6))
    _panel_label(ax1, "a"); _panel_label(ax2, "b"); _panel_label(ax3, "c")

    # (a) QSENSE
    im1 = ax1.imshow(gr['qsense_coverage'], cmap="Blues",
                     aspect="auto", vmin=0, vmax=100, origin="lower")
    ax1.set_title("QSENSE det. coverage (%)")

    # (b) UCJ
    im2 = ax2.imshow(gr['ucj_coverage'], cmap="Oranges",
                     aspect="auto", vmin=0, vmax=100, origin="lower")
    ax2.set_title("UCJ det. coverage (%)")

    # (c) Difference
    diff = gr['qsense_coverage'] - gr['ucj_coverage']
    d_max = max(abs(diff.min()), abs(diff.max()), 1)
    norm = TwoSlopeNorm(vmin=-d_max, vcenter=0, vmax=d_max)
    im3 = ax3.imshow(diff, cmap="RdBu_r", aspect="auto",
                     norm=norm, origin="lower")
    ax3.set_title(r"QSENSE$-$UCJ (%)")

    for ax, im in [(ax1, im1), (ax2, im2), (ax3, im3)]:
        ax.set_xlabel(r"$\varepsilon_2$")
        ax.set_ylabel(r"$\varepsilon$ (FCI)")
        ax.set_xticks(range(len(epsilon_2_grid)))
        ax.set_xticklabels(eps2_labels, rotation=45)
        ax.set_yticks(range(len(epsilon_grid)))
        ax.set_yticklabels(eps_labels)
        fig.colorbar(im, ax=ax, shrink=0.75, pad=0.03)

    # Text annotations
    for i in range(len(epsilon_grid)):
        for j in range(len(epsilon_2_grid)):
            for ax, arr, thresh in [
                (ax1, gr['qsense_coverage'], 50),
                (ax2, gr['ucj_coverage'], 50),
                (ax3, diff, 15),
            ]:
                val = arr[i, j]
                if ax is ax3:
                    clr = "w" if abs(val) > thresh else "k"
                else:
                    clr = "w" if val < thresh else "k"
                ax.text(j, i, f"{val:.0f}", ha="center", va="center",
                        color=clr, fontsize=7)

    fig.suptitle(f"2-D threshold sweep — r = {label}")
    fig.tight_layout()
    _save_figure(fig, f"grid_search_coverage_{suffix}", save_dir)

    best_q = np.unravel_index(np.argmax(gr['qsense_coverage']),
                               gr['qsense_coverage'].shape)
    best_u = np.unravel_index(np.argmax(gr['ucj_coverage']),
                               gr['ucj_coverage'].shape)
    print(f"[r = {label}]")
    print(f"  Best QSENSE: {np.max(gr['qsense_coverage']):.1f} % "
          f"at eps={epsilon_grid[best_q[0]]:.0e}, eps2={epsilon_2_grid[best_q[1]]:.0e}")
    print(f"  Best UCJ:    {np.max(gr['ucj_coverage']):.1f} % "
          f"at eps={epsilon_grid[best_u[0]]:.0e}, eps2={epsilon_2_grid[best_u[1]]:.0e}")
    print(f"  Largest QSENSE advantage: {np.max(diff):.1f} %")
    print(f"  Largest UCJ advantage:    {-np.min(diff):.1f} %")
    return fig


# ── Tail behaviour across thresholds ──────────────────────────────────────

def analyze_tail_behavior_across_thresholds(qsense_df, ucj_df, fci_df,
                                            epsilon_values):
    """Characterise how methods handle rare determinants across regimes.

    For each ε the *tail* is defined as FCI determinants with probability
    in $[\\varepsilon/100,\\, \\varepsilon]$.
    """
    qsense_dict = dict(zip(qsense_df['both spins'], qsense_df['probability']))
    ucj_dict    = dict(zip(ucj_df['both spins'],    ucj_df['probability']))

    results = {
        'epsilon': epsilon_values,
        'tail_regimes': [],
        'qsense_tail_coverage': [], 'ucj_tail_coverage': [],
        'tail_amplification_qsense': [], 'tail_amplification_ucj': [],
    }
    for ep in epsilon_values:
        fci_high = fci_df[fci_df['probability'] > ep * 10]
        fci_mid  = fci_df[(fci_df['probability'] <= ep * 10)
                          & (fci_df['probability'] > ep)]
        fci_tail = fci_df[(fci_df['probability'] <= ep)
                          & (fci_df['probability'] > ep / 100)]

        if len(fci_tail) > 0:
            q_found = sum(1 for d in fci_tail['both spins'] if qsense_dict.get(d, 0) > 0)
            u_found = sum(1 for d in fci_tail['both spins'] if ucj_dict.get(d, 0) > 0)
            tc_q = q_found / len(fci_tail) * 100
            tc_u = u_found / len(fci_tail) * 100
        else:
            tc_q = tc_u = 0

        ratios_q, ratios_u = [], []
        for _, row in fci_tail.iterrows():
            det, fp = row['both spins'], row['probability']
            qp = qsense_dict.get(det, 0)
            up = ucj_dict.get(det, 0)
            if qp > 0:
                ratios_q.append(qp / fp)
            if up > 0:
                ratios_u.append(up / fp)

        results['tail_regimes'].append({
            'high': len(fci_high), 'mid': len(fci_mid), 'tail': len(fci_tail)})
        results['qsense_tail_coverage'].append(tc_q)
        results['ucj_tail_coverage'].append(tc_u)
        results['tail_amplification_qsense'].append(
            np.mean(ratios_q) if ratios_q else 0)
        results['tail_amplification_ucj'].append(
            np.mean(ratios_u) if ratios_u else 0)
    return results


def plot_tail_behavior(tail_results, label,
                       save_dir=None, suffix=""):
    """Four-panel tail-behaviour figure."""
    tr = tail_results
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(7.0, 5.5))
    _panel_label(ax1, "a"); _panel_label(ax2, "b")
    _panel_label(ax3, "c"); _panel_label(ax4, "d")

    eps_arr = tr['epsilon']

    # (a) Tail coverage
    ax1.semilogx(eps_arr, tr['qsense_tail_coverage'],
                 color=COLOR_QSENSE, marker=MARKER_QSENSE, linewidth=1.2,
                 markersize=5, label="QSENSE")
    ax1.semilogx(eps_arr, tr['ucj_tail_coverage'],
                 color=COLOR_UCJ, marker=MARKER_UCJ, linewidth=1.2,
                 markersize=5, linestyle="--", label="UCJ")
    ax1.set_xlabel(r"FCI threshold ($\varepsilon$)")
    ax1.set_ylabel("Tail coverage (%)")
    ax1.set_title(r"Coverage of FCI tail ($p \in [\varepsilon/100,\,\varepsilon]$)")
    ax1.legend(**_method_legend_kwargs(), loc="upper right")

    # (b) Tail amplification
    ax2.semilogx(eps_arr, tr['tail_amplification_qsense'],
                 color=COLOR_QSENSE, marker=MARKER_QSENSE, linewidth=1.2,
                 markersize=5, label="QSENSE")
    ax2.semilogx(eps_arr, tr['tail_amplification_ucj'],
                 color=COLOR_UCJ, marker=MARKER_UCJ, linewidth=1.2,
                 markersize=5, linestyle="--", label="UCJ")
    ax2.set_xlabel(r"FCI threshold ($\varepsilon$)")
    ax2.set_ylabel("Avg amplification factor")
    ax2.set_title("Tail state amplification (method / FCI)")
    ax2.legend(**_method_legend_kwargs(), loc="upper right")

    # (c) Regime sizes
    regime_data = np.array([[r['high'], r['mid'], r['tail']]
                             for r in tr['tail_regimes']])
    ax3.loglog(eps_arr, regime_data[:, 0],
               color=CB_VERMIL, marker="o", markersize=4, linewidth=1.2,
               label=r"High ($>10\varepsilon$)")
    ax3.loglog(eps_arr, regime_data[:, 1],
               color=CB_ORANGE, marker="s", markersize=4, linewidth=1.2,
               linestyle="--", label=r"Mid ($\varepsilon$–$10\varepsilon$)")
    ax3.loglog(eps_arr, regime_data[:, 2],
               color=CB_PURPLE, marker="D", markersize=4, linewidth=1.2,
               linestyle=":", label=r"Tail ($\varepsilon/100$–$\varepsilon$)")
    ax3.set_xlabel(r"FCI threshold ($\varepsilon$)")
    ax3.set_ylabel("Number of determinants")
    ax3.set_title("FCI probability regime sizes")
    ax3.legend(**_method_legend_kwargs(), loc="lower left")

    # (d) Coverage vs amplification scatter
    for i, ep in enumerate(eps_arr):
        ax4.scatter(tr['qsense_tail_coverage'][i],
                    tr['tail_amplification_qsense'][i],
                    color=COLOR_QSENSE, s=35, alpha=0.85,
                    marker=MARKER_QSENSE,
                    edgecolors="k", linewidths=0.3, zorder=3,
                    label="QSENSE" if i == 0 else "")
        ax4.scatter(tr['ucj_tail_coverage'][i],
                    tr['tail_amplification_ucj'][i],
                    color=COLOR_UCJ, s=35, alpha=0.85,
                    marker=MARKER_UCJ,
                    edgecolors="k", linewidths=0.3, zorder=3,
                    label="UCJ" if i == 0 else "")
        if tr['qsense_tail_coverage'][i] > 0:
            ax4.annotate(f"{ep:.0e}",
                         (tr['qsense_tail_coverage'][i],
                          tr['tail_amplification_qsense'][i]),
                         xytext=(4, 4), textcoords="offset points", fontsize=7)

    ax4.set_xlabel("Tail coverage (%)")
    ax4.set_ylabel("Avg amplification factor")
    ax4.set_title("Coverage vs amplification")
    ax4.legend(**_method_legend_kwargs(), loc="upper left")

    fig.suptitle(f"Tail behaviour — r = {label}")
    fig.tight_layout()
    _save_figure(fig, f"tail_behaviour_{suffix}", save_dir)

    print(f"[r = {label}] Tail insights:")
    for i, ep in enumerate(eps_arr):
        parts = []
        if tr['qsense_tail_coverage'][i] > 0:
            parts.append(f"QSENSE {tr['qsense_tail_coverage'][i]:.1f} % "
                         f"({tr['tail_amplification_qsense'][i]:.1f}x)")
        if tr['ucj_tail_coverage'][i] > 0:
            parts.append(f"UCJ {tr['ucj_tail_coverage'][i]:.1f} % "
                         f"({tr['tail_amplification_ucj'][i]:.1f}x)")
        if parts:
            print(f"  eps={ep:.0e}: {', '.join(parts)}")
    return fig