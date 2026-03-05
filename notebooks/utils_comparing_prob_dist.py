# Format FCI data in the same way as QSENSE and UCJ
from dataclasses import dataclass
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from typing import List, Dict, Tuple, Union
from pathlib import Path
import pyci
from typing import NewType
import sys, os as _os
sys.path.insert(0, _os.path.abspath(_os.path.join(_os.path.dirname(__file__), "..")))


def ab_bitstrings_to_spinorb(a_str, b_str, norb):
    """Convert (α_int, β_int) bitstrings back to full spin–orbital occupation vector."""
    occ_a = np.array([(a_str >> i) & 1 for i in range(norb)], dtype=int)
    occ_b = np.array([(b_str >> i) & 1 for i in range(norb)], dtype=int)
    sd = np.empty(2 * norb, dtype=int)
    sd[0::2] = occ_a
    sd[1::2] = occ_b
    return sd


# Type Aliases for clarity
slater_determinant_bitstring = NewType('slater_determinant_bitstring', np.ndarray)
slater_determinant_int = NewType('slater_determinant_int', int)
coefficient = NewType('coefficient', float)


def spinorb_to_ab_bitstrings(sd):
    """Convert full spin–orbital occupation vector (len=2*norb)
    to (α_int, β_int) bitstrings for PySCF FCI."""
    norb = len(sd) // 2
    occ_a = sd[0::2]  # even indices → alpha orbitals
    occ_b = sd[1::2]  # odd indices  → beta orbitals
    # Convert to bitstrings (LSB = orbital 0)
    mask = (1 << np.arange(norb, dtype=np.uint64)) # np arrange creates [0, 1, 2, ..., norb-1], and 1<< does bitshift, so we get [1, 2, 4, 8, ..., 2**(norb-1)]
    return int(mask @ occ_a), int(mask @ occ_b)


def format_fci_as_dataframe(wfn_fci, eigvecs, geometry_idx=0):
    """
    Format FCI wavefunction into same DataFrame structure as QSENSE/UCJ
    
    Args:
        wfn_fci: pyci wavefunction object
        eigvecs: eigenvector coefficients from FCI solve
        geometry_idx: which geometry this is (for labeling)
    
    Returns:
        DataFrame with columns: spin-up, spin-down, probability, both spins
    """
    # Get probabilities — use only the ground state eigenvector.
    # PyCI's op.solve(n=k) returns eigvecs with shape (k, n_dets) in DESCENDING
    # energy order, so the ground state is the LAST row (index -1).
    # When n=1 the result is 1-D.
    gs_vec = eigvecs[-1] if eigvecs.ndim == 2 else eigvecs
    probabilities = np.abs(gs_vec) ** 2
    
    # Get all determinants as occupation arrays
    # Shape: (n_determinants, 2) where each row is [alpha_occ, beta_occ]
    all_dets = wfn_fci.to_occ_array()
    
    # Convert occupation arrays to bitstring integers
    # PyCI stores occupations as arrays of occupied orbital indices
    # We need to convert to bitstring format matching QSENSE/UCJ
    def occ_array_to_bitstring(occ_array):
        """Convert occupation array (list of occupied orbitals) to bitstring integer"""
        bitstring = 0
        for orb in occ_array:
            bitstring |= (1 << orb)
        return bitstring
    
    spin_up_list = []
    spin_down_list = []
    
    for det in all_dets:
        spin_up_list.append(occ_array_to_bitstring(det[0]))
        spin_down_list.append(occ_array_to_bitstring(det[1]))
    
    # Create DataFrame
    fci_df = pd.DataFrame({
        'spin-up': spin_up_list,
        'spin-down': spin_down_list,
        'probability': probabilities
    })
    
    # Add combined spin column for easier visualization
    fci_df['both spins'] = fci_df['spin-up'] + fci_df['spin-down']
    
    print(f"\nFCI Geometry {geometry_idx} Statistics:")
    print(f"Total probability: {fci_df['probability'].sum():.10f}")
    print(f"Number of determinants: {len(fci_df)}")
    print(f"Max probability: {fci_df['probability'].max():.6e}")
    print(f"Number with prob > 1e-4: {(fci_df['probability'] > 1e-4).sum()}")
    
    return fci_df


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
    determinants_pmf: Dict[Tuple[int, int], float]  # (spin-up, spin-down) -> probability
    determinants_amplitudes: Dict[Tuple[int, int], float]  # (spin-up, spin-down) -> amplitude
    overlap_with_important: List[Tuple[Determinant, float, float]]  # (det, qsense_prob, fci_prob)
    n_spin_orbitals: int
    csf_format: List[Union[List[slater_determinant_bitstring], List[slater_determinant_int], List[coefficient]]] = None  # To be filled in __post_init__

    def __post_init__(self):
        """
        Converts the determinant distribution to the list-based format expected by Helm_between_CSFs
        and stores it in the `csf_format` attribute.
        """
    
        determinants = [ab_bitstrings_to_spinorb(spin_up_int, spin_down_int, self.n_spin_orbitals) for spin_up_int, spin_down_int in self.determinants_pmf.keys()]
        coefficients = [amplitude for amplitude in self.determinants_amplitudes.values()]
        
        # The original implementation of Helm_between_CSFs seems to use CSF[0] and CSF[2],
        # so we will create a list with an empty list for the indices (CSF[1]).
        self.csf_format = [determinants, [], coefficients]
    
    def get_total_overlap(self) -> float:
        """Calculate total probability mass in important FCI determinants (QSENSE probs)."""
        return sum(qsense_prob for _, qsense_prob, _ in self.overlap_with_important)
    
    def get_fci_overlap_mass(self) -> float:
        """Total FCI probability mass for overlapped determinants."""
        return sum(fci_prob for _, _, fci_prob in self.overlap_with_important)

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
    
    def load_and_solve_fci(self, num_eigenvalues: int = 1, tol: float = 1e-10) -> Tuple[float, np.ndarray]:
        """Load FCIDUMP and solve FCI problem using PyCI."""
        print(f"Loading FCIDUMP from: {self.fcidump_path}")
        
        # Use PyCI to solve FCI
        hamiltonian = pyci.hamiltonian(self.fcidump_path)
        self.wfn_fci = pyci.fullci_wfn(hamiltonian.nbasis, *self.occs)
        self.wfn_fci.add_all_dets()
        
        print(f"System: {hamiltonian.nbasis} orbitals, {self.occs} electrons")
        print(f"Total determinants: {len(self.wfn_fci)}")
        print("Solving FCI...")
        
        op = pyci.sparse_op(hamiltonian, self.wfn_fci)
        eigvals, eigvecs = op.solve(n=num_eigenvalues, tol=tol)
        
        # PyCI returns eigenvalues in DESCENDING order (most negative = ground state last).
        self.eigvals = eigvals          # all requested eigenvalues, descending order
        self.fci_ground_energy = eigvals[-1]   # ground state is last (most negative)
        self.eigvecs = eigvecs          # shape (num_eigenvalues, n_dets), same order
        
        for i, e in enumerate(eigvals):
            label = "GS" if i == len(eigvals) - 1 else f"S{len(eigvals) - 1 - i}"
            print(f"FCI Energy[{i}] ({label}): {e:.8f}")
        
        return eigvals, eigvecs
    
    def wavefunction_to_dataframe(self):
        """Convert FCI wavefunction to DataFrame using existing utility."""
        print("Converting wavefunction to DataFrame...")
        
        # Use the existing utility function
        self.df_fci = format_fci_as_dataframe(self.wfn_fci, self.eigvecs, geometry_idx=0)
        
        # Sort by probability
        self.df_fci = self.df_fci.sort_values('probability', ascending=False).reset_index(drop=True)
        self.df_fci['cumulative_probability'] = self.df_fci['probability'].cumsum()
        
        return self.df_fci
    
    def extract_important_determinants(self, cutoff: float = 1e-4):
        """Extract determinants with probability above cutoff."""
        print(f"\nExtracting determinants with probability > {cutoff}")
        
        important_mask = self.df_fci['probability'] > cutoff
        important_df = self.df_fci[important_mask].copy()
        
        # Create Determinant objects
        self.important_determinants = []
        for idx, row in important_df.iterrows():
            det = Determinant(
                config=(row['spin-up'], row['spin-down']),
                fci_probability=row['probability']
            )
            self.important_determinants.append(det)
        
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
    
    def load_qsense_states(self, data_folder: Path, n_spin_orbitals: int, important_determinants: List[Determinant] = None):
        """Load QSENSE states from output folder."""
        print(f"\nLoading QSENSE states from {data_folder}")
        
        state_files = [f for f in data_folder.iterdir() if "state" in f.name and "sds" in f.name]
        n_states = len(state_files)
        print(f"Number of states: {n_states}")
        
        all_qsense_dets = []
        
        for ucsf_file in state_files:
            state_id = int(ucsf_file.stem.replace("state_", "").replace("_sds", ""))
            pdf_file = data_folder / f"state_{state_id}_pdf.txt"
            amplitudes_file = data_folder / f"state_{state_id}_amplitudes.txt"
            
            # Read determinants and probabilities and amplitudes
            sds = pd.read_csv(ucsf_file, sep=r'\s+', header=None, names=["spin-up", "spin-down"])
            probabilities = np.loadtxt(pdf_file)
            amplitudes = np.loadtxt(amplitudes_file)
            
            # Create determinant distribution for this state.
            # det_distribution stores the within-sector PMF P_α(d), i.e. the raw per-sector
            # probabilities (summing to 1 per sector). These are used directly in the
            # partition-sampling optimisation where allocation weights π_α are applied separately.
            # The combined mixture DataFrame uses prob_mixture = P_α(d) / n_states, assuming
            # all states are equally weighted; adjust if a non-uniform prior over sectors is used.
            det_distribution = {}
            for idx, row in sds.iterrows():
                config = (row['spin-up'], row['spin-down'])
                prob_mixture = probabilities[idx] / n_states  # mixture probability for combined DataFrame
                det_distribution[config] = probabilities[idx]  # within-sector PMF for optimisation
                
                # Add to combined DataFrame using mixture probabilities so that
                # df_qsense['probability'].sum() ≈ 1.0 across all states and determinants.
                all_qsense_dets.append({
                    'spin-up': row['spin-up'],
                    'spin-down': row['spin-down'],
                    'probability': prob_mixture,
                    'amplitude': amplitudes[idx],
                    'state_id': state_id
                })
            
            # Find overlap with important FCI determinants if provided
            overlaps = []
            if important_determinants is not None:
                important_configs = {det.config: det for det in important_determinants}
                for config, qsense_prob in det_distribution.items():
                    if config in important_configs:
                        fci_det = important_configs[config]
                        overlaps.append((fci_det, qsense_prob, fci_det.fci_probability))
            
            # Create QSENSEState object
            qsense_state = QSENSEState(
                state_id=state_id,
                determinants_pmf=det_distribution,
                determinants_amplitudes={config: amplitudes[idx] for idx, config in enumerate(det_distribution.keys())},
                overlap_with_important=overlaps,
                n_spin_orbitals=n_spin_orbitals
            )
            
            self.qsense_states[state_id] = qsense_state
            
            if important_determinants is not None:
                print(f"  State {state_id}: {len(overlaps)} overlapping determinants, "
                      f"total overlap: {qsense_state.get_total_overlap():.4f}")
        
        # Create combined DataFrame
        self.df_qsense = pd.DataFrame(all_qsense_dets)
        self.df_qsense['both spins'] = self.df_qsense['spin-up'] + self.df_qsense['spin-down']
        
        # Check for duplicates
        duplicates = self.df_qsense.duplicated(subset=['spin-up', 'spin-down'], keep=False)
        if duplicates.any():
            print(f"Warning: Found {duplicates.sum()} duplicate determinants across states")
        else:
            print(f"✓ No duplicate determinants found")
        
        print(f"\nQSENSE DataFrame created with {len(self.df_qsense)} determinants")
        print(f"Total probability: {self.df_qsense['probability'].sum():.10f}")
        
        return self.qsense_states, self.df_qsense
    
    def compute_overlap_with_fci(self, important_determinants: List[Determinant]):
        """Compute overlap between QSENSE states and important FCI determinants."""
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
# VISUALIZATION FUNCTIONS
# ============================================================================


def extract_molecule_info(fcidump_path):
    """
    Extract molecule name, stretch distance, and basis set from FCIDUMP filename.
    
    Expected format: n2_X_XX_basis_YoYe_FCIDUMP or N2_X_XX_basis_YoYe_FCIDUMP
    Returns: (molecule_name, stretch_distance_str, stretch_distance_float, basis_set)
    """
    from pathlib import Path
    
    filename = Path(fcidump_path).name
    parts = filename.split('_')
    
    if len(parts) >= 4 and parts[0].lower() in ['n2', 'h2', 'lih', 'h2o', 'co', 'nh3']:
        molecule = parts[0].upper()  # N2, H2, etc.
        
        # Extract stretch distance (e.g., "1_10" -> "1.10")
        if len(parts) >= 3:
            dist_part1 = parts[1]
            dist_part2 = parts[2]
            stretch_str = f"{dist_part1}.{dist_part2}"
            
            # Extract basis set if available
            basis_set = parts[3] if len(parts) > 3 else "unknown"
            
            try:
                stretch_float = float(stretch_str)
                return molecule, stretch_str, stretch_float, basis_set
            except ValueError:
                pass
    
    # Fallback: just return filename
    return filename, "unknown", None, "unknown"

def compare_probability_distributions(qsense_df, ucj_df, fci_df, 
                                     threshold=1e-8, figsize=(15, 10)):
    """
    Create comprehensive comparison plots of three probability distributions
    
    Args:
        qsense_df, ucj_df, fci_df: DataFrames with columns [spin-up, spin-down, probability]
        threshold: minimum probability to include in plots
        figsize: figure size
    """
    fig, axes = plt.subplots(2, 3, figsize=figsize)
    
    # Filter to important determinants
    qsense_filtered = qsense_df[qsense_df['probability'] > threshold].copy()
    ucj_filtered = ucj_df[ucj_df['probability'] > threshold].copy()
    fci_filtered = fci_df[fci_df['probability'] > threshold].copy()
    
    # Sort by probability descending
    qsense_filtered = qsense_filtered.sort_values('probability', ascending=False).reset_index(drop=True)
    ucj_filtered = ucj_filtered.sort_values('probability', ascending=False).reset_index(drop=True)
    fci_filtered = fci_filtered.sort_values('probability', ascending=False).reset_index(drop=True)
    
    methods = [
        ('QSENSE', qsense_filtered, 'blue'),
        ('UCJ', ucj_filtered, 'green'),
        ('FCI', fci_filtered, 'red')
    ]
    
    # Row 1: Probability distributions (log scale)
    for idx, (name, df, color) in enumerate(methods):
        ax = axes[0, idx]
        ax.plot(df['probability'].values, 'o-', color=color, alpha=0.6, markersize=3)
        ax.set_yscale('log')
        ax.set_xlabel('Determinant Index (sorted)')
        ax.set_ylabel('Probability')
        ax.set_title(f'{name}\n{len(df)} determinants > {threshold}')
        ax.grid(True, alpha=0.3)
    
    # Row 2: Cumulative probability
    for idx, (name, df, color) in enumerate(methods):
        ax = axes[1, idx]
        cumsum = np.cumsum(df['probability'].values)
        ax.plot(cumsum, color=color, linewidth=2)
        ax.axhline(y=0.95, color='black', linestyle='--', alpha=0.5, label='95%')
        ax.axhline(y=0.99, color='gray', linestyle='--', alpha=0.5, label='99%')
        ax.set_xlabel('Number of Determinants')
        ax.set_ylabel('Cumulative Probability')
        ax.set_title(f'{name} Cumulative Distribution')
        ax.legend()
        ax.grid(True, alpha=0.3)
        
        # Add text showing N for 95% and 99%
        n_95 = np.argmax(cumsum >= 0.95) + 1
        n_99 = np.argmax(cumsum >= 0.99) + 1
        ax.text(0.02, 0.5, f'N(95%) = {n_95}\nN(99%) = {n_99}', 
                transform=ax.transAxes, fontsize=9, verticalalignment='center',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    plt.tight_layout()
    return fig

def compare_top_determinants(qsense_df, ucj_df, fci_df, n_top=20):
    """
    Compare the top N determinants across methods
    
    Returns a comparison DataFrame showing which determinants appear in top N for each method
    """
    # Get top N for each method
    qsense_top = set(zip(qsense_df.nlargest(n_top, 'probability')['spin-up'],
                        qsense_df.nlargest(n_top, 'probability')['spin-down']))
    ucj_top = set(zip(ucj_df.nlargest(n_top, 'probability')['spin-up'],
                     ucj_df.nlargest(n_top, 'probability')['spin-down']))
    fci_top = set(zip(fci_df.nlargest(n_top, 'probability')['spin-up'],
                     fci_df.nlargest(n_top, 'probability')['spin-down']))
    
    # Find overlaps
    all_dets = qsense_top | ucj_top | fci_top
    
    comparison_data = []
    for det in all_dets:
        comparison_data.append({
            'spin-up': det[0],
            'spin-down': det[1],
            'in_QSENSE': det in qsense_top,
            'in_UCJ': det in ucj_top,
            'in_FCI': det in fci_top,
            'prob_QSENSE': qsense_df[(qsense_df['spin-up']==det[0]) & 
                                     (qsense_df['spin-down']==det[1])]['probability'].values[0] 
                          if det in qsense_top else 0,
            'prob_UCJ': ucj_df[(ucj_df['spin-up']==det[0]) & 
                              (ucj_df['spin-down']==det[1])]['probability'].values[0] 
                       if det in ucj_top else 0,
            'prob_FCI': fci_df[(fci_df['spin-up']==det[0]) & 
                              (fci_df['spin-down']==det[1])]['probability'].values[0] 
                       if det in fci_top else 0,
        })
    
    comparison_df = pd.DataFrame(comparison_data)
    
    # Count overlaps
    print(f"\n=== Top {n_top} Determinant Overlap ===")
    print(f"QSENSE ∩ UCJ: {len(qsense_top & ucj_top)}")
    print(f"QSENSE ∩ FCI: {len(qsense_top & fci_top)}")
    print(f"UCJ ∩ FCI: {len(ucj_top & fci_top)}")
    print(f"All three: {len(qsense_top & ucj_top & fci_top)}")
    print(f"Total unique: {len(all_dets)}")
    
    return comparison_df


def plot_determinant_probabilities(comparison_df, figsize=(12, 6)):
    """
    Plot probabilities of important FCI determinants across all three methods
    
    Args:
        comparison_df: Output from compare_important_fci_determinants
        figsize: Figure size
    
    Returns:
        matplotlib figure
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    x = np.arange(len(comparison_df))
    
    # Plot probabilities
    ax.plot(x, comparison_df['prob_FCI'].values, 'o-', label='FCI', 
            color='red', alpha=0.7, markersize=4, linewidth=2)
    ax.plot(x, comparison_df['prob_QSENSE'].values, 's-', label='QSENSE', 
            color='blue', alpha=0.7, markersize=3, linewidth=1.5)
    ax.plot(x, comparison_df['prob_UCJ'].values, '^-', label='UCJ', 
            color='green', alpha=0.7, markersize=3, linewidth=1.5)
    
    ax.set_yscale('log')
    ax.set_xlabel('Important FCI Determinant Index (sorted by FCI probability)', fontsize=11)
    ax.set_ylabel('Probability', fontsize=11)
    ax.set_title('Probability of Important FCI Determinants Across Methods', 
                 fontsize=12, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    return fig


def superimpose_probability_distributions(qsense_df, ucj_df, fci_df, epsilon=1e-4,
                                          figsize=(14, 6), log_scale=True,
                                          methods_to_plot=None):
    """
    Superimpose probability distributions from multiple ansätze on a single plot.
    
    For each determinant with FCI probability > epsilon, plots the probability
    of measuring that determinant in each ansatz. Determinants are identified
    by their 'both spins' value (spin-up + spin-down), not distinguishing
    between spin-up and spin-down separately. Determinants are sorted by
    FCI probability (descending).
    
    Note: If 'both spins' column doesn't exist, it will be computed as 
    spin-up + spin-down.
    
    Args:
        qsense_df: QSENSE probability DataFrame with columns [spin-up, spin-down, probability]
        ucj_df: UCJ probability DataFrame with columns [spin-up, spin-down, probability]
        fci_df: FCI probability DataFrame with columns [spin-up, spin-down, probability]
        epsilon: Probability cutoff - only FCI determinants with prob > epsilon are plotted
        figsize: Figure size tuple
        log_scale: If True, use log scale for y-axis
        methods_to_plot: List of methods to include, e.g. ['QSENSE', 'UCJ', 'FCI']. 
                         Default is all three.
    
    Returns:
        fig: matplotlib figure
        comparison_df: DataFrame with probabilities for all methods
    """
    if methods_to_plot is None:
        methods_to_plot = ['QSENSE', 'UCJ', 'FCI']
    
    # Ensure 'both spins' column exists in all dataframes
    def ensure_both_spins(df):
        if 'both spins' not in df.columns:
            df = df.copy()
            df['both spins'] = df['spin-up'] + df['spin-down']
        return df
    
    qsense_df = ensure_both_spins(qsense_df)
    ucj_df = ensure_both_spins(ucj_df)
    fci_df = ensure_both_spins(fci_df)
    
    # Filter FCI to important determinants
    important_fci = fci_df[fci_df['probability'] > epsilon].copy()
    important_fci = important_fci.sort_values('probability', ascending=False).reset_index(drop=True)
    
    n_important = len(important_fci)
    total_prob_captured = important_fci['probability'].sum()
    
    # Create lookup dictionaries using 'both spins' as key
    qsense_prob_dict = dict(zip(qsense_df['both spins'], qsense_df['probability']))
    ucj_prob_dict = dict(zip(ucj_df['both spins'], ucj_df['probability']))
    
    # Build comparison data
    comparison_data = []
    for idx, row in important_fci.iterrows():
        both_spins = row['both spins']
        comparison_data.append({
            'index': len(comparison_data),
            'both spins': both_spins,
            'prob_FCI': row['probability'],
            'prob_QSENSE': qsense_prob_dict.get(both_spins, 0.0),
            'prob_UCJ': ucj_prob_dict.get(both_spins, 0.0)
        })
    
    comparison_df = pd.DataFrame(comparison_data)
    
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    
    x = np.arange(n_important)
    
    # Color and marker settings
    style_config = {
        'FCI': {'color': 'red', 'marker': 'o', 'markersize': 2, 'linewidth': 2, 'alpha': 0.8},
        'QSENSE': {'color': 'blue', 'marker': 's', 'markersize': 2, 'linewidth': 0.5, 'alpha': 0.7},
        'UCJ': {'color': 'green', 'marker': '^', 'markersize': 2, 'linewidth': 0.5, 'alpha': 0.7}
    }
    
    # Plot each method
    for method in methods_to_plot:
        col = f'prob_{method}'
        if col in comparison_df.columns:
            style = style_config[method]
            ax.plot(x, comparison_df[col].values, 
                    marker=style['marker'], 
                    markersize=style['markersize'],
                    linewidth=style['linewidth'],
                    alpha=style['alpha'],
                    color=style['color'],
                    label=method)
    
    if log_scale:
        ax.set_yscale('log')
    
    ax.set_xlabel('Important FCI Determinant Index (sorted by FCI probability)', fontsize=11)
    ax.set_ylabel('Probability', fontsize=11)
    ax.set_title(f'Superimposed Probability Distributions\n'
                 f'{n_important} FCI determinants with prob > {epsilon:.0e} '
                 f'(captures {100*total_prob_captured:.10f}% of FCI probability)', 
                 fontsize=12, fontweight='bold')
    ax.legend(fontsize=10, loc='upper right')
    ax.grid(True, alpha=0.3)
    
    # Add statistics text box
    n_in_qsense = (comparison_df['prob_QSENSE'] > 0).sum()
    n_in_ucj = (comparison_df['prob_UCJ'] > 0).sum()
    
    stats_text = (f"Coverage of FCI determinants:\n"
                  f"  QSENSE: {n_in_qsense}/{n_important} ({100*n_in_qsense/n_important:.10f}%)\n"
                  f"  UCJ: {n_in_ucj}/{n_important} ({100*n_in_ucj/n_important:.10f}%)")
    
    ax.text(0.98, 0.02, stats_text, transform=ax.transAxes, fontsize=9,
            verticalalignment='bottom', horizontalalignment='right',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))
    
    plt.tight_layout()
    
    return fig, comparison_df




def superimpose_probability_distributions(qsense_df, ucj_df, fci_df, epsilon=1e-4,
                                          epsilon_2=0.0, figsize=(14, 6), log_scale=True,
                                          methods_to_plot=None):
    """
    Superimpose probability distributions from multiple ansätze on a single plot.
    
    For each determinant with FCI probability > epsilon, plots the probability
    of measuring that determinant in each ansatz. Determinants are identified
    by their 'both spins' value (spin-up + spin-down), not distinguishing
    between spin-up and spin-down separately. Determinants are sorted by
    FCI probability (descending).
    
    Args:
        qsense_df: QSENSE probability DataFrame with columns [spin-up, spin-down, probability, both spins]
        ucj_df: UCJ probability DataFrame with columns [spin-up, spin-down, probability, both spins]
        fci_df: FCI probability DataFrame with columns [spin-up, spin-down, probability, both spins]
        epsilon: Probability cutoff for FCI - only FCI determinants with prob > epsilon are plotted
        epsilon_2: Probability cutoff for QSENSE/UCJ - counts how many FCI determinants are 
                   present in QSENSE/UCJ with probability > epsilon_2
        figsize: Figure size tuple
        log_scale: If True, use log scale for y-axis
        methods_to_plot: List of methods to include, e.g. ['QSENSE', 'UCJ', 'FCI']. 
                         Default is all three.
    
    Returns:
        fig: matplotlib figure
        comparison_df: DataFrame with probabilities for all methods
    """
    if methods_to_plot is None:
        methods_to_plot = ['QSENSE', 'UCJ', 'FCI']
    
    # Filter FCI to important determinants
    important_fci = fci_df[fci_df['probability'] > epsilon].copy()
    important_fci = important_fci.sort_values('probability', ascending=False).reset_index(drop=True)
    
    n_important = len(important_fci)
    total_prob_captured = important_fci['probability'].sum()
    
    # Create lookup dictionaries using 'both spins' as key
    qsense_prob_dict = dict(zip(qsense_df['both spins'], qsense_df['probability']))
    ucj_prob_dict = dict(zip(ucj_df['both spins'], ucj_df['probability']))
    
    # Build comparison data
    comparison_data = []
    for idx, row in important_fci.iterrows():
        both_spins = row['both spins']
        comparison_data.append({
            'index': len(comparison_data),
            'both spins': both_spins,
            'prob_FCI': row['probability'],
            'prob_QSENSE': qsense_prob_dict.get(both_spins, 0.0),
            'prob_UCJ': ucj_prob_dict.get(both_spins, 0.0)
        })
    
    comparison_df = pd.DataFrame(comparison_data)
    
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    
    x = np.arange(n_important)
    
    # Color and marker settings
    style_config = {
        'FCI': {'color': 'red', 'marker': 'o', 'markersize': 6, 'linewidth': 2, 'alpha': 0.8},
        'QSENSE': {'color': 'blue', 'marker': 's', 'markersize': 4, 'linewidth': 1.5, 'alpha': 0.7},
        'UCJ': {'color': 'green', 'marker': '^', 'markersize': 4, 'linewidth': 1.5, 'alpha': 0.7}
    }
    
    # Plot each method
    for method in methods_to_plot:
        col = f'prob_{method}'
        if col in comparison_df.columns:
            style = style_config[method]
            ax.plot(x, comparison_df[col].values, 
                    marker=style['marker'], 
                    markersize=style['markersize'],
                    linewidth=style['linewidth'],
                    alpha=style['alpha'],
                    color=style['color'],
                    label=method)
    
    if log_scale:
        ax.set_yscale('log')
    
    ax.set_xlabel('Important FCI Determinant Index (sorted by FCI probability)', fontsize=11)
    ax.set_ylabel('Probability', fontsize=11)
    ax.set_title(f'Superimposed Probability Distributions\n'
                 f'{n_important} FCI determinants with prob > {epsilon:.0e} '
                 f'(captures {100*total_prob_captured:.1f}% of FCI probability)', 
                 fontsize=12, fontweight='bold')
    ax.legend(fontsize=10, loc='upper right')
    ax.grid(True, alpha=0.3)
    
    # Compute coverage statistics with epsilon_2 threshold
    n_in_qsense = (comparison_df['prob_QSENSE'] > epsilon_2).sum()
    n_in_ucj = (comparison_df['prob_UCJ'] > epsilon_2).sum()
    
    if epsilon_2 > 0:
        stats_text = (f"FCI dets (prob > {epsilon:.0e}) present with prob > {epsilon_2:.0e}:\n"
                      f"  QSENSE: {n_in_qsense}/{n_important} ({100*n_in_qsense/n_important:.1f}%)\n"
                      f"  UCJ: {n_in_ucj}/{n_important} ({100*n_in_ucj/n_important:.1f}%)")
    else:
        stats_text = (f"Coverage of FCI determinants:\n"
                      f"  QSENSE: {n_in_qsense}/{n_important} ({100*n_in_qsense/n_important:.1f}%)\n"
                      f"  UCJ: {n_in_ucj}/{n_important} ({100*n_in_ucj/n_important:.1f}%)")
    
    ax.text(0.98, 0.02, stats_text, transform=ax.transAxes, fontsize=9,
            verticalalignment='bottom', horizontalalignment='right',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))
    
    plt.tight_layout()
    
    return fig, comparison_df


def compute_half_determinant_cartesian_product_space(fci_df, epsilon=1e-4):
    """
    Compute the half-determinant Cartesian product space.
    
    This is the space PySCF effectively diagonalizes: take all unique spin-up 
    configurations and all unique spin-down configurations from determinants 
    with probability > epsilon, then form their Cartesian product.
    
    Args:
        fci_df: FCI probability DataFrame with columns [spin-up, spin-down, probability]
        epsilon: Probability threshold for "important" determinants
    
    Returns:
        dict with keys:
            - 'spin_up_configs': set of unique spin-up configurations
            - 'spin_down_configs': set of unique spin-down configurations
            - 'cartesian_product_size': total size of Cartesian product space
            - 'original_determinants': set of (spin-up, spin-down) tuples from FCI
            - 'coverage_ratio': original_size / cartesian_product_size
    """
    # Filter to important determinants
    important_fci = fci_df[fci_df['probability'] > epsilon].copy()
    
    # Extract unique half-determinants
    spin_up_configs = set(important_fci['spin-up'].unique())
    spin_down_configs = set(important_fci['spin-down'].unique())
    
    # Original determinants
    original_dets = set(zip(important_fci['spin-up'], important_fci['spin-down']))
    
    # Cartesian product size
    cartesian_size = len(spin_up_configs) * len(spin_down_configs)
    
    result = {
        'spin_up_configs': spin_up_configs,
        'spin_down_configs': spin_down_configs,
        'cartesian_product_size': cartesian_size,
        'original_determinants': original_dets,
        'n_original': len(original_dets),
        'coverage_ratio': len(original_dets) / cartesian_size if cartesian_size > 0 else 0
    }
    
    print(f"\n{'='*60}")
    print(f"HALF-DETERMINANT CARTESIAN PRODUCT SPACE (ε = {epsilon:.0e})")
    print(f"{'='*60}")
    print(f"Unique spin-up configurations:   {len(spin_up_configs)}")
    print(f"Unique spin-down configurations: {len(spin_down_configs)}")
    print(f"Cartesian product space size:    {cartesian_size}")
    print(f"Original FCI determinants:       {len(original_dets)}")
    print(f"Coverage ratio:                  {100*result['coverage_ratio']:.2f}%")
    print(f"Sparsity (unused combinations):  {cartesian_size - len(original_dets)}")
    
    return result


def compare_cartesian_product_coverage(qsense_df, ucj_df, fci_df, epsilon=1e-4, epsilon_2=0.0):
    """
    Compare how well QSENSE and UCJ cover the half-determinant Cartesian product space
    defined by important FCI determinants.
    
    This analysis shows whether the ansätze include all the "building blocks" 
    (half-determinants) that PySCF would use in its diagonalization.
    
    Args:
        qsense_df, ucj_df, fci_df: Probability DataFrames
        epsilon: Probability threshold for important FCI determinants
        epsilon_2: Probability threshold for QSENSE/UCJ - only counts half-determinants
                   that appear in determinants with prob > epsilon_2
    
    Returns:
        dict with coverage statistics for both methods
    """
    # Get the FCI Cartesian product space
    fci_space = compute_half_determinant_cartesian_product_space(fci_df, epsilon)
    
    fci_spin_up = fci_space['spin_up_configs']
    fci_spin_down = fci_space['spin_down_configs']
    fci_dets = fci_space['original_determinants']
    
    # Filter QSENSE/UCJ by epsilon_2 threshold before extracting half-determinants
    qsense_filtered = qsense_df[qsense_df['probability'] > epsilon_2]
    ucj_filtered = ucj_df[ucj_df['probability'] > epsilon_2]
    
    # Get half-determinants from filtered QSENSE and UCJ
    qsense_spin_up = set(qsense_filtered['spin-up'].unique())
    qsense_spin_down = set(qsense_filtered['spin-down'].unique())
    qsense_dets = set(zip(qsense_filtered['spin-up'], qsense_filtered['spin-down']))
    
    ucj_spin_up = set(ucj_filtered['spin-up'].unique())
    ucj_spin_down = set(ucj_filtered['spin-down'].unique())
    ucj_dets = set(zip(ucj_filtered['spin-up'], ucj_filtered['spin-down']))
    
    # Compute coverage
    results = {
        'fci': {
            'n_spin_up': len(fci_spin_up),
            'n_spin_down': len(fci_spin_down),
            'cartesian_size': fci_space['cartesian_product_size'],
            'n_determinants': len(fci_dets)
        },
        'qsense': {
            'spin_up_coverage': len(fci_spin_up & qsense_spin_up) / len(fci_spin_up),
            'spin_down_coverage': len(fci_spin_down & qsense_spin_down) / len(fci_spin_down),
            'determinant_coverage': len(fci_dets & qsense_dets) / len(fci_dets),
            'missing_spin_up': fci_spin_up - qsense_spin_up,
            'missing_spin_down': fci_spin_down - qsense_spin_down,
            'missing_determinants': fci_dets - qsense_dets
        },
        'ucj': {
            'spin_up_coverage': len(fci_spin_up & ucj_spin_up) / len(fci_spin_up),
            'spin_down_coverage': len(fci_spin_down & ucj_spin_down) / len(fci_spin_down),
            'determinant_coverage': len(fci_dets & ucj_dets) / len(fci_dets),
            'missing_spin_up': fci_spin_up - ucj_spin_up,
            'missing_spin_down': fci_spin_down - ucj_spin_down,
            'missing_determinants': fci_dets - ucj_dets
        }
    }
    
    print(f"\n{'='*70}")
    print(f"CARTESIAN PRODUCT SPACE COVERAGE ANALYSIS")
    print(f"FCI threshold: ε = {epsilon:.0e}, QSENSE/UCJ threshold: ε₂ = {epsilon_2:.0e}")
    print(f"{'='*70}")
    print(f"\nFCI defines the target space:")
    print(f"  {len(fci_spin_up)} spin-up × {len(fci_spin_down)} spin-down = "
          f"{fci_space['cartesian_product_size']} possible combinations")
    print(f"  Actual FCI determinants: {len(fci_dets)}")
    
    for method, data in [('QSENSE', results['qsense']), ('UCJ', results['ucj'])]:
        print(f"\n{method} coverage (using dets with prob > {epsilon_2:.0e}):")
        print(f"  Spin-up half-dets:   {100*data['spin_up_coverage']:.1f}% "
              f"({len(fci_spin_up) - len(data['missing_spin_up'])}/{len(fci_spin_up)})")
        print(f"  Spin-down half-dets: {100*data['spin_down_coverage']:.1f}% "
              f"({len(fci_spin_down) - len(data['missing_spin_down'])}/{len(fci_spin_down)})")
        print(f"  Full determinants:   {100*data['determinant_coverage']:.1f}% "
              f"({len(fci_dets) - len(data['missing_determinants'])}/{len(fci_dets)})")
    
    return results


def plot_cartesian_product_coverage(qsense_df, ucj_df, fci_df, epsilon=1e-4, epsilon_2=0.0, 
                                    figsize=(8, 6)):
    """
    Create bar chart visualization of half-determinant Cartesian product space coverage.
    
    Args:
        qsense_df, ucj_df, fci_df: Probability DataFrames
        epsilon: Probability threshold for FCI
        epsilon_2: Probability threshold for QSENSE/UCJ
        figsize: Figure size
    
    Returns:
        matplotlib figure
    """
    coverage_data = compare_cartesian_product_coverage(qsense_df, ucj_df, fci_df, epsilon, epsilon_2)
    
    fig, ax = plt.subplots(figsize=figsize)
    
    categories = ['Spin-Up\nHalf-Dets', 'Spin-Down\nHalf-Dets', 'Full\nDeterminants']
    qsense_coverage = [
        coverage_data['qsense']['spin_up_coverage'] * 100,
        coverage_data['qsense']['spin_down_coverage'] * 100,
        coverage_data['qsense']['determinant_coverage'] * 100
    ]
    ucj_coverage = [
        coverage_data['ucj']['spin_up_coverage'] * 100,
        coverage_data['ucj']['spin_down_coverage'] * 100,
        coverage_data['ucj']['determinant_coverage'] * 100
    ]
    
    x = np.arange(len(categories))
    width = 0.35
    
    bars1 = ax.bar(x - width/2, qsense_coverage, width, label='QSENSE', color='blue', alpha=0.7)
    bars2 = ax.bar(x + width/2, ucj_coverage, width, label='UCJ', color='green', alpha=0.7)
    
    ax.set_ylabel('Coverage (%)', fontsize=11)
    title = f'Coverage of FCI Half-Determinant Space\n(FCI ε={epsilon:.0e}'
    if epsilon_2 > 0:
        title += f', QSENSE/UCJ ε₂={epsilon_2:.0e})'
    else:
        title += ')'
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(categories)
    ax.legend()
    ax.set_ylim(0, 105)
    ax.axhline(y=100, color='red', linestyle='--', alpha=0.5)
    ax.grid(True, alpha=0.3, axis='y')
    
    # Add percentage labels on bars
    for bar in bars1 + bars2:
        height = bar.get_height()
        ax.annotate(f'{height:.1f}%',
                    xy=(bar.get_x() + bar.get_width() / 2, height),
                    xytext=(0, 3), textcoords="offset points",
                    ha='center', va='bottom', fontsize=8)
    
    plt.tight_layout()
    return fig


def superimpose_marginal_distributions(qsense_df, ucj_df, fci_df, epsilon=1e-4,
                                       epsilon_2=0.0, figsize=(14, 6), log_scale=True):
    """
    Plot superimposed marginal (half-determinant) probability distributions.
    
    Creates two subplots:
    - Left: Spin-up marginal probabilities for all three methods
    - Right: Spin-down marginal probabilities for all three methods
    
    This tests whether QSENSE solves the exponentially small tail problem of FCI:
    whether its higher-probability states provide the building blocks to more 
    easily reach the states that the FCI wavefunction has damped.
    
    Args:
        qsense_df, ucj_df, fci_df: Probability DataFrames with [spin-up, spin-down, probability]
        epsilon: Probability threshold for FCI marginals - only plots half-determinants
                 that appear in FCI determinants with prob > epsilon
        epsilon_2: Probability threshold for QSENSE/UCJ - only includes half-determinants
                   from determinants with prob > epsilon_2
        figsize: Figure size tuple
        log_scale: If True, use log scale for y-axis
    
    Returns:
        fig: matplotlib figure
        spin_up_comparison: DataFrame comparing spin-up marginal probabilities
        spin_down_comparison: DataFrame comparing spin-down marginal probabilities
    """
    
    def compute_marginals(df, threshold=0.0):
        """Compute marginal probabilities for spin-up and spin-down configurations."""
        filtered = df[df['probability'] > threshold]
        spin_up_marginal = filtered.groupby('spin-up')['probability'].sum()
        spin_down_marginal = filtered.groupby('spin-down')['probability'].sum()
        return spin_up_marginal, spin_down_marginal
    
    # Compute marginals for FCI (using epsilon threshold)
    fci_up, fci_down = compute_marginals(fci_df, epsilon)
    
    # Compute marginals for QSENSE and UCJ (using epsilon_2 threshold)
    qsense_up, qsense_down = compute_marginals(qsense_df, epsilon_2)
    ucj_up, ucj_down = compute_marginals(ucj_df, epsilon_2)
    
    # Get the set of important FCI half-determinants
    fci_up_configs = set(fci_up.index)
    fci_down_configs = set(fci_down.index)
    
    # Build comparison DataFrames for spin-up
    spin_up_data = []
    for config in sorted(fci_up_configs, key=lambda x: fci_up.get(x, 0), reverse=True):
        spin_up_data.append({
            'config': config,
            'prob_FCI': fci_up.get(config, 0.0),
            'prob_QSENSE': qsense_up.get(config, 0.0),
            'prob_UCJ': ucj_up.get(config, 0.0)
        })
    spin_up_comparison = pd.DataFrame(spin_up_data)
    
    # Build comparison DataFrames for spin-down
    spin_down_data = []
    for config in sorted(fci_down_configs, key=lambda x: fci_down.get(x, 0), reverse=True):
        spin_down_data.append({
            'config': config,
            'prob_FCI': fci_down.get(config, 0.0),
            'prob_QSENSE': qsense_down.get(config, 0.0),
            'prob_UCJ': ucj_down.get(config, 0.0)
        })
    spin_down_comparison = pd.DataFrame(spin_down_data)
    
    # Create figure with two subplots
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)
    
    # Style configuration
    style_config = {
        'FCI': {'color': 'red', 'marker': 'o', 'markersize': 5, 'linewidth': 1.5, 'alpha': 0.8},
        'QSENSE': {'color': 'blue', 'marker': 's', 'markersize': 4, 'linewidth': 1.2, 'alpha': 0.7},
        'UCJ': {'color': 'green', 'marker': '^', 'markersize': 4, 'linewidth': 1.2, 'alpha': 0.7}
    }
    
    # Plot spin-up marginals
    x_up = np.arange(len(spin_up_comparison))
    for method in ['FCI', 'QSENSE', 'UCJ']:
        style = style_config[method]
        ax1.plot(x_up, spin_up_comparison[f'prob_{method}'].values,
                 marker=style['marker'], markersize=style['markersize'],
                 linewidth=style['linewidth'], alpha=style['alpha'],
                 color=style['color'], label=method)
    
    if log_scale:
        ax1.set_yscale('log')
    ax1.set_xlabel('Spin-Up Config Index (sorted by FCI marginal prob)', fontsize=11)
    ax1.set_ylabel('Marginal Probability', fontsize=11)
    ax1.set_title(f'Spin-Up Marginal Distribution\n({len(fci_up_configs)} configs from FCI)', 
                  fontsize=12, fontweight='bold')
    ax1.legend(fontsize=9)
    ax1.grid(True, alpha=0.3)
    
    # Add coverage stats for spin-up
    n_up_qsense = (spin_up_comparison['prob_QSENSE'] > 0).sum()
    n_up_ucj = (spin_up_comparison['prob_UCJ'] > 0).sum()
    stats_up = (f"Coverage:\n"
                f"QSENSE: {n_up_qsense}/{len(fci_up_configs)}\n"
                f"UCJ: {n_up_ucj}/{len(fci_up_configs)}")
    ax1.text(0.97, 0.97, stats_up, transform=ax1.transAxes, fontsize=8,
             verticalalignment='top', horizontalalignment='right',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))
    
    # Plot spin-down marginals
    x_down = np.arange(len(spin_down_comparison))
    for method in ['FCI', 'QSENSE', 'UCJ']:
        style = style_config[method]
        ax2.plot(x_down, spin_down_comparison[f'prob_{method}'].values,
                 marker=style['marker'], markersize=style['markersize'],
                 linewidth=style['linewidth'], alpha=style['alpha'],
                 color=style['color'], label=method)
    
    if log_scale:
        ax2.set_yscale('log')
    ax2.set_xlabel('Spin-Down Config Index (sorted by FCI marginal prob)', fontsize=11)
    ax2.set_ylabel('Marginal Probability', fontsize=11)
    ax2.set_title(f'Spin-Down Marginal Distribution\n({len(fci_down_configs)} configs from FCI)', 
                  fontsize=12, fontweight='bold')
    ax2.legend(fontsize=9)
    ax2.grid(True, alpha=0.3)
    
    # Add coverage stats for spin-down
    n_down_qsense = (spin_down_comparison['prob_QSENSE'] > 0).sum()
    n_down_ucj = (spin_down_comparison['prob_UCJ'] > 0).sum()
    stats_down = (f"Coverage:\n"
                  f"QSENSE: {n_down_qsense}/{len(fci_down_configs)}\n"
                  f"UCJ: {n_down_ucj}/{len(fci_down_configs)}")
    ax2.text(0.97, 0.97, stats_down, transform=ax2.transAxes, fontsize=8,
             verticalalignment='top', horizontalalignment='right',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))
    
    # Add overall title
    if epsilon_2 > 0:
        fig.suptitle(f'Half-Determinant Marginal Distributions\n'
                     f'(FCI ε={epsilon:.0e}, QSENSE/UCJ ε₂={epsilon_2:.0e})', 
                     fontsize=13, fontweight='bold', y=1.02)
    else:
        fig.suptitle(f'Half-Determinant Marginal Distributions (FCI ε={epsilon:.0e})', 
                     fontsize=13, fontweight='bold', y=1.02)
    
    plt.tight_layout()
    
    # Print summary statistics
    print(f"\n{'='*70}")
    print(f"MARGINAL DISTRIBUTION ANALYSIS")
    print(f"FCI threshold: ε = {epsilon:.0e}, QSENSE/UCJ threshold: ε₂ = {epsilon_2:.0e}")
    print(f"{'='*70}")
    
    print(f"\nSpin-Up Marginals ({len(fci_up_configs)} FCI configs):")
    print(f"  QSENSE coverage: {n_up_qsense}/{len(fci_up_configs)} ({100*n_up_qsense/len(fci_up_configs):.1f}%)")
    print(f"  UCJ coverage:    {n_up_ucj}/{len(fci_up_configs)} ({100*n_up_ucj/len(fci_up_configs):.1f}%)")
    
    # Check if QSENSE has higher probability on average for covered configs
    covered_up = spin_up_comparison[spin_up_comparison['prob_QSENSE'] > 0]
    if len(covered_up) > 0:
        ratio_up = (covered_up['prob_QSENSE'] / covered_up['prob_FCI'].replace(0, np.nan)).mean()
        print(f"  Avg QSENSE/FCI ratio (covered): {ratio_up:.2f}x")
    
    print(f"\nSpin-Down Marginals ({len(fci_down_configs)} FCI configs):")
    print(f"  QSENSE coverage: {n_down_qsense}/{len(fci_down_configs)} ({100*n_down_qsense/len(fci_down_configs):.1f}%)")
    print(f"  UCJ coverage:    {n_down_ucj}/{len(fci_down_configs)} ({100*n_down_ucj/len(fci_down_configs):.1f}%)")
    
    covered_down = spin_down_comparison[spin_down_comparison['prob_QSENSE'] > 0]
    if len(covered_down) > 0:
        ratio_down = (covered_down['prob_QSENSE'] / covered_down['prob_FCI'].replace(0, np.nan)).mean()
        print(f"  Avg QSENSE/FCI ratio (covered): {ratio_down:.2f}x")
    
    return fig, spin_up_comparison, spin_down_comparison


def analyze_tail_amplification(qsense_df, ucj_df, fci_df, epsilon=1e-4):
    """
    Analyze whether QSENSE/UCJ amplify the exponentially small tail of FCI.
    
    For each important FCI half-determinant, computes the ratio of marginal 
    probability in QSENSE/UCJ vs FCI. A ratio > 1 indicates the ansatz gives
    more weight to that half-determinant than FCI does.
    
    Args:
        qsense_df, ucj_df, fci_df: Probability DataFrames
        epsilon: Probability threshold for important FCI determinants
    
    Returns:
        dict with analysis results
    """
    def compute_marginals(df):
        spin_up = df.groupby('spin-up')['probability'].sum()
        spin_down = df.groupby('spin-down')['probability'].sum()
        return spin_up, spin_down
    
    # Filter FCI to important determinants for defining the target space
    important_fci = fci_df[fci_df['probability'] > epsilon]
    fci_up_important, fci_down_important = compute_marginals(important_fci)
    
    # Get full marginals for all methods
    fci_up, fci_down = compute_marginals(fci_df)
    qsense_up, qsense_down = compute_marginals(qsense_df)
    ucj_up, ucj_down = compute_marginals(ucj_df)
    
    # Compute ratios for spin-up
    up_ratios_qsense = []
    up_ratios_ucj = []
    for config in fci_up_important.index:
        fci_prob = fci_up.get(config, 0)
        if fci_prob > 0:
            qsense_prob = qsense_up.get(config, 0)
            ucj_prob = ucj_up.get(config, 0)
            if qsense_prob > 0:
                up_ratios_qsense.append(qsense_prob / fci_prob)
            if ucj_prob > 0:
                up_ratios_ucj.append(ucj_prob / fci_prob)
    
    # Compute ratios for spin-down
    down_ratios_qsense = []
    down_ratios_ucj = []
    for config in fci_down_important.index:
        fci_prob = fci_down.get(config, 0)
        if fci_prob > 0:
            qsense_prob = qsense_down.get(config, 0)
            ucj_prob = ucj_down.get(config, 0)
            if qsense_prob > 0:
                down_ratios_qsense.append(qsense_prob / fci_prob)
            if ucj_prob > 0:
                down_ratios_ucj.append(ucj_prob / fci_prob)
    
    results = {
        'spin_up': {
            'qsense_ratios': np.array(up_ratios_qsense),
            'ucj_ratios': np.array(up_ratios_ucj),
            'n_fci_configs': len(fci_up_important)
        },
        'spin_down': {
            'qsense_ratios': np.array(down_ratios_qsense),
            'ucj_ratios': np.array(down_ratios_ucj),
            'n_fci_configs': len(fci_down_important)
        }
    }
    
    print(f"\n{'='*70}")
    print(f"TAIL AMPLIFICATION ANALYSIS (ε = {epsilon:.0e})")
    print(f"{'='*70}")
    print(f"Ratio > 1 means the ansatz gives MORE weight to that half-det than FCI")
    
    for spin, data in results.items():
        print(f"\n{spin.replace('_', '-').title()} half-determinants:")
        print(f"  FCI configs: {data['n_fci_configs']}")
        
        if len(data['qsense_ratios']) > 0:
            print(f"  QSENSE - mean ratio: {data['qsense_ratios'].mean():.2f}, "
                  f"median: {np.median(data['qsense_ratios']):.2f}, "
                  f"max: {data['qsense_ratios'].max():.2f}")
            print(f"           configs with ratio > 1: {(data['qsense_ratios'] > 1).sum()}")
        
        if len(data['ucj_ratios']) > 0:
            print(f"  UCJ    - mean ratio: {data['ucj_ratios'].mean():.2f}, "
                  f"median: {np.median(data['ucj_ratios']):.2f}, "
                  f"max: {data['ucj_ratios'].max():.2f}")
            print(f"           configs with ratio > 1: {(data['ucj_ratios'] > 1).sum()}")
    
    return results