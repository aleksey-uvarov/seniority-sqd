import numpy as np
import matplotlib.pyplot as plt

def plot_mo_slice(mol, mf, mo_index=0, grid_size=50, extent=2.0, slice_axis="z", slice_index=None):
    """
    Visualize a molecular orbital slice from a PySCF calculation.
    
    Parameters
    ----------
    mol : pyscf.gto.Mole
        Molecule object.
    mf : pyscf.scf.hf.SCF
        Converged mean-field object (e.g. RHF, UHF).
    mo_index : int
        Index of the molecular orbital to visualize (0 = lowest).
    grid_size : int
        Number of points along each axis for the cube grid.
    extent : float
        Extent of the cube in Å (goes from -extent to +extent).
    slice_axis : str
        Axis to slice through ("x", "y", or "z").
    slice_index : int or None
        Index of the slice to plot. If None, uses the middle slice.
    
    Returns
    -------
    None (plots the orbital slice).
    """
    
    # Grid definition
    x = np.linspace(-extent, extent, grid_size)
    y = np.linspace(-extent, extent, grid_size)
    z = np.linspace(-extent, extent, grid_size)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    coords = np.vstack((X.flatten(), Y.flatten(), Z.flatten())).T

    # Evaluate AOs
    ao_values = mol.eval_gto("GTOval_sph", coords)

    # Select orbital coefficients
    mo_coeff = mf.mo_coeff
    mo_values = ao_values @ mo_coeff[:, mo_index]
    mo_values = mo_values.reshape((grid_size, grid_size, grid_size))

    # Slice setup
    if slice_index is None:
        slice_index = grid_size // 2
    
    if slice_axis == "x":
        data = mo_values[slice_index, :, :]
        xlabel, ylabel = "y (Å)", "z (Å)"
        extent_plot = (-extent, extent, -extent, extent)
    elif slice_axis == "y":
        data = mo_values[:, slice_index, :]
        xlabel, ylabel = "x (Å)", "z (Å)"
        extent_plot = (-extent, extent, -extent, extent)
    elif slice_axis == "z":
        data = mo_values[:, :, slice_index]
        xlabel, ylabel = "x (Å)", "y (Å)"
        extent_plot = (-extent, extent, -extent, extent)
    else:
        raise ValueError("slice_axis must be 'x', 'y', or 'z'.")

    # Plot
    plt.imshow(data.T, extent=extent_plot, cmap="seismic", origin="lower")
    plt.colorbar(label="ψ(r)")
    plt.title(f"MO #{mo_index} slice along {slice_axis}-axis")
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.show()




def format_csf_as_statevector(csf, n_qubits=None, precision=6):
    """
    Convert a CSF/UCSF entry into a Qiskit-style statevector expression.
    
    Parameters
    ----------
    csf : list
        One CSF/UCSF entry: [occupation_arrays, decimal_labels, amplitudes].
    n_qubits : int, optional
        Number of qubits (default: length of occupation array).
    precision : int
        Decimal places for amplitudes.

    Returns
    -------
    str
        A string representation of the statevector.
    """
    occ_arrays, decimal_labels, amplitudes = csf
    occ_arrays = np.atleast_2d(occ_arrays)   # ensure list of arrays
    amplitudes = np.array(amplitudes)

    if n_qubits is None:
        n_qubits = len(occ_arrays[0])

    terms = []
    for occ, dec, coeff in zip(occ_arrays, decimal_labels, amplitudes):
        # Convert occupation array (like [1,0,0,1]) → bitstring "1001"
        bitstring = "".join(str(int(x)) for x in occ)
        # Format amplitude nicely
        coeff_str = f"{coeff:.{precision}f}"
        # Add term
        terms.append(f"{coeff_str} |{bitstring}⟩")

    return " + ".join(terms)