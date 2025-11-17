import pytest
from typing import Union, List
import pathlib
from qiskit.quantum_info import Statevector
from qiskit_nature.second_q.mappers import JordanWignerMapper
import qiskit_nature.second_q.operators
import qiskit_nature.second_q.formats as formats
import sympy as sp
import numpy as np
from main import CSFs, fcidump_to_utilcsf, ucsfs_from_avo
from util_CSF_and_UCSF_2 import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin
import pyscf


def calculate_closed_form(fci_dump_file: Union[str, pathlib.Path],
                          inital_state: Statevector) -> tuple[float, float]:
    """
    Note on how qiskit represents electron states:
    1100 "naturally" means that the two lowest spin-orbitals are occupied (one spin up, one spin down).

    HOWEVER,
    in a qiskit FermionicOp, this state is represented as 0101. This is because qiskit groups all spin-up orbitals first, then all spin-down orbitals.
    """
    T = qiskit_nature.second_q.operators.FermionicOp(data={"+_1 +_3 -_2 -_0": 1}, num_spin_orbitals=4)
    T = T - T.adjoint()
    dump_object = formats.fcidump.FCIDump.from_file(fci_dump_file)
    problem = formats.fcidump_to_problem(dump_object)
    H = problem.hamiltonian.second_q_op()
    HT = H @ T
    TH = T @ H
    THT = T @ H @ T
    mapper = JordanWignerMapper()
    qubit_H = mapper.map(H)
    qubit_HT = mapper.map(HT)
    qubit_TH = mapper.map(TH)
    qubit_THT = mapper.map(THT)
    
    H_expected = inital_state.expectation_value(qubit_H).real
    HT_expected = inital_state.expectation_value(qubit_HT).real
    TH_expected = inital_state.expectation_value(qubit_TH).real
    THT_expected = inital_state.expectation_value(qubit_THT).real

    # Now, we plug that into cos^2(θ ) ⟨ψ| H |ψ⟩ + cos(θ ) sin(θ ) ⟨ψ| H ˆT01 |ψ⟩ − ⟨ψ| ˆT01H |ψ⟩ − sin^2(θ ) ⟨ψ| ˆT01H ˆT01 |ψ⟩
    # we want ti find the angle θ that minimizes this expression

    # Define the symbolic variable
    theta = sp.Symbol('theta', real=True)
    
    # Construct the energy expression:
    # E(θ) = cos²(θ) ⟨ψ| H |ψ⟩ + cos(θ) sin(θ) (⟨ψ| HT |ψ⟩ - ⟨ψ| TH |ψ⟩) - sin²(θ) ⟨ψ| THT |ψ⟩
    energy_expr = (sp.cos(theta)**2 * H_expected + 
                    sp.cos(theta) * sp.sin(theta) * (HT_expected - TH_expected) - 
                    sp.sin(theta)**2 * THT_expected)
    
    # Take the derivative with respect to theta
    derivative = sp.diff(energy_expr, theta)
    print(f"Energy expression: {energy_expr}")
    print(f"Derivative of energy expression: {derivative}")
    
    # Solve for critical points
    critical_points = sp.solve(derivative, theta)
    print(f"Critical points found: {critical_points}")

    # Evaluate the energy at each critical point to find the minimum
    min_energy = float('inf')
    optimal_theta = None
    
    for point in critical_points:
        # Convert to numerical value (all real)
        theta_val = float(point)
        energy_val = float(energy_expr.subs(theta, theta_val))
        if energy_val < min_energy:
            min_energy = energy_val
            optimal_theta = theta_val
            print(f"Found new minimum energy: {min_energy} at theta = {theta_val}")
    
    return min_energy, optimal_theta



fci_dump_files = [pathlib.Path("/workspace/test_suite/fcidump_test_less_simple.dat"),
                  pathlib.Path("/workspace/test_suite/fcidump_test_less_simple.dat"),
                  pathlib.Path("/workspace/test_suite/fci_dump_test_not_nice_numbers.dat")]
max_seniority = [0,2]
@pytest.mark.parametrize("fci_dump_file", fci_dump_files)
@pytest.mark.parametrize("inital_state", [Statevector.from_label('0101')])
@pytest.mark.parametrize("max_seniority", max_seniority)

def test_reading_fci_dump_and_calculate(fci_dump_file, inital_state: Statevector, max_seniority):
    for fci_dump_file in fci_dump_files:
        calculated_min_energy, optimal_theta = calculate_closed_form(fci_dump_file, inital_state)
        print(f"Calculated minimum energy: {calculated_min_energy}, optimal theta: {optimal_theta}")

        fcidump_data = pyscf.tools.fcidump.read(fci_dump_file)
        print(f"FCIDUMP data: {fcidump_data}")
        Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(fcidump_data)
        obt = obt_phys_spatial_to_spin(obt_spatial) # one-body integrals in spin-orbital basis
        tbt = tbt_phys_spatial_to_spin(tbt_spatial) # two-body integrals in spin-orbital basis

        CSF_list, _ = CSFs(obt_spatial.shape[0], nelec,
                            0,
                            1,
                            max_seniority,
                            l_pair_ex=False)

        print(f"Number of CSFs generated: {len(CSF_list)}")
        list_Uext_CSFs, list_list_theta = ucsfs_from_avo(list_CSF=CSF_list,
                                actmo_start=0,
                                actmo_end=2,
                                obt=obt,
                                tbt=tbt,
                                orbene=orbene,
                                mp2_ampld_thrsh=0,
                                lazy_eval_of_pair_excitations=False,
                                nparal=1,
                                Enuc=Enuc,
                                return_thetas=True)

        computed_theta = list_list_theta[0][0]  

        assert np.isclose(optimal_theta, computed_theta), f"Expected theta: {optimal_theta}, got: {computed_theta}"


if __name__ == "__main__":
    test_reading_fci_dump_and_calculate(fci_dump_file=fci_dump_files[0],
                                        inital_state=Statevector.from_label('1010'),
                                        max_seniority=0)
    print("All tests passed.")