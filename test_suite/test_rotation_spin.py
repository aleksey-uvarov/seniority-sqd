"""Spin telemetry agrees with PySCF, including incomplete and open-shell spaces."""
import numpy as np
import pyci
import pytest
from pyscf.fci import cistring, spin_op
from orbital_rotation_utils import pyci_spin_square, run_rotation_and_report
from rotation_stderr_format import parse_rotation_info_from_stderr

@pytest.mark.parametrize('nelec', [(2,2),(3,1),(1,0)])
def test_sparse_spin_matches_pyscf(nelec):
    wfn=pyci.fullci_wfn(4,*nelec)
    wfn.add_all_dets()
    rng=np.random.default_rng(19)
    coeffs=rng.normal(size=len(wfn))
    coeffs[::3]=0  # an incomplete sampled subspace
    coeffs/=np.linalg.norm(coeffs)
    ci=np.zeros(tuple(cistring.num_strings(4,n) for n in nelec))
    for det,c in zip(wfn.to_det_array(),coeffs):
        ci[cistring.str2addr(4,nelec[0],int(det[0,0])),cistring.str2addr(4,nelec[1],int(det[1,0]))]=c
    assert pyci_spin_square(wfn,coeffs)==pytest.approx(spin_op.spin_square(ci,4,nelec)[0],abs=1e-12)


def test_rotation_reports_final_vector_spin(tmp_path, capsys):
    from pyscf import gto,scf,ao2mo,tools
    mol=gto.M(atom='H 0 0 0; H 0 0 1.3',basis='sto-3g',verbose=0)
    mf=scf.RHF(mol).run()
    path=tmp_path/'h2'
    h1=mf.mo_coeff.T@mf.get_hcore()@mf.mo_coeff
    eri=ao2mo.restore(1,ao2mo.kernel(mol,mf.mo_coeff),2)
    tools.fcidump.from_integrals(str(path),h1,eri,2,2,nuc=mol.energy_nuc())
    w=pyci.fullci_wfn(2,1,1);w.add_all_dets()
    energy,vectors=pyci.sparse_op(pyci.hamiltonian(str(path)),w).solve(n=1,tol=1e-12)
    result=run_rotation_and_report(h1,0.5*eri.transpose(0,2,3,1),mol.energy_nuc(),w,vectors[0],float(energy[0]),'analytical',1,str(tmp_path),'spin')
    info=parse_rotation_info_from_stderr(capsys.readouterr().err)
    assert info['S2_before']==pytest.approx(0,abs=1e-10)
    assert info['S2_after']==pytest.approx(pyci_spin_square(result['wfn'],result['coeffs']),abs=1e-10)


def test_old_rotation_records_have_unknown_spin():
    info=parse_rotation_info_from_stderr('[ROTATION] E_before=-1 E_after=-2 dE=-1 n_macro=1 converged=True')
    assert info['S2_before'] is None and info['S2_after'] is None
