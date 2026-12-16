"""CCSD initialization expressed in the input FCIDUMP basis; never writes a FCIDUMP.

``hf`` solves the reference internally and saves C[input, reference]. The UCJ
state must be rotated with C before determinants are measured. ``input`` keeps
the supplied orbital ordering and Aufbau reference (appropriate for naive HF).
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
from pathlib import Path
from typing import Any
import warnings

import numpy as np


def load_preparation(bundle: str | Path, fcidump: str | Path, *, allow_nonconverged: bool = False
                     ) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    """(t1, t2, C[input, reference], metadata) of a preparation, checked against the FCIDUMP's hash, C's orthogonality and the shapes."""
    with np.load(bundle, allow_pickle=False) as data:
        metadata = json.loads(str(data['metadata']))
        if metadata['fcidump_sha256'] != hashlib.sha256(Path(fcidump).read_bytes()).hexdigest():
            raise ValueError('UCJ preparation does not match the input FCIDUMP')
        t1, t2, rotation = (data[k].copy() for k in ('t1', 't2', 'rotation'))
    if not metadata['ccsd_converged']:
        message = 'UCJ CCSD initialization did not converge; inspect ' + str(bundle)
        if not allow_nonconverged:
            raise RuntimeError(message + '; accepting it requires --allow-nonconverged-ccsd true')
        warnings.warn(message, RuntimeWarning)
    n = rotation.shape[0]
    if rotation.shape != (n, n) or not np.isfinite(rotation).all() or not np.allclose(rotation.T @ rotation, np.eye(n), atol=1e-10, rtol=0):
        raise ValueError('UCJ reference-to-input matrix must be finite and orthogonal')
    if not np.isfinite(t1).all() or not np.isfinite(t2).all():
        raise ValueError('UCJ CCSD amplitudes must be finite')
    if t1.ndim != 2 or sum(t1.shape) != n:
        raise ValueError('UCJ amplitude dimensions do not match the orbital rotation')
    nocc, nvir = t1.shape
    if t2.shape != (nocc, nocc, nvir, nvir):
        raise ValueError('UCJ amplitude dimensions do not match the orbital rotation')
    return t1, t2, rotation, metadata


def prepare(fcidump: str | Path, cache_dir: str | Path, reference: str, *, allow_nonconverged: bool = False) -> Path:
    """One cached initialization per Hamiltonian/reference, shared by all replicates."""
    from pyscf.tools import fcidump as fd
    from hamiltonians.make_fcidump_and_ccsd import freeze_reference_from_fcidump, run_ccsd

    if reference not in ('input', 'hf'):
        raise ValueError('CCSD reference must be input or hf')
    digest = hashlib.sha256(Path(fcidump).read_bytes()).hexdigest()
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    bundle = cache_dir / f'{digest}_{reference}_v1.npz'
    with bundle.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not bundle.exists():
            integrals = fd.read(str(fcidump))
            if integrals.get('MS2', 0) != 0 or integrals['NELEC'] % 2:
                raise ValueError('Spin-balanced UCJ preparation requires a closed-shell reference')
            mf = fd.to_scf(str(fcidump))
            if reference == 'hf':
                mf.kernel()
                if not mf.converged:
                    raise RuntimeError('UCJ HF reference did not converge')
            else:
                freeze_reference_from_fcidump(mf, integrals['NORB'], integrals['NELEC'] // 2)
            ccsd, t1, t2 = run_ccsd(mf, [])
            metadata = {'fcidump_sha256': digest, 'fcidump': str(Path(fcidump).resolve()),
                        'reference': reference, 'ccsd_converged': bool(ccsd.converged),
                        'reference_energy': float(mf.e_tot), 'ccsd_energy': float(ccsd.e_tot),
                        'ccsd_max_cycle': int(ccsd.max_cycle), 'ccsd_conv_tol': float(ccsd.conv_tol),
                        'rotation_convention': 'C[input orbital, CCSD reference orbital]', 'version': 1}
            # Atomic publication: interrupted preparations cannot masquerade as a cache hit.
            temporary = bundle.with_suffix('.tmp')
            with temporary.open('wb') as stream:
                np.savez(stream, t1=t1, t2=t2, rotation=mf.mo_coeff, metadata=json.dumps(metadata))
            temporary.replace(bundle)
        load_preparation(bundle, fcidump, allow_nonconverged=allow_nonconverged)
    return bundle


def main() -> None:
    """The command line: ``python -m sqdlab.prepare_ucj <fcidump> --reference input|hf``."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fcidump')
    parser.add_argument('--reference', choices=('input', 'hf'), required=True)
    parser.add_argument('--cache-dir', default='results/ucj_ccsd')
    parser.add_argument('--allow-nonconverged-ccsd', action='store_true')
    args = parser.parse_args()
    print(prepare(args.fcidump, args.cache_dir, args.reference,
                  allow_nonconverged=args.allow_nonconverged_ccsd))


if __name__ == '__main__':
    main()
