"""Seniority weights of the cached FCI vectors (no extra reference solves) and of low-bond-dimension DMRG states
(``[diagnostics] dmrg_bond_dims``), and the dimensions of the seniority sectors."""
from __future__ import annotations

from collections.abc import Iterable, Mapping
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
from typing import Any
import re
import numpy as np
import pandas as pd
from .config import Study
from .layout import REPO_ROOT
from .registry import parse_senset
from .extension_points import ReportInputs, analysis_step

FCI = 'FCI'


@lru_cache(maxsize=None)
def active_space(fcidump: str) -> tuple[int, int]:
    """(NORB, NELEC) of a repo-relative FCIDUMP, from its header."""
    with (REPO_ROOT / fcidump).open() as handle:
        header = handle.read(4096)
    found = {key: re.search(rf'\b{key}\s*=\s*(\d+)', header, re.I) for key in ('NORB', 'NELEC')}
    missing = [key for key, match in found.items() if match is None]
    if missing:
        raise ValueError(f'{fcidump}: no {" or ".join(missing)} in the header')
    return int(found['NORB'][1]), int(found['NELEC'][1])


def norbitals(fcidump: str) -> int:
    """NORB of a repo-relative FCIDUMP, from its header."""
    return active_space(fcidump)[0]


def sector_dimension(norb: int, nelec: tuple[int, int], seniority: int) -> int:
    """Determinants of ``nelec`` electrons in ``norb`` orbitals with ``seniority`` singly occupied orbitals: the ``doubly`` occupied,
    ``alpha``-only, ``beta``-only and ``empty`` orbitals are a multinomial choice."""
    total = 0
    for doubly in range(min(nelec) + 1):
        alpha, beta = nelec[0] - doubly, nelec[1] - doubly
        empty = norb - doubly - alpha - beta
        if alpha + beta == seniority and empty >= 0:
            total += factorial(norb) // (factorial(doubly) * factorial(alpha) * factorial(beta) * factorial(empty))
    return total


def dimension_lines(study: Study, system: str, sensets: Iterable[str]) -> list[tuple[str, int]]:
    """``(label, dimension)`` of the full Hilbert space and of the full seniority sectors of each set in ``sensets``. The dimensions
    depend on the number of orbitals and electrons only, not on the frame."""
    spec = study.systems[system]
    norb = norbitals(spec.fcidump(next(iter(spec.frames))))
    lines = [('Hilbert-space dimension', comb(norb, spec.nelec[0]) * comb(norb, spec.nelec[1]))]
    for senset in dict.fromkeys(sensets):
        lines.append((f'Seniority-sector dimension ($\\Omega$ = {senset})',
                      sum(sector_dimension(norb, spec.nelec, s) for s in parse_senset(senset))))
    return lines


def sector_weights(civec: np.ndarray, norb: int, nelec: tuple[int, int]) -> pd.DataFrame:
    """Sum |c_ab|² by popcount(a XOR b), in PySCF determinant ordering."""
    from pyscf.fci import cistring
    shape = (comb(norb, nelec[0]), comb(norb, nelec[1]))
    vector = np.asarray(civec)
    if vector.shape != shape or not np.isfinite(vector).all():
        raise ValueError('CI vector shape/values do not match the declared space')
    weights = np.abs(vector) ** 2
    norm = float(weights.sum())
    if not np.isclose(norm, 1.0, atol=1e-8, rtol=0):
        raise ValueError(f'CI vector is not normalized: {norm}')
    alpha = cistring.make_strings(range(norb), nelec[0])
    beta = cistring.make_strings(range(norb), nelec[1])
    sectors = np.fromiter((int(a ^ b).bit_count() for a in alpha for b in beta),
                          dtype=np.int16, count=vector.size).reshape(shape)
    return pd.DataFrame([dict(seniority=int(s), weight=float(weights[sectors == s].sum()),
                              dimension=int((sectors == s).sum())) for s in np.unique(sectors)])


def run(study: Study, refs: Mapping[str, Any], *, output_dir: str | Path | None = None) -> pd.DataFrame:
    """Seniority weights of every declared frame, from the cached FCI vectors, and of the DMRG states at the bond dimensions
    of ``[diagnostics] dmrg_bond_dims``: ``csv/seniority_weights.csv`` (``source``: FCI or ``DMRG BD=<bond dimension>``; for DMRG rows also the largest discarded weight and the block2 version).
    External energy-only references have no FCI vector and are omitted from the FCI rows."""
    from .dmrg import dmrg_weights
    output = Path(output_dir or study.output_dir)
    rows = []
    for name, ref in refs.items():
        system = study.systems[name]
        for frame in system.frames:
            path = system.fcidump(frame)
            if frame in ref.frames:
                result = ref.frames[frame]
                for row in sector_weights(result.civec(), norbitals(path), system.nelec).to_dict('records'):
                    rows.append(dict(system=name, frame=frame, source=FCI, energy=result.energy, fcidump_sha256=result.sha256, **row))
            singlet = system.nelec[0] == system.nelec[1]        # the DMRG state is a spin-adapted singlet
            for bond_dim in study.sections.get('diagnostics', {}).get('dmrg_bond_dims', []) if singlet else []:
                table = dmrg_weights(path, system.nelec, bond_dim, output / 'cache' / 'dmrg')
                rows += [dict(system=name, frame=frame, source=f'DMRG BD={bond_dim}', energy=row.energy, fcidump_sha256=row.fcidump_sha256,
                              seniority=row.seniority, weight=row.weight, dimension=row.dimension, discarded_weight=row.discarded_weight, block2=row.block2)
                         for row in table.itertuples()]
    table = pd.DataFrame(rows, columns=['system', 'frame', 'source', 'energy', 'fcidump_sha256', 'seniority', 'weight', 'dimension', 'discarded_weight', 'block2'])
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    table.to_csv(output / 'csv' / 'seniority_weights.csv', index=False)
    return table


@analysis_step(position=90)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The seniority weights of the FCI and DMRG states."""
    run(inputs.study, inputs.references, output_dir=inputs.output)
