"""A main.py --rotation_resume_from file for one of job 3152156's six rotations stopped by the wall time, from the final snapshot
read out of the live processes (jobs/3152156_final_snapshot_2026-12-20/, see its README.md).

The file holds orbital_rotation (U_replicate<r>_b<b>.npy: the product of the finished cycles' rotations, relative to the input
FCIDUMP's orbitals), energy_history (the finished cycles' e_diag), gradient_method (the stopped call's --rotation_gradient_method)
and converged=False. No fingerprints: the stopped runs recorded none, so the resume relies on its energy check alone (the ground
state in the U-rotated orbitals over the rebuilt determinant set must reproduce the last stored energy).

The energies are taken at full precision from the py-spy dump of the same process (`energy_history: [...]`, Python's repr, which
round-trips the float64), and checked against table.md (8 decimals) and its cycles-done count; table.md alone is too coarse
(5e-9 Ha rounding) for the resume check at --eigensolver_tol 1e-8.

python experiments/fe2s2_22e16o_postprocessing_trillium_2026-12-18/rotation_resume_from_snapshot.py <replicate> <b> <output .npz>
  [--snapshot DIR]  (default: jobs/3152156_final_snapshot_2026-12-20 next to this file)
The output may not be inside the snapshot directory (the snapshot is kept as read).
"""
import argparse
import ast
import json
import os
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SNAPSHOT = HERE / 'jobs' / '3152156_final_snapshot_2026-12-20'
TABLE_ROUNDING_HA = 0.5e-8      # table.md prints 8 decimals


def _dump_of(snapshot: Path, replicate: int, b: int) -> Path:
    """The py-spy dump (tri<node>_<pid>.txt) whose header names this replicate and b."""
    found = []
    for dump in sorted(snapshot.glob('tri*_*.txt')):
        head = dump.read_text().splitlines()[:6]
        if f'fixed_shots {b}' in head and f'replicate_{replicate}' in head:
            found.append(dump)
    if len(found) != 1:
        raise ValueError(f'{len(found)} dumps for replicate {replicate}, b {b} in {snapshot}')
    return found[0]


def _table_row(snapshot: Path, replicate: int, b: int):
    """(cycles done, energies) of the table.md row of this replicate and b."""
    for line in (snapshot / 'table.md').read_text().splitlines():
        cells = [c.strip() for c in line.strip().strip('|').split('|')]
        if len(cells) < 6 or not cells[0].isdigit():
            continue
        if int(cells[0]) == replicate and int(float(cells[1])) == b:
            done = int(cells[5])
            energies = [float(c) for c in cells[6:] if c not in ('', '—', '-')]
            return done, energies
    raise ValueError(f'no table.md row for replicate {replicate}, b {b}')


def resume_payload_from_snapshot(snapshot: Path, replicate: int, b: int) -> dict:
    """The arrays of the resume file of (replicate, b), checked against every copy the snapshot keeps."""
    snapshot = Path(snapshot)
    dump = _dump_of(snapshot, replicate, b)
    text = dump.read_text()
    [history] = re.findall(r'^\s*energy_history: (\[.*\])\s*$', text, flags=re.M)
    energy_history = [float(e) for e in ast.literal_eval(history)]
    [method] = re.findall(r'--rotation_gradient_method (\S+)', text)

    done, table_energies = _table_row(snapshot, replicate, b)
    if len(energy_history) != done or len(table_energies) != done:
        raise ValueError(f'{dump.name}: {len(energy_history)} energies in the dump, {len(table_energies)} in table.md, '
                         f'{done} cycles done')
    worst = max(abs(a - t) for a, t in zip(energy_history, table_energies))
    if worst > TABLE_ROUNDING_HA + 1e-12:
        raise ValueError(f'{dump.name}: the dump and table.md differ by {worst:.3g} Ha')

    U = np.load(snapshot / f'U_replicate{replicate}_b{b}.npy')
    arrays = json.loads(dump.with_suffix('.arrays.json').read_text())['U']
    if not np.array_equal(U, np.asarray(arrays['values'], dtype=np.float64).reshape(arrays['shape'])):
        raise ValueError(f'U_replicate{replicate}_b{b}.npy differs from {dump.with_suffix(".arrays.json").name}')
    n = U.shape[0]
    if U.shape != (n, n) or np.max(np.abs(U.T @ U - np.eye(n))) > 1e-12:
        raise ValueError(f'U_replicate{replicate}_b{b}.npy is not an orthogonal square matrix')
    return dict(orbital_rotation=np.asarray(U, dtype=np.float64), energy_history=np.asarray(energy_history, dtype=np.float64),
                gradient_method=np.array(method), converged=np.array(False))


def write_resume_file(payload: dict, output: Path, snapshot: Path = SNAPSHOT) -> Path:
    """Write ``payload`` as ``output`` (.npz); refused inside the snapshot directory or over an existing file."""
    output = Path(output).resolve()
    if Path(snapshot).resolve() in output.parents:
        raise ValueError(f'{output} is inside the snapshot directory {snapshot}; write it elsewhere')
    if output.suffix != '.npz':
        raise ValueError(f'{output}: give a .npz path')
    if output.exists():
        raise ValueError(f'{output} exists; not overwritten')
    with open(output, 'xb') as f:
        np.savez(f, **payload)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('replicate', type=int)
    parser.add_argument('b', type=int)
    parser.add_argument('output')
    parser.add_argument('--snapshot', default=str(SNAPSHOT))
    args = parser.parse_args()
    payload = resume_payload_from_snapshot(Path(args.snapshot), args.replicate, args.b)
    path = write_resume_file(payload, Path(args.output), Path(args.snapshot))
    print(f'{path}: {len(payload["energy_history"])} cycles, last E = {float(payload["energy_history"][-1])!r}, '
          f'gradient_method {payload["gradient_method"]}')


if __name__ == '__main__':
    main()
