"""Uniform-sampling control for the split-spin SQD baselines: every determinant of the (n_alpha, n_beta) sector equally
likely, drawn with the rng.choice call of standard_sqd.py, solved with its split-spin solve (standard_skqd.split_spin_solve).
A post-hoc control of the LUCJ/SKQD sample-quality grid (DECLARED_DESIGN.md, amendment 6): it tells a flatter sampler apart
from a better one. Stdout ends like standard_sqd.py's split-spin branch: unique sampled determinants, product dimension, energy.

    .venv/bin/python experiments/uniform_determinant_sampling_control.py FCIDUMP --shots 10000 --seed 1 --eigensolver_tol 1e-08
"""
import argparse
import sys
from pathlib import Path

import ffsim
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from standard_sqd import ffsim_string_to_alpha_beta  # noqa: E402
from experiments.standard_skqd import split_spin_solve  # noqa: E402

parser = argparse.ArgumentParser()
parser.add_argument("fcidump")
parser.add_argument("--shots", type=int, required=True)
parser.add_argument("--seed", type=int, required=True)
parser.add_argument("--eigensolver_tol", type=float, default=None)
args = parser.parse_args()

mol_data = ffsim.MolecularData.from_fcidump(args.fcidump)
norb, nelec = mol_data.norb, mol_data.nelec
dim = ffsim.dim(norb, nelec)
rng = np.random.default_rng(args.seed)
chosen_amplitudes = np.unique(rng.choice(range(dim), size=args.shots, p=np.full(dim, 1.0 / dim)))
strings = ffsim.addresses_to_strings(chosen_amplitudes, norb=norb, nelec=nelec, bitstring_type=ffsim.BitstringType.STRING)
ci_dets = [ffsim_string_to_alpha_beta(x, norb) for x in strings]
ci_strs_a = sorted({a for a, _ in ci_dets})
ci_strs_b = sorted({b for _, b in ci_dets})
energy, _, _ = split_spin_solve(args.fcidump, ci_strs_a, ci_strs_b, args.eigensolver_tol)
print(len(chosen_amplitudes))
print(len(ci_strs_a) * len(ci_strs_b))
print(energy)
