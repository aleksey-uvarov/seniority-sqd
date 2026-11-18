# One 14-orbital run of the no-pool code: cost (2026-11-18)

Purpose: the 14-orbital row of the cost table (owner, 2026-11-17: yes). One run, no replicate, no comparison of energies:
`main.py` at `ccb4dcf8` (`code_commit.txt`), command in `command.txt`. N2 (10e,14o) 1.50 Å, window 0-13, every seniority, 1e5
shots, R = 5, sector admission from sector 0 at D_res > 1e-6 Ha², states built at admission (no pool, no CSF-span screen),
ψ₀-referenced EN-CSF angles capped at π/5, Fermi-distance pair order, exact PT without amplitude access, spin targeting,
`--sample_only` (no diagonalization of the final subspace, no rotation). Empty cache, one process.

| step | time, s (the program's timers) |
|---|---|
| the seed state (seniority-0 sector: 2,002 determinants, 45 pair rotations) | 678.9 |
| 5 rounds: sampling, H ψ₀ on the generated determinants, admission, 1,215 states built, exact PT scores | 414.0 |
| — of which the ψ₀-referenced builds of the admitted states (222 + 809 + 168 + 16) | 17.9 + 132.2 + 34.4 + 3.0 = 187.5 |
| total | 1,094.1 |

CPU time 1,057.5 s user + 16.6 s system. Peak memory footprint 9.7 GB (`/usr/bin/time -l`; maximum resident set 4.1 GB).
Admitted states by round: 1, 223, 1,032, 1,200, 1,216 (of 519, 4,472, 6,413, 6,572 sectors that H ψ₀ reaches). 64,093
sampled determinants.

The run's elapsed time (2,612 s, 11:40:42-12:24:14) is not a cost: the laptop slept from 11:55 to 12:21 (lid closed,
`pmset -g log`), and the replicate sweep of the final study ran beside it from 11:51. The program's timers
(`time.perf_counter`, which stops during sleep) agree with the CPU time.

Against the stored 14-orbital runs with a pool (`experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/
n2_14o_screened__fifth_pi__fermi_level_distance/1.50`, 2026-11-17: R = 3, every candidate rebuilt, a pool screened at 1e-12):
- per cell at 1e5 shots: 252-300 s there (2 adaptive rounds, 277 + 1,315 candidates rebuilt), 414 s here (4 adaptive rounds,
  1,215 states built). Per adaptive round about the same (125 s and 104 s).
- before the first cell: there the CSF-span solve (15-21 GB, bug ledger O-32) and the pool's warm-up (975 s on 5 workers);
  here the seed state, 679 s on one core, cached for later runs with the same cache folder.
- memory: 9.7 GB here at a bag of about 64,000 determinants; the stored jobs peaked at 2.9-3.0 GB up to 1e8 shots. Not
  measured here at larger budgets. The likely holder is the rectangular operator of `residual_outside_bag` (sampled
  determinants × their single and double excitations), which grows with the bag (bug ledger O-43).
