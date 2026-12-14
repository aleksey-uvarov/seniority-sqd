# Sampling from the FCI state and from FCI projected on the QSENSE sectors: N2 and Fe2S2 (10e,10o)

Report of two studies, merged on 2026-11-02:

- **This folder (main).** Shots drawn from the FCI state, and from FCI projected on each QSENSE sector, against the recorded QSENSE runs. Started 2026-10-30; uniform arm and post-rotation energies added 2026-11-02.
- **[FCI-informed sampling laws](../optimizing_sampling_wave_functions_with_fci_2026-10-31/README.md) (supporting).** Given FCI, what is the best law to sample from? Run 2026-10-31.

Nothing is committed.

## The questions

1. Does sampling from the **FCI state** give lower energies and fewer SDs than sampling from our QSENSE (UCSF) states, uniformly and adaptively?
2. Does sampling from **FCI projected on each sector**, first uniformly and then adaptively, improve on them too?
3. Does any of it **beat HCI**?

## Answers

All at R = 3, geometric means of 3 replicates. Each value pair is before / after the orbital rotation; each triple is N2 1.50 Å / N2 2.50 Å / Fe2S2. Every ratio is written numerator / denominator.

1. **FCI state against QSENSE: yes on both counts. By far against uniform QSENSE; against adaptive QSENSE, SDs adaptive QSENSE / FCI state = 1.2–2.6.**
   - **Against uniform QSENSE**, at the error uniform QSENSE reaches with 1e7 shots:
     - SDs, uniform QSENSE / FCI state = 20.8 / 19.6 / 4.7 before rotation, 17.7 / 15.2 / 4.8 after.
     - The FCI state gets there with 1.7e5–3.3e5 shots instead of 1e7.
   - **Against adaptive QSENSE**, at the error adaptive QSENSE reaches with 1e7 shots:
     - SDs, adaptive QSENSE / FCI state = 1.97 / 2.57 / 1.28 before, 1.96 / 2.34 / 1.19 after.
     - At equal shots (1e7), error, adaptive QSENSE / FCI state = 1.8 / 11 / 15.
2. **Projected FCI against QSENSE: energy yes, SDs only a little.**
   - **Uniform:**
     - SDs, uniform QSENSE / uniform projected FCI = 3.3 / 2.5 / 1.5, at uniform QSENSE's 1e7 error.
     - Error at 1e7, the same ratio = 2.0 / 2.1 in N2.
     - Uniform shots stay a poor allocation, though. In N2 uniform projected FCI never reaches adaptive QSENSE's error by 1e7 shots. In Fe2S2 it reaches near-FCI energies only by drawing nearly the whole space (61,077 of 63,504 SDs at 1e7).
   - **Adaptive:**
     - Error at 1e7, adaptive QSENSE / adaptive projected FCI = 4.0 / 16 / 2.2 before, 3.9 / 12 / 2.2 after.
     - SDs at adaptive QSENSE's error, the same ratio = only 1.04 / 1.27 / 1.34 before, 1.04 / 1.14 / 1.21 after.
     - Shots, adaptive QSENSE / adaptive projected FCI = 5.6–1,200.
   - **What limits it:** in N2, the shot allocation, since the FCI state is the same law inside each sector with shots ∝ sector weight. In Fe2S2, the admitted sectors: projected FCI sits on their floor.
3. **HCI: not beaten by sampling the FCI state or its projections.** All at adaptive QSENSE's error:
   - **N2:**
     - SDs, FCI state / spin-closed HCI = 1.06 / 1.07 at 1.50 Å, 1.14 / 0.96 at 2.50 Å: level.
     - SDs, FCI state / plain HCI = 1.3–1.4.
     - SDs, adaptive projected FCI / closed HCI = 1.96–2.32.
   - **Fe2S2:** SDs, FCI state / plain HCI (AF seed) = 0.68 / 0.64. But plain HCI is spin-broken there and spin-closed HCI is unresolved at these sizes, so this is not a claim of beating HCI.
   - **Only the supporting study's law gets below HCI,** and it uses FCI to choose configurations (water-filling on e_C/|C|; below).
4. **The orbital rotation changes no answer.**
   - It lowers QSENSE more than the FCI arms: N2 2.50 Å adaptive 0.419 → 0.295 mHa, against 0.026 → 0.026 for projected FCI.
   - So the gaps shrink a little after rotation, but every ordering above holds.

Everything here knows FCI: it bounds what better states could do inside this pipeline, noiseless, at 10 orbitals. It is not a method a run can use.

### Figures

Two per system, one before and one after the rotation. Each shows error against shots (left) and against SDs (right) at R = 3; HCI is the same unrotated grid in both.

| System | Before rotation | After rotation |
|---|---|---|
| N2 1.50 Å | [figure](figures/n2_10o10e_1.50A_error_vs_shots_and_sds_before_rotation_rounds3.png) | [figure](figures/n2_10o10e_1.50A_error_vs_shots_and_sds_after_rotation_rounds3.png) |
| N2 2.50 Å | [figure](figures/n2_10o10e_2.50A_error_vs_shots_and_sds_before_rotation_rounds3.png) | [figure](figures/n2_10o10e_2.50A_error_vs_shots_and_sds_after_rotation_rounds3.png) |
| Fe2S2 | [figure](figures/fe2s2_10o10e_error_vs_shots_and_sds_before_rotation_rounds3.png) | [figure](figures/fe2s2_10o10e_error_vs_shots_and_sds_after_rotation_rounds3.png) |

## What was compared

| Arm | States sampled | Sectors that get shots | Shots per sector | Rounds |
|---|---|---|---|---|
| **QSENSE, uniform** (recorded runs) | UCSF states, fixed-reference angles | Every UCSF state: Ω ∈ {0, 2, 4, 6} in N2 (the owner's choice for the uniform arm, 2026-10-31), every seniority in Fe2S2 | The same for every state | One batch |
| **QSENSE, adaptive** (recorded runs, the headline) | UCSF states, psi_0-referenced angles | Adaptive sector admission: a sector enters when its D_res > 1e-6 Ha², every seniority | Adaptive shot allocation: exact PT without amplitude access | R = 3 or 5 |
| **Projected FCI, uniform** | P_s\|FCI⟩ / ‖P_s\|FCI⟩‖ in each sector | As QSENSE, uniform | The same for every state | One batch |
| **Projected FCI, adaptive** | P_s\|FCI⟩ / ‖P_s\|FCI⟩‖ in each sector | As QSENSE, adaptive (admission reacts to what these states draw) | As QSENSE, adaptive | R = 3 or 5 |
| **FCI state** | \|c_d\|² over every SD | No sectors | No allocation | One batch |
| **HCI** (reference, no sampling) | | | | |

- **After the draw**, every arm follows the pipeline: spin completion, then the lowest singlet on the SDs (tol 1e-8) in the FCIDUMP orbitals. That is the energy **before rotation**.
- **After rotation**: the pipeline's final orbital rotation of that state (main.py `--rotate_orbitals`: micro-CASSCF on the fixed SDs, analytical gradient, singlet re-solves, at most 20 macro-iterations). 444 of 504 of this folder's arm cells stop at 20 unconverged, as the recorded runs do. The recorded runs' values come from their records; this folder's arms are rotated with the same code.
- **HCI is never rotated**, as in the paper's figures. Plain HCI is the lowest root of any spin; "closed" is each HCI state completed under spin, a fairer rival since every arm here is spin-complete.
- **Projected states.** A sector whose FCI amplitudes are all zero (symmetry-forbidden in N2) has no projected state and leaves the pool. The uniform pool gives N / (states in the pool) shots to each state.
- **Cases.**
  - N2 (10e,10o) at 1.50 and 2.50 Å with every seniority, since the paper's algorithm has no global seniority cap, and Fe2S2 (10e,10o).
  - Capped N2 (seniority ≤ 6) is in [Appendix A](#appendix-a-n2-with-the-global-seniority-cap-6).
  - Adaptive arms at R = 3 (figures and main tables) and R = 5 (tables).
  - 3 replicates everywhere.
- **Budgets.** Recorded runs: 1e4–1e7 shots. This folder's sampled arms: 1e3–1e7 in half-decades, the FCI state up to 1e8.
- **Where the recorded runs come from.**
  - No-cap N2: `studies/n2_10o_end_to_end.toml`, the uncapped study of 2026-10-31. It reproduces the earlier no-cap runs of the but_why follow-up at 1e7 bit for bit.
  - Fe2S2: `studies/fe2s2_10o_end_to_end.toml`.

Terms:

- **S**: the SDs of the final solve.
- **A**: every SD of a run's admitted sectors.
- **Floor**: the error of the lowest singlet on A, which no draw from those sectors can beat.
- **Error**: E − E_FCI, in mHa.
- **Geometric means** are over the 3 replicates.
- **Sizes and shots at a target error** are interpolated log-log between budgets on the geometric means. "≤" marks a curve that already starts below the target, so its value is an upper bound.
- **HCI at a target error** is the smallest converged state on its threshold grid at or below the target.
- **Ratios** are always written numerator / denominator.

## Results

R = 3 unless stated. Before / after rotation in every cell that has two values.

### At 1e7 shots

Geometric means of the 3 replicates (`tables/per_replicate_at_1e7_shots.csv` has each one).

| Arm | N2 1.50 Å: SDs | N2 1.50 Å: error (mHa) | N2 2.50 Å: SDs | N2 2.50 Å: error (mHa) | Fe2S2: SDs | Fe2S2: error (mHa) |
|---|---|---|---|---|---|---|
| QSENSE, uniform | 34,929 | 1.392 / 0.951 | 35,625 | 1.350 / 0.843 | 58,144 | 0.284 / 0.281 |
| QSENSE, adaptive | 10,147 | 0.129 / 0.126 | 8,253 | 0.419 / 0.295 | 13,099 | 0.460 / 0.450 |
| Projected FCI, uniform | 11,606 | 0.686 / 0.574 | 20,827 | 0.654 / 0.650 | 61,077 | < 0.001 / < 0.001 |
| Projected FCI, adaptive | 11,237 | 0.032 / 0.032 | 9,283 | 0.026 / 0.026 | 14,884 | 0.207 / 0.202 |
| FCI state | 6,139 | 0.071 / 0.071 | 5,837 | 0.038 / 0.037 | 24,762 | 0.032 / 0.031 |
| QSENSE, adaptive, R = 5 | 10,730 | 0.075 / 0.075 | 8,958 | 0.242 / 0.204 | 16,439 | 0.380 / 0.375 |
| Projected FCI, adaptive, R = 5 | 12,028 | 0.020 / 0.020 | 10,513 | 0.012 / 0.012 | 18,539 | 0.098 / 0.095 |

| Error at 1e7 shots, numerator / denominator | N2 1.50 Å | N2 2.50 Å | Fe2S2 |
|---|---|---|---|
| QSENSE uniform / FCI state | 19.5 / 13.4 | 35.6 / 22.7 | 8.9 / 9.0 |
| QSENSE adaptive / FCI state | 1.80 / 1.78 | 11.1 / 7.9 | 14.5 / 14.4 |
| QSENSE uniform / projected FCI uniform | 2.03 / 1.66 | 2.07 / 1.30 | above 9,000 (projected FCI uniform reaches FCI with 96 % of the space) |
| QSENSE adaptive / projected FCI adaptive | 4.0 / 3.9 | 16.4 / 11.6 | 2.23 / 2.22 |
| QSENSE adaptive / projected FCI adaptive, R = 5 | 3.7 / 3.7 | 19.4 / 16.4 | 3.9 / 4.0 |

At equal shots every better state lowers the error. Sizes at 1e7 against adaptive QSENSE:

- SDs, adaptive projected FCI / adaptive QSENSE = 1.11 / 1.12 in N2.
- SDs, FCI state / adaptive QSENSE = 0.61 / 0.71 in N2 and 1.89 in Fe2S2.

### SDs at equal error

The targets are the errors the recorded runs reached at 1e7 shots:

| Recorded run at 1e7 shots | N2 1.50 Å (mHa) | N2 2.50 Å (mHa) | Fe2S2 (mHa) |
|---|---|---|---|
| Uniform QSENSE | 1.392 / 0.951 | 1.350 / 0.843 | 0.284 / 0.281 |
| Adaptive QSENSE | 0.129 / 0.126 | 0.419 / 0.295 | 0.460 / 0.450 |

| SDs, numerator / denominator | At the error of | N2 1.50 Å | N2 2.50 Å | Fe2S2 |
|---|---|---|---|---|
| **Q1** QSENSE uniform / FCI state | QSENSE uniform | 20.8 / 17.7 | 19.6 / 15.2 | 4.7 / 4.8 |
| **Q1** QSENSE adaptive / FCI state | QSENSE adaptive | 1.97 / 1.96 | 2.57 / 2.34 | 1.28 / 1.19 |
| **Q1** QSENSE adaptive / FCI state, R = 5 | QSENSE adaptive, R = 5 | 1.78 / 1.78 | 2.42 / 2.35 | 1.48 / 1.56 |
| **Q2** QSENSE uniform / projected FCI uniform | QSENSE uniform | 3.3 / 3.2 | 2.5 / 1.9 | 1.50 / 1.56 |
| **Q2** QSENSE adaptive / projected FCI adaptive | QSENSE adaptive | 1.04 / 1.04 | 1.27 / 1.14 | 1.34 / 1.21 |
| **Q2** QSENSE adaptive / projected FCI adaptive, R = 5 | QSENSE adaptive, R = 5 | 1.02 / 1.02 | 1.17 / 1.14 | 1.46 / 1.52 |
| **Q2** projected FCI uniform / projected FCI adaptive | QSENSE adaptive | uniform never reaches it | uniform never reaches it | 3.4 / 3.3 |
| **Q3** FCI state / HCI closed under spin (HF seed) | QSENSE adaptive | 1.06 / 1.07 | 1.14 / 0.96 | closed HCI unresolved |
| **Q3** FCI state / plain HCI (HF seed; Fe2S2 AF seed) | QSENSE adaptive | 1.40 / 1.38 | 1.39 / 1.34 | 0.68 / 0.64 |
| **Q3** projected FCI adaptive / HCI closed under spin | QSENSE adaptive | 2.0 / 2.0 | 2.3 / 2.0 | |

Above 1 the denominator needs fewer SDs. HCI is the same unrotated grid in both columns. Only the target moves with the rotation.

The same comparisons in SDs, with shots in brackets (sizes and shots of every curve at every target: `tables/sds_and_shots_at_target_errors.csv`):

| At the error of adaptive QSENSE at 1e7 | N2 1.50 Å | N2 2.50 Å | Fe2S2 |
|---|---|---|---|
| QSENSE, uniform | not reached by 1e7 | not reached by 1e7 | ≤ 34,203 (1e4) |
| QSENSE, adaptive | 10,147 / 10,147 (1e7) | 8,253 / 8,253 (1e7) | 13,099 (1e7) / 11,404 (4.5e4) |
| Projected FCI, uniform | not reached by 1e7 | not reached by 1e7 | 33,461 / 31,176 (9e3) |
| Projected FCI, adaptive | 9,769 / 9,792 (1.8e6) | 6,518 / 7,217 (5.4e5 / 1.0e6) | 9,770 / 9,386 (8e3) |
| FCI state | 5,164 / 5,183 (4.7e6) | 3,205 / 3,523 (8.6e5 / 1.2e6) | 10,260 / 9,594 (1.3e5 / 9.7e4) |
| FCI state, no spin completion (lowest root of any spin) | 3,387 | 1,960 | 8,341 |
| HCI, plain | 3,700 / 3,754 | 2,300 / 2,636 | 15,023 (AF), 12,606 (AF iterate), 20,089 (HF) |
| HCI, closed under spin | 4,856 / 4,856 | 2,812 / 3,678 | unresolved (grid starts at 24,188 SDs, 0.047 mHa) |

| At chemical accuracy (1.6 mHa) | N2 1.50 Å | N2 2.50 Å | Fe2S2 |
|---|---|---|---|
| QSENSE, uniform | 33,983 / 31,955 | 31,406 / 23,427 | ≤ 34,203 (1e4) |
| QSENSE, adaptive | 5,705 / 4,585 | 3,600 / 3,014 | ≤ 10,097 (1e4) |
| Projected FCI, uniform | 10,120 / 9,648 | 12,560 / 11,715 | 27,014 / 13,301 |
| Projected FCI, adaptive | 4,875 / 4,579 | 2,933 / 2,789 | ≤ 6,029 (1e3) |
| FCI state | 1,530 / 1,354 | 1,625 / 1,553 | 4,796 / ≤ 2,062 (1e3) |
| HCI, plain | 1,023 | 1,502 | 1,640 (AF seed, ⟨S²⟩ 2.57), 4,825 (HF) |
| HCI, closed under spin | 1,257 | 1,518 | unresolved |

Notes:

- **Fe2S2 adaptive QSENSE after rotation is lowest at 1e5 shots** (0.409 mHa, 12,166 SDs), not at 1e7 (0.450 mHa). The unconverged rotation gains more on the smaller set (0.485 → 0.409 against 0.460 → 0.450). So its own curve first reaches its 1e7 error at 11,404 SDs.
- **The N2 uniform arms are limited to Ω ≤ 6** by the uniform baseline's definition. Their floor from the cap is 0.341 and 0.164 mHa before rotation. They stay above it (0.65–1.39 mHa at 1e7), so the cap is not what stops them at these budgets. The FCI state has no cap.
- **Adaptive QSENSE beats projected FCI with uniform shots.** It needs fewer SDs at uniform QSENSE's error (5,885 against 10,456 at N2 1.50 Å; 4,348 against 14,248 at 2.50 Å) and reaches errors uniform projected FCI does not. So in N2 the allocation matters more than the state.
- **Spin completion costs the FCI state SDs.** In N2, SDs with spin completion / without = 1.52 / 1.64. Without it, the FCI state is below plain HCI (3,387 and 1,960 against 3,700 and 2,300 SDs) but spin-broken. Shots, without / with spin completion = 5.5 / 4.3.

### Why projected FCI barely shrinks S: allocation in N2, sectors in Fe2S2

In N2, A (the admitted sectors) holds all but 1e-6 of the FCI weight. The FCI state is then the projected states' law inside each sector, with shots ∝ sector weight instead of exact PT's allocation. So the gap, SDs adaptive projected FCI / FCI state = 1.75–2.06 at adaptive QSENSE's error (R = 3 and 5, before and after rotation), is the allocation.

In Fe2S2, S of projected FCI adaptive sits on E(A) before and after rotation, so only more sectors would help:

| Fe2S2, 1e7 shots | Recorded QSENSE, R = 3 | Projected FCI adaptive, R = 3 | Recorded QSENSE, R = 5 | Projected FCI adaptive, R = 5 |
|---|---|---|---|---|
| SDs in A | 14,652 | 15,012 | 18,372 | 18,652 |
| Floor E(A) − E_FCI (mHa) | 0.212 / 0.207 | 0.207 / 0.203 | 0.102 / 0.099 | 0.098 / 0.095 |
| Error of S (mHa) | 0.460 / 0.450 | 0.207 / 0.203 | 0.380 / 0.375 | 0.098 / 0.095 |

No-cap N2 floors are at most 0.004 mHa. All 60 floors, with the capped cases: `tables/sector_floors_at_1e7_shots.csv`.

## Supporting: FCI-informed sampling laws (study of 2026-10-31)

Given FCI, which law minimizes energy and SDs? Here a "configuration" C is a spatial orbital occupation: spin completion brings a drawn SD's whole C, so a sampling wave function decides a law over configurations. Its importance is its first-order removal penalty, e_C = c_C^T (H_CC − E_FCI) c_C. The three proposals:

1. **Sharpened FCI amplitudes, q_d ∝ |c_d|^(2α).** Rejected: it only trades shots for SDs.
2. **The law that minimizes expected missing energy plus a price λ per SD:** x_C = max(0, ln((e_C − λ|C|)/μ)) expected draws ("water-filling"). It is nearly flat over the kept configurations and zero elsewhere. The simpler q_C ∝ e_C/|C| ("energy per SD") was also tested.
3. **The same pair-rotation circuits with trained angles.** (a) Angles fit to FCI's configuration law, in the adaptive pipeline. (b) Angles and shots per sector trained together for proposal 2's objective.

All arms are before rotation, R = 3, 3 replicates. The no-sampling references take whole configurations by decreasing e_C/|C|, or by backward elimination. [Figures, one per system](figures/n2_10o10e_1.50A_fci_informed_sampling_laws_error_vs_sds.png) (also `n2_10o10e_2.50A_…`, `fe2s2_10o10e_…`). Left panel: only the sector states change. Right panel: law and shots chosen together.

| SDs (shots), before rotation | At adaptive QSENSE's error, N2 1.50 Å | N2 2.50 Å | Fe2S2 | At chemical accuracy, N2 1.50 Å | N2 2.50 Å | Fe2S2 |
|---|---|---|---|---|---|---|
| QSENSE, adaptive | 10,147 (1e7) | 8,253 (1e7) | 13,099 (1e7) | 5,705 (1.3e5) | 3,600 (2.5e4) | ≤ 10,097 (1e4) |
| Projected FCI, adaptive | 9,769 (1.8e6) | 6,518 (5.4e5) | 9,770 (8e3) | 4,875 (4.1e4) | 2,933 (1.3e4) | ≤ 6,029 (1e3) |
| FCI state | 5,164 (4.7e6) | 3,205 (8.6e5) | 10,260 (1.3e5) | 1,530 (1.5e5) | 1,625 (1.2e5) | 4,796 (9.5e3) |
| P1 sharpened, α = 1.5, one batch | not by 1e8 (lowest 1.41 mHa) | not by 1e8 (0.69) | 9,754 (2.4e7) | 1,251 (7.4e7) | 1,281 (1.4e7) | 4,335 (5.0e5) |
| P2 energy per SD, in the adaptive pipeline | 8,246 (3.2e5) | 5,631 (1.2e5) | ≤ 10,484 (1e4) | ≤ 3,633 (1e4) | ≤ 2,921 (1e4) | ≤ 10,484 (1e4) |
| P2 energy per SD, one batch | 4,600 (2.9e6) | 2,579 (7.8e5) | 9,825 (6.1e3) | 1,206 (9.9e4) | 1,228 (1.0e5) | ≤ 5,051 (1e3) |
| **P2 water-filling, 1e4 shots** | **3,777** | **2,138** | **8,001** | **889** | **898** | **3,466** |
| P3a angles fit to FCI, in the adaptive pipeline | 10,987 (7.5e6) | 7,128 (9.9e5) | ≤ 10,688 (1e4) | 5,878 (1.2e5) | 2,824 (1.2e4) | ≤ 10,688 (1e4) |
| **P3b angles and shots trained** | **3,982 (3.8e6)** | **2,192 (1.1e7)** | **8,215 (1.9e3)** | **913 (2.9e6)** | **925 (9.9e5)** | **3,685 (8.7e2)** |
| No sampling: ranked by e_C/\|C\| | 3,776 | 2,138 | 8,009 | 894 | 896 | 3,455 |
| HCI, plain | 3,700 | 2,300 | 15,023 (AF) | 1,023 | 1,502 | 1,640 (AF, spin-broken) |
| HCI, closed under spin | 4,856 | 2,812 | unresolved | 1,257 | 1,518 | unresolved |

What the supporting study adds to the three questions:

- **Changing only the sector states does not shrink S.** Inside the adaptive pipeline, energy-per-SD states reach 0.008 / 0.011 / 0.207 mHa at 1e7 shots. That is below projected FCI in N2, but at 11.9k / 9.9k / 14.9k SDs. Size needs the shots per sector chosen with the law.
- **With both chosen, sampling becomes selection.** SDs, water-filling / selecting configurations outright by e_C/|C| = 0.99–1.003. At adaptive QSENSE's error it beats plain HCI at 2.50 Å and in Fe2S2 and ties it at 1.50 Å (3,777 against 3,700 SDs); at chemical accuracy it beats N2 HCI (889 and 898 against 1,023 and 1,502 SDs). It needs 1e4 shots instead of 1e7. The kept law is nearly flat: near chemical accuracy the largest share of shots on one configuration is 0.43 % / 0.41 % / 1.2 %, against 79.6 % / 12.2 % / 90.7 % under the Born law.
- **The existing gates can do it.** SDs, P3b / water-filling = 1.02–1.06. Its cost in N2 is shots: nearly all go to the 25-angle seniority-0 sector, which cannot be flat over its 252 pair states.
- **Fitting angles to FCI alone is not enough.** P3a raises the classical fidelity of the configuration law (weighted by sector FCI weight) from 0.916 / 0.793 / 0.994 to 0.998 / 0.990 / 0.997. It makes 115 / 208 / 175 unreachable configurations reachable (11 left at 2.50 Å). Yet S stays large, and at 1.50 Å the error at adaptive QSENSE's size is worse (0.222 against 0.129 mHa). In Fe2S2, any state without the π/4 cap's exact zeros reaches the sector floor (0.207 mHa).

## Checks

- **Controls.**
  - 7 adaptive cells: the recorded UCSF states through this folder's pipeline code.
  - 10 uniform cells, which are 6 distinct runs, since the uncapped and capped studies share their uniform arm.
  - Every control gives the recorded SDs in the same order, the same shots per state in every round, and the recorded energy before rotation within 9e-14 Ha.
- **Rotation against the records.** 12 controls agree with the recorded E_after within 6e-11 Ha; the other 5 differ by 4e-7 to 3e-6 Ha (0.003 mHa at most).
  - The cause: the rotation stops at 20 macro-iterations unconverged, and where it stops depends on the order of the determinants. On the capped control, the record's own order lands 2.9e-8 Ha from the record and the sorted order 1.5e-6 Ha.
  - The control tolerance after rotation is therefore 1e-5 Ha.
- **Every cell.** Energy through the full-space Hamiltonian within 1.3e-13 Ha; ⟨S²⟩ ≤ 5e-15 before and after rotation. No rotation raised an energy, and no cell failed.
- **Projected states.** `<P_s|H|P_s>` through the interleaved coefficients against the full-space Hamiltonian, every state of every case: within 4.3e-14 Ha.
- **Floors.** E(A) ≤ E(S) asserted for all 60 floors.
- **The supporting study.**
  - 594 water-filling and P3b sets rebuilt from their seeds match PyCI's own lowest root within 1.8e-10 mHa (`../optimizing_sampling_wave_functions_with_fci_2026-10-31/tables/final_solve_audit.csv`).
  - e_C against the full-space Hamiltonian: within 1.1e-14 Ha.
  - The fast circuit code against the repo's builder: within 1.4e-14.
  - The first-order model predicts the solved error with a median ratio (predicted / solved) of 1.03 / 1.09 / 1.33.
- **Refactor.** The merged tabulate script reproduces the earlier reports' numbers wherever the inputs did not change, e.g. water-filling 3,777 / 2,138 / 8,001 and projected FCI adaptive 9,769 / 6,518 / 9,770 SDs.

## Limits

- **FCI in, bound out.** Every arm except the recorded runs uses the FCI state. Noiseless, 10 orbitals only.
- **HCI knows no FCI and is never rotated.** In Fe2S2, plain HCI below its jump to 15,023 SDs is spin-broken (⟨S²⟩ ≈ 1.5; 2.57 at chemical accuracy). The closed-HCI grid starts at 24,188 SDs and 0.047 mHa, so it does not bound the closed size at these targets. The but_why study's pruned closed states (8,206 SDs at 0.638 mHa, 13,134 at 0.170 mHa) bracket the FCI state and projected FCI adaptive near 0.46 mHa: no claim either way in Fe2S2.
- **The uniform arms in N2 are over Ω ∈ {0, 2, 4, 6}** (the owner's definition of the uniform baseline). The adaptive arms and the FCI state have every seniority. So "FCI state against uniform QSENSE" in N2 also compares coverage.
- **The rotation** stops unconverged at 20 macro-iterations in most cells, as in the recorded runs; its end point is reproducible to about 3e-6 Ha.
- **The supporting arms are before rotation only**, at R = 3.
- **Replicates do not pair.** This folder's arms seed from the cell name; the recorded runs have their own seeds.
- **Not tested:** exact PT with amplitude access (the allocation used is blind to the states' probabilities), and N2 (10e,14o).
- **`notebooks/but_why_lib.py`** was edited by another session on 2026-10-31. One cell per arm recomputed under a newer version was identical; `provenance.json` holds the hash at each stage.
- **The palette validator could not run** (Node is not installed). Colours are the headline blue and red for QSENSE, Okabe-Ito for the rest, and HCI pink and grey; every arm also has its own marker, and projected FCI is dashed.

## Appendix A: N2 with the global seniority cap ≤ 6

The capped headline (`studies/old_adhoc_and_neg/n2_10o_end_to_end_seniority_capped_2026-10-22.toml`) admits sectors of Ω ≤ 6 only. Its uniform arm is the same one as above.

Figures: 1.50 Å [before](figures/n2_10o10e_1.50A_seniority_le6_error_vs_shots_and_sds_before_rotation_rounds3.png) and [after](figures/n2_10o10e_1.50A_seniority_le6_error_vs_shots_and_sds_after_rotation_rounds3.png) the rotation; 2.50 Å [before](figures/n2_10o10e_2.50A_seniority_le6_error_vs_shots_and_sds_before_rotation_rounds3.png) and [after](figures/n2_10o10e_2.50A_seniority_le6_error_vs_shots_and_sds_after_rotation_rounds3.png).

| R = 3, 1e7 shots | 1.50 Å: SDs | 1.50 Å: error (mHa) | 2.50 Å: SDs | 2.50 Å: error (mHa) |
|---|---|---|---|---|
| QSENSE, adaptive, capped | 8,792 | 0.458 / 0.365 | 7,646 | 0.573 / 0.450 |
| Projected FCI, adaptive, capped | 9,778 | 0.371 / 0.298 | 8,614 | 0.182 / 0.182 |
| Floor of the capped admitted sectors | 13,852 | 0.341 / 0.256 | 13,872 | 0.164 / 0.164 |
| FCI state (no cap) | 6,139 | 0.071 / 0.071 | 5,837 | 0.038 / 0.037 |

- **The cap binds.** Projected FCI ends near the cap's floor at both geometries.
- **The rotation lowers that floor at 1.50 Å** (0.341 → 0.256 mHa), because rotated orbitals mix seniorities.
- **SDs, capped QSENSE adaptive / capped projected FCI adaptive,** at capped QSENSE's 1e7 error: 1.07 / 1.04 at 1.50 Å and 1.31 / 1.18 at 2.50 Å.
- **SDs, capped QSENSE adaptive / FCI state**: 2.79 / 2.54 and 2.73 / 2.50.

## What changed from the two earlier reports

- **No-cap N2 reference.** It now reads the official uncapped study, `studies/n2_10o_end_to_end.toml`. Its runs at 1e7 are bit-identical to the follow-up's, and it adds 1e4–1e6.
- **New: uniform arms and the rotation.** Both uniform arms (recorded QSENSE uniform, new projected FCI uniform) and the post-rotation energies of every arm.
- **Dropped: "projected FCI, recorded sectors and shots".** It kept the recorded runs' sectors and shots per sector and changed only the states. At R = 3 it gave the same errors as the adaptive arm (0.030–0.032 against 0.027–0.037 mHa, 0.021–0.026 against 0.019–0.033, 0.212–0.213 against 0.205–0.208). Its one finding, that admission and allocation barely react to better states, is visible in the adaptive arm alone.
- **Moved: the global seniority cap** to Appendix A. The paper's algorithm has none.
- **Merged code.**
  - The two tabulate scripts are now one.
  - The floor and audit scripts are now stages of the runners.
  - Two unused rankings of the supporting study (W_C/|C|, largest |c_d|) were dropped.
  - The old tables and figures were replaced by the ones listed under Files.

## Files

| Path | What |
|---|---|
| `simulate_sampling_from_fci_and_sector_projected_fci.py` | The arms, the rotation and the floors, in stages. One file per finished cell in `cells/` (row; final state `.npz`; per-state rounds `.csv` for adaptive arms), prints in `logs/`, `cells.csv`, `provenance.json` per stage |
| `tabulate_and_plot_sampling_from_fci_and_sector_projected_fci.py` | Every table and figure of this report, from the cells of both studies, the records and the HCI scans; no solves |
| `tables/per_replicate_at_1e7_shots.csv` | Every replicate of the five arms at 1e7 shots: SDs, error before and after the rotation, FCI weight outside S, composition, sectors |
| `tables/sds_and_shots_at_target_errors.csv` | Every curve (both studies, HCI) at four targets (QSENSE uniform and adaptive at 1e7, chemical accuracy, 0.1 mHa), before and after the rotation |
| `tables/error_at_the_recorded_size.csv` | Every curve's error at the sizes of QSENSE uniform and adaptive at 1e7 |
| `tables/sector_floors_at_1e7_shots.csv` | E(A) of the adaptive runs at 1e7, before and after the rotation |
| `tables/first_order_model_against_the_solve.csv`, `tables/circuit_fit_quality.csv` | The supporting study's checks and trained circuits |
| `figures/<system>_error_vs_shots_and_sds_{before,after}_rotation_rounds3` | Two per system (and per capped N2 geometry), one per rotation stage, png and pdf |
| `figures/<system>_fci_informed_sampling_laws_error_vs_sds` | The supporting study, one per system |

Cells of the "projected FCI, recorded sectors and shots" arm (dropped on 2026-11-02, see Limits) are still in `cells/`; no script reads them.

## Reproduce

From the repo root. Cells: about 30 min at 5 jobs for the sampled arms, rotation about 1 h at 4 jobs. A finished cell is never recomputed.

```bash
S=experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30
.venv/bin/python $S/simulate_sampling_from_fci_and_sector_projected_fci.py --stage cells --arms projected_fci_uniform projected_fci_adaptive --shots 1e3 3e3 1e4 3e4 1e5 3e5 1e6 3e6 1e7
.venv/bin/python $S/simulate_sampling_from_fci_and_sector_projected_fci.py --stage cells --arms fci_state --shots 1e3 3e3 1e4 3e4 1e5 3e5 1e6 3e6 1e7 3e7 1e8
.venv/bin/python $S/simulate_sampling_from_fci_and_sector_projected_fci.py --stage cells --arms control_recorded_ucsf_uniform --shots 1e5 1e7 --replicates 2
.venv/bin/python $S/simulate_sampling_from_fci_and_sector_projected_fci.py --stage cells --arms control_recorded_ucsf_states --cases "N2 1.50 A, no seniority cap" Fe2S2 --rounds 5 --replicates 2 --shots 1e7
.venv/bin/python $S/simulate_sampling_from_fci_and_sector_projected_fci.py --stage rotate --jobs 4      # only cells stored before the rotation was part of a cell
.venv/bin/python $S/simulate_sampling_from_fci_and_sector_projected_fci.py --stage floors --jobs 4
# the supporting study's stages: ../optimizing_sampling_wave_functions_with_fci_2026-10-31/README.md
.venv/bin/python $S/tabulate_and_plot_sampling_from_fci_and_sector_projected_fci.py
```

The other five adaptive controls: `--arms control_recorded_ucsf_states --rounds 3 --replicates 2`, at `--shots 1e7` for every case except N2 1.50 Å, seniority ≤ 6, at `--shots 1e5`.
