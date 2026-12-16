# Determinant sets of HCI, UCJ-SQD and SQuAD (2026-12-10)

Owner, 2026-12-10: compare the sets of determinants of the three methods; HCI against SQuAD first; UCJ-SQD's draws (raw) and its
Cartesian-product expansions (A x B, and U x U, the one the benchmark figures draw). Not committed; nothing in `results/` written.

## What is compared

| Method | Set | Source | Replicates |
|---|---|---|---|
| SQuAD | the bag of the last round (the determinants the final diagonalization before the orbital rotation spans) | `round_psi0_*.npz` of the headline arm: exact PT, b = 1e4 (N2 10o), 1e3 ([2Fe-2S]) or 1e6 (N2 14o), eps_1 = 1e-12 Ha (10o) or 1e-5 Ha (14o), D_res 1e-6 (eps_2 = 1e-3 Ha); runs found through `csv/*round_runs.csv` | 7 (10o, [2Fe-2S]), 5 (14o) |
| HCI | the variational space of each threshold of `[benchmark.hci]` (seed hf) | rebuilt, `hci_sets/` (dimension and energy equal `csv/hci.csv`) | deterministic |
| UCJ-SQD | `raw` (distinct draws), `a_times_b`, `pooled` (U x U) | `../ucj_sqd_with_stored_samples_2026-12-10/run_1/samples` | 5 per (shots, reps) |

`compare_determinant_sets.py --systems n2_10o fe2s2 n2_14o` writes `<system>/{pairs,weights,coverage}.csv` and `sanity_checks.txt`;
`summarize.py` writes `summary.txt`. Matching by dimension: the HCI threshold, or the SQuAD round, whose size is nearest on a log scale.
The replicate k of UCJ-SQD and of SQuAD only share a label.

## Sanity checks (all pass: N2 10o 476, [2Fe-2S] 156, N2 14o 647; `sanity_checks.txt`)

- Every rebuilt HCI point equals the report's dimension and energy (1e-8 Ha); the exact (10o) energy equals the report's `E_ref`.
- Every SQuAD bag: electrons, unique strings, bag size equals the recorded one, file belongs to the study's FCIDUMP.
- 10o SQuAD: H in the span of the stored bag has the energy the run recorded (|difference| < 2e-13 Ha, 36 bags): the strings are read right.
- Every UCJ draw: the identity file names the FCIDUMP used; raw / A x B / U x U sizes equal the run records (`SDs_final`, `SDs_pre_split`).
- UCJ U x U: `standard_sqd.py`'s own solver on the set read here gives the energy the run recorded (1e-6 Ha), in every frame.
- N2 10o: reading orbital p as bit p captures 0.67-0.98 of the exact state, bit-reversed reading below 5e-9. In [2Fe-2S] this test cannot tell
  (the UCJ draws hold ~1 % of the exact state; they are not the AF state), so the energy check above carries it. Said in the NOTE line.

## Caveats

- SQuAD's reported energy is after a final orbital rotation; the bag compared here is the set before it, in the study's orbitals.
- [2Fe-2S]: UCJ-SQD is in the `reopt` frame, SQuAD in `CASSCF`: their sets are in other orbitals, so UCJ against SQuAD is flagged
  `same_frame = False` and means little. UCJ against HCI uses HCI rebuilt in the UCJ frame.
- 14 orbitals: the HCI thresholds (1e-2 .. 1e-4 Ha) end at 3-9.5e4 determinants, below the SQuAD bags (1.9-3.5e5), so "nearest dimension" is the
  tightest threshold, and the exact state is not available: weights are against the tightest HCI vector.

## Useful and useless exclusive determinants (owner, 2026-12-11)

`useful_and_useless_exclusive_determinants.py` (output `useful_and_useless_exclusive_determinants_output.txt`, per-replicate CSV beside it) splits
common, HCI-only and SQuAD-only determinants (Table 1's pairing; [2Fe-2S]: AF seed, eps 6e-5) into useful (among the N largest |c_i| of the exact
state, N the size of the set that holds it) and useless, and gives each group's exact weight, its lowering of E(common), and its make-up: seniority,
excitation rank from HF (N2), electrons moved between irons and |M_S| of iron A (orbitals 0-4; [2Fe-2S]), spin partner of a pattern the other
method holds, sector (open-shell orbitals) held by the other method, sibling of a useful determinant. `useful_and_useless_mechanism_checks.py`
(output beside it) checks two causes: SQuAD's coverage of each sector's pair placements by seniority (N2), and which |M_S(A)| HCI keeps in the
patterns of SQuAD's useful exclusives ([2Fe-2S]). N2 14o is not covered: it has no exact state, and HCI's own vector would bias "useful" towards HCI.

## Sector graph of [2Fe-2S] (owner, 2026-12-12; prototype)

`plot_fe2s2_sector_graph.py` -> `figures/fe2s2_sector_graph_hci_squad_couplings_above_1e-5_hartree.png` (CIPSI dropped 2026-12-13; the
three-panel `..._hci_cipsi_squad_...png` with plain CIPSI AF seed at 16,384 SDs is kept): one panel per method (HCI AF seed eps 6e-5 Ha, SQuAD replicate 1); node = UCSF sector (512), x = seniority split by open shells on iron A,
y = exact weight of the sector, size = SDs held, fill = share of the sector's exact weight held; lines = exact-state coupling energy
|<Psi_P|H|Psi_Q>| >= 1e-5 Ha (in [2Fe-2S] H itself couples every sector to all 255 that differ in 2 or 4 open orbitals; not so in N2, see below). A spring layout and "each sector's strongest coupling" edges were tried and dropped (a blob; a hairball).

## Hamiltonian couplings between sectors (owner, 2026-12-13)

`hamiltonian_couplings_between_sectors.py` (output `hamiltonian_couplings_between_sectors_output.txt`): integral census and, per pair of UCSF
sectors, the largest |<I|H|J>| between their determinants (PyCI's sparse H over all 63,504). Every ORBSYM in these FCIDUMPs is 1, so symmetry is
read from the integrals. N2 10o (HF canonical orbitals): 87 % of h_pq and 76 % of (pq|rs) are zero (< 1e-10 Ha); the 512 sectors fall into
4 blocks of 128 that H does not connect, the exact state lives in one (other blocks <= 4e-14 weight), each sector couples to 58 sectors (57 at 2.50 A), not 255,
and zero integrals cut 512 of the 4,224 structural pairs inside the ground-state block too (1.10, 1.50 A; 576 at 2.50 A). At 2.50 A the orbitals carry ~1e-7 Ha symmetry
noise (326 integrals between 1e-10 and 1e-6), so the four blocks appear only at a 1e-6 Ha cut. Neither HCI nor any SQuAD bag holds a determinant
in the 384 decoupled sectors. [2Fe-2S] (CASSCF frame): no integral below 1e-10; every sector couples to all 255 at >= 3e-5 Ha, but the largest
elements spread over 3.5 decades (median 5e-4 Ha; ~63 neighbours per sector at >= 1e-3 Ha, ~34 at >= 1e-2 Ha). Pairs that change iron A's open
count by an odd number (an odd number of electrons moved between the irons) are not weaker than the others (median 6e-4 vs 4e-4 Ha).

## Determinants every SQuAD replicate agrees on (owner, 2026-12-13)

`consistent_exclusive_determinants_workbook.py` -> `workbooks/hci_and_squad_determinants_<case>.xlsx` (N2 10o per geometry, [2Fe-2S]): sheets
README, summary, then one per set (common useful, HCI-only, HCI-only useful / useless, SQuAD-only, SQuAD-only useful / useless, common useless),
one determinant per row (occupation, PyCI strings, seniority, open orbitals, exact c and rank, system descriptors, held by the other method).
A determinant is listed only when it is in the set for all 7 SQuAD replicates (HCI-only: in no bag). The summary sheet sets each set's make-up
beside the per-replicate mean of the 2026-12-11 split. openpyxl is not installed: the script writes the .xlsx parts itself (checked: zip and XML
valid, macOS QuickLook renders it; not opened in Excel here).

## Sector graph with Hamiltonian edges (owner, 2026-12-13; prototype)

`plot_sector_graph_hamiltonian_edges.py --hamiltonian_edge_cut_hartree 0.05` -> `figures/{n2_10o,fe2s2}_sector_graph_hamiltonian_edges_above_0.05_hartree.png`
(the 0.01 Ha renders beside them are a hairball: 2,900-3,200 edges per N2 panel, 8,546 for [2Fe-2S]). Same nodes and layout as the [2Fe-2S]
sector graph; edge = largest |H_IJ| between the two sectors' determinants >= 0.05 Ha. N2: only the ground state's 128-sector symmetry block.
What H alone shows (`hamiltonian_couplings_between_sectors.py`, item 4): in N2 the coupling is set by which open orbitals change (58 flip sets;
within one, at most a factor 2 between sectors), so every sector has the same number of strong edges (15 / 22 / 27 at 1.10 / 1.50 / 2.50 A),
heavy or not: H's graph looks the same from every sector and cannot rank them. In [2Fe-2S] the sectors that carry the weight have fewer strong
couplings than the rest (2.8 against 4.9 per sector). Which sectors matter comes from H together with the state (the exact-state coupling edges
above, or HCI's |H_IJ c_J|). Panels (SQuAD replicate 1): N2 HCI holds 126-128 of 128 sectors, SQuAD 118-127, both miss weight mainly inside
sectors they hold (N2 SQuAD 3e-5 to 2e-4, HCI ~1e-6); at 2.50 A HCI holds a sector whose exact weight is ~1e-22.
Exclusive subgraphs and one graph for both methods (owner, 2026-12-13): the same script now colours each method's exclusive subgraph (sectors
only it holds, and the H edges among them) in both figures, and also writes `..._hci_and_squad_in_one_graph.png` (left half of a node HCI,
right half SQuAD, each filled by its share; outline = who holds the sector). In every replicate SQuAD holds no sector HCI lacks, so only HCI
has an exclusive subgraph: [2Fe-2S] 208 sectors (seniority 4: 75, 6: 132, 8: 1; exact weight 2.4e-4, HCI holds half of it; 232 edges >= 0.05 Ha
in 30 pieces), N2 10 / 1 / 3-5 sectors at 1.10 / 1.50 / 2.50 A (weight <= 3e-7). SQuAD's advantage lies inside shared sectors (fuller halves).
Owner, later on 2026-12-13: one figure per N2 geometry (`n2_10o_<geometry>_sector_graph_...`; the three-geometry `n2_10o_sector_graph_...png`
files are superseded but kept), a PDF beside every PNG, and seniorities in which neither method holds an SD are left out (said in the legend):
[2Fe-2S] seniority 0 and 2 (46 sectors, exact weight 3.5e-6); none in N2 (HCI holds every seniority). Charge transfer in [2Fe-2S] means
iron-to-iron: electrons on iron A's 3d orbitals (0-4) != 5; the exact state has 0.924 of its weight with 5 + 5, 0.076 with one electron moved
(d4-d6), 1.8e-4 with two.

