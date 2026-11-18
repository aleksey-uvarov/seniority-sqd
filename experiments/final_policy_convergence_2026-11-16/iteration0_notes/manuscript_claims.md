# Manuscript claims per decision question (notes file)

Agent scope: what `MAIN/docs/newest_manuscrip.tex` currently claims, per decision question P1-P4, S1-S4, C1-C7.
MAIN = /Users/rodrigo/Desktop/my_repos/seniority-sqd

Labels: CODE (read code, checkout + path:line), DOC (a document says so), RAW (read/recomputed from a stored record).

Status: started 2026-11-16. Findings appended as they are obtained.

---

## 1. First pass over MAIN/docs/newest_manuscrip.tex (518 lines, read in full) -- all DOC

Structural fact (DOC, newest_manuscrip.tex:474-482): the Numerics section of the newest draft is EMPTY headings only
("\section{Computational Details}" is one line of topics at :475; "\section{Numerics}" has six empty sub-headings :476-482).
So the newest draft itself quotes NO energy numbers. The numbers the paper would quote live in
MAIN/docs/manuscript_numerics_2026-10-27/numerics_revised.tex (to be read next). Appendix is "[coming soon]" (:509) with
five empty sub-headings (:510-518). Discussion is four unanswered questions (:494-500).

Quotes by decision question (line numbers of newest_manuscrip.tex):

- What the quantum computer does (S1): abstract :63 "we repeatedly prepare an ansatz state in a quantum device, and then measure
  it in the computational basis" ... "rather than sampling from one (Local) Unitary Cluster Jastrow state, we sample from several
  support-disjoint states, coming from the basis of the Quantum Seniority-based Subspace Expansion algorithm".
  :219 "Here these states supply the samples used by SQD."  Alg. 1 :284/:292 "Draw n_alpha from |phi_alpha>".
  :409-413 defines p_alpha(d) = |<d|phi_alpha>|^2, D_alpha = {d: p_alpha(d) > 0}, U_alpha = D_alpha \ S.
  => The draft states |c|^2 sampling from the prepared UCSF. Flat draws (1/n within each label) are NOT mentioned anywhere.

- State definition (Q1): :200-211 |phi_alpha> = W_alpha(theta) |Phi_alpha>, product of pair rotations exp(theta T_ia), factor 1 first.
  :217 "Rotations sharing an orbital generally do not commute."

- Spin completion: :221-225 "each new Slater determinant (SD) is used to generate all spin reassignments of its singly occupied
  orbitals at fixed spin projection M_S ... makes it closed under S^2." No cost statement (C(s, s/2) not named).

- Proposal / enumeration (P1): footnote :229-231 "The recipe need only construct states as their sectors are admitted; neither all
  sectors nor all circuits need be enumerated in advance."  :122 "[the label set L] In general, it can grow exponentially with the
  number of qubits."  :300 "a candidate-proposal rule phi^prop" (unspecified).  :314 "Propose candidates sectors to expand search
  space, according to phi^prop. If r=1 then this step is trivial."  :512 appendix "Other Algorithms to propose sectors" (empty).
  => The draft leaves the proposal rule UNSPECIFIED; it does not say "score every label of the envelope".

- Admission (P2): :419-433 R_alpha^sect = <psi_ref| H Pi_alpha H |psi_ref> (Ha^2), "sectors with R_alpha^sect > eps_1 are admitted
  while the reference is held fixed". No numerical value of eps_1 in the draft. :315 "Depending on the scorer, it may be necessary
  to construct a vector in each candidate sector in order to score it."  :316 "Allow sectors according to some threshold eps_1."

- Seniority cap / CSF-span screen (P3): :270 "bounding the maximum allowed seniority independently of M reduces the number of
  local-seniority patterns from exponential to polynomial in M. A preliminary CSF diagonalization gives another coarse choice: we
  build a candidate CSF pool, diagonalize the Hamiltonian in its span, and retain representatives whose squared ground-state
  coefficients exceed a threshold eps." (this is the fixed-sector-set section; the CSF-span screen is described as a method step).

- Candidates rebuilt each round (P4): :317 "Set xi^(r) = xi_curr U xi_new and construct any newly needed sampling states."
  :315 scoring may need "a vector in each candidate sector". :416 "An acceptable policy for state prep could also be to just decide
  the angles using the psi_ref from the first round, and never re-computing them ... This is what the version with a fixed number
  of sectors does."

- Angles (S2): :343-400 EN-type PT, theta = arctan2(c2, c1) (:393-396); c1, c2 defined vs psi_ref (:365-369).
  Footnote :399 "When the direct estimates provide no usable sampling angle, we use heuristic donor angles; the self-reference case
  has a separate rule capped at +-pi/4." => the draft caps ONLY the self-reference case at pi/4; it does not state a cap on every
  angle, nor pi/5.  :308 "psi_ref is also used, through PT, to define the angles of pair excitations in Q-SENSE states".

- Pair order (S3) and its pool (S4): :402-405 "We order retained rotations by their individual lowering of a fixed
  reduced-CSF-space energy, with the largest lowering acting first; the precise comparison is deferred to Appendix" (appendix empty).
  :341 "For a selected sector set xi, these representatives form a reduced CSF basis for B_xi = span{Phi_alpha : alpha in xi}".

- Rounds (C1): Alg. 1 takes "rounds R" (:279); :272 "Hyperparameters to tune include which scorer to choose, how many rounds ...
  We explore and recommend some default choices." No value of R in the newest draft.

- Allocation (C2): :439-448 unweighted exact-PT score G^PT "requires access to sampling support and external Hamiltonian couplings,
  but not the magnitudes of the sampling-state amplitudes"; :450-466 residual alternative R^shot; :466-469 "We also consider
  probability-weighted exact PT, which requires p_alpha(d), and MLE and Good-Turing variants based on observed determinants."
  Alg. 1 :283 round 1 uniform.

- EN denominator / spin (C3): :442 sum restricted to h_dd - E_ref > eps_den; :448 "terms failing the cutoff are omitted".
  :225 "Selecting the target total-spin root remains a separate requirement." :266 "reference updates must retain the prescribed
  exact quantum numbers." :319 "rediagonalize at the target spin". :502 "some knobs and switches are incompatible with each other in
  theory but not necessarily in practice. For example, spin symmetry enforcement" (unfinished sentence).

- Orbital rotation (C4): :325-334 energy minimised over kappa with RDMs held fixed; "This can be done iteratively until some
  convergence threshold. Note that these RDMs are constructed in the small sampled subspace, so this stays computationally tractable."

- Scope (C5): :344 "stretched N2 and [2Fe-2S] clusters" named as systems; no active-space sizes in the newest draft.
- Baselines (C6): :63 "(Local) Unitary Cluster Jastrow"; :76 HCI/SHCI/CIPSI; :494-498 "Why are we better that UCJ? / Are we better
  than QSE? / Why are we not better than HCI?" (empty). :96 "...Jordan-Wigner, UCJ, LUCJ, we ignore noise and configuration recovery..."
- Statistics (C7): :486-489 "Energy errors are approximately log-normal across replicates at fixed N, as verified by Q-Q test, so we
  report geometric means with geometric-SEM error bars in log-space throughout; energy folds are ratios of geometric means and
  dimension folds are ratios of arithmetic means of D. The OLS model used to test window-size (W) significance is in Appendix".

## 2. MAIN/docs/manuscript_outdated_items.md (114 lines, read in full) -- DOC

- :3-7 Status 2026-10-22: every replacement comes from the important re-runs (2026-10-01..03), which "predate sector admission
  (2026-10-14), singlet targeting (2026-10-15) and the pi/4 cap on every EN-CSF angle (2026-10-20; the re-runs cap only psi_ref's
  own rows)". "Since 2026-10-20 the N2 UCJ-SQD benchmark curve uses split spins on".
- :12-14 headline R by owner's rule: Fe2S2 R = 9 (x0.82-0.90 error, x0.79-0.99 dimension at 1e4-1e7, 10 seeds), N2 R = 3.
- :18 Status 2026-10-30 "At risk, nothing edited": in numerics_revised.tex every N2 (10e,10o) number, "allowed global seniorities
  are {0,2,4,6}" and "fixed-to-expanding ratio 0.95-1.37" (line 37, caption line 47) change if the no-cap reruns replace them, "since
  the cap set a floor of 0.340 and 0.163 mHa at 1.50 and 2.50 A". Fe2S2 "holds a window of its own" against HCI (line 72) "is literally
  true for converged runs only" (negative results D9). "QSENSE numbers there are after the rotation and HCI is unrotated."
- :37-40 "The main-text default configuration (R, W, completion) is not decided yet".
- :85 H2O re-runs "were declared but never launched".
- The file's item table refers to docs/current_rough_draft.tex, which git status shows as DELETED in the working tree (" D
  docs/current_rough_draft.tex"); docs/previous_rough_draft.tex (3964 lines, untracked) is presumably its rename -- to check.

## 3. MAIN/docs/manuscript_numerics_2026-10-27/numerics_revised.tex (91 lines, read in full) -- DOC
This is the "Drop-in replacement for Section 5" (:3), "revised 2026-10-27 against QSENSE_SQD_New_Manuscript-17.pdf and the reports
regenerated 2026-10-27 (sqdlab, git 66fec44c + working tree)" (:2). It is the ONLY place where the paper's numbers currently live.
File list of the folder: numbers_from_csv.py (+_output.txt 18 kB), numerics_bib_entries.bib, numerics_preview.pdf,
numerics_revised.tex, numerics_revision_notes.md (26 kB), prompt_ucj_pooled_strings.md, si_fe2s2_legacy.tex,
support_floor_general.py (+output, run_all.sh), support_floor_pow2_check.py, support_floor_test.py (+output).

Configuration stated (line numbers of numerics_revised.tex):
- Scope (C5) :15 "N2/cc-pVDZ in (10o,10e) and (14o,10e) active spaces at three bond lengths, and a [2Fe-2S] model in a (10o,10e)
  active space. Nitrogen uses the RHF orbital frame; Q-SENSE calculations for the iron-sulfur model use CASSCF orbitals."
  No Fe2S2 22e16o, no H2O.
- Admission (P2) :19 "Expanding runs admit a candidate sector when D_res = ||Pi_alpha H |psi_ref>||^2 ... exceeds 1e-6 Eh^2".
  Captions :47, :63, :88 "admission D_res > 1e-6 Eh^2".
- Allocation (C2) :19 "Both adaptive protocols use PT shot allocation [Eq. unweighted-pt] without access to sampling-state
  amplitudes, singlet-targeted solves and spin completion between rounds."
- Angles (S2) :19 "The fixed family keeps the fixed-reference angles of its initial construction. The expanding protocols build
  each newly admitted state from the preceding-round reference with candidate-pool donors" ... "In every protocol of this
  section, each EN-CSF angle is capped at pi/4". Captions repeat "Every EN-CSF angle is capped at pi/4".
- P4 (implied) :19 "build each newly admitted state from the preceding-round reference with candidate-pool donors" -- "candidate-
  pool donors" implies the candidate pool exists as built CSF/UCSF objects each round.
- Orbital rotation (C4) :21 "final analytical orbital optimization ... limited to 20 macro-iterations. That limit, rather than a
  convergence criterion, ends the optimization in practice, so further iterations may lower these energies."
- Seniority cap (P3) :37 N2 10o "allowed global seniorities are {0,2,4,6}"; :51 N2 14o "{0,2,4,6,8}"; :70 Fe2S2 "{0,2,4,6,8,10}
  contains 512 local-seniority sectors that together span every M_S=0 determinant".
- Rounds (C1) :37 N2 10o R=3 both; :51 N2 14o "R=3 or 5"; :70 Fe2S2 R=3.
- Start: N2 from Omega=0 (:37), Fe2S2 from Omega=10 (:70).
- Baselines (C6) :23-28 UCJ-SQD "spin-balanced UCJ form with L=3 layers and no locality constraint"; diagonalise in A x B (distinct
  alpha strings x distinct beta strings) -- i.e. split spins ON, although the words "split spins" do not appear; "no post-sampling
  orbital optimization"; "CCSD converges at 1.10 A, converges from an unstable RHF reference at 1.50 A, and does not converge at
  2.50 A or for [2Fe-2S]". :30 "variational HCI without a perturbative correction, in the Q-SENSE orbital frame".
  HCI seeds: N2 HF-seeded; Fe2S2 HF- and AF-seeded (:88).
- Statistics (C7) :32 "Curves show geometric-mean energy errors and arithmetic-mean dimensions over independent replicates; bands
  show one standard deviation of the log error or of the dimension, not confidence intervals." -> CONFLICT with newest_manuscrip.tex
  :488 "geometric-SEM error bars in log-space throughout" (SD vs SEM; memory note already flags "SEM-vs-SD conflict").
  Replicates: Q-SENSE 3, UCJ-SQD 5; N2 14o fixed family ONE replicate at R=3 and R=5 (:51).

Headline numbers quoted (all DOC until spot-checked):
N2 10o (R=3, cap {0,2,4,6}, pi/4, D_res>1e-6, 3 reps, 1e4-1e7 shots) :37-39
- fixed/expanding error ratio 0.95-1.37.
- adaptive-fixed lowers uniform error 5.6-16x (1.10 A), 1.9-13x (1.50 A), 1.7-3.2x (2.50 A).
- expanding vs UCJ-SQD: 11-136x (1.10), 5-42x (1.50), 8-12x (2.50) more accurate.
- expanding uses 2.7-4.6x fewer determinants than fixed, 3.2-5.3x fewer than uniform at matched shots.
- at 1.6 mEh: expanding 2.0k / 4.0k / 2.9k determinants; fixed 7.9k / 13.8k / 13.6k; uniform 23k / 32k / 23k.
- shots to 1.6 mEh: adaptive (1.4-7.4)e4; uniform 3e5 - 4e6.
- HCI eps=1e-4 at 1.10 A: 0.012 mEh with 4.2k dets vs expanding 0.097 mEh with 7.4k at 1e7 shots.
N2 14o :51-55
- fixed/expanding 0.93-1.40 at same R; expanding spaces 1.3-2.4x smaller.
- uniform 1.7-10.8x less accurate up to 1e7, 2.2-5.4x at 1e8; uniform reaches 1.6 mEh at ~3e7 / 8e7 shots with 309k / 427k dets.
- expanding reaches 1.6 mEh with 41-43k and 95-109k dets, (2.3-2.8)e5 and (1.3-1.8)e6 shots; 3.9-7.5x dimension saving.
- 2.50 A: only expanding R=5 at 1e8 reaches 1.6 mEh; GM 1.90 -> 1.24 mEh (R=3 -> R=5); all 3 reps 1.20-1.30 mEh.
- at 1e8 expanding R=5 vs UCJ-SQD: 123x, 73x, 6.6x.
- R=5/R=3 error factors: 0.74-0.82 at 1e7 (expanding), 0.95-0.98 (fixed, one replicate); at 1e8: 0.67, 0.75, 0.66; spaces 8-25 % larger.
- R=5, 1e8: 0.16 and 0.34 mEh at 1.10 / 1.50 A vs HCI eps=1e-4 0.18 / 0.39 mEh with 32k / 51k dets; QSENSE 5.5-6x as many dets.
Fe2S2 10o :70-74
- fixed PT and uniform coincide (ratio 0.91 at 1e4; 0.99-1.00 above), plateau 0.28 mEh with 57k-58k of 63,504 dets.
- expanding 0.41-0.54 mEh = 1.3-1.6x uniform error, 3.4-4.4x fewer dets (10k-13k).
- UCJ-SQD 0.14-0.23 Eh above FCI, 310-470x expanding error.
- "holds a window of its own" vs HCI: no converged AF-seeded HCI between 8.2k and 15.0k dets; factors 1.7-2.2 (AF seed, 0.89 mEh
  with 8.2k) and 2.1-2.8 (HF seed). Above: AF-HCI 0.28 mEh with 15k, 0.050 mEh with 30k.
- cap explanation: 1,408 of 3,520 EN-CSF angles at exactly +-pi/4; 94 states lose a configuration; 175 seniority-6 configurations
  (3,500 dets) have zero amplitude in every state; reachable span 60,004 dets -> floor 0.278 mEh vs observed plateau 0.281 mEh.
- legacy (cap only on reference's own rows): reaches all 8,953 configurations; uniform 0.029 mEh, PT 0.014 mEh at 1e7; PT lowers
  uniform error 1.8-3.0x; at 1e4 capped uniform 0.39 vs 0.74 mEh.

## 4. MAIN/docs/manuscript_numerics_2026-10-27/numerics_revision_notes.md (238 lines, read in full) -- DOC

KEY PROVENANCE FINDING (DOC, :3-5): "Draft revised: ~/Downloads/QSENSE_SQD_New_Manuscript-17.pdf, the newest draft. No newer .tex
exists in Downloads or the repo (docs/newest_manuscrip.tex is from Oct 22 and its Numerics section is empty), so I rebuilt the
Numerics from the PDF text." => docs/newest_manuscrip.tex is NOT the newest text of the paper: a PDF "Manuscript-17" outside the
repository is newer. The notes cite content of that PDF that is absent from docs/newest_manuscrip.tex:
  - :203 "Eq. 15 clip_[-pi/4, pi/4][.]" (the .tex Eq. pt-pair-angle :393-396 has no clip, only the footnote self-reference cap)
  - :203 "the Discussion's E_{S~Gamma}[.]"; :206-210 sections 6.2, 6.3, App. 8.1, 8.2 with text (the .tex Discussion is 4 questions).
  - :226 Discussion first paragraph "Adaptive allocation improves accuracy within the tested fixed sampling families"
  - :230 Conclusions "shot allocation provides little advantage ... suffering from success"
  - :207 "UCJ, LUCJ, and the variationally optimized related states, [as well as I think the Krylov basis]"
  - :228 "Methods 4.2. Eq. 16 defines phi^sect = 2||Pi H Psi||, which has units of Eh, but the text says 'units of Ha^2' and eps_1 is
    in Ha^2. The code admits on D_res = ||Pi H Psi||^2 (Ha^2)."
  CONFLICT (DOC vs DOC): newest_manuscrip.tex :423-430 defines R^sect = <psi|H Pi H|psi> directly in Ha^2 (no phi^sect = 2||.||),
  so the units issue of item 2 is a Manuscript-17 issue, not present in the .tex in the repo.

Provenance table for the Fe2S2 curves (:44-62): raw file names, studies, caches:
  capped: results/fe2s2/end_to_end raw/fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_all_states_from_round1.csv
          (method en, rounds 3, 12 rows); study studies/fe2s2_10o_end_to_end.toml; runs 2026-10-21 (rep 1), 10-25 (reps 2-3)
  legacy: results/fe2s2/important_reruns raw/fe2s2_CASSCF_sen0-2-4-6-8-10_angles-en-csf_window1_noenrichrounds_enrich_nosplitspins.csv
  "State family / screening | 512 sectors, 1 seed CSF each; no CSF-span screen; theta tiers 885 direct / 2635 donor" (:52)
  "Angle reference / donors | fixed reference (theta_ref 10), cached donors" (:55)
  "Final orbital optimization | analytical, 20 macro-iterations (cap reached in every run)" (:59)
Fe2S2 values table (:66-71), GM error mEh / mean dimension:
  1e4: legacy PT R=9 0.394/18.4k; legacy uniform 0.737/30.1k; capped fixed PT R=3 0.352/29.1k; capped uniform 0.386/34.2k; expanding 0.537/10.1k
  1e7: 0.0142/58.3k; 0.0286/59.9k; 0.281/57.1k; 0.281/58.1k; 0.450/13.1k
Support test (:91-94): capped cache 8,778 of 8,953 configurations reachable, span 60,004, lowest singlet - E_FCI = 0.2783 mEh;
  legacy 8,953/8,953, 63,504, 0.0000.
N2 10o table (:147-151) per geometry expanding error at 1e4,1e5,1e6,1e7 (mEh):
  1.10 A 1.91, 0.599, 0.214, 0.0968; 1.50 A 3.85, 1.31, 0.547, 0.365; 2.50 A 1.75, 1.17, 0.713, 0.450
  fixed/expanding: 1.07,1.02,1.08,1.30 | 0.98,1.08,1.12,1.37 | 1.07,0.95,1.10,0.99
N2 14o (:158-164): error at 1e8 R=3/R=5: 0.233/0.157, 0.455/0.343, 1.90/1.24 mEh; reps at 2.50 A R=5: 1.235, 1.297, 1.200.
  UCJ/expanding at 1e8: 82.9, 54.7, 4.3 (R=3); 123, 72.6, 6.6 (R=5).
UCJ (:176-177, :198, :222, :227): "The alpha x beta product beats unsplit in 27 of 27 (14o) and 12 of 12 (Fe) cells." Our
  standard_sqd.py passes separate alpha and beta sets (A x B), "not the paper's recipe" (U x U); item 0 (:227) "recommended before
  submission": pass pooled set, rerun UCJ-SQD; "the current baseline is slightly handicapped. The size of the effect is unknown".
Caveats (:233-238): 14o fixed-family curves single-seed; "orbital optimization stops at its 20-iteration cap in essentially every
  run"; matched-accuracy numbers interpolated between budgets a decade apart.
(iii) :103 "The O-31 decision to cap every angle was based on N2 (14o) evidence, and it removes support here. That is a method
  decision for you."

## 5. File dates (RAW: ls -la, 2026-11-16)
- MAIN/docs/newest_manuscrip.tex: 35,348 bytes, mtime Oct 22 13:51 (identical minute to ~/Downloads/QSENSE_SQD_New_Manuscript-11.pdf).
- MAIN/docs/previous_rough_draft.tex: 246,367 bytes, mtime Oct 6 21:15.
- ~/Downloads holds QSENSE_SQD_New_Manuscript-12 ... -20.pdf; newest = -20.pdf, Oct 28 11:38 (-17 = Oct 27 21:55, the one
  numerics_revised.tex was written against). => The repository's "newest" .tex is 9 PDF versions behind the newest compiled
  draft; nothing after 2026-10-28 exists as a draft (so nothing reflects rows 43-51, pi/5, flat draws, pair-order work).

## 6. Newer results: MAIN/docs/unsolved/2026-10-21_experiment_inventory.md rows 43-51 (DOC; lines 139-147)
Row 43 (N2 10o no seniority cap, 378 cells): "At R = 3, 1e7, after rotation, geometric means: 0.047, 0.126, 0.295 mHa (capped
  0.097, 0.365, 0.450) for 8.3k, 10.1k, 8.3k SDs (capped 7.4k, 8.8k, 7.6k). At R = 5: 0.041, 0.075, 0.204 mHa." "Fixed sectors
  flatten at the floor at 1e7 (fixed over expanding error up to 2.11 at R = 3; capped up to 1.37)." Decision cell: "Nothing yet:
  manuscript numbers await the owner."
Row 44: fixed + uniform arms stay at Omega in {0,2,4,6}; "At 1e7, R = 3, fixed sectors / expanding error before rotation x2.66 /
  4.90 / 1.97 at 1.10 / 1.50 / 2.50 A, size x3.02 / 3.17 / 3.92."
Row 45 (N2 14o no cap, 1e5-1e7): "CSF-span screen 1e-12 and exact pi/4 cap unchanged"; "Headline uncapped / capped error before
  rotation 0.9725-1.0209 per cell"; "The screen also keeps a different list (1.50 A: 1,627 states against 1,544 ...)";
  "HF-HCI (no spin target) at 14o 2.50 A is not a singlet above a jump: 41 of 70 fine-grid thresholds, eps >= 3.45e-4, <S^2> up to
  6.0 ... the study's eps = 1e-3, 3e-3, 1e-2 points are among them (also in the capped report's figure)."
Row 46 (14o 1e8): "Headline at 1e8 after rotation, R = 3 / 5 (mHa): 0.233 / 0.156, 0.456 / 0.339, 1.867 / 1.208 (capped 0.233 /
  0.157, 0.455 / 0.343, 1.899 / 1.243). Uniform over {0,2,4,6} at 1e8: 1.044, 2.867, 7.937 mHa (capped over {0,...,8} reached
  1.6 mHa at 1.10 and 1.50 A; now only at 1.10 A ...: uniform / headline SDs at 1.6 mHa 4.60 (R = 3), 4.38 (R = 5), was 7.49, 7.21,
  4.50, 3.92). Uniform / headline error at 1e8 4.25-8.46 (was 2.25-5.43). UCJ-SQD / headline at 1e8, R = 3 / 5: 82.9 / 124,
  54.5 / 73.5, 4.42 / 6.82."
Row 47 (flat draws within each UCSF state): "every determinant a state lists drawn with probability 1/n instead of |c|^2; a
  classical control, no prepared state". "Per shot, flat draws win wherever round 1 draws HF. Headline after rotation at the top
  budget, flat / |c|^2 error, R = 3 (R = 5): N2 10o at 1e7 0.034 / 0.012 / 0.016 (0.029 / 0.0017 / 0.0010) at 1.10 / 1.50 / 2.50 A;
  Fe2S2 at 1e7 0.45 (0.25); N2 14o at 1e8 0.37 / 0.29 / 0.19 (0.47 / 0.18 / 0.17), i.e. 0.087 / 0.131 / 0.362 mHa (0.073 / 0.061 /
  0.205) against 0.233 / 0.456 / 1.867 (0.156 / 0.339 / 1.208)." "At matched SDs |c|^2 wins in N2: flat / |c|^2 error at the same
  SD count 1.4-3.3 (10o headline, R = 3 ...) and 4.2-7.6 (14o headline, R = 3 ...)". "In Fe2S2 flat wins at matched SDs
  (0.57-0.77, headline R = 3)". "A 14o flat cell costs about x10 a |c|^2 cell (x10 the determinants)". "Failure: 54 cells end
  31-727 mHa off (N2 10o fixed sectors and uniform at 1e4-1e5, 14o uniform at 1e5-1e6) ... round 1 missed HF ... exact PT never
  refunds it because the O-22 intruder guard skips unseen candidates with h_dd < E_0". "fixed sectors and uniform under flat draws
  give the whole 63,504-SD space (FCI) from 1e6" (Fe2S2). Decision cell: "nothing yet (owner)".
Row 48 (Fe2S2 at 1e3 shots): headline R=3 0.654 mHa (0.537 at 1e4), 6.3k SDs; uniform 3.05 mHa at 1e3. "Fixed sectors refused in
  all 3 replicates: round 1 has 334 shots for 512 active states".
Row 49 (Fe2S2 fixed sectors R=5): R=5 / R=3 = 0.349/0.352, 0.303/0.303, 0.290/0.290, 0.282/0.281 mHa at 1e4..1e7.
Row 50 (angle caps pi/5, pi/6, pi/3; headline only): "Fe2S2, after the rotation, mean of 3: R = 3 at 1e7 0.450 (pi/4) -> 0.203 mHa
  at every other cap, R = 5 0.375 -> 0.094-0.095; ... 11-17 % more SDs than pi/4 (1e5-1e7). N2 2.50 A: pi/5 and pi/6 lower (R = 3,
  1e7: 0.296 -> 0.230 / 0.249; R = 5: 0.210 -> 0.191 / 0.190), pi/3 higher (0.326, 0.280) and one pi/3 cell failed to admit ...
  N2 1.10 / 1.50 A: no change beyond the replicate spread". Status "pending (owner: which cap becomes the default)" -- (since then
  the orchestrator's brief says the owner fixed pi/5 for every further test on 2026-11-16).
Row 51 (uniform shots over active states): "R = 5: N2 10o x1.84-2.43 at 1.10 and 1.50 A (dimension x1.07-1.75), x1.04-1.76 at
  2.50 A; N2 14o x1.21-2.32 (dimension x1.18-1.51), at 2.50 A 1e8 2.80 / 1.21 mHa, so only exact PT reaches chemical accuracy
  there; Fe2S2 x0.99-1.03 from 1e4 ..., x1.33 at 1e3. R = 3: N2 10o x0.99-1.75, N2 14o x1.05-1.46, Fe2S2 x0.88-1.13." (ratio =
  uniform-over-active-states error / exact-PT error).
Row 40 (context, fixed sectors 14o R=5, one replicate): R=5/R=3 error x0.90-1.03.

## 7. MAIN/docs/31_RESULTS__NEGATIVE_RESULTS.md D8-D10 (DOC; lines 536-567)
D8 "N2 (10e,10o) with a global seniority cap at 6 -- FAILED (it set the energy floor)": floor 0.340 and 0.163 mHa at 1.50 and
  2.50 A for all SDs of seniority <= 6; "At 14o the same cap can cost at most 0.002, 0.011 and 0.034 mHa".
D9 "'Better determinants than HCI at matched dimension' -- FAILED in the tested scope": "The solve space beats spin-closed HCI in 0
  of 70 cells and anything in N2 in 0 of 46; N2's error is 3.8-92x plain HCI's capped, 15-58x uncapped. Fe2S2 keeps wins only
  against HCI that is not pruned, spin-closed or post hoc closed: converged AF runs in 15 of 24 cells, all below that scan's jump
  to 15,023 SDs, where they are spin-broken (<S^2> ~ 1.5) ... against runs grown with spin-flip-closed selection the wins are 12
  of 24, all of R = 3 ...; growth iterates in 6 of 24; runs seeded from the aufbau determinant in FCIDUMP order (labelled HF,
  11.2 Ha above FCI) in 24 of 24, not like for like".
D10 "Sampling from the FCI state, or from FCI projected on the QSENSE sectors -- FAILED to beat spin-closed HCI": "SDs, adaptive
  QSENSE / adaptive projected FCI = 1.04 / 1.27 / 1.34"; "SDs, FCI state / spin-closed HCI = 1.06 and 1.14 in N2"; "Only a law
  chosen with FCI gets below N2 HCI ... 889 and 898 SDs, against 1,023 and 1,502 for plain HCI"; "Exact PT with amplitude access
  was not tested."

## 8. The newest COMPILED draft is outside the repo: ~/Downloads/QSENSE_SQD_New_Manuscript-20.pdf (Oct 28 11:38)
I extracted its text read-only with pdftotext into my helper folder:
  /private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/f61a0443-5d22-4b63-9eb6-071f0b3a1339/scratchpad/iteration0/manuscript_claims/m20.txt (1375 lines; "m20:NNN" below = line of that text file, not a PDF page).
All statements from it are DOC. It is a much fuller draft than docs/newest_manuscrip.tex (which = Manuscript-11, Oct 22):
it has Numerics (the numerics_revised.tex text), a Discussion with a cost analysis, Conclusions and appendices 8.1-8.4.
Where the two differ, M-20 is "what the paper currently claims"; the .tex is what the repository holds.

M-20, lines 20-480 (abstract .. Sec. 5 start):
- m20:27-28 abstract "we repeatedly prepare an ansatz state in a quantum device, and then measure it in the computational basis"
- m20:98-101 Eq. (2) "Preparing a normalized state |phi> and measuring it therefore samples SD |d> from probability mass function
  Gamma_phi(d) := |<d|phi>|^2" -> S1: |c|^2 law stated as THE sampling law.
- m20:107-108 "Here we sample Q-SENSE states, using noiseless simulations without configuration recovery."
- m20:228-233 fixed sector set: "Bounding the maximum allowed seniority independently of M reduces the number of local-seniority
  patterns from exponential to polynomial in M. Another coarse choice is a preliminary diagonalization in a reduced basis with one
  seed CSF per candidate pattern retains sectors whose representative has squared ground-state coefficient above a threshold eps.
  The two restrictions can be combined. This selects representatives, not complete sector bases; the label count alone does not
  bound state-construction or scoring costs."  [scalability sentence + its own caveat]
- m20:239-240 footnote 2 "The recipe need only construct states as their sectors are admitted; neither all sectors nor all circuits
  need be enumerated in advance."  [scalability sentence]
- m20:247-275 Algorithm 1 now has budgets B_1..B_R, round 1 uniform w = 1/|xi|, "Spin-complete S^(r) at the prescribed M_S",
  "diagonalize at the target spin".
- m20:293-308 expanding algorithm: step 2 "Propose candidates sectors ... according to phi^prop"; step 3 "Depending on the scorer,
  it may be necessary to construct a vector in each candidate sector in order to score it"; step 5 "construct any newly needed
  sampling states"; step 7 "Each new SD is used to generate all spin reassignments of its singly occupied orbitals at fixed M_S".
- m20:336-339 "This can be done iteratively until some convergence threshold. Note that these RDMs are constructed in the small
  sampled subspace, so this stays computationally tractable."  [tractability sentence]
- m20:345-355 seeds: "one normalized singlet seed CSF per local-seniority pattern ... pair rotations over the full orbital set ...
  one singlet genealogical coupling with nonzero coefficients on all compatible spin assignments".
- m20:379 Eq. (15) "theta_{alpha,ia} = clip_[-pi/4, pi/4] arctan(c2/c1)" -> S2: pi/4 cap on every direct angle, in the main
  equation (the .tex has arctan2 without clip + footnote for the self-reference case only).
- m20:386-390 S3/S4 pair order: "We order them by their individual lowering of a fixed reduced-CSF-space energy, with the largest
  lowering acting first. For each test, we append the CSFs generated by that pair to the original reduced space and diagonalize
  the augmented Hamiltonian. These are independent comparisons, not a greedy sequence of enlargements. Applicable pairs are
  retained even when their individual lowering is zero. The pair set and its order remain fixed when the angle reference changes;
  the appendix specifies the tie convention."  -> this is the R0 order over the whole reduced CSF space B_xi (the pool).
- m20:391-393 "Fixed-reference construction retains the initial prescription while the allocation reference evolves. In the
  updated-reference protocol, new candidates use the preceding round's |psi_ref>; admitted states retain their circuits."
- m20:397-426 Eq. (16) phi^sect = 2||Pi_alpha H |psi_ref>||; "This scorer has units of Ha^2 ... Sectors with phi^sect > eps_1 are
  admitted while the reference is held fixed. Here eps_1 also has units of Ha^2." (units inconsistency flagged in revision notes
  item 2 is STILL in M-20: 2||.|| has units of Ha.)
- m20:430-440 Eq. (17) PT score "requires access to sampling support and external Hamiltonian couplings, but not the magnitudes of
  the sampling-state amplitudes."

M-20, Sec. 5 Numerics and Sec. 6 Discussion (m20:476-978) -- DOC:
- m20:476-485 same configuration as numerics_revised.tex: D_res > 1e-6 Eh^2; "PT shot allocation without amplitude access,
  singlet-targeted solves, and spin completion between rounds"; fixed family = fixed-reference angles; expanding = "preceding-round
  reference with candidate-pool donors"; "Every angle theta_ia used to construct QSENSE states is clipped to [-pi/4, pi/4]".
- m20:492-496 "Q-SENSE diagonalizes H in the span of the sampled determinants and their spin-completion partners, so every
  determinant in the space was either measured or shares its spatial configuration with one that was. Its energies include the
  final orbital optimization of Eq. (11), stopped at 20 macro-iterations, a limit it reaches in practice."
- m20:506-515 UCJ: "spin-balanced form with L = 3 layers and no locality constraint"; "We use the product A x B of the distinct
  sampled alpha and beta strings, which is contained in U x U" (i.e. split spins ON; the words "split spins" are not used, and no
  "split spins off" wording survives in M-20 Numerics).
- m20:519-520 "bands of one standard deviation" (C7; no SEM here).
- m20:527-548 N2 numbers identical to numerics_revised.tex (0.95-1.37; 5.6-16; 11-136 ...; 14o 0.93-1.40; 3.9-7.5-fold ...).
- m20:780-784 Fig. 4 caption Fe2S2: "Family Omega in {0,..,10} (the full space); expanding runs start from Omega = 10; R = 3;
  other settings as in Sec. ??" (broken reference).
- m20:792-803 Sec. 6.1: "Allocation cannot recover support absent from the available circuits"; "newly admitted states use the
  preceding round's reference, while admitted states retain their circuits".
- m20:832-846 Sec. 6.2 F_prep (Eq. 20) "shot-weighted fidelity"; "at 1.10 A with R = 5 and N = 1e6, preparation infidelities are
  0.72 for Q-SENSE and 0.029 for UCJ, whereas recovered-state infidelities are 2.3e-4 and 0.013". (F_prep is a DIAGNOSTIC under
  the contract -- used as such in the draft, not as method input. OK.)
- m20:861 "These scores are tractable proxies for improvement, rather than an exact optimization of J_N."  [tractability sentence]
- m20:872-877 Sec. 6.3 "Why are we usually not better than HCI? SDs are a really good basis..." (unfinished).

SCALABILITY / POLYNOMIAL-COST SENTENCES in M-20 Sec. 6.4-6.5 (DOC):
 (a) m20:883-886 "A one- and two-body Hamiltonian acts on at most four spin orbitals, so for a system with n spin-orbitals, each
     retained sector has connected candidate sectors in O(n^4). Therefore, in the worst case we need to score O(A n^4) candidate
     sectors. For arbitrary sector-scoring policy phi^sec with computational complexity in O(K), a full adaptive sector expansion
     step has a complexity in O(K A n^4)."
     => the paper's stated proposal rule for cost purposes is "Hamiltonian-connected candidate sectors of the retained sectors",
        NOT the baseline the runs used (score every not-yet-admitted label of the global-seniority envelope).
 (b) m20:887-890 "one sparse matrix-vector multiplication Pi_alpha H |psi_ref> per sector ... O(D n^4) ... at most O(D n^4)
     nonzero entries ... careless ... O(A D n^8)".
 (c) m20:891-898 "all O(A n^4) scorer evaluations share the |psi_ref> computation ... group its nonzero entries by sector in a
     single pass ... this grouping also costs O(D n^4) in total, assuming efficient sector indexing. The combined cost of explicit
     candidate enumeration and shared score evaluation is therefore O((A + D) n^4), excluding sampling-state construction and the
     subsequent projected solve."
 (d) m20:899 "The resulting connection-generation cost is competitive with exhaustive selected-CI selection."
 (e) m20:904-907 "Adaptation can cost more than the final diagonalization. Proposal, scoring, and intermediate solves may
     together dominate the calculation".
 (f) m20:908-911, 943-944 "Our analysis establishes competitive worst-case scaling for proposal and full-sector scoring; whether
     those costs are repaid ... depends on the system and the complete sequence of rounds."
 (g) m20:922-940 Table 1: "Expanding-sector SQD | Initial reference, sampling states, and sector bookkeeping | O((A + D) n^4) |
     L(d)"; caption "The expanding-sector bound includes explicit candidate-sector enumeration and shared evaluation of the
     full-sector coupling scores, assuming efficient indexing ... additional score processing, sampling-state updates, measurement
     processing, quantum executions ... are excluded".
 (h) m20:948-955 "The sampling states admit explicit quantum circuits with polynomial ideal resource bounds, and plausibly
     implementable on current hadrware. The branching-path construction of Tao, Wang, and Zuo [?] prepares the spin functions of
     our genealogical CSF seeds with O(Omega) depth under suitable parallelization and at most O(Omega^2) elementary gates.
     Combined with the compressed orbital encoding of Q-SENSE [?] ... Each compressed pair rotation requires two CNOTs".
 (i) m20:956-960 "For K pair rotations, a conservative per-preparation bound is O(M + Omega^2 + K) gates and O(1 + Omega + K)
     depth ... Admitting more sectors increases the number of circuits to construct and manage, but does not itself increase the
     depth of an individual preparation. For computational-basis sampling, the compressed outcomes can be decoded into determinants
     classically, avoiding quantum decompression."
 (j) m20:971-972 limitation "spin symmetry enforcement and PT scorer to allocate samples: if we restrict" (unfinished; = C3).
 (k) m20:974-975 "Instead of having few rounds and admitting several sectors each round we could have more rounds and admit just
     the best new sector each round."

M-20, Conclusions and appendices (m20:983-1375) -- DOC:
- m20:984-987 Conclusions: "In our algorithm, we are given a Hamiltinian, a shot budget, and a starting reference. We in turn tell
  you which circuits to build, when to build them, and how many samples to allocate to each one." "If we select our circuits
  carefully, shot allocation provides little advantage, but this is because we are suffereing from success."
  -> CONFLICT with inventory row 51 (DOC): on N2 uniform shots over the active states are x1.2-2.4 worse than exact PT at R = 5
     (and Fe2S2's "no advantage" is the pi/4 floor, O-36; revision notes item 4 already flagged this sentence).
- m20:1077-1078 App. 8.1 pair-order ties: "energy changes within 1e-10 Ha of the first member of a tie group are ordered by
  orbital-pair indices."
- m20:1079-1082 guards: numerator/denominator <= 1e-12 Ha -> zero coefficient; "a row is direct only if both |c1|, |c2| > 1e-12".
- m20:1083-1093 "For updated-reference construction, evaluate all current candidate rows against the same preceding-round reference
  before admission. For pair (i, a), let J_ia contain its direct rows. A row failing the direct test borrows [Eq. 22: |c1|-weighted
  mean of arctan(c2/c1) over J_ia] ... This signed arithmetic mean is formed before clipping; direct and borrowed angles then
  receive the same pi/4 cap. The construction is independent of candidate visitation order. Rejected candidates can be rebuilt in
  later rounds."
  -> P4: the paper states that ALL CURRENT CANDIDATE rows are evaluated before admission, each round ("every candidate" rebuilt);
     the donor table needs every candidate's rows. This is a method step in the paper.
- m20:1094-1104 fixed-reference construction: "reference-connected donor pool"; self-reference row uses raw c2, then clipping.
- m20:1110-1113 App. 8.2 circuits: "This is a circuit realization of the sampling states; it does not require preparing the
  evolving classical reference |psi_ref> on the device." (section otherwise empty: no encoding/circuit given despite Sec. 6.5's
  "Appendix 8.2 gives the encoding and circuit construction").
- m20:1117-1131 App. 8.3: D_2state (Eq. 23) alternative; "The reported principal admission rule uses the whole-sector residual."
  "Prescribed expansion by global seniority is another control."
- m20:1135-1139 App. 8.4: sample-based scores "address a practical question: how much of the allocation benefit survives when we
  cannot evaluate all external Hamiltonian couplings?" ... "it does not remove the cost of state construction, sector admission,
  or the sampled-space solve."
- m20:1190-1204, 1286-1301 Fig. 6/7 legends (14o): arms "D_res > 1e-6", "D_res > 1e-7", "D_2state > 1e-6", fixed-reference vs
  psi_0 angles "donors: the round's candidates (headline)", R = 3 and 5. Fig. 6 caption "Enter Caption".
- m20:1307-1309 "I could add: MP2 vs EN2 ...; fixed reference vs previous round's recomputed reference ...; cap in PT angles vs no cap".
- m20:1311-1315, 1363-1370 SI Fig. 8 = legacy Fe2S2 fixed-family study, R = 9, ten replicates, "reference-self-row angle clipping
  ... without between-round completion or an enforced sampled-space spin target".
- m20:1235 "8.6 Computational Settings" empty; 9.1-9.4 SI headings empty.

M-20 middle (m20:626-743) -- DOC: Fig. 2/3/4 captions say "protocols and settings as in Sec. ??" (broken refs); Fe2S2 paragraph
  m20:726-735 keeps "Against HCI, the expanding protocol holds a window of its own ... beat every HCI run of equal or smaller size,
  by factors of 1.7-2.2 against the AF seed and 2.1-2.8 against the HF seed" and "The 0.28 mEh plateau comes from the ansatz ...
  with rotations pinned at +-pi/4, amplitudes cancel exactly, and 175 seniority-6 configurations get zero weight in every sampling
  state ... 0.278 mEh above FCI". m20:741-743 Discussion "Adaptive allocation improves accuracy within the tested fixed sampling
  families" (revision notes item 1 flagged: not true for capped Fe2S2).

## 9. previous_rough_draft.tex (Oct 6), consulted ONLY where the newer drafts are silent -- DOC
- "split spins off" wording: previous_rough_draft.tex:1202-1209 "Split-spin (Cartesian-product) diagonalization. Optionally ...
  This always improves energy accuracy but can produce many irrelevant determinants ... Therefore, all numbers in this paper use
  split-spins off; the Cartesian-product option is not used in any reported table or figure." and :1661 "'split_spins': [False]".
  -> CONFLICT with M-20 m20:509-512 / numerics_revised.tex:28 (UCJ-SQD diagonalises in A x B = split spins ON) and with
     manuscript_outdated_items.md:6-7 ("Since 2026-10-20 the N2 UCJ-SQD benchmark curve uses split spins on"). The newer drafts no
     longer contain the sentence, but the legacy SI study's raw file is "..._nosplitspins.csv" (revision notes :47), i.e. QSENSE off.
- exact PT and hardware: previous_rough_draft.tex:909-911 "Scorer A, the exact perturbative energy, is too impractical to implement
  on hardware. It sums over the entire unseen tail U_alpha --- exponentially many in the naive case ---, and weights each term by
  p_{alpha,i} amplitudes a device doesn't necessarily hands us." The newer drafts dropped this admission and keep only "requires
  access to sampling support and external Hamiltonian couplings, but not the magnitudes of the sampling-state amplitudes"
  (newest_manuscrip.tex:448; m20:438-439).
- "oracle" vocabulary: previous draft uses "Oracle EN" throughout (e.g. :1123, :1745, :2655); newest .tex and M-20 use "exact PT" /
  "PT" (no "oracle" in newest_manuscrip.tex; grep).
- seniority-capped polynomial count: previous_rough_draft.tex:579-592 "We fix a global seniority cutoff ... this yields C(M, Omega)
  states".

## 10. MAIN/docs/21_CODE__BUG_LEDGER.md entries that bear on the paper's claims -- DOC (working-tree version, file is modified/uncommitted)
- O-32 (:182-206) "The UCSF warm-up spends hours on Python CSF matrix elements": "The pair selection
  (select_ia_pairs_parallel._process_one_csf) builds, for every CSF and every candidate pair, the pair-excited CSF's matrix
  elements with all nCSF CSFs ... then diagonalizes the enlarged matrix ..., only to order the pairs (Ethrsh = 0 keeps every
  pair): about nCSF^2 x pairs calls, ~5e7 at N2 1.50 A. Fe2S2 (22e,16o) (30,827 states ...) would be far worse." "UCSF generation
  of the window 0-13 study took 6,600-9,440 s per geometry (6 workers)". "at N2 (10e,14o) the CSF-span solve before the pair
  ordering (PyCI operator over about 4M SDs) peaks at 15-21 GB per geometry".
  => the paper's pair order (m20:386-390 "append the CSFs generated by that pair to the original reduced space and diagonalize the
     augmented Hamiltonian") is computed over the WHOLE reduced CSF space of the envelope, and (at 14o) after a CSF-span solve
     over all ~4M determinants of the active space: both are "enumerate every label / every determinant of the active space".
- O-33 (:406-427) "Scores without amplitude access count support determinants of zero amplitude": "A UCSF's determinant list is
  its whole pair-excitation space ... With the CSF window and the pair window covering every orbital ..., that list is every
  M_s = 0 determinant of the state's open-shell pattern. Without amplitude access, make_en_scorer gives every out-of-bag support
  determinant weight 1 ... make_residual_norm_scorer sums r(d)^2 over all of them."  "Two readings. (a) 'Without amplitude access'
  means knowing the support from the circuit's structure ... then the code is the definition, and the method text must define a
  state's support as its construction support, not {d : p(d) > 0}."
  => CONFLICT (DOC vs DOC): newest_manuscrip.tex:409-413 and M-20 define D_alpha = {d : p_alpha(d) > 0} and U_alpha = D_alpha \ S;
     the code sums over the label's full determinant list (every M_S = 0 determinant of the open-shell pattern).
  => Tractability: the allocation score "exact PT without amplitude access" as coded enumerates every determinant of each funded
     label (contract: "No step may enumerate ... every determinant of a label").
- O-22 (:208-244) EN denominators under spin targeting: "make_en_scorer skips out-of-bag determinants with an EN denominator below
  DIV_GUARD (it drops them)". "Measured with targeting, admission D_res > 1e-6 and R = 3 or 9: the guard dropped 0 candidates ...
  in every Fe2S2 {10}, N2 10o ... and N2 14o (1.10, 1.50 A) run. Only the Fe2S2 {0} stress test had them". "The item stays OPEN
  until the owner picks the policy." (+ inventory row 47: the guard is what makes flat-draw cells that miss HF fail by 31-727 mHa.)
- O-25 (:280-287) "connected_to_psi0 keeps only candidates whose open-shell pattern is within 4 flips of a psi_0 determinant with
  |c| >= COEFF_CUTOFF; the rest are never scored." (a connectivity filter exists in code, applied to the enumerated pool.)
- O-36 (:503-512) pi/4 cancellation; "Status. Since 2026-11-11 ... --en_csf_angle_cap_magnitude {quarter_pi, fifth_pi, sixth_pi,
  third_pi} ... The default stays pi/4." "Not rerun: the other curves, the N2 14o studies and the no-cap reruns (rows 43-46, exact
  pi/4)."
- O-37 (:514-522) "micro_casscf (analytical gradient, --rotation_max_macro 20) stops at 20 macro-iterations without converging in
  most cells ... 444 of 504 of its arm cells stopped at 20 ... Data impact. At most about 0.003 mHa on any after-rotation energy"
  (order dependence only; "Not tested: whether more macro-iterations remove the spread").
- O-38 (:524-529) "utilcsf.make_and_apply_U_matrix forms U = Prod_k exp(theta_k G_k) as a dense M x M matrix over a label's M
  determinants ... O(P M^3) for P pairs. This is the emulation of the quantum state preparation, which the tractability rule
  allows to be exponential." (Q1; consistent with contract; deferred by owner 2026-11-16.)

## 11. Tractability contract as written -- DOC: MAIN/docs/handoff_2026-11-16_final_orchestrator_proposal_and_construction_policies.md :41-80
Table of "Known or suspected violations to verify first" (:72-80):
 - "proposal (baseline existing_envelope_connected_to_psi0) | scores every not-yet-admitted label of the global-seniority envelope
   each round | enumerates the envelope; combinatorial in n"
 - "pair-order pool | one CSF per label over the whole envelope (8,100 labels at N2 14o unscreened, 30,827 at Fe2S2 22e16o);
   R0-exact-fast does one eigh of it, R3b needs its ground state"
 - "UCSF warm-up (bug ledger O-32) | builds every label's UCSF before round 1"
 - "flat draws | 1/n over the label's listed M_S = 0 determinants; inventory row 47 calls it 'a classical control, no prepared
   state' | needs no quantum computer. If flat draws carry a result, say plainly what the quantum computer contributes. The list is
   exponential in n at low seniority unless it is sampled without listing"
 - "exact PT without amplitude access | unseen determinants weighted 1 | confirm that the sum runs over H-connected determinants
   and not over a label's whole list"
 - :97-98 "The owner knows that today's UCSF construction rule breaks the tractability contract".
 - :240 "The manuscript draft docs/newest_manuscrip.tex, for what the paper currently claims."

## 12. CODE spot-checks, newest method code: CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders @ 76f8c1a5
(read-only grep/sed; nothing run)
- CHEAP main.py:1343-1349 --sector_admission_scorer help: "With --gradual_sector_growth (whose schedule becomes the envelope): from
  round 2 on, admit an envelope state only once H connects its open-shell pattern to the previous round's ground state psi_0 and
  this score exceeds --sector_admission_threshold ... support_residual_norm: ||<d|H|psi_0>||^2 over the state's determinants
  (Ha^2)." => CODE: candidates are the envelope's states (pre-built list), filtered by connectivity to psi_0; the admission score
  sums over "the state's determinants" (the label's determinant list).
- CHEAP main.py:1350 --sector_admission_threshold default None (mandatory with the scorer; no code default 1e-6 or 1e-4).
- CHEAP en_csf_angle_options.py:89 DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE = "quarter_pi"  (pi/4 is still the CODE default; pi/5 is an
  option value "fifth_pi").
- CHEAP en_csf_angle_options.py:32 DEFAULT_EN_CSF_ANGLE_REFERENCE = "fixed_reference"; :55 DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE =
  "connected_seniority_sectors". (The paper's headline = previous_round_psi0 + round_candidates: non-default flags.)
- CHEAP main.py:1389-1397 --en_csf_angle_donor_source: "round_candidates (owner, 2026-10-20): the rows of all the round's
  candidates that qualify for the direct tier, before admission (two passes ...). round_admitted_candidates (cheaper): the
  candidates are scored first and only the admitted ones are rebuilt" => P4: "every candidate rebuilt" = round_candidates (the
  paper's headline, m20:1083-1093); "admitted only" = round_admitted_candidates.
- CHEAP ucsf_pair_excitation_orders.py:41 DEFAULT_UCSF_PAIR_EXCITATION_ORDER = "global_energy_lowering" (= R0, "by the energy each
  pair lowers among every pool CSF, largest first, with Python matrix elements (the warm-up's cost, bug ledger O-32)",
  main.py:1374-1376). :47 "two_state_lowering_vs_own_csf": "two-state lowering of Phi_b^ia against the label's own CSF Phi_b
  (coupling (ia|ia))" exists (commit c23b6ab1) but is not the default. => the paper's stated order (m20:386-390) = today's CODE
  default = the whole-pool (envelope) order.
- CHEAP main.py:1405-1409 --flat_sampling_within_each_state: "Draw each state's shots with probability 1/n over the n determinants
  it lists, whatever their amplitudes, instead of |c|^2 (a classical control: no prepared state)."
- CHEAP main.py:1179-1186 --csf_span_weight_threshold: "keep only the CSFs whose weight |c_mu|^2 in the ground state of H in the
  span of all generated CSFs exceeds this value, before the UCSFs are built ... Default (omitted): keep every CSF."
- CHEAP main.py:1460-1465 --rotation_max_macro default = 1 ("Default 1 reproduces the original single-shot rotate-then-re-diag
  behavior"); the paper's "20 macro-iterations" is a study setting (pprot-analytical_max20), not the code default.
- CHEAP main.py:1191 --split_spins store_true (default off); QSENSE runs use it off; UCJ baseline on (docs).

## 13. RAW spot-check 1: Fe2S2 (10e,10o) headline numbers of numerics_revised.tex:72 / m20:647-651
Script: .../iteration0/manuscript_claims/spot_fe2s2_b.py (pandas read of the report's raw/ CSVs, which point to runs.jsonl lines).
Source: MAIN/results/fe2s2/end_to_end/raw/
  A = fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates.csv  (method en, rounds 3, pp_rot analytical_max20; 12 rows)
  B = ..._spin_all_states_from_round1.csv (fixed sectors; method en, rounds 3; 12 rows)
  C = ..._uniform_baseline_spin_targeted_final_solve.csv (12 rows)
RAW geometric mean of err_after over 3 replicates (mHa) [min-max], mean dim (determinants), at 1e4 / 1e5 / 1e6 / 1e7 shots:
  A expanding: 0.5371 [0.5302-0.5415] 10,097 | 0.4093 [0.4004-0.4262] 12,166 | 0.4522 [0.4509-0.4534] 12,937 | 0.4498 [0.4482-0.4529] 13,099
  B fixed:     0.3519 [0.3435-0.3624] 29,143 | 0.3031 43,230 | 0.2897 52,756 | 0.2811 [0.2806-0.2820] 57,061
  C uniform:   0.3859 34,203 | 0.3068 48,109 | 0.2907 54,806 | 0.2810 58,144
  => MATCHES the draft: "0.41-0.54 mEh", "10k-13k", plateau "0.28 mEh with 57k-58k", revision-notes table (0.537/10.1k ... 0.450/13.1k).
  Ratios recomputed: expanding / uniform error = 1.39, 1.33, 1.56, 1.60 (draft "1.3 to 1.6"); uniform / expanding dims = 3.39, 3.95,
  4.24, 4.44 (draft "3.4 to 4.4"). fixed / uniform error = 0.912, 0.988, 0.997, 1.000 (draft "0.91 at 1e4, 0.99-1.00 above").
Record-level trace: row (replicate 1, 1e7, R = 3) -> MAIN/experiments/Fe2S2_sweep_end_to_end_2026-10-21/<A dir>/fe2s2/replicate_1/en/
  Results_unknown_stretch/Results_unknown_stretch/param_sweep_results_fe2s2_10e10o_casscf_FCIDUMP_20260805_csf0-9_ucsf0-9_sen10_
  shots100000-10000000_full_scoreren_2026102102.jsonl, 3rd line: status success, calculated_ground_state_energy
  -116.51672010322683 Ha, 'Total SDs (pre-split-spins)' 13094; E_ref -116.51718030417176 Ha -> 0.4602 mHa before rotation; the
  CSV's err_after 0.4482 mHa, dim 13,094.
Configuration columns of the same rows (RAW): split_spins False (36/36 rows); en_csf_angle_cap 'every_angle' (pi/4);
  sector_admission_scorer support_residual_norm, threshold 1e-06; en_csf_angle_reference previous_round_psi0; donor source
  round_candidates; csf_span_weight_threshold NaN (no screen); enforce_spin_symmetry True; enrich_between_rounds True;
  initial_sectors 10; theta_direct 885, theta_donor 2635, theta_discarded 0; amp_access False.
  rot_converged = False and rot_n_macro = 20 in 36 of 36 rows (C4: the 20-iteration limit ends every one of these runs).

## 14. RAW spot-check 2: N2 (10e,14o) headline at 1e8 shots (numerics_revised.tex:53-55; m20:633-640)
Script: .../manuscript_claims/spot_14o_and_cap.py and spot_c.py.
Source: MAIN/results/n2_14o/window0-13_end_to_end/raw/n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_
  enrich_nosplitspins_pprot-analytical_max20_spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates.csv
  (method en, pp_rot analytical_max20). err_after per replicate (mHa), order 1.10 | 1.50 | 2.50 A:
  R = 3, 1e8: 0.233 0.235 0.232 | 0.446 0.486 0.435 | 1.895 1.860 1.942   (GM 0.233 / 0.455 / 1.90: matches draft)
  R = 5, 1e8: 0.155 0.154 0.161 | 0.349 0.361 0.320 | 1.235 1.297 1.200   (GM 0.157 / 0.343 / 1.24: matches draft "1.20-1.30")
  R = 5, 1e8 dimensions: 190,886 / 190,346 / 191,765 | 280,984 / 280,052 / 283,894 | 310,554 / 307,658 / 306,736 determinants.
  R = 3, 1e7: 0.479 0.495 0.484 | 0.908 0.947 1.009 | 3.662 3.948 3.866;  R = 5, 1e7: 0.393 0.399 0.396 | 0.716 0.717 0.719 | 2.862 2.828 2.832
Record trace: (2.50 A, replicate 2, R = 5, 1e8) -> MAIN/experiments/N2_14o_sweep_end_to_end_2026-10-21/<dir>/2.50/replicate_2/en/
  Results_2.50A_stretch/Results_2.50A_stretch/param_sweep_results_n2_2_50_ccpvdz_14o10e_FCIDUMP_csf0-13_ucsf0-13_sen8_
  shots10000000-100000000_full_scoreren_2026102322.jsonl, 2nd line: status success, calculated_ground_state_energy
  -108.81916546376624 Ha, 307,658 SDs; E_ref -108.82052344375998 Ha -> 1.358 mHa before rotation, 1.297 mHa after.
Configuration columns (RAW, 36/36 rows): csf_span_weight_threshold = 1e-12; en_csf_angle_cap every_angle (pi/4); split_spins False;
  senset 0-2-4-6-8; initial_sectors 0; sector_admission_threshold 1e-06; donors round_candidates; enforce_spin_symmetry True;
  rot_n_macro 20 and rot_converged False in 36/36.
  => FINDING (RAW vs DOC): every 14o headline number of the paper was produced WITH the CSF-span screen at 1e-12, which neither
     numerics_revised.tex nor M-20 Sec. 5 mentions (the method text mentions a "preliminary diagonalization in a reduced basis"
     only as an option for fixed sector sets, m20:230-231).

## 15. RAW spot-check 3: newer results the draft does not contain
Script: .../manuscript_claims/spot_c.py and spot_d.py.
(a) pi/5 cap, Fe2S2 (10e,10o), headline, 1e7 shots -- MAIN/results/fe2s2/angle_cap_magnitudes/raw/fe2s2_10o_angle_cap_magnitudes_
    CASSCF_sen0-2-4-6-8-10_..._previous_round_psi0_donors_round_candidates.csv:
    fifth_pi R = 3: 0.203 / 0.203 / 0.203 mHa (3 replicates), mean 14,990 determinants; R = 5: 0.095 x3, 18,636 determinants.
    sixth_pi R = 3 0.203, R = 5 0.094; third_pi R = 3 0.203, R = 5 0.094.
    Against pi/4 (spot-check 1): 0.4498 mHa, 13,099 determinants. => pi/4 error / pi/5 error = 2.22 at R = 3, 1e7;
    pi/5 dimension / pi/4 dimension = 1.14. Matches inventory row 50.
(b) N2 (10e,10o) headline at 1e7, R = 3, capped {0,2,4,6} vs every seniority -- MAIN/results/n2/end_to_end/raw/ and
    MAIN/results/n2/end_to_end_no_seniority_cap/raw/ (same file-name stem, sen0-2-4-6 vs sen0-2-4-6-8-10):
    capped:   1.10 A 0.0920 0.1007 0.0980 (GM 0.0968), 7,435 dets | 1.50 A 0.3665 0.3570 0.3724 (0.3653), 8,792 | 2.50 A 0.4338
              0.4326 0.4858 (0.4501), 7,646        <- these are the draft's numbers ("0.097 mEh with 7.4k")
    uncapped: 1.10 A 0.0426 0.0509 0.0488 (GM 0.0473), 8,347 dets | 1.50 A 0.1165 0.1372 0.1249 (0.1259), 10,148 | 2.50 A 0.2803
              0.2780 0.3301 (0.2952), 8,253;  R = 5: 0.0408 / 0.0750 / 0.2040 mHa, 8,793 / 10,731 / 8,961 dets.
    => capped error / uncapped error at R = 3, 1e7 = 2.05 (1.10 A), 2.90 (1.50 A), 1.52 (2.50 A). Matches inventory row 43.
    (In the capped report the R = 5 headline has ONE replicate at 1e7: 0.0877 / 0.3299 / 0.3929 mHa.)
(c) Flat draws, N2 (10e,14o) headline at 1e8 -- MAIN/results/n2_14o/window0-13_end_to_end_no_seniority_cap_with_1e8_and_flat_draws/raw/
    ..._spin_admission_Dres_1e-6_psi0_angles_flat_draws_within_each_state.csv:
    R = 3: 0.0871 0.0870 0.0865 | 0.1320 0.1321 0.1294 | 0.3611 0.3624 0.3625 mHa; 502,034 / 613,467 / 658,471 determinants
    R = 5: 0.0728 0.0729 0.0728 | 0.0608 0.0610 0.0610 | 0.2051 0.2051 0.2051 mHa; 528,365 / 686,229 / 757,940 determinants
    Against |c|^2 (uncapped, row 46, DOC): 0.233 / 0.456 / 1.867 (R = 3), 0.156 / 0.339 / 1.208 (R = 5).
    => flat error / |c|^2 error at 1e8: 0.37 / 0.29 / 0.19 (R = 3); 0.47 / 0.18 / 0.17 (R = 5): matches row 47. Flat dimension /
       |c|^2 dimension (R = 5, vs capped-study dims of spot-check 2; uncapped dims not re-read) about 2.8 / 2.4 / 2.4.
    csf_span_weight_threshold 1e-12 here too.
