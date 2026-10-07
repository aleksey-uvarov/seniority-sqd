# Reviewer 3: style and concreteness

Source: `docs/solved/PT_angle_investigation.tex` (1151 lines, treated as authoritative) and `QSENSE_SQD_New_Manuscript-2.pdf` (25 pp., every page viewed). Findings cite the PDF page, the section and the tex line(s). The tex and PDF match in content. The rendering issues in R3-03 and R3-04 come from the tex itself, not from a version mismatch.

This review does not delete anything. A cut means "cut or condense, author's call", and each one comes with condensed text. The voice stays. The test I applied to each aside: does it tell the reader something, or record an honest change of mind? If not, it's noise.

---

## 1. Top 10 changes by impact on the reader

### T1. Define the cast before Sec. 2 uses it (High)
**Where:** pp. 1–6, Secs. 1–4 (tex 69–275).
**Problem:** Sec. 2.1 (tex 98) uses ψ_ref, c₁ and c₂, and Sec. 2.1/2.2 use "the oracle" (tex 102, 135). Sec. 3 uses "HF rows", "25 pairs", "saddle frame" (Fig. 1 title), r_EN = c₂ and Ω. None of these is defined until Sec. 4 (Alg. 1, tex 256–260), Sec. 5.1 (frames, tex 281) or Sec. 5.4 (oracle, Eq. 12, tex 341). Seniority Ω is never defined in Part I; its only definition is Ω(D) in Appendix C.4 (tex 949, p. 23). A group member who doesn't know the codebase can't follow Sec. 2–3.
**Fix (pick one):**
(a) Move Sec. 4 ("en-csf as it actually runs") up to become Sec. 2, right after the rotation identity. This order works: what we sample → how the angles are made today → what the angle should be → why the rules differ → data. The renumbering is free because every cross-ref uses `\ref`.
(b) Or add this box at the end of Sec. 1 (after tex 89):
```latex
\paragraph{Cast (used from here on).}
\begin{itemize}
  \item \emph{Seniority} $\Omega$: number of singly occupied orbitals of a CSF; $\Omega_{\max}=10$ for 10o/10e. ``sen-$k$'' $\equiv\Omega=k$.
  \item $\psi_{\text{ref}}$: the reference state en-csf measures every CSF against. For N$_2$ ($\Omega_{\text{ref}}=0$) it is the Aufbau/HF CSF \texttt{2222200000}, so ``HF rows'' $=$ ``$\psi_{\text{ref}}$'s own rows'' $=$ ``self-rows'': the 25 $(i,a)$ pairs ($5$ occupied $\times$ $5$ virtual) acting on it.
  \item $c_1, c_2$: Epstein--Nesbet first-order coefficients of $\Phi$ and its partner $\Phi'$ relative to $\psi_{\text{ref}}$,
        $c_1=\bra{\psi_{\text{ref}}}H\ket{\Phi}/(E_r-E_\Phi)$, $c_2=\bra{\psi_{\text{ref}}}H\ket{\Phi'}/(E_r-E_{\Phi'})$ (Alg.~\ref{alg:en-csf-current}).
  \item \emph{Oracle}: angles read off the exact singlet FCI vector, $\theta=\operatorname{atan2}(C_{\Phi'}\,\mathrm{sign}\,C_\Phi,|C_\Phi|)$ (Sec.~\ref{sec:oracle}).
  \item \emph{Saddle / stable frame}: two orbital sets for N$_2$ (RHF a saddle point vs.\ a stable minimum at 1.50, 2.50\,\AA; Sec.~\ref{sec:learned}). Part~I is saddle frame unless stated.
  \item Arm letters (A, F, M, C, \dots): Who's who table, Sec.~5.1.
\end{itemize}
```

### T2. One symbol, one meaning (High)
**Where:** throughout.
**Problem:** Several symbols mean different things in different places:
- **D** has five meanings: the correlation gap E_Φ − E₀ (Sec. 3.1, tex 167; the 3.2 table header "wanted, D = 0.1"); arm D, all θ = 0 (tex 300); the density matrix (B.1, tex 663); the DMRG bond dimension (C.4, tex 967–972); a determinant (Eq. 39, tex 947).
- **V** has four: the coupling ⟨Φ|H|Φ′⟩ (Eq. 6); the perturbation H − H⁽⁰⁾ (Eq. 17); V̂_µ in Eq. 13 (undefined); the code's Fock `V = 2*einsum…` (tex 670).
- **c₁, c₂** are EN coefficients in Sec. 2/Alg. 1 but exact FCI coefficients in Eq. 12 (tex 341) and in Sec. 8 item 7 (tex 528). Eq. 12's c₁ is literally the C_Φ already defined in Eq. 5.
- **"en"** has four meanings: the Epstein–Nesbet rule "EN" (Sec. 3); `en-csf`; the old failed `en` pair source (App. A, tex 623); the adaptive **`en` scorer** (Sec. 5.6, tex 400), which ranks UCSFs by the EN energy lowering of their unseen determinants and has nothing to do with angles.
- **"oracle"** means FCI angles in the report. In the code, the "oracle EN scorer" (`utils_sample_reallocation_optimized.py:590`) is a different thing.

**Fix:**
- Rename the correlation gap D → **δ** (or E_corr^Φ); write "bond dimension M" in C.4 and "determinant d" in Eq. 39. Arm D can keep its letter.
- In Eq. 12 write `c_1→C_\Phi, c_2→C_{\Phi'}`, and in Sec. 8 item 7 "threshold on $C_\Phi^2+C_{\Phi'}^2$".
- In Sec. 5.6 (tex 400) replace "`en` scorer, no amplitude access" with:
  > adaptive allocation with the Epstein–Nesbet scorer (`--adaptive_sampling_scorer en`: each round, shots go to the UCSFs whose not-yet-seen determinants would lower the current intermediate ground-state energy most; "no amplitude access" = every unseen determinant weighted equally), 9 rounds, all budget scorer-driven (`exploration 0, adaptation 1`).
- In Part II Eq. 13 drop "Ŵ_µ V̂_µ|HF⟩ =".

### T3. "Which run?" The same cell has different numbers in different tables, and three different statistics are used (High)
**Where:** Sec. 4 (tex 275), 5.4 (tex 352–362), 5.5 (tex 385–391), 5.6 (tex 410–433), Fig. 4/5 captions, C.3 (tex 926).
**Problem:**
- F at 2.50 Å: 6.94 / 2.51 / 1.91 / 1.33 mHa in Sec. 5.4 vs 6.74 / 2.67 / 1.97 / 1.34 in Sec. 5.6.
- F at 1.50 Å, 10⁶: 6.03 (Sec. 5.5) vs 6.45 (Sec. 5.6).
- C at 2.50 Å, 10⁶: 1.46 vs 1.35.
- Tier split at 1.10 Å: 32/3061/382 (Sec. 4) vs 32/3158/285 (C.3, "after the seeding fix").
- Statistics: Sec. 5.4 uses mean ± sd, Sec. 5.6 the arithmetic mean, Figs. 4–5 the geometric mean ± log-SEM.
- Singlet counts appear as "(0)", "(0/5)", or not at all.

The reader can't tell whether these are different runs (independent vs per-state seeding? pre/post cap? pre/post R-35?) or errors.
**Fix:** Give every results table a one-line provenance in its caption, e.g. Sec. 5.4:
> Uniform allocation, independent seeds (before `--per_state_seeding`), saddle frame, 5 seeds; mean ± sd in mHa; (n) = seeds whose ground state is a singlet, out of 5.

Sec. 5.6:
> Paired seeds (`--per_state_seeding`), same five seeds; arithmetic mean in mHa; these supersede Secs. 5.4–5.5 where cells overlap.

Use one singlet notation everywhere: "(n/5)", shown only when n < 5. Then add one sentence to C.3: "The C.3 counts come from the 2026-09-xx run (`<commit>`); Sec. 4's are from `main` after d599f783."

### T4. Make the TL;DR match the body (High)
**Where:** p. 1, tex 61.
**Problems:**
- "Adaptive shot allocation moves it by up to 17×", but Sec. 5.6 (tex 439) says M improves **20×**.
- "Swapping angle sources moves the error by ∼2× at most", but the paired table has F/M at 3.6× (2.50 Å adaptive 10⁷: 0.82 vs 0.23) and U at 37×. The claim needs its scope.
- "Capping them at π/4 fixes it" overclaims: F still misses the singlet at 2.50 Å adaptive 10⁴–10⁵ (tex 430–431) and in the stable frame at every budget (tex 472).
- The ledger IDs (O-2, R-35, …) used later are never located.

**Replacement:**
```latex
\textbf{The answer.} Mostly NO. One angle formula was broken: $\psi_{\text{ref}}$'s own pair angles were unbounded, and at 2.50\,\AA{} that alone trapped every seed in a triplet. Capping them at $\pi/4$ (\texttt{main}, \texttt{d599f783}) gives a singlet in every uniform-allocation seed from $10^5$ shots on (saddle frame). After that, swapping between sensible angle sources (en-csf, MP2, oracle) moves the error by $\lesssim2$--$3\times$; adaptive shot allocation moves it by up to $20\times$ (1.10\,\AA, $10^6$ shots). The angles were never the main event.

\textbf{Where the bodies are buried.} Archive: tag \texttt{investigations-2026-09-30} (\texttt{git worktree add ../archive investigations-2026-09-30}); status pages in \path{docs/investigations/}; ledger IDs (O-$n$, R-$n$) refer to \path{docs/21_CODE__BUG_LEDGER.md}. Every number in Part~I is recomputed from the stored results, and the energy identities from the FCIDUMP integrals. The code to-do list is Sec.~\ref{sec:actions}.
```

### T5. Figures: five of seven are never cited; Figs. 4–5 are unreadable; Figs. 6–7 have no provenance; two sections are empty (High)
**Where:** pp. 5, 13, 14, 19, 22.
**Problems:**
- `\ref` counts: fig:rules 0, fig:paired-shots 0, fig:paired-dim 0, fig:amplitudes 0, fig:placeholder 0.
- Figs. 4–5 are two stacked figure PDFs each. Each half has its own suptitle and a duplicate legend. At `\linewidth` the axis text is about 4 pt. Fig. 5's legend wraps, so "10⁴ shots" sits alone below the arm list.
- The y-axes are in **Ha** while every table and the text use **mHa** ("chemical accuracy (0.0016 Ha)" vs "1.6 mHa" in the text).
- The legend label "F EN-CSF, literal HF det. (self-row clipped = current en-csf)" is jargon the text never uses.
- Figs. 6 and 7 (Fe₂S₂) use condition names (ROHF5, BROKEN, "gen Fock diagonal (CASSCF 1RDM)", EN) that no caption defines. They show a "π/2 bound" line, and the Fig. 6 file is dated 2026-09-09, **before the cap** (d599f783, 2026-09-30). Nothing says so.
- C.1 "Some results" and C.3 "Some more results" are headings with only a figure, and the `\newpage` at tex 817 and 924 leaves about 0.7 blank page each (pp. 19, 22).

**Fix:**
- Cite every figure. Fig. 2: in Sec. 3.3 after the error table, add "(Fig. 2 shows all 25 rows)". Fig. 4: in the first Sec. 5.6 bullet, add "(Fig. 4)". Fig. 5: in the "small subspaces" bullet, add "(Fig. 5)".
- Regenerate Figs. 4–5 as one 2×3 grid each: shared legend once at the bottom, 8 pt at final size, y in mHa, legend "F en-csf (current main)".
- Fig. 6 caption:
  > Fe₂S₂ 10o/10e, all seniority sectors, 2026-09-09 (before the π/4 cap). (a) CSFs per seniority; (b) selected pair excitations per seniority for MP2 vs EN; (c) |θ| per seniority by orbital-energy source: ROHF5 = S=5 ROHF Fock diagonal (App. B.2), BROKEN = closed-shell HF orbital energies (`orbene="broken"`, Sec. 8 item 2), gen-Fock = CASSCF-1RDM generalized Fock diagonal (B.3), EN = old per-reference EN.
- Retitle C.1 → "Fe₂S₂ angle distributions by PT flavour (pre-cap)" and add two sentences on what the figure shows. Retitle C.3 → "Seeding fix and reference overlap". Delete the two `\newpage`.

### T6. Part I and Part II say the same things two to six times; condense the Part II copies to pointers (Medium, about 1.5 pp.)
Each Part II copy below should keep only what's new as log.

| Content | Copies (tex) | Recommendation |
|---|---|---|
| Rotation identity e^{θT} = cos + T sin | Sec. 1 (76–89); Part II intro (574–581); C.2 item 3 + footnote 1 (834–842) | Part II intro: keep the three "trench coat" bullets (Â replaces Φ, unitarity, linearization). They are new. Replace tex 578–581 with "On span{Φ, Φ′}, T² = −1, so e^{θT}\|Φ⟩ = cos θ\|Φ⟩ + sin θ\|Φ′⟩ (Eq. 4), whereas Â\|Φ⟩ = \|Φ′⟩." In C.2 item 3, replace the series with "as in Eq. (3), e^{θT_ij} = cos θ + T_ij sin θ". |
| en-csf algorithm | Alg. 1 (250–274); Alg. 2 (885–914) | Alg. 2 adds three justifications (why donor seeding exists, the "0 not NaN" rationale, the discarded-tier verification) but repeats the rest. It also **contradicts** Alg. 1: donors from "Ω_ref − 2, Ω_ref − 4" (906) vs "Ω_ref ± 2, ±4" (266); and it still lists "MP2 pool amplitudes" as required input. Condense to: "More formally: Alg. 1 is what shipped. Design notes behind it:" plus 3 bullets (texts in R3-41). |
| Reference overlap with FCI | Sec. 5.2 table (311–320); C.3 table (930–941); C.4 sector table (979–987) | Add the useful C.3 column (E_FCI − E_ref = 0.094 / 0.246 / 0.637 Ha, which is Sec. 3's δ) to the Sec. 5.2 table. In C.3 keep only the correction sentence ("the 2.50 Å row previously quoted the spin-contaminated root…; the first reference I had was 2202220000…"). Keep the C.4 table (it adds P(Ω)). |
| "Pipeline searches only the sampled space ⇒ Aufbau" | 256, 308, 864, 892, 941, 989 (six times) | Keep in Alg. 1 and Sec. 5.2; elsewhere use "(Sec. 5.2)". |
| Ceiling paradox | Sec. 5.4 bullet (374); Sec. 7 item 2 (484); Sec. 8 item 5 (521) | Sec. 7 item 2 → "Kill the ceiling paradox (tool: Sec. 8 item 5)." |
| k capped pairs leave 2^{−k} | 103, 397, 442, 514 | Keep 103 and 514; tex 397 last sentence → "(the cap is per pair; Sec. 8 item 3 for what that costs)". |
| MP2 "4× too big" claim | 554, 725, 630 | Keep the Sec. 8 entry. In B.1 replace the parenthetical (725) with "(The ½ is from `g_transformed = 0.5*g_raw.transpose(0,2,3,1)`; see 'Looks like a bug, isn't'.)" |
| Spin-trap re-run | Sec. 7 item 1 (483); Sec. 8 item 1 (495–497) | Sec. 7 item 1 → one line + pointer (R3-35). |
| D.1 "What is implemented" | 997–1016 restates Eqs. 41–42 = Alg. 1 | Replace D.1 with "Shipped rule: Alg. 1 (atan2 of c₂ sign c₁ and \|c₁\|)." Keep D.2–D.5. |

### T7. Separate Sec. 7 (science) from Sec. 8 (code), and give every action item a "Done when" (Medium)
**Where:** pp. 10–12, tex 481–556.
**Problems:**
- Three of Sec. 7's six items (1, 2, 6) are Sec. 8 items in other words.
- Sec. 8 items 10 (Docs) and 11 (Data hygiene) aren't code changes.
- Only items 1 and 4 have "Done when".
- Item 10's third bullet ("Track this file") is about the report itself, which is untracked (`?? docs/solved/PT_angle_investigation.tex`).

**Fix:**
- Sec. 7 keeps only the open *questions* (3, 4, 5, and the Fe₂S₂ half of 6). Items 1, 2 and the code half of 6 become pointers (R3-35).
- Move items 10–11 into a new `\subsection*{Docs and data hygiene}` after "Looks like a bug, isn't".
- Add "Done when" lines (R3-37).

### T8. Replace noise asides with the information they gesture at (Medium)
(These are judgments; the voice stays.)
- tex 612, "(I was confused about why there wasn't a square in the numerator but now i know)". Say what you now know:
  > (Why no square? The *amplitude* is linear in V; the second factor of V in E⁽²⁾ comes from ⟨φ₀|V|φ_j⟩. The angle wants the amplitude, not the energy.)
- tex 635, "yeah whatever we basically just pick…". The paragraph carries real information. Cut only the opener and fix the typos:
  > What the code actually picks: one DOMO placement per SOMO set (the lowest orbitals doubly occupied, which I GUESS makes chemical sense), and one genealogical coupling: the FIRST one, `list_CSF_prototype[:1]`, not the one with the largest support, like I thought. Pair rotations are applied largest-energy-contribution first:
- tex 876, "because that's where we start killing babies." Keep it, but attach the meaning. As written a reader can't tell what dies:
  > …because that's where we start killing babies: at θ = π/2, cos θ = 0 and the parent CSF hands ALL its weight to the partner, so it disappears from the sample.

  (Author's call whether this line survives a group audience; with the gloss it at least carries information.)
- tex 878, "pfff … STUPIDDDD … beee". Condense to the worry and the verdict:
  > What if a sector has many CSFs to choose from? JUST THE SMALLEST IN ENERGY? That means computing energies, which felt STUPID: the only diagonalizations we do are in a tiny subspace, and this one wouldn't be. (Verdict: it's only diagonal elements over the sampled CSFs, so it costs nothing. That's what the code does now.)
- tex 892, "so who cares" inside the algorithm box → "so it doesn't matter".
- tex 797, B.3: "(I have more to say about this, but it doesn't matter for now…)". Either say the one thing or cut it. Suggested:
  > Needs the 1RDM, i.e. something close to the answer, so it's not a practical source for large systems. We use it only as a reference curve (the "gen Fock diagonal (CASSCF 1RDM)" condition in Fig. 6).

### T9. Rendering bugs that mislead or look unfinished (Medium; one-line fixes)
- **CLI flags render with a single dash.** `\texttt{--per\_state\_seeding}` prints as "-per_state_seeding" (pp. 6, 9, 10, 11, 12, 22; 13 occurrences of `\texttt{--`). Copy-pasting it gives the wrong flag. Fix:
  ```latex
  \newcommand{\cli}[1]{\texttt{-{}-#1}}   % then \cli{per\_state\_seeding}
  ```
  or a global replace `\texttt{--` → `\texttt{-{}-`.
- **Nested brackets** "⟨|ψ_ref⟩| H ||ψ_ref⟩⟩" (p. 22 Alg. 2, p. 23 C.3 text and table header) come from `\psiref` already containing `\ket` (tex 44) and being wrapped in `\bra{}`/`\braket{}`. Fix: change tex 44 to `\newcommand{\psiref}{\psi_{\text{ref}}}` and write `\ket{\psiref}` where a ket is meant (tex 892, 928, 945).
- **Running header "PRIME AI paper"** on every page is a template leftover from PRIMEarxiv.sty. After `\begin{document}`:
  ```latex
  \pagestyle{fancy}\fancyhead[R]{\textit{PT angles for QSENSE states}}
  ```
  (or `\renewcommand{\headeright}{…}` if the sty defines it).
- **Orange TODO** on p. 24 (tex 974). The block2 version (0.5.3) is already in the settings paragraph, and the section ends "moot for now". Replace with:
  > (Run in a standalone block2 0.5.3 environment, not cross-checked against the repo's PyCI environment; moot, see below.)
- The `\cancelto` arrow on p. 21 (tex 868) runs through the next line. Add `\\[4pt]` before "Now, c₂ …" or drop the cancel.
- Typos (they read as noise, not voice): descisions, sepparate, restruct, simething, unfeasable, bassi, orbtals, soubly, measureing, doagonalizations, soecific, becuase, proceeed, excitaions, filterd, exacly, **doesn0t**, "pT flavour", Moller → Møller, Nan → NaN, "Fe2S2" unsubscripted in Part II and the Fig. 6 caption, \|ϕ_u⟩ → \|ϕ_µ⟩ (tex 562).

### T10. Sec. 5.5's pre-registered test isn't visibly evaluated (Medium–High)
**Where:** p. 8, tex 378–395.
**Problems:**
- Rule (3) is "no worse than A at **1.10 Å**", but the table has a **1.50 Å** column and no 1.10 Å column. The reader can't check rule (3).
- The "HF-row err (2.50 Å)" column is the mean \|Δsin²θ\| from Sec. 3.3, a weight error, in a table whose other columns are mHa energy errors.

**Fix:**
- Add the 1.10 Å 10⁶ column (or change rule 3 to 1.50 Å if that's what was pre-registered and say so).
- Rename the column `HF-row $\overline{|\Delta\sin^2\theta|}$`.
- Add a pass/fail column (✓/✗ per rule). The current text "G1, G2, G2d all fail; G2 ties F within noise" then becomes readable at a glance.
- Explain why A = Ab = F at 1.50 Å (6.03): "the cap never fires at 1.10 or 1.50 Å, so these arms coincide there."

---

## 2. Page-by-page findings

| ID | Sev | Location | Problem | Fix |
|---|---|---|---|---|
| R3-01 | Med | p. 1, title/header | "PRIME AI paper" header | T9 |
| R3-02 | High | p. 1, TL;DR (tex 61) | 17× vs 20×; "∼2× at most" unscoped; "fixes it" overclaims | T4 replacement |
| R3-03 | Med | p. 1, TL;DR (tex 63) "Where the bodies are buried" | Keep the header. It doesn't say how to open the tag or where the ledger lives. | T4 replacement |
| R3-04 | Low | p. 1, Part I opening | No roadmap; Part I has 8 sections of mixed type | After `\part{Current understanding}` add: "Secs. 1–4: what we sample and what the angle should be; 5: the N₂ data; 6–8: decided / next / code to-do." |
| R3-05 | Med | p. 1, Sec. 1 (tex 74) "One DMO placement per SOMO set" | DMO here, DOMO elsewhere (524, 635, fn 2); SOMO/DOMO never expanded | "One placement of the doubly occupied orbitals (DOMOs) per set of singly occupied ones (SOMOs) …"; use DOMO everywhere |
| R3-06 | High | p. 2, Sec. 2.1 (tex 98) "en-csf plugs in first-order guesses, C_Φ ≈ c₁" | c₁, c₂, ψ_ref used before definition | T1 |
| R3-07 | Low | p. 2 (tex 98) "Hold that thought." | Keep, but say where it pays off | "Hold that thought (Sec. 3.2, 5.4)." |
| R3-08 | Med | p. 2, Sec. 2.1 (tex 102) "the oracle (Sec. 5.4) says" | Oracle used before definition | T1 |
| R3-09 | Med | p. 2, Sec. 2.2 (tex 135) "on all 25 HF rows to 5×10⁻⁷ Ha" | Which geometry? Why 25? | "on all 25 HF rows (5 occupied × 5 virtual) at 1.10 and 2.50 Å, to 5×10⁻⁷ Ha" |
| R3-10 | Med | p. 2 (tex 135) "15/181, 46/221 and 47/245" | Numerator and denominator undefined ("rows with real weight": what threshold?) | "positive ratios on 15 of 181, 46 of 221 and 47 of 245 rows with C_Φ² + C_Φ′² > 10⁻⁴ (1.10, 1.50, 2.50 Å)" (insert the threshold actually used) |
| R3-11 | Low | p. 3, Sec. 3 (tex 138) "Here's the punchline of the whole madness." | Fine. Sec. 3 belongs before the data as the explanation, once T1 is done. No reorder needed. | Keep |
| R3-12 | Med | p. 3, Eq. 10 / bullets (tex 167–173) | D (correlation gap) collides with arm D, density D, bond dimension D | Rename δ (T2) |
| R3-13 | Med | p. 4, Fig. 1 | x-label "Gap above reference energy (Ha)", but the three markers measure gaps above three different energies; tiny row labels; row order differs between panels without saying so | x-label "Denominator (Ha)"; caption add "Rows sorted by the exact gap; orbital indices are 0-based active orbitals (0–4 occupied in HF)." |
| R3-14 | Med | p. 4, Sec. 3.2 (tex 188) "The table we kept going back and forth on" | Lead-in is conversational filler, and the reader isn't told what to read from the table. The Δ values are hand-picked ("Δ picked per row") with no stated rationale. | "Weight cos²θ kept on Φ for representative (c₂, Δ) pairs (Δ chosen so that V = −c₂Δ is a plausible N₂ coupling; n.p. = (c₂, δ) combination forbidden because δ ≥ E_Φ − E_low). Columns 3–5 are what rules built from c₂ alone give; 6–7 are what Eq. 11 wants." |
| R3-15 | Low | p. 4 (tex 206) "Moral: … your reference energy is garbage" | Keep: it carries the point | Keep |
| R3-16 | Med | p. 5, Sec. 3.3 table (tex 212) | Pair labels "1→8", "4→5" unexplained (0-based? active?); caption "(Ha; ratios r)" sits outside the table | Make it a captioned table: "HF rows at 2.50 Å, saddle frame. Orbitals are 0-based active indices (0–4 occupied). V and gaps in Ha; r columns are dimensionless ratios C_Φ′/C_Φ." |
| R3-17 | Med | p. 5, Fig. 2 | Never cited; panel (e) "E₀ denominator" vs table "BW, E₀ = E_FCI" | Cite it (T5); retitle (e) "BW (E₀ = E_FCI)" |
| R3-18 | Med | p. 6, Sec. 4, Alg. 1 | Placed after the sections that need it | Move it (T1a) |
| R3-19 | Med | p. 6 (tex 275) "out of 3475 rows" | "rows" is defined only in Sec. 5.1 (tex 283) | "out of 3475 (Φ, i, a) rows (466 CSFs × their applicable pairs)" |
| R3-20 | Med | p. 6, Sec. 5.1 (tex 283) "466 sampled CSFs" | "sampled" means both "selected into the CSF set" and "drawn as shots", which is confusing in a sampling paper | "466 CSFs in the UCSF set" (or "selected CSFs") consistently, keeping "sampled" for shots |
| R3-21 | Low | p. 6 (tex 281) full FCIDUMP paths in running text | Useful for the future self, but long | Keep, or move to a footnote; the second path is already abbreviated with "…" |
| R3-22 | Low | p. 6 (tex 282) FCI energies to 8 decimals here, 6 in C.3/C.4 | Inconsistent precision for the same numbers | 6 decimals (µHa) everywhere |
| R3-23 | Low | p. 6 (tex 282) "Remember that; it comes back to bite." | Keep; add a pointer | "…comes back to bite (Plot twist #3, Sec. 5.6)." |
| R3-24 | Med | p. 6 (tex 285) "Orbital energies: diag_h1 for en-csf (deprecated…), sidecar for MP2" | "sidecar" undefined; and diag_h1 doesn't affect en-csf angles (Sec. 8 item 2), so why list it? | "Orbital energies: MP2 uses the sidecar Fock diagonal (Prop. 2's ε_p); en-csf's angles never use orbital energies (its `diag_h1` setting, deprecated since 22c2bbba, is inert)." |
| R3-25 | Low | p. 7, Who's who table | Fine where it is: first arm use is Sec. 5.2/5.4. Missing: what "self-row"/"literal HF det." means | Covered by T1's cast box |
| R3-26 | Low | p. 7, Sec. 5.2 table | 0.9677 / 0.892 / 0.3496 mixed precision; add the δ column (T6) | 3 decimals |
| R3-27 | Low | p. 7, Sec. 5.3 (tex 336) dimension formulas + two dimension lists | Thorough; the reader only needs "empty at Ω = 0, 2" | Keep (it proves the point). Optionally move the two formulas to a footnote. |
| R3-28 | Low | p. 7 (tex 343) "Validated to death (validation_report.txt)" | Keep the voice; give the path | `experiments/N2_sweep/oracle_fci_angles/validation_report.txt` (on the tag) |
| R3-29 | Med | p. 8, Sec. 5.4 table + ceilings (tex 352–366) | 1.10 Å rows duplicate Sec. 5.6; "A = F" unexplained; "summed overlap from 0.7620 to 0.7750": overlap of what, summed over what? | "A = F (the cap never fires at 1.10 Å)". Rewrite: "Optimizing all of a CSF's angles jointly (arm E) raises Σ_µ \|⟨ϕ_µ\|FCI⟩\|² over the 466 UCSFs only from 0.7620 to 0.7750 (2.50 Å)…" (adjust to the actual quantity). |
| R3-30 | Med | p. 8 (tex 370) "It zeroes 62% of the rows" | Geometry missing | "…62% of the 3475 rows at 1.10 Å" |
| R3-31 | High | p. 8, Sec. 5.5 | Rule (3) vs table column; mixed-unit column | T10 |
| R3-32 | Med | p. 9, Sec. 5.6 (tex 400) | "en scorer, no amplitude access, exploration 0, adaptation 1" is opaque; "Adaptive cells at 1.10 and 1.50 Å stop at 10⁶" gives no reason | T2 replacement; add the reason (e.g. "(cost; already at the reachable-space ceiling)") |
| R3-33 | Med | p. 9, Sec. 5.6 table vs Fig. 4 | Same data, different statistic (arithmetic vs geometric mean) | T3: say so in the Fig. 4 caption: "geometric mean, so values differ slightly from the table" |
| R3-34 | Low | p. 10 (tex 446) "Plot twist #3" is an underlined paragraph; #1 and #2 are subsections | Inconsistent navigation; #3 is the most important twist | `\subsection{Plot twist \#3: the spin trap}\label{sec:spintrap}` |
| R3-35 | Med | p. 10–11, Sec. 7 (tex 483, 484, 488) | Overlaps Sec. 8 items 1, 5, 3 | Item 1: "Does `--enrich_between_rounds` rescue the 2.50 Å adaptive cells? (Sec. 8 item 1.)" Item 2: "What are F\C and C\F, and where is the FCI weight? (Sec. 8 item 5.)" Item 6: "Fe₂S₂: how often does the cap fire, and what is Πcos²θ per CSF? (Sec. 8 item 3; N₂ 2.50 Å HF: 0.029.)" |
| R3-36 | Med | p. 10 (tex 472) "Infinite shots, PERFECT angles, and it still misses" | C is the capped oracle, not perfect angles; and B (raw oracle) does worse (quintet) | "Infinite shots, oracle angles, and it still misses chemical accuracy." |
| R3-37 | Med | p. 11–12, Sec. 8 items 2, 3, 5–9 | No "Done when" | 2: "Done when the Fe₂S₂ MP2 arm's orbene is set to an approved source, or the arm is labelled historical in every table." 3: "Done when `[THETA]` prints n_capped and min Πcos²θ, and the per-CSF CSV has the columns." 5: "Done when the F-vs-C report runs on the 2.50 Å ceilings and names the missing weight." 6: "Done when a non-canonical-placement unit test passes." 7: "Deferred until the oracle returns." 8: "Done when a bare-CLI run with `--seed` reproduces a toml run's random numbers." 9: "Done when ⟨S²⟩ is computed from PyCI's own determinant list." |
| R3-38 | Low | p. 11, Sec. 8 item 1 (tex 495–497) | Long, but each clause carries evidence. Fine. | Optionally drop "(the `[SPIN]` line and `spin_info` already exist; put them in the tables)" → "(`[SPIN]`/`spin_info` exist)" |
| R3-39 | Low | p. 11–12, Sec. 8 item 6 (tex 524) | 9 lines. The sign-flip explanation is useful; "pair_is_applicable's docstring says the two match. They don't. They just never disagree today…" can be tighter. | "…The docstring claims the two match; they only agree because canonical DOMO placement makes the reverse case impossible (0 of 3 475 rows at each geometry). Sample any other placement and en-csf hands those rows a donor angle for the OPPOSITE move." |
| R3-40 | Low | p. 12, "Already fixed, don't redo" / "Looks like a bug, isn't" | Highly useful; keep (see §3) | Keep. Item 11 pointer "(item 11)" will need renumbering after T7. |
| R3-41 | Med | p. 13–14, Figs. 4–5 | Duplicate legends/suptitles, ~4 pt text, Ha axes, jargon legend, never cited | T5 |
| R3-42 | Med | p. 15, Part II intro (tex 562–571) | Eq. 13 "Ŵ_µ V̂_µ\|HF⟩" undefined; T_ij with j > i vs T_ia elsewhere; "\|ϕ_u⟩"; "QSENSE paper explores … PT and AO": AO undefined, paper uncited | Replace Eq. 13 by "\|ϕ_µ⟩ = Π e^{θ_ia T_ia}\|Φ_µ⟩ (Eq. 1)"; add "(this log writes T_ij for Part I's T_ia, i → j)"; "PT (perturbation theory) and AO (amplitude optimization) [cite QSENSE paper]" (check the expansion of AO) |
| R3-43 | Low | p. 15 (tex 589–610) textbook RSPT Eqs. 17–23 | Standard; only Eq. 20 and the underbrace "amplitude" matter | Condense (author's call): keep Eq. 20 and one line "E⁽²⁾ = Σ_j (amplitude)·⟨φ₀\|V\|φ_j⟩". |
| R3-44 | Med | p. 16 (tex 612, 635) | Noise asides | T8 |
| R3-45 | Low | p. 16, App. A list item 1 (tex 619) | Raw call signature in prose ("space where single excitaions are allowed") | `\texttt{UCSFs\_from\_pair\_amplitudes(...)}` builds the UCSFs; it calls `prepare_grouped_ia_pair_amplitudes`, which branches on `pair_amplitude_source`: |
| R3-46 | Low | p. 17, App. A closing paragraph (tex 648) | Excellent: answers the opening question. A model for the other appendices. | Keep |
| R3-47 | Med | p. 17, B.1 (tex 657–682) | The false start (D = diag(2…), Eq. 26, "the code does not respect…") reads as a code bug; it was a double count in the derivation. Clutter, and misleading. | Condense to: "Closed-shell Fock: F_pq = h_pq + 2Σ_i g_pqii − Σ_i g_piiq, sums over doubly occupied i (an occupied-orbital indicator density, not total population; using D_rr = 2 here double-counts, which was my first attempt). This is exactly `fcidump_to_utilcsf`'s `V = 2*einsum(...) - einsum(...)`." |
| R3-48 | Low | p. 17 (tex 692–694) "avoiding an explicit proof of that fact for every determinant compared below" | Superfluous | Cut |
| R3-49 | Low | p. 18, B.1 Code check parenthetical (tex 725) | Third copy of the 4× story | T6 |
| R3-50 | Med | p. 18, B.2 (tex 767–770) "Neither the code nor its comments state why…" | A real open question that bears directly on Sec. 8 item 2 (Fe₂S₂ MP2 denominator), but lives only in the log | Add "(open; see Sec. 8 item 2)" and list it in Sec. 7 |
| R3-51 | Low | p. 18, B.3 (tex 797) | Stub with an unexplained "more to say" | T8 |
| R3-52 | High | p. 19, Fig. 6 + empty C.1 | No provenance (pre-cap), undefined condition names, blank half page | T5 |
| R3-53 | Low | p. 19, C intro (tex 802) "bassi" | typo | "basis" |
| R3-54 | Low | p. 20, C.2 (tex 820–847) | "three new descisions", but item 3 is the rotation identity, not a decision; switches from Ω = k to Ω = 6 | "two decisions and one identity"; condense item 3 (T6). Keep the rest as log: it's the origin of en-csf. |
| R3-55 | Low | p. 20, footnotes 2–3 | Footnote 3's "Confirmed: …" is exactly the right correction style; footnote 2 has "doesn0t", "but but but" | Fix typos; keep |
| R3-56 | Med | p. 21 (tex 876–880) | "killing babies", "pfff/STUPIDDDD" | T8 |
| R3-57 | Low | p. 21 (tex 880) "ACTUALLY NO; … (Tried it …) Why orthogonal-or-parallel at all? … The code has exactly two branches…" | Valuable (it's the only place the half-overlap failure mode is explained), but buried in a 12-line paragraph | Split it: keep "ACTUALLY NO…(Tried it, Sec. 5.3…)" as log, and move "Why orthogonal-or-parallel at all? …rest" into a Part I Remark after Alg. 1 titled "Why ψ_ref must be parallel or orthogonal to each CSF". |
| R3-58 | Med | p. 22, Alg. 2 | Duplicates Alg. 1 and contradicts it (Ω_ref − 2, −4 vs ± 2, ± 4) | Condense (T6). The three design-note bullets: (1) "ψ_ref's own row is a 0/0 under the c₁ ratio (E_r − E_ψref ≡ 0), so the harvesting loop can't see it; seed it directly, capped at π/4, or a donor θ can exceed π/2 and break `donor_theta`'s (−π/2, π/2) assumption." (2) "Numerators/denominators ≤ ε give 0, not NaN; that's the common case, since only CSFs within a double excitation of ψ_ref couple." (3) "Discarded = real Slater–Condon disconnection: exhaustively checked, 0 discarded rows trace to 'not applicable' or a vanishing denominator." |
| R3-59 | High | p. 22, Fig. 7 + empty C.3 heading | Same as Fig. 6; panel (c) "SQD energy (Ha)" with a −1.163×10² offset and no reference energy, so it can't be read as error; `\label{fig:placeholder}` | Caption: "Fe₂S₂ 10o/10e, pre-cap (date/commit). (a) pairs per seniority by condition, (b) \|θ\| distributions (dashed: π/2), (c) SQD energy vs shots, seniority 0–10, no orbital rotation." Relabel to `fig:fe2s2-encsf`. Cite it in C.3. |
| R3-60 | Med | p. 23, C.3 (tex 926) "n2_1_10, real pipeline run" | Tier counts differ from Sec. 4 with no explanation; run name is a directory stub | T3: "Run n2_1_10 (date, commit, before d599f783)…" |
| R3-61 | Low | p. 23, C.3 table | Duplicates Sec. 5.2 | T6 |
| R3-62 | Low | p. 23, C.4 "Settings" (tex 967) | 8 lines of DMRG schedule for a decision marked moot. Keep the two gotchas (driver.dmrg returns the pre-truncation energy; S_z-mode lands on quintet/septet). | Condense the schedule to "standard warm-up D = 1→256, noise 10⁻⁴→0, 30 sweeps max, seeds 11/23/37; script: `<path>`" |
| R3-63 | Med | p. 24, orange TODO (tex 974) | Placeholder left in a circulated document | T9 |
| R3-64 | Med | p. 24, App. D title "Claude's proposed improvement" | It's now the record of a rejected alternative; the title names the proposer, not the content. The section is also a near-copy of `docs/three_state_theta_alternative.tex`. | `\section{The three-state ($3\times3$) angle: considered and rejected}` plus one line: "Written with Claude Code; a copy lives in `docs/three_state_theta_alternative.tex`. Verdict: not adopted (D.5)." |
| R3-65 | Low | p. 24, D.1 | Restates Alg. 1 | T6 |
| R3-66 | Low | p. 25, D.5 bullet 4 "Cost is six H elements plus three overlaps, not six elements." | Repeats D.2 | Cut (author's call) |
| R3-67 | Low | p. 25, D "Update: the 2×2 turned out to be the WORST…" | Good log-correction one-liner; it's the right length for a duplicate | Keep |
| R3-68 | Low | preamble tex 18–30, 42 | `amsmath, booktabs, hyperref` loaded twice; `tikz`/`quantikz`/`multirow`/`subcaption` unused; `\AUTHOR`/`\FLAG` unused | Remove the duplicates (avoids option clashes) |
| R3-69 | Low | throughout | "sen-0 / sen0 / seniority 0 / Ω = 0 / Sen. 0" (11 variants) | Ω = 0 in math, "seniority 0" in prose |
| R3-70 | Low | throughout | "Fe2S2" vs Fe₂S₂; "N2" vs N₂ in Part II and captions | `Fe$_2$S$_2$`, `N$_2$` |
| R3-71 | Low | throughout | "EN" (rule) vs "EN2" (App. C title) vs "en-csf" vs "EN-CSF" (figure legends) | EN = rule; `en-csf` = code path; never "EN-CSF"; App. C title "Epstein–Nesbet (EN)" |
| R3-72 | Low | Sec. 8 preface, ledger IDs O-2, O-8, R-1, R-18, R-35 | Fine once the ledger file is named (T4); the IDs help a future reader act | Keep |
| R3-73 | Low | commit hashes in running text (d599f783, f270c921, 22c2bbba, 970c2eaa, 6efe9a0d, d6909974) | Keep: each marks a before/after boundary a reader needs for old data. Don't add more. | Keep |

---

## 3. Keep: this works (don't over-correct)

- **The TL;DR box** structure (question / answer / where): right for a report like this. Fix the numbers only (T4).
- **Sec. 2.1's "Two catches"** and **Remark 1** ("sign agreement with the oracle is mostly a vanity metric"): sharp and short.
- **Sec. 3, "every rule is the same formula with a different energy"**, with Eq. 10's underbraces (BW = EN + δ = MP2 + C + δ): the best idea in the document. Its place before the data is right once the cast is defined.
- **"MP2 got lucky. It isn't smart."** and the Sec. 3.2 **Moral**: voice that carries a claim.
- **The "Plot twist #n" headers**: good navigation, and they make the "descent" framing work as structure, not just mood.
- **Sec. 5.5 "Rules fixed BEFORE running"**: pre-registration, explicitly stated. Keep, and make it visibly evaluated (T10).
- **"So we keep the cap. It's a heuristic, and here's why it's a good one."**: honest, and it gives the reasons.
- **Sec. 5.6's underlined bullet lead-ins** ("Adaptive crushes everything else", "All-π/4 is a disaster", "What accurate angles DO buy: small subspaces"). Each is a claim, then the numbers. Keep the caps here; they mark the claims.
- **"Remember that; it comes back to bite."**, **"SO close"**, **"beautiful, useless"**, **"It's dumber than it sounds, in a good way"**, **"Validated to death"**: voice that costs one clause and reads well.
- **Sec. 8's "To do / Done when" format**, plus **"Already fixed, don't redo"** and **"Looks like a bug, isn't"**. These last two are the most useful parts for the future self and for anyone running a code agent on the repo. Keep both.
- **The Part II inline corrections**: "(Verdict: …)", "(Tried it, Sec. 5.3: …)", footnote 3's "Confirmed: …", and D's "Update: …". This is exactly the promised "corrected wherever it turned out to be wrong". Keep the pattern; it's why Part II isn't just a messy draft.
- **App. A's closing "So, to answer the question at the top of this section"**: closes the loop. More appendix sections should end like this.
- **The C.4 gotchas** (driver.dmrg's pre-truncation energy; S_z-mode DMRG converging to quintet/septet as "converged"): real traps worth keeping even though the DMRG reference is moot.
- **App. D's probe tables**: concrete, reproducible, and they settle the argument.
- **Sec. 8 item 3's Πcos²θ table**: one small table that makes the "death by a thousand rotations" point unarguable.

---

## 4. Cut list and estimated savings (25 pp. → about 20 pp., ≈ 20%)

| # | Cut / condense (author's call) | tex | Est. saving |
|---|---|---|---|
| 1 | Remove `\newpage` after Fig. 6 and Fig. 7, and give C.1/C.3 two sentences instead of an empty heading | 817, 924 | 1.0 p (whitespace) |
| 2 | Merge Fig. 4 top/bottom and Fig. 5 top/bottom into single-legend 2×3 grids | 455–469 | 0.8 p |
| 3 | Alg. 2 → "Alg. 1 shipped; design notes" (3 bullets) | 885–914 | 0.5 p |
| 4 | Part II textbook RSPT (Eqs. 17–19, 21–22) → Eq. 20 + one line | 589–610 | 0.3 p |
| 5 | B.1 false start (Eqs. 25–26 and the "code does not respect" paragraph) → 2 lines; drop "avoiding an explicit proof…" | 657–694 | 0.3 p |
| 6 | C.3 overlap table → pointer to Sec. 5.2 (+δ column there); keep the correction sentence | 928–941 | 0.3 p |
| 7 | D.1 → one-line pointer; D.5 bullet 4 | 997–1016, 1138 | 0.25 p |
| 8 | Rotation identity re-derivations in the Part II intro and C.2 item 3 (+ footnote 1) → pointers to Eqs. 3–4 | 578–581, 834–842 | 0.25 p |
| 9 | C.4 DMRG settings → one line + script path; TODO → one clause | 967, 974 | 0.15 p |
| 10 | "pfff/STUPIDDDD" and "ACTUALLY NO" paragraphs condensed (T8, R3-57; move the half-overlap remark to Part I) | 878–880 | 0.15 p |
| 11 | Sec. 7 items 1, 2, 6 → pointers to Sec. 8 | 483–488 | 0.1 p |
| 12 | Smaller duplicates: "searches only the sampled space" ×4, 2^{−k} ×2, 4× MP2 ×2, Sec. 5.4's 1.10 Å rows (already in 5.6) | various | 0.25 p |
| 13 | Sec. 8 items 1 and 6 tightened (R3-38, R3-39) | 495–525 | 0.1 p |
| | **Total** | | **≈ 4.5–5 pp. (18–20%)** |

None of these removes information: each cut is either whitespace, a duplicate replaced by a pointer, or a false start replaced by its conclusion. Items 1–2 alone recover about 1.8 pages, cost no prose, and fix the readability of the two most data-dense figures.
