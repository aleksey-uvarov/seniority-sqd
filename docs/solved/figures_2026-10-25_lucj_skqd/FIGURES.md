# Figures

Both figures are written by `make_figures.py` (200 dpi PNG) from the same records as the tables (`build_tables.py`).

Common to both. Columns = systems: N2 at 1.10, 1.50 and 2.50 Å (cc-pVDZ, 10e/10o active space, HF orbitals), Fe2S2 (10e/10o) in the
RHF orbital frame and in the CASSCF orbital frame; both Fe2S2 frames share one FCI energy. Top row = UCJ and LUCJ arms (none exist in
the CASSCF frame; that slot holds the legend); bottom row = SKQD arms, with UCJ, L=3 (U3) as a thin pale-blue reference line. Every
grid arm uses split spins (subspace = product of the unique sampled alpha strings and beta strings, lowest root of the projected
Hamiltonian) and no orbital rotation. y = error = E - E_FCI in mHa, where E_FCI is the lowest M_S = 0 eigenvalue (a singlet in all
systems), log scale. Lines with markers = medians over the 5 replicates (seeds paired across arms); faint points = the individual
replicates. Black stars = the owner's headline method QSENSE (sector admission, split spins off, 3 rounds; energy before its final
orbital rotation, so that it is comparable with the unrotated arms) as context, not paired: N2 replicate 1 only at 1e5-1e7 shots;
Fe2S2 CASSCF frame, median (large star) and replicates 1-3 (faint stars). Horizontal line = chemical accuracy, 1.5936 mHa.
**Clipping:** errors below 1e-5 mHa are drawn at 1e-5 mHa, inside the grey band at the bottom. These are full-space subspaces
(63,504 determinants, FCI by exhaustion; error -1.5e-7 to 3.2e-6 mHa, the rounding level of the stored E_FCI) and a few replicates
within 1e-5 mHa of FCI; a line that drops into the band means the median subspace became (or nearly became) the full space.

Line encoding. Hue = connectivity / ansatz: blue = UCJ (all-to-all), orange = LUCJ heavy-hex, green = LUCJ square lattice, violet =
SKQD from the aufbau determinant, red = SKQD from the lowest diagonal-energy determinant. Line style: dotted = L = 1 truncated (CCSD
double factorization truncated, no refit), solid = L = 3 truncated, dashed = L = 3 compressed refit (U3c, L3); for SKQD, solid = dt =
pi/ΔE, dashed = dt = 1.0 a.u. (ΔE = E_max - E_min of the (5a, 5b) sector; d = 15 Krylov states, shots split equally). For N2 1.10
and 1.50 Å the aufbau and lowest-diagonal determinants coincide, so only the violet SKQD arms exist there.

## fig_error_vs_shots.png — (a) error vs total shots

x = total shots (1e4-1e7, log). Equal-shot comparison. The compressed refits (dashed) and SKQD reach the grey band at 1e5-1e7
shots because their subspaces fill the 63,504-determinant space (see table_lucj.md, table_skqd.md); there, the error measures the
subspace size, not the quality of the distribution. U1 at N2 2.50 Å drops from 154 to 10.3 mHa between 1e6 and 1e7 shots (3 of 5
replicates at about 10 mHa, 2 at about 48 mHa). In the Fe2S2 CASSCF frame the aufbau-start SKQD sits at 669-4055 mHa (its start
determinant is 11.195 Ha above E_FCI, 4 mHa below the top of the spectrum).

## fig_error_vs_dimension.png — (b) error vs product dimension

x = split-spin product dimension (number of determinants in the subspace, log); same arms, medians at (median dimension, median
error), replicates at their own (dimension, error). Reference curves: grey line = uniform control R0 (determinants drawn
uniformly from the 63,504, same split-spin solve; medians of 5 replicates at 10, 30, 100, 300, 1e3, 1e4 shots, with faint
replicates); green = HCI (selected CI, its dimension = number of determinants) from the HF determinant (solid) and, for Fe2S2, from
the antiferromagnetic determinant (dashed). The Fe2S2 HCI curves exist only in the CASSCF frame; they are drawn in the RHF-frame
panels as a cross-frame reference (labelled in the panel). QSENSE stars at their own dimension (determinants, split spins off).
Vertical line = full space, 63,504 determinants. No interpolation is used anywhere; table_equal_dimension.md gives, for every point,
the nearest R0 and HCI points and the bracket verdict.
