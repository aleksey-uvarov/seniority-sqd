"""
SCF basin-of-attraction map: which RHF solution does each setting find?

Companion diagnostic for make_fcidump_and_ccsd.py. Answers "can I tune my way
out of SCF non-convergence?" by scoring each configuration on WHICH stationary
point it reaches -- not on mf.converged, which is the wrong metric: at
stretched geometries pyscf reports converged=True on saddle points hundreds of
mHa above the true RHF minimum, and everything downstream (the FCIDUMP, the
'<outname>_FCIDUMP_mo_energy.npy' orbene sidecar, the CCSD amplitudes) is built
from those orbitals.

Measured on N2/cc-pVDZ: R <= 1.40 A is internally stable and fine; R >= 1.60 A
reports converged=True on a saddle up to 0.32 Ha too high. Across the full
208-configuration sweep at 2.50 A, 179 reported converged=True while
internally unstable, and only 3 distinct solutions were reached at all.

The starting density dominates: 206 of the 208 runs land in the basin their
dm0 determines, with the algorithm / conv_tol / level_shift axes changing only
the cycle count. But it does NOT decide alone -- 2 runs escaped the minao
basin into the stable solution, both via the same corner (ADIIS + damp=0.5 +
diis_start_cycle=10 + conv_tol=1e-11), taking 113-130 cycles rather than the
usual 7. Damping with delayed DIIS lengthens the trajectory enough to leave
the basin, and ADIIS is well behaved far from convergence. The same corner
also has the sweep's only divergence (EDIIS, 500 cycles, |grad| ~ 2), so it is
exploratory rather than reliable: stability repair, or a dm0 chained from a
shorter bond length, remain the dependable routes.

Everything is swept: all 6 init guesses plus dm0 seeds, CDIIS/ADIIS/EDIIS/
SOSCF, two conv_tol values, and four (level_shift, damp, diis_start_cycle)
combinations.

Every run is written to CSV (--csv) and an energy-level plot (--png), which
shows where each configuration lands and where stability repair sends it.

Closed-shell RHF only. pyscf auto-dispatches to ROHF when mol.spin != 0, whose
stability analysis and Fock damping behave differently; that case is out of
scope here.

Usage:
    python experiments/scf_basin_map_2026-09-23/scf_basin_map.py --mol "N 0 0 0; N 0 0 2.5"
    python experiments/scf_basin_map_2026-09-23/scf_basin_map.py --mol "N 0 0 0; N 0 0 3.0" --basis sto-3g
"""

import argparse
import csv
import itertools
from pathlib import Path
import warnings

import numpy as np
from pyscf import gto, scf

# 'chkfile' is excluded: it needs an external file, and is really just "some
# dm0 you already had", which the dm0: seeds already cover.
INIT_GUESSES = ("minao", "atom", "huckel", "mod_huckel", "sap", "1e")
DIIS_ALGOS = {"CDIIS": scf.CDIIS, "ADIIS": scf.ADIIS, "EDIIS": scf.EDIIS}
ALGOS = tuple(DIIS_ALGOS) + ("SOSCF",)
CONV_TOLS = (1e-9, 1e-11)
# (level_shift, damp, diis_start_cycle); first entry is the no-damping baseline.
DAMPING = ((0.0, 0.0, 1), (0.5, 0.0, 1), (0.0, 0.5, 10), (0.5, 0.5, 10))
MAX_CYCLE = 500      # not an axis: measured, the loop exits near cycle 7 regardless
BASIN_TOL = 1e-4     # Ha window within which two solutions count as the same basin


def check_stability(mf):
    """Return (mo_next, internally_stable, externally_stable)."""
    res = mf.stability(internal=True, external=True, return_status=True)
    return res[0], res[-2], res[-1]


def stabilize(mol, mf, max_rounds=8, mo0=None):
    """
    Reconverge from the stability analysis's rotated orbitals until internally
    stable. A plain re-kernel() lands back on the same saddle point: a converged
    density is a fixed point of the SCF iteration, so the lower solution is only
    reachable by seeding from a density built off the ROTATED orbitals.

    Note mf.stability() returns rotated MO coefficients, not the Hessian
    eigenvector -- pyscf exponentiates the eigenvector into a unitary and
    applies it to the orbitals internally.

    mo0 is those rotated orbitals if already computed for mf, letting a caller
    that has just run check_stability skip repeating that (expensive) analysis.

    Returns (mf, rounds_used, reached_stable).
    """
    mo = mo0
    for r in range(max_rounds):
        if mo is None:
            mo, stable, _ = check_stability(mf)
            if stable:
                return mf, r, True
        dm = mf.make_rdm1(mo, mf.mo_occ)
        mf = scf.RHF(mol)
        mf.max_cycle, mf.verbose = MAX_CYCLE, 0
        mf.kernel(dm0=dm)
        mo = None
    return mf, max_rounds, False


def run_one(mol, dm0, algo, tol, level_shift, damp, diis_start):
    """
    Run one configuration. Returns (mf, cycles_used, gradient_norm).

    The gradient is recomputed from the converged orbitals, so it is the honest
    non-extrapolated value -- DIIS can satisfy the convergence test at a point
    whose actual gradient is an order of magnitude larger.
    """
    n = [0]
    if algo == "SOSCF":
        mf = scf.RHF(mol).newton()
    else:
        mf = scf.RHF(mol)
        mf.DIIS = DIIS_ALGOS[algo]
        mf.level_shift, mf.damp, mf.diis_start_cycle = level_shift, damp, diis_start
    mf.max_cycle, mf.conv_tol, mf.verbose = MAX_CYCLE, tol, 0
    mf.callback = lambda env: n.__setitem__(0, n[0] + 1)
    mf.kernel(dm0=dm0)
    return mf, n[0], np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ))


# ------------------------------------------------------------------ plotting --
# Status palette + chart ink, light surface.
GOOD, SERIOUS, CRITICAL = "#0ca30c", "#ec835a", "#d03b3b"
SURFACE, INK, INK_2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9"

# status -> (color, marker, legend label). Encoded by shape AND color AND a
# direct label on every level: the status green fails CVD separation against
# both the orange and the red (OKLab dE 5.6 and 4.1, floor 6.0), so hue only
# ever reinforces a distinction that shape and text already carry.
STATUS = {
    "stable":   (GOOD,     "o", "converged + internally stable"),
    "unstable": (SERIOUS,  "^", "converged, NOT internally stable"),
    "diverged": (CRITICAL, "X", "did not converge"),
}
STATUS_ORDER = ("stable", "unstable", "diverged")

# pyscf's own defaults -- a bare pyscf.scf.RHF(mol).run(), i.e. exactly what
# make_fcidump_and_ccsd.py does today.
DEFAULT_CELL = dict(start="guess:minao", algo="CDIIS", tol=1e-9, ls=0.0, dp=0.0, ds=1)


def _xpos(i, n):
    """x of the i-th run in a level of n -- density across a fixed width = count."""
    return 0.5 if n == 1 else 0.06 + 0.88 * i / (n - 1)


def _status_of(r):
    if not r["conv"]:
        return "diverged"
    return "stable" if r["stable"] else "unstable"


def make_plot(rows, basins, stable_mf, default_mf, out_path):
    """
    Energy-level diagram of the sweep: every run is a dot at its exact converged
    energy, so runs reaching the same solution stack into one razor-thin line.
    Arrows show where stability repair sends each level, with the rounds needed.

    The y-axis is broken when a diverged run sits far above the real solutions;
    this is a level diagram with no baseline, so a break distorts no magnitude.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plotted = [r for r in rows if np.isfinite(r["E"])]
    levels = {}
    for r in plotted:
        levels.setdefault(round(r["E"], 6), []).append(r)
    levels = sorted(levels.items())

    real = [(e, rs) for e, rs in levels if _status_of(rs[0]) != "diverged"]
    if not real:
        return None
    lo, hi = min(e for e, _ in real), max(e for e, _ in real)
    span = max(hi - lo, 1e-6)
    far = [(e, rs) for e, rs in levels
           if _status_of(rs[0]) == "diverged" and e > hi + span]
    bottom = sorted(lv for lv in levels if lv not in far)

    broken = bool(far)
    if broken:
        fig, (ax_t, ax_b) = plt.subplots(
            2, 1, figsize=(10.5, 6.6), dpi=160, sharex=True,
            gridspec_kw=dict(height_ratios=[1, 6], hspace=0.06))
        axes = [ax_t, ax_b]
    else:
        fig, ax_b = plt.subplots(figsize=(10.5, 6.0), dpi=160)
        ax_t, axes = None, [ax_b]
    fig.patch.set_facecolor(SURFACE)
    for ax in axes:
        ax.set_facecolor(SURFACE)

    def draw(ax, level_list):
        for e, rs in level_list:
            n = len(rs)
            color, marker, _ = STATUS[_status_of(rs[0])]
            ax.axhline(e, color=GRID, lw=1, zorder=1)
            ax.plot([_xpos(i, n) for i in range(n)], [e] * n, linestyle="none",
                    marker=marker, markersize=7, markerfacecolor=color,
                    markeredgecolor=SURFACE, markeredgewidth=0.6, alpha=0.95, zorder=3)

    draw(ax_b, bottom)
    if broken:
        draw(ax_t, far)

    stable_e = stable_mf.e_tot if stable_mf is not None else lo

    # Where stability repair sends each level, and how many rounds it took.
    moves = {}
    for r in plotted:
        if not np.isfinite(r["E_rep"]) or abs(r["E_rep"] - r["E"]) < BASIN_TOL:
            continue
        key = (round(r["E"], 6), round(r["E_rep"], 6), r["rounds"])
        moves[key] = moves.get(key, 0) + 1
    for k, ((e_from, e_to, rnds), n_runs) in enumerate(sorted(moves.items())):
        x = 0.70 + 0.11 * k
        ax_b.annotate("", xy=(x, e_to), xytext=(x, e_from),
                      arrowprops=dict(arrowstyle="-|>", color=GOOD, lw=1.7,
                                      shrinkA=4, shrinkB=4, mutation_scale=13),
                      zorder=4)
        # Anchor the label below the arrow's midpoint: the midpoint of a long
        # repair arrow tends to land on an intermediate level's marker row.
        ax_b.text(x + 0.018, e_from + 0.64 * (e_to - e_from),
                  f"{n_runs} runs\nrepair in\n{rnds} round{'s' if rnds != 1 else ''}",
                  fontsize=8, color=INK_2, va="center", ha="left", linespacing=1.45)

    # Direct labels on every level.
    for ax, level_list in [(ax_b, bottom)] + ([(ax_t, far)] if broken else []):
        for e, rs in level_list:
            status = _status_of(rs[0])
            basin = basins.get(rs[0]["E"], "")
            head = f"basin {basin}" if basin else "no basin"
            d = f"   {e - stable_e:+.3f} Ha" if abs(e - stable_e) > BASIN_TOL else ""
            ax.annotate(f"{head}   n={len(rs)}{d}\n{STATUS[status][2]}",
                        xy=(1.01, e), xycoords=("axes fraction", "data"),
                        va="center", ha="left", fontsize=8.5,
                        color=INK if status == "stable" else INK_2,
                        fontweight="bold" if status == "stable" else "normal")

    # Call out where a bare RHF(mol).run() -- today's pipeline -- lands.
    for e, rs in bottom:
        for i, r in enumerate(rs):
            if all(r.get(k) == v for k, v in DEFAULT_CELL.items()):
                x_d = _xpos(i, len(rs))
                ax_b.plot([x_d], [e], marker="o", markersize=17, linestyle="none",
                          markerfacecolor="none", markeredgecolor=INK,
                          markeredgewidth=1.8, zorder=5)
                ax_b.annotate(
                    "your pipeline today\n"
                    r"$\mathrm{pyscf.scf.RHF(mol).run()}$" "\n"
                    f"lands {e - stable_e:+.3f} Ha off",
                    xy=(x_d, e), xytext=(x_d + 0.05, e - span * 0.12),
                    fontsize=9, color=INK, ha="left", va="top", linespacing=1.5,
                    arrowprops=dict(arrowstyle="-", color=INK, lw=1.4,
                                    shrinkA=0, shrinkB=11), zorder=6)
                break

    for ax in axes:
        ax.set_xlim(-0.02, 1.02)
        ax.set_xticks([])
        ax.tick_params(axis="y", colors=MUTED, labelsize=8.5, length=0)
        for side in ("top", "right", "bottom"):
            ax.spines[side].set_visible(False)
        ax.spines["left"].set_color(GRID)

    pad = span * 0.28
    ax_b.set_ylim(lo - pad, hi + pad)
    if broken:
        fe = [e for e, _ in far]
        fpad = max((max(fe) - min(fe)) * 0.6, span * 0.18)
        ax_t.set_ylim(min(fe) - fpad, max(fe) + fpad)
        ax_t.set_yticks([round(min(fe), 2)])
        ax_b.spines["left"].set_bounds(lo - pad, hi + pad)
        kw = dict(marker=[(-1, -0.6), (1, 0.6)], markersize=8, linestyle="none",
                  color=MUTED, mec=MUTED, mew=1.2, clip_on=False)
        ax_t.plot([0], [0], transform=ax_t.transAxes, **kw)
        ax_b.plot([0], [1], transform=ax_b.transAxes, **kw)
    ax_b.set_ylabel("RHF total energy  (Ha)", color=INK_2, fontsize=9.5, labelpad=8)

    n_tot = len(rows)
    n_uns = sum(1 for r in rows if r["conv"] and r["stable"] is False)
    n_rep = sum(1 for r in rows if np.isfinite(r["E_rep"]))
    n_rep_ok = sum(1 for r in rows if r["rep_stable"] is True)
    fig.text(0.10, 0.955,
             f"{n_tot} SCF configurations reach only {len(levels)} distinct solutions",
             color=INK, fontsize=13.5, fontweight="bold", ha="left", va="top")
    fig.text(0.10, 0.908,
             f"{n_uns} report converged=True while internally unstable "
             f"— but {n_rep_ok} of {n_rep} converged runs repair to the stable solution",
             color=INK_2, fontsize=9.5, ha="left", va="top")

    handles = [Line2D([], [], linestyle="none", marker=STATUS[s][1], markersize=7,
                      markerfacecolor=STATUS[s][0], markeredgecolor=SURFACE,
                      label=STATUS[s][2])
               for s in STATUS_ORDER if any(_status_of(r) == s for r in plotted)]
    if moves:
        handles.append(Line2D([], [], color=GOOD, lw=1.7, marker=">", markersize=5,
                              label="stability repair"))
    leg = ax_b.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, -0.16),
                      ncol=len(handles), frameon=False, fontsize=9,
                      handletextpad=0.5, columnspacing=1.6)
    for txt in leg.get_texts():
        txt.set_color(INK_2)

    fig.subplots_adjust(left=0.10, right=0.64, top=0.86, bottom=0.13)
    fig.savefig(out_path, facecolor=SURFACE)
    plt.close(fig)
    return out_path


def main():
    parser = argparse.ArgumentParser(
        description="Map which SCF solution each convergence setting converges to")
    parser.add_argument("--mol", required=True,
                        help="Geometry in PySCF format, e.g. 'N 0 0 0; N 0 0 2.5'")
    parser.add_argument("--basis", default="cc-pvdz")
    parser.add_argument("--csv", default=str(Path(__file__).with_suffix(".csv")),
                        help="Path for the full per-configuration table")
    parser.add_argument("--png", default=str(Path(__file__).with_suffix(".png")),
                        help="Path for the energy-level plot")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")

    mol = gto.Mole()
    mol.build(atom=args.mol, basis=args.basis, spin=0, verbose=0)
    print(f"=== RHF basin map: {args.mol!r} / {args.basis} ===")

    # Reference solutions: dm0 seeds, and the yardstick for labelling basins.
    default_mf = scf.RHF(mol)
    default_mf.verbose = 0
    default_mf.kernel()
    _, default_stable, _ = check_stability(default_mf)
    print(f"default settings: E = {default_mf.e_tot:.8f}  "
          f"converged={default_mf.converged}  internally_stable={default_stable}")

    starts = {f"guess:{k}": np.asarray(default_mf.get_init_guess(mol, k))
              for k in INIT_GUESSES}
    starts["dm0:default"] = default_mf.make_rdm1()

    # A seed derived from the default run ALONE: its orbitals rotated along the
    # stability eigenvector, NOT reconverged. Deliberately not the repaired
    # solution itself -- seeding with the answer and observing you still have
    # the answer proves nothing. This density is obtainable without knowing
    # where the repair ends up.
    mo_d, stable_d, _ = check_stability(default_mf)
    if not stable_d:
        starts["dm0:rotated"] = default_mf.make_rdm1(mo_d, default_mf.mo_occ)

    # Reference solution for labelling basins (not used as a seed).
    stable_mf, rounds, ok = stabilize(mol, default_mf, mo0=mo_d if not stable_d else None)
    if ok and rounds:
        print(f"stability repair: E = {stable_mf.e_tot:.8f} after {rounds} round(s)"
              f"  (dE = {stable_mf.e_tot - default_mf.e_tot:+.6f} Ha)")
    elif not ok:
        print("stability repair: did NOT reach a stable solution")
        stable_mf = None

    rows = []
    for (sname, dm0), algo, tol, (ls, dp, ds) in itertools.product(
            starts.items(), ALGOS, CONV_TOLS, DAMPING):
        if algo == "SOSCF" and (ls, dp, ds) != DAMPING[0]:
            continue  # SOSCF ignores these; the cells would only duplicate
        try:
            mf, ncyc, grad = run_one(mol, dm0, algo, tol, ls, dp, ds)
            mo, stable, stable_ext = check_stability(mf)
            # Apply the repair to THIS run's own result. Recorded per row so the
            # CSV justifies stabilize() on its own, without leaning on the
            # dm0:stable seed (which is circular -- it starts from the answer).
            if not mf.converged:
                E_rep, rounds, rep_stable = np.nan, -1, None   # not a stationary point
            elif stable:
                E_rep, rounds, rep_stable = mf.e_tot, 0, True  # already there
            else:
                rep, rounds, ok = stabilize(mol, mf, mo0=mo)
                E_rep, rep_stable = rep.e_tot, ok
            rows.append(dict(start=sname, algo=algo, tol=tol, ls=ls, dp=dp, ds=ds,
                             E=mf.e_tot, conv=bool(mf.converged), cyc=ncyc,
                             grad=grad, stable=stable, stable_ext=stable_ext,
                             E_rep=E_rep, rounds=rounds, rep_stable=rep_stable,
                             err=""))
        except Exception as exc:
            rows.append(dict(start=sname, algo=algo, tol=tol, ls=ls, dp=dp, ds=ds,
                             E=np.nan, conv=False, cyc=-1, grad=np.nan,
                             stable=None, stable_ext=None, E_rep=np.nan,
                             rounds=-1, rep_stable=None, err=type(exc).__name__))

    # Cluster the distinct energies reached into labelled basins A, B, C, ...
    # Only converged runs get a basin: a run that exhausted max_cycle is not
    # sitting on a stationary point at all (its |grad| is typically O(1)), so
    # clustering it would invent a "solution" that does not exist.
    raw_energies = {r["E"] for r in rows if np.isfinite(r["E"]) and r["conv"]}
    rep_energies = {r["E_rep"] for r in rows if np.isfinite(r["E_rep"])}
    basins, reps = {}, []
    for e in sorted(raw_energies | rep_energies):
        if reps and abs(e - reps[-1]) < BASIN_TOL:
            basins[e] = basins[reps[-1]]
        else:
            reps.append(e)
            basins[e] = chr(ord("A") + len(reps) - 1)

    ref_e = stable_mf.e_tot if stable_mf is not None else (reps[0] if reps else 0.0)
    ref_label = "stable" if stable_mf is not None else "lowest found"
    print("\n--- distinct solutions reached ---")
    for e in reps:
        tags = []
        if stable_mf is not None and abs(e - stable_mf.e_tot) < BASIN_TOL:
            tags.append("STABLE")
        if abs(e - default_mf.e_tot) < BASIN_TOL:
            tags.append("default-settings")
        print(f"  basin {basins[e]}: E = {e:.8f}  {e - ref_e:+.4f} Ha vs {ref_label}"
              f"{'   (' + ', '.join(tags) + ')' if tags else ''}")

    hdr = (f"\n{'start':16} {'algo':6} {'conv_tol':>9} {'lshift':>7} {'damp':>5} "
           f"{'E':>15} {'basin':>5} {'conv':>5} {'stable':>6} {'cyc':>4} {'|grad|':>9}")
    print(hdr)
    print("-" * (len(hdr) - 1))
    for r in rows:
        head = (f"{r['start']:16} {r['algo']:6} {r['tol']:9.0e} "
                f"{r['ls']:7.2f} {r['dp']:5.2f} ")
        if not np.isfinite(r["E"]):
            print(head + f"{'FAILED':>15} {'-':>5} {'-':>5} {'-':>6} {'-':>4} {r['err']:>9}")
        else:
            print(head + f"{r['E']:15.8f} {basins.get(r['E'], '-'):>5} "
                         f"{str(r['conv']):>5} {str(r['stable']):>6} {r['cyc']:4d} "
                         f"{r['grad']:9.2e}")

    n = len(rows)
    n_stable = sum(1 for r in rows if r["stable"] is True)
    n_lying = sum(1 for r in rows if r["conv"] and r["stable"] is False)
    n_noconv = sum(1 for r in rows if np.isfinite(r["E"]) and not r["conv"])
    n_raised = sum(1 for r in rows if not np.isfinite(r["E"]))
    print(f"\nconfigurations:                          {n}")
    print(f"reached an internally stable solution:   {n_stable}/{n}")
    print(f"reported converged=True but NOT stable:  {n_lying}/{n}")
    print(f"did not converge (no basin assigned):    {n_noconv}/{n}")
    if n_raised:
        print(f"raised an exception:                     {n_raised}/{n}")
    print(f"distinct solutions found:                {len(reps)}")

    # The repair, applied to every converged run's own result. This is the
    # non-circular evidence for stabilize(): it starts from wherever that
    # configuration actually landed, not from a seed that knows the answer.
    repairable = [r for r in rows if np.isfinite(r["E_rep"])]
    if repairable:
        landed = {}
        for r in repairable:
            landed.setdefault(basins.get(r["E_rep"], "?"), []).append(r)
        best = min(basins.get(r["E_rep"], "?") for r in repairable)
        rounds_used = [r["rounds"] for r in repairable]
        print(f"\n--- after stability repair, per configuration ---")
        for b in sorted(landed):
            e = landed[b][0]["E_rep"]
            print(f"  basin {b}: E = {e:.8f}   {len(landed[b])}/{len(repairable)} "
                  f"repaired runs land here")
        print(f"  rounds needed: min {min(rounds_used)}, max {max(rounds_used)}")
        if len(landed) == 1:
            print(f"  => every converged configuration repairs to the SAME solution "
                  f"(basin {best}), regardless of guess, algorithm, or damping.")
    if n_stable == 0:
        print("\n  Nothing reached a stable solution: tuning these attributes "
              "cannot fix this geometry. The starting density decides it -- use "
              "stability repair, or seed dm0 from a shorter bond length.")
    elif len(reps) > 1:
        print("\n  Multiple stationary points are reachable here: settings that "
              "merely report converged=True are not interchangeable, and the "
              "FCIDUMP / orbene sidecar depend on which one you land in.")

    with open(args.csv, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["start", "algo", "conv_tol", "level_shift", "damp",
                         "diis_start_cycle", "E", "basin", "converged",
                         "stable_internal", "stable_external", "cycles",
                         "grad", "E_repaired", "basin_repaired", "repair_rounds",
                         "stable_after_repair", "error"])
        for r in rows:
            writer.writerow([
                r["start"], r["algo"], r["tol"], r["ls"], r["dp"], r["ds"],
                "" if not np.isfinite(r["E"]) else f"{r['E']:.10f}",
                basins.get(r["E"], ""), r["conv"], r["stable"], r["stable_ext"],
                r["cyc"],
                "" if not np.isfinite(r["grad"]) else f"{r['grad']:.3e}",
                "" if not np.isfinite(r["E_rep"]) else f"{r['E_rep']:.10f}",
                basins.get(r["E_rep"], ""),
                "" if r["rounds"] < 0 else r["rounds"],
                "" if r["rep_stable"] is None else r["rep_stable"],
                r["err"],
            ])
    print(f"\nwrote {args.csv}  ({len(rows)} rows)")

    try:
        png = make_plot(rows, basins, stable_mf, default_mf, args.png)
        if png:
            print(f"wrote {png}")
    except ImportError:
        print("(matplotlib not available -- skipped the plot)")


if __name__ == "__main__":
    main()
