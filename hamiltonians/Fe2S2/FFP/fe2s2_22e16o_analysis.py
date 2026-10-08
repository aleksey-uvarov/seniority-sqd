"""
Fe2S2 (22e,16o): carve, exact spin ladder and ground-state analysis.

Long-form sister of 22e16o_active_space_rrf.py (and successor to
fe2s210o10e_for_qsense.py, without any Q-SENSE pickle / orbital-energy output).

Source Hamiltonian: Li & Chan (30e,20o) [2Fe-2S] FCIDUMP. Orbital labels
(0-based) from the MO pictures in their repository, re-derived in step 1 from
the integrals:

    0, 1     terminal S on Fe_A      frozen (doubly occupied)
    2..6     Fe_A 3d                 active
    7..12    bridging S 3p           active
    13..17   Fe_B 3d                 active
    18, 19   terminal S on Fe_B      frozen (doubly occupied)

What it does
  0. self-test  : Fe-3d-only (10e,10o) CASCI against Li & Chan's S=0 / S=5 values
  1. labels     : classify the 20 orbitals from the integrals alone
  2. carve      : (22e,16o) CASCI "freeze" Hamiltonian -> FCIDUMP (no CI needed)
  3. ladder     : exact FCI for S = 0..5 in the Ms = S sector, Heisenberg analysis
  4. analysis   : NOONs, seniority distribution, dominant configurations, ...
  5. CASSCF     : optional singlet CASSCF(22,16) -> second FCIDUMP + same analysis
  6. SS ladder  : optional state-specific CASSCF for every spin (expensive)

Spin handling. No fix_spin_ penalty is used by default. In these localized
orbitals the S^2 penalty is strongly non-diagonal and Davidson stalls: with
shift = 0.5 the S = 4 sector (183,040 determinants) was not converged after
400 cycles, while without a penalty it converges to 1e-10. Instead:
  * S = 0 uses direct_spin0 (singlet-symmetric vector, even S only);
  * S > 0 uses the Ms = S sector, whose lowest state has spin S for an
    antiferromagnetic ladder.
<S^2> is checked for every state and a warning is printed if it is off.

Energies are "active-space" energies on Li & Chan's zero; add E_CORE_LICHAN for
totals. Exact FCI values for the default pick, CASCI freeze (2026-10-06):
    S = 5 : -116.44162383 Ha     S = 4 : -116.44940963 Ha
    S = 3 : -116.45559739 Ha     S = 0 : -116.46410357 Ha
(S = 1, 2 not yet run.) Cost on 2 cores: S=3 5 min, S=0 70 min with --max-space 8.

Usage
    python fe2s2_{SPACE}_analysis.py                  # steps 0-4
    python fe2s2_{SPACE}_analysis.py --casscf         # + step 5
    python fe2s2_{SPACE}_analysis.py --casscf --ss-ladder
    python fe2s2_{SPACE}_analysis.py --spins 5,4,3    # quick partial ladder
"""
import os
import json
import math
import time
import argparse
import datetime
import numpy as np
from pyscf import mcscf, ao2mo, tools, fci
from pyscf.fci import cistring

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('--fcidump', default='fe2s2_fresh_download',
                    help='Li & Chan (30e,20o) FCIDUMP (default: %(default)s)')
parser.add_argument('--casscf', action='store_true',
                    help='also run singlet CASSCF(22,16) and write its FCIDUMP')
parser.add_argument('--ss-ladder', action='store_true',
                    help='state-specific CASSCF for every spin (needs --casscf; slow)')
parser.add_argument('--spins', default='5,4,3,2,1,0',
                    help='spins to solve, in this order (default: %(default)s)')
parser.add_argument('--max-space', type=int, default=16,
                    help='Davidson subspace size; ~2*max_space CI vectors are held '
                         '(153 MB each at S=0). Larger converges faster.')
parser.add_argument('--spin-penalty', type=float, default=0.0,
                    help='fix_spin_ shift in Ha (default 0 = off; see docstring)')
parser.add_argument('--bridging', default='7,8,9,10,11,12',
                    help='bridging-S orbitals kept active (default: all six). Any left out\n'
                         'are frozen too, e.g. --bridging 9,10 gives a (14e,12o) space.')
parser.add_argument('--max-macro', type=int, default=100,
                    help='CASSCF macro-iteration limit (default: %(default)s)')
parser.add_argument('--no-selftest', action='store_true')
parser.add_argument('--no-plot', action='store_true')
args = parser.parse_args()

norb        = 20
FE_A        = [2, 3, 4, 5, 6]
BRIDGING_S  = [int(b) for b in args.bridging.split(',')]
assert set(BRIDGING_S) <= {7, 8, 9, 10, 11, 12}
FE_B        = [13, 14, 15, 16, 17]
active_pick = FE_A + BRIDGING_S + FE_B          # native Li-Chan order
FROZEN      = sorted(set(range(norb)) - set(active_pick))   # [0, 1, 18, 19] by default
ncas        = len(active_pick)                  # 16
nelec_tot   = 30
n_act_elec  = nelec_tot - 2 * (norb - ncas)     # 22
na0         = n_act_elec // 2                   # 11
SPINS       = [int(s) for s in args.spins.split(',')]
S_MAX       = 5                                 # two S = 5/2 centres

E_CORE_LICHAN = -4976.26532397                  # README; not contained in the FCIDUMP
E_REF_30E20O  = -116.6056091                    # README, DMRG M = 8000, S = 0
E_CHECK       = ({5: -116.44162383, 4: -116.44940963,     # default pick, this carve
                  3: -116.45559739, 0: -116.46410357}
                 if len(BRIDGING_S) == 6 else {})
LICHAN_10E10O = {0: -27.887643, 5: -27.890357}  # Fe-3d-only CASCI, E[act]

HA2CM = 219474.6313708
LARGE_CI_TOL = 0.03
moltag   = 'fe2s2'
SPACE    = f'{n_act_elec}e{ncas}o'
date_str = datetime.date.today().strftime('%Y%m%d')
fcidump_casci   = f'{moltag}_{SPACE}_casci_FCIDUMP_{date_str}'
fcidump_casscf  = f'{moltag}_{SPACE}_casscf_FCIDUMP_{date_str}'
casscf_orbs_npy = f'casscf_orbitals_{SPACE}_{date_str}.npy'
results_json    = f'{moltag}_{SPACE}_results_{date_str}.json'
LADDER_PLOT_PATH = 'Figures/'
results = {'date': date_str, 'active_pick': active_pick, 'frozen': FROZEN}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def make_solver(S, penalty=None):
    """FCI solver for the lowest spin-S state, solved in the Ms = S sector.
    penalty = fix_spin_ shift in Ha (None -> --spin-penalty, 0 -> off)."""
    penalty = args.spin_penalty if penalty is None else penalty
    use_spin0 = (S == 0 and penalty == 0)
    solver = fci.direct_spin0.FCI() if use_spin0 else fci.direct_spin1.FCI()
    solver.conv_tol = 1e-10
    solver.max_cycle = 1000
    solver.max_space = args.max_space
    solver.verbose = 0
    if penalty > 0:
        fci.addons.fix_spin_(solver, shift=penalty, ss=S * (S + 1))
    return solver


def carve(mf, pick, nelecas):
    """Freeze every orbital outside `pick` as doubly occupied.
    Returns (h1eff, h2eff, ecore, mo) with the active block in `pick` order."""
    mf.mo_coeff = np.eye(mf.mo_coeff.shape[0]) #The orbitals are declared to be exactly the FCIDUMP orbitals
    mc = mcscf.CASCI(mf, len(pick), nelecas) # just declare the object
    mo = mc.sort_mo(pick, base=0) #This reorders columns of the identity. PySCF takes the orbitals not in pick ([0, 1, 18, 19]), puts the first ncore = 4 of them as core, then the 16 picked ones in your order, then any leftovers as virtuals (none here).
    h1, ecore = mc.get_h1eff(mo)
    h2 = mc.get_h2eff(mo)
    return h1, h2, float(ecore), mo


def popcount_table(nbits):
    t = np.zeros(1 << nbits, dtype=np.uint8)
    for b in range(nbits):
        t[(np.arange(1 << nbits) >> b) & 1 == 1] += 1
    return t


def ci_character(ci, n, nelec, top=8):
    """Seniority distribution, per-orbital single-occupation probability and
    dominant spatial configurations of a determinant CI vector (vectorized)."""
    na, nb = nelec
    sa = np.asarray(cistring.make_strings(range(n), na), dtype=np.int64)
    sb = np.asarray(cistring.make_strings(range(n), nb), dtype=np.int64)
    w = np.asarray(ci).reshape(len(sa), len(sb)) ** 2
    singly = sa[:, None] ^ sb[None, :]
    omega = popcount_table(n)[singly]
    sen = np.bincount(omega.ravel(), weights=w.ravel(), minlength=n + 1)
    w_odd = np.array([w[((singly >> p) & 1) == 1].sum() for p in range(n)])
    del omega
    mask = w > 1e-12
    doubly = (sa[:, None] & sb[None, :])[mask]
    key = (doubly << n) | singly[mask]
    wm = w[mask]
    del singly, doubly
    uniq, inv = np.unique(key, return_inverse=True)
    cfg_w = np.bincount(inv, weights=wm)
    order = np.argsort(-cfg_w)[:top]
    cfgs = []
    for k in order:
        d, s = int(uniq[k]) >> n, int(uniq[k]) & ((1 << n) - 1)
        occ = ''.join('2' if (d >> p) & 1 else ('1' if (s >> p) & 1 else '0')
                      for p in range(n))
        cfgs.append((float(cfg_w[k]), bin(s).count('1'), occ))
    return {'seniority': {int(k): float(v) for k, v in enumerate(sen) if v > 1e-12},
            'w_odd': w_odd, 'configs': cfgs, 'n_configs': int(len(uniq))}


def solve_state(h1, h2, ecore, n, S, ci0=None, keep_ci=False, penalty=None):
    nelec = (na0_cur + S, na0_cur - S)
    solver = make_solver(S, penalty)
    t0 = time.time()
    e, ci = solver.kernel(h1, h2, n, nelec, ecore=ecore, ci0=ci0)
    s2 = fci.spin_op.spin_square0(np.asarray(ci), n, nelec)[0]
    dm1 = solver.make_rdm1(ci, n, nelec)
    ndet = cistring.num_strings(n, nelec[0]) * cistring.num_strings(n, nelec[1])
    out = {'S': S, 'nelec': nelec, 'E': float(e), 'S2': float(s2),
           'converged': bool(solver.converged), 'ndet': int(ndet),
           'occ': np.diag(dm1).copy(), 'noons': np.linalg.eigvalsh(dm1)[::-1],
           'dm1': dm1, 'seconds': time.time() - t0}
    out.update(ci_character(ci, n, nelec))
    out['solver'] = solver
    if keep_ci:
        out['ci'] = ci
    flag = ''
    if not out['converged']:
        flag += '  ** NOT CONVERGED **'
    if abs(s2 - S * (S + 1)) > 1e-4:
        flag += f'  ** <S^2> != {S * (S + 1)}: wrong spin; rerun with --spin-penalty 0.02 **'
    sen = out['seniority']
    print(f'  S={S}  ({nelec[0]:>2d},{nelec[1]:>2d})  ndet={ndet:>9d}  E={e:.10f}  '
          f'<S^2>={s2:9.5f}  <Omega>={sum(k * v for k, v in sen.items()):7.4f}  '
          f'{out["seconds"]:7.0f}s{flag}', flush=True)
    return out


def ladder(h1, h2, ecore, n, spins, tag):
    print(f'\n=== exact spin ladder, {tag} (lowest state of each Ms = S sector) ===')
    states = {}
    for S in spins:
        states[S] = solve_state(h1, h2, ecore, n, S, keep_ci=(S == 0))
        # checkpoint after every state: the big sectors take a long time
        results.setdefault('checkpoint', {})[f'{tag} | S={S}'] = {
            'E': states[S]['E'], 'S2': states[S]['S2'],
            'converged': states[S]['converged'], 'seniority': states[S]['seniority']}
        with open(results_json, 'w') as f:
            json.dump(results, f, indent=1)
    e_min_spin = min(states, key=lambda s: states[s]['E'])
    e0 = states[0]['E'] if 0 in states else states[e_min_spin]['E']
    zero = 'S=0' if 0 in states else f'S={e_min_spin}'
    print(f"\n{'S':>3} {'E (Ha)':>17} {'dE (mHa)':>10} {'dE (cm^-1)':>11} {'<S^2>':>9} "
          f"{'W(Omega=max)':>13} {'<Omega>':>8}   relative to {zero}")
    for S in sorted(states):
        st = states[S]
        sen = st['seniority']
        om_max = min(n_act_cur, 2 * n - n_act_cur)
        print(f"{S:>3d} {st['E']:>17.10f} {(st['E'] - e0) * 1e3:>10.4f} "
              f"{(st['E'] - e0) * HA2CM:>11.1f} {st['S2']:>9.5f} "
              f"{sen.get(om_max, 0.0):>13.6f} {sum(k * v for k, v in sen.items()):>8.4f}")
    print(f'lowest spin: S = {e_min_spin}')
    return states


def heisenberg_analysis(E):
    """E[S], S = 0..5. Convention of the 10e10o script: dE = J * S(S+1), i.e.
    H = 2J S_A.S_B. Multiply J by 2 for the H = J S_A.S_B convention."""
    E = np.asarray(E, float); S = np.arange(len(E)); x = S * (S + 1)
    dE = (E - E[0]) * HA2CM
    J_gap = dE[1] / 2
    lo = S <= 2
    J_low = np.sum(x[lo] * dE[lo]) / np.sum(x[lo] ** 2)
    J_all = np.sum(x * dE) / np.sum(x ** 2)
    Jbq, Kbq = np.linalg.lstsq(np.vstack([x, x ** 2]).T, dE, rcond=None)[0]
    resid = dE - J_low * x
    Jeff = np.concatenate([[np.nan], np.diff(dE) / (2 * S[1:])])
    print('\n% --- Heisenberg residual table (dE = J S(S+1) convention) ---')
    print(r'\begin{tabular}{rrrrr}\hline')
    print(r'$S$ & $\Delta E$ & $J_{\rm low}\,S(S+1)$ & residual & $J_{\rm eff}(S)$ \\')
    print(r'    & (cm$^{-1}$) & (cm$^{-1}$) & (cm$^{-1}$) & (cm$^{-1}$) \\\hline')
    for s in S:
        je = '--' if s == 0 else f'{Jeff[s]:.1f}'
        print(f'{s} & {dE[s]:.1f} & {J_low * x[s]:.1f} & {resid[s]:+.1f} & {je} \\\\')
    print(r'\hline\end{tabular}')
    print(f'% J_gap={J_gap:.1f}  J_low={J_low:.1f}  J_all={J_all:.1f}  '
          f'biquadratic K={Kbq:.3f} cm^-1   '
          f'(J_gap = {J_gap / HA2CM * 1e3:.4f} mHa; x2 for H = J S_A.S_B)')
    return dict(J_gap=float(J_gap), J_low=float(J_low), J_all=float(J_all),
                Kbq=float(Kbq), Jeff=[float(v) for v in Jeff[1:]])


def plot_spin_ladder(E, outpath, J_exp_cm=148.0, title_tag=''):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    E = np.asarray(E, float)
    S = np.arange(E.size); x = S * (S + 1)
    dE = (E - E[0]) * HA2CM
    lo = S <= 2
    J_low = float(np.sum(x[lo] * dE[lo]) / np.sum(x[lo] ** 2))
    a, b = np.linalg.lstsq(np.vstack([x, x ** 2]).T, dE, rcond=None)[0]
    Jeff = np.diff(dE) / (2 * S[1:])
    style = {'font.size': 11, 'font.family': 'serif',
             'axes.spines.top': False, 'axes.spines.right': False}
    with plt.rc_context(style):
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.1))
        xx = np.linspace(0, x.max(), 200)
        ax1.plot(xx, J_low * xx, '--', color='0.5',
                 label=fr'Heisenberg (low-$S$), $J={J_low:.0f}$ cm$^{{-1}}$')
        ax1.plot(xx, a * xx + b * xx ** 2, '-', color='steelblue', alpha=0.8,
                 label=fr'bilinear-biquadratic ($b={b:.2f}$)')
        ax1.scatter(x, dE, s=55, color='tomato', zorder=5, edgecolor='k', linewidth=0.5)
        for xi, yi, Si in zip(x, dE, S):
            ax1.annotate(f'{yi:.0f}', (xi, yi), textcoords='offset points',
                         xytext=(7, -3), fontsize=8.5, color='0.15')
            ax1.annotate(f'$S={Si}$', (xi, yi), textcoords='offset points',
                         xytext=(2, -14), fontsize=8, color='0.45')
        ax1.set_xlabel(r'$S(S+1)$'); ax1.set_ylabel(r'$E(S)-E(0)$  (cm$^{-1}$)')
        ax1.set_title('Spin ladder vs. Heisenberg interval rule')
        ax1.legend(fontsize=8.5, loc='upper left', frameon=False)
        ax1.set_xlim(-1, x.max() + 1)
        ax2.axhline(J_exp_cm, color='seagreen', ls=':', lw=1.6,
                    label=fr'expt. $|J|={J_exp_cm:.0f}$ cm$^{{-1}}$ (Gillum 1976)')
        ax2.plot(S[1:], Jeff, 'o-', color='tomato', lw=1.6, markersize=7,
                 markeredgecolor='k', markeredgewidth=0.5,
                 label=r'$J_{\rm eff}(S)=[E(S)-E(S-1)]/2S$')
        for Si, Ji in zip(S[1:], Jeff):
            ax2.annotate(f'{Ji:.0f}', (Si, Ji), textcoords='offset points',
                         xytext=(0, 8), ha='center', fontsize=8.5, color='0.15')
        ax2.set_xlabel(r'$S$  (upper level of the rung)')
        ax2.set_ylabel(r'$J_{\rm eff}$  (cm$^{-1}$)')
        ax2.set_title('Effective exchange per rung')
        ax2.set_xticks(S[1:]); ax2.set_ylim(0, max(J_exp_cm, Jeff.max()) * 1.12)
        ax2.legend(fontsize=8.5, loc='lower left', frameon=False)
        if title_tag:
            fig.suptitle(title_tag, fontsize=10, color='0.35', y=1.02)
        fig.tight_layout(); fig.savefig(outpath, dpi=200, bbox_inches='tight')
        plt.close(fig)
    print(f'spin-ladder figure -> {outpath}')


def finish_ladder(states, tag, key):
    """Heisenberg analysis, plot and JSON entry for a complete S = 0..5 ladder."""
    results[key] = {str(S): {k: (v.tolist() if isinstance(v, np.ndarray) else v)
                             for k, v in st.items()
                             if k in ('E', 'S2', 'converged', 'ndet', 'occ', 'noons',
                                      'seniority', 'seconds')}
                    for S, st in states.items()}
    if sorted(states) != list(range(S_MAX + 1)):
        print(f'({tag}: partial ladder, Heisenberg analysis skipped)')
        return
    E = [states[S]['E'] for S in range(S_MAX + 1)]
    results[key + '_heisenberg'] = heisenberg_analysis(E)
    if not args.no_plot:
        os.makedirs(LADDER_PLOT_PATH, exist_ok=True)
        plot_spin_ladder(E, os.path.join(LADDER_PLOT_PATH,
                                         f'{moltag}_{SPACE}_{key}_{date_str}.png'),
                         title_tag=fr'Fe$_2$S$_2$ ({n_act_elec}e,{ncas}o) {tag}')


def report_ground_state(st, labels, tag):
    n = len(labels)
    print(f'\n=== ground-state character, S = {st["S"]}, {tag} ===')
    print(f"{'active':>6} {'ref orb':>8} {'type':>8} {'occupation':>11} {'P(singly occ)':>14}")
    for i in range(n):
        print(f'{i:>6d} {active_pick[i]:>8d} {labels[i]:>8s} {st["occ"][i]:>11.4f} '
              f'{st["w_odd"][i]:>14.4f}')
    for name in ('Fe_A', 'S_br', 'Fe_B'):
        idx = [i for i in range(n) if labels[i] == name]
        print(f'  electrons on {name:<5s}: {st["occ"][idx].sum():.4f}')
    noons = st['noons']
    print('NOONs: ' + np.array2string(noons, precision=4, floatmode='fixed', max_line_width=120))
    print(f'orbitals partially occupied (0.1 < n < 1.9): '
          f'{int(np.sum((noons > 0.1) & (noons < 1.9)))} / {n}')
    print('\nseniority distribution (Omega = number of singly occupied orbitals)')
    for om, w in sorted(st['seniority'].items()):
        print(f'  Omega {om:>2d} : {w:>8.5f}  {"#" * int(round(60 * w))}')
    print(f'  <Omega> = {sum(k * v for k, v in st["seniority"].items()):.4f}; '
          f'{st["n_configs"]} spatial configurations with weight > 1e-12')
    print(f'\ndominant spatial configurations (2/1/0, order {"|".join(["Fe_A", "S_br", "Fe_B"])})')
    print(f"{'weight':>8} {'Omega':>6}  occupation")
    for w, om, occ in st['configs']:
        nb_ = len(BRIDGING_S)
        print(f'{w:>8.4f} {om:>6d}  {occ[:5]} {occ[5:5 + nb_]} {occ[5 + nb_:]}')
    if 'ci' in st:
        dets = sorted(st['solver'].large_ci(st['ci'], n, st['nelec'], tol=LARGE_CI_TOL,
                                            return_strs=False), key=lambda t: -abs(t[0]))
        print(f'\nleading Slater determinants (|coeff| > {LARGE_CI_TOL:g}): {len(dets)} found')
        for c, oa, ob in dets[:6]:
            oa = [int(v) for v in oa]; ob = [int(v) for v in ob]
            print(f'  {c * c:>8.4f} {c:>+9.4f}   a={oa} b={ob}')
        top_w = max((c * c for c, _, _ in dets), default=0.0)
        print(f'  largest single-determinant weight: {top_w:.4f}')


# ---------------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------------
mf_as = tools.fcidump.to_scf(args.fcidump)
mf_as.mol.verbose = 0
mf_as.mol.symmetry = False
mf_as.mo_coeff = np.eye(norb)
assert mf_as.mol.nelectron == nelec_tot and mf_as.get_hcore().shape == (norb, norb)
print(f'input FCIDUMP: {args.fcidump}  ({nelec_tot}e, {norb}o), ECORE = {mf_as.mol.energy_nuc():.8f}')

# ---------------------------------------------------------------------------
# 0) Self-test: Fe-3d-only (10e,10o) CASCI vs Li & Chan (seconds)
# ---------------------------------------------------------------------------
if not args.no_selftest:
    print('\n=== 0) self-test: Fe-3d (10e,10o) CASCI on the unrelaxed orbitals ===')
    h1t, h2t, ect, _ = carve(mf_as, FE_A + FE_B, (5, 5))
    na0_cur, n_act_cur = 5, 10
    for S in (0, 5):
        # Fe-3d-only ladder is FERROmagnetic (S=5 lowest), so the penalty is required
        # here; it converges without trouble in this small space.
        st = solve_state(h1t, h2t, 0.0, 10, S, penalty=0.2)
        diff = st['E'] - LICHAN_10E10O[S]
        print(f'      E[act] = {st["E"]:.6f}   Li & Chan {LICHAN_10E10O[S]:.6f}   '
              f'diff = {diff:+.1e} Ha')
        assert abs(diff) < 5e-6, 'self-test failed: wrong FCIDUMP or orbital indexing'
    print('self-test passed')

na0_cur, n_act_cur = na0, n_act_elec

# ---------------------------------------------------------------------------
# 1) Orbital labels from the integrals
# ---------------------------------------------------------------------------
print('\n=== 1) orbital classification from the integrals ===')
h_full = mf_as.get_hcore()
eri_full = ao2mo.restore(1, mf_as._eri, norb)
J_full = np.einsum('ppqq->pq', eri_full)
print(f"{'orb':>3} {'h_pp':>9} {'J_pp':>7} {'<J|Fe_A>':>9} {'<J|Fe_B>':>9}  assigned     from integrals")
for p in range(norb):
    ja, jb = J_full[p, FE_A].mean(), J_full[p, FE_B].mean()
    if J_full[p, p] > 0.6:
        guess = 'Fe_A 3d' if ja > jb else 'Fe_B 3d'
    elif max(ja, jb) / min(ja, jb) > 1.6:
        guess = 'terminal S (A)' if ja > jb else 'terminal S (B)'
    else:
        guess = 'bridging S'
    assigned = ('Fe_A 3d' if p in FE_A else 'Fe_B 3d' if p in FE_B else
                'bridging S' if p in (7, 8, 9, 10, 11, 12) else
                'terminal S (A)' if ja > jb else 'terminal S (B)')
    mark = '' if guess == assigned else '   <-- MISMATCH'
    print(f'{p:>3d} {h_full[p, p]:>9.4f} {J_full[p, p]:>7.4f} {ja:>9.4f} {jb:>9.4f}  '
          f'{assigned:<12s} {guess}{mark}')
    assert guess == assigned, f'orbital {p}: label disagrees with the integrals'
del eri_full
labels = ['Fe_A'] * len(FE_A) + ['S_br'] * len(BRIDGING_S) + ['Fe_B'] * len(FE_B)

# ---------------------------------------------------------------------------
# 2) Carve: CASCI "freeze" Hamiltonian
# ---------------------------------------------------------------------------
print(f'\n=== 2) ({n_act_elec}e,{ncas}o) CASCI freeze ===')
h1e_cas, h2e_cas, ecore, mo_casci = carve(mf_as, active_pick, (na0, na0))
tools.fcidump.from_integrals(fcidump_casci, h1e_cas, h2e_cas, ncas, n_act_elec,
                             nuc=ecore, ms=0)
print(f'frozen (doubly occupied) : {FROZEN}')
print(f'active, in this order    : {active_pick}')
print(f'ECORE (frozen folded in) : {ecore:.10f} Ha   (+ {E_CORE_LICHAN} for totals)')
print(f'wrote: {fcidump_casci}')
results['casci_ecore'] = ecore

# ---------------------------------------------------------------------------
# 3) Exact spin ladder on the CASCI Hamiltonian
# ---------------------------------------------------------------------------
states_ci = ladder(h1e_cas, h2e_cas, ecore, ncas, SPINS, 'CASCI freeze')
for S, eref in E_CHECK.items():
    if S in states_ci:
        d = states_ci[S]['E'] - eref
        print(f'check S={S}: {d:+.2e} Ha vs reference {eref}'
              + ('' if abs(d) < 1e-6 else '   ** MISMATCH **'))
if 0 in states_ci:
    print(f'E(S=0) - E(30e,20o DMRG) = {(states_ci[0]["E"] - E_REF_30E20O) * 1e3:.3f} mHa '
          '(cost of freezing the terminal S orbitals)')
finish_ladder(states_ci, 'CASCI freeze', 'casci_ladder')

# ---------------------------------------------------------------------------
# 4) Ground-state analysis (CASCI Hamiltonian)
# ---------------------------------------------------------------------------
gs_spin = 0 if 0 in states_ci else min(states_ci, key=lambda s: states_ci[s]['E'])
report_ground_state(states_ci[gs_spin], labels, 'CASCI freeze')

# ---------------------------------------------------------------------------
# 5) Optional: singlet CASSCF(22,16)
#    ncore = 4, nvir = 0: the only rotations are terminal-S <-> active.
# ---------------------------------------------------------------------------
states_scf = None
if args.casscf:
    print(f'\n=== 5) singlet CASSCF({n_act_elec},{ncas}) ===')
    mf_as.mo_coeff = np.eye(norb)
    mycas = mcscf.CASSCF(mf_as, ncas, (na0, na0))
    mycas.verbose = 4
    mo_guess = mycas.sort_mo(active_pick, base=0)
    mycas.fcisolver = make_solver(0)
    mycas.conv_tol = 1e-8
    mycas.conv_tol_grad = 1e-5
    mycas.max_cycle_macro = args.max_macro
    mycas.kernel(mo_guess, ci0=states_ci[0].get('ci') if 0 in states_ci else None)
    if not mycas.converged:
        print('WARNING: CASSCF did NOT converge. Do not use the CASSCF artifacts.')
    np.save(casscf_orbs_npy, mycas.mo_coeff)
    h1s, ecs = mycas.get_h1eff()
    h2s = mycas.get_h2eff()
    tools.fcidump.from_integrals(fcidump_casscf, h1s, h2s, ncas, n_act_elec, nuc=ecs, ms=0)

    # self-check: energy from exactly the integrals that were written
    dm1, dm2 = mycas.fcisolver.make_rdm12(mycas.ci, ncas, (na0, na0))
    e_recon = (ecs + np.einsum('pq,pq->', h1s, dm1)
               + 0.5 * np.einsum('pqrs,pqrs->', ao2mo.restore(1, h2s, ncas), dm2))
    assert abs(e_recon - mycas.e_tot) < 1e-7, f'integral self-check failed: {e_recon}'

    # mo_coeff lives in the 20 orthonormal FCIDUMP orbitals -> exact populations
    act = slice(mycas.ncore, mycas.ncore + ncas)
    C = np.asarray(mycas.mo_coeff)[:, act]
    kept = np.sum(C[active_pick, :] ** 2, axis=0)
    parent = np.sum(C[active_pick, :] * np.eye(ncas), axis=0) ** 2
    s2 = mycas.fcisolver.spin_square(mycas.ci, ncas, (na0, na0))[0]
    e_casci0 = states_ci[0]['E'] if 0 in states_ci else float('nan')
    print(f'\nCASSCF e_tot           : {mycas.e_tot:.10f} Ha   <S^2> = {s2:.6f}   '
          f'converged = {mycas.converged}')
    print(f'CASSCF - CASCI         : {(mycas.e_tot - e_casci0) * 1e3:.4f} mHa')
    print(f'CASSCF - (30e,20o) ref : {(mycas.e_tot - E_REF_30E20O) * 1e3:.4f} mHa')
    print(f'wrote: {fcidump_casscf}\nwrote: {casscf_orbs_npy}')
    print('\nactive orbitals after CASSCF (weights in the original Li-Chan orbitals)')
    print(f"{'active':>6} {'ref orb':>8} {'type':>6} {'on parent orb':>14} {'on picked set':>13} "
          f"{'on frozen set':>14}")
    for i in range(ncas):
        print(f'{i:>6d} {active_pick[i]:>8d} {labels[i]:>6s} {parent[i]:>14.4f} '
              f'{kept[i]:>13.4f} {1 - kept[i]:>14.4f}')
    print(f'mean frozen-orbital leakage into the active space: {1 - kept.mean():.4f}')
    results['casscf'] = {'E': float(mycas.e_tot), 'S2': float(s2),
                         'converged': bool(mycas.converged), 'ecore': float(ecs),
                         'frozen_orbital_leakage': (1 - kept).tolist()}

    states_scf = ladder(h1s, h2s, float(ecs), ncas, SPINS,
                        'vertical, at the singlet CASSCF orbitals')
    finish_ladder(states_scf, 'CASSCF (S=0 orbitals)', 'casscf_vertical_ladder')
    gs2 = 0 if 0 in states_scf else min(states_scf, key=lambda s: states_scf[s]['E'])
    report_ground_state(states_scf[gs2], labels, 'singlet CASSCF orbitals')

    # -----------------------------------------------------------------------
    # 6) Optional: state-specific CASSCF for every spin
    # -----------------------------------------------------------------------
    if args.ss_ladder:
        print('\n=== 6) state-specific CASSCF ladder ===')
        print(f"{'S':>3} {'E (Ha)':>17} {'dE (cm^-1)':>11} {'<S^2>':>9} {'conv':>5} {'leak':>7}")
        E_ss = {}
        for S in sorted(SPINS):
            ne = (na0 + S, na0 - S)
            cs = mcscf.CASSCF(mf_as, ncas, ne)
            cs.verbose = 0
            cs.fcisolver = make_solver(S)
            cs.conv_tol, cs.conv_tol_grad, cs.max_cycle_macro = 1e-8, 1e-5, args.max_macro
            cs.kernel(mycas.mo_coeff)
            s2s = fci.spin_op.spin_square0(np.asarray(cs.ci), ncas, ne)[0]
            leak = 1 - np.sum(np.asarray(cs.mo_coeff)[active_pick, act] ** 2, axis=0).mean()
            E_ss[S] = float(cs.e_tot)
            e_zero = E_ss[min(E_ss)]
            bad = '' if abs(s2s - S * (S + 1)) < 1e-4 else '  ** wrong spin **'
            print(f'{S:>3d} {cs.e_tot:>17.10f} {(cs.e_tot - e_zero) * HA2CM:>11.1f} '
                  f'{s2s:>9.5f} {str(cs.converged):>5s} {leak:>7.4f}{bad}', flush=True)
        results['casscf_state_specific'] = {str(k): v for k, v in E_ss.items()}
        if sorted(E_ss) == list(range(S_MAX + 1)):
            E = [E_ss[S] for S in range(S_MAX + 1)]
            results['casscf_state_specific_heisenberg'] = heisenberg_analysis(E)
            if not args.no_plot:
                os.makedirs(LADDER_PLOT_PATH, exist_ok=True)
                plot_spin_ladder(E, os.path.join(
                    LADDER_PLOT_PATH, f'{moltag}_{SPACE}_ss_ladder_{date_str}.png'),
                    title_tag=fr'Fe$_2$S$_2$ ({n_act_elec}e,{ncas}o) state-specific CASSCF')

# ---------------------------------------------------------------------------
# Results file + LaTeX summary
# ---------------------------------------------------------------------------
with open(results_json, 'w') as f:
    json.dump(results, f, indent=1)
print(f'\nwrote: {results_json}')

print('\n' + '=' * 70 + '\n=== LaTeX summary ===\n' + '=' * 70)
for tag, states in (('CASCI freeze', states_ci), ('singlet CASSCF orbitals', states_scf)):
    if not states:
        continue
    ezero = states[min(states)]['E']
    print(f'\n% --- spin ladder, {tag} (E[act]; add {E_CORE_LICHAN} Ha for totals) ---')
    print(r'\begin{tabular}{rrrrrr}')
    print(r'  \hline')
    print(r'  $S$ & $N_{\rm det}$ & $E$ (Ha) & $\Delta E$ (mHa) & $\langle S^2\rangle$ '
          r'& $W_{\Omega=10}$ \\')
    print(r'  \hline')
    for S in sorted(states):
        st = states[S]
        print(f'  {S} & {st["ndet"]} & ${st["E"]:.8f}$ & ${(st["E"] - ezero) * 1e3:.3f}$ & '
              f'${st["S2"]:.4f}$ & ${st["seniority"].get(10, 0.0):.4f}$ \\\\')
    print(r'  \hline')
    print(r'\end{tabular}')
    gs = states[min(states)]
    print(f'\n% --- seniority distribution, S = {gs["S"]}, {tag} ---')
    print(r'\begin{tabular}{rr}')
    print(r'  \hline')
    print(r'  $\Omega$ & Weight \\')
    print(r'  \hline')
    for om, w in sorted(gs['seniority'].items()):
        print(f'  {om} & ${w:.5f}$ \\\\')
    print(r'  \hline')
    print(r'\end{tabular}')
    tex = {'Fe_A': r'Fe$_A$ $3d$', 'Fe_B': r'Fe$_B$ $3d$', 'S_br': r'bridging S $3p$'}
    print(f'\n% --- orbital occupations, S = {gs["S"]}, {tag} ---')
    print(r'\begin{tabular}{rrlrr}')
    print(r'  \hline')
    print(r'  Active idx & Li--Chan orbital & Type & Occupation & $P$(singly occ.) \\')
    print(r'  \hline')
    for i in range(ncas):
        print(f'  {i} & {active_pick[i]} & {tex[labels[i]]} & ${gs["occ"][i]:.4f}$ & '
              f'${gs["w_odd"][i]:.4f}$ \\\\')
    print(r'  \hline')
    print(r'\end{tabular}')
    print('% natural occupations: '
          + ', '.join(f'{v:.4f}' for v in gs['noons']))
