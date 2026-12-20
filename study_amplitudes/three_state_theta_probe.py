"""
study_amplitudes/three_state_theta_probe.py
-------------------------------------------
Produces the numbers cited in docs/three_state_theta_alternative.tex (removed; git show 437cf4b8d:<path>).

Two questions about the three-state alternative to the shipped PT2 ratio,
both of which need an answer BEFORE anyone adopts it:

  (1) When H01 = H02 = 0 (psi_ref disconnected), which eigenvector does
      eigh() actually hand back?  The claim "the NaN fixes itself" only holds
      if the selected eigenvector still has weight on span{Phi, Phi^(ia)}.

  (2) How far does theta_3x3 drift from arctan(c2/c1) as H12 grows?  The
      claimed first-order equivalence quietly assumes H12 is small too -- but
      H12 is precisely the coupling the rotation exists to resum.

Runs on a synthetic 3x3, so it is instant and needs no molecule. Everything
here is diagnostic: nothing in this file is imported by the pipeline.
"""

import os
import sys

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from per_csf_thetas import theta_from_coefs  # noqa: E402


def three_state(E_r, E_1, E_2, H01, H02, H12):
    return np.array([[E_r, H01, H02],
                     [H01, E_1, H12],
                     [H02, H12, E_2]], dtype=float)


def pt2_theta(E_r, E_1, E_2, H01, H02):
    """The shipped formula: two independent first-order coefficients."""
    c1 = H01 / (E_r - E_1)
    c2 = H02 / (E_r - E_2)
    return theta_from_coefs(c1, c2), c1, c2


def block_mixing_angle(E_1, E_2, H12):
    """phi from diagonalising the {Phi, Phi^(ia)} block alone."""
    return 0.5 * np.arctan2(2.0 * H12, E_1 - E_2)


def three_state_theta(H, select="weighted"):
    """theta from the 3x3 ground eigenvector, under two selection rules.

    select="lowest"    literally eigh(...)[:, 0]  -- the naive rule.
    select="weighted"  the lowest eigenvector carrying non-negligible weight
                       in span{Phi, Phi^(ia)}; reduces to the 2x2 block's
                       lower eigenvector exactly when psi_ref decouples.
    """
    w, V = np.linalg.eigh(H)
    if select == "lowest":
        idx = 0
    else:
        idx = next((k for k in range(V.shape[1])
                    if V[1, k] ** 2 + V[2, k] ** 2 > 1e-12), 0)
    v = V[:, idx]
    return float(np.arctan(v[2] / v[1])), idx, v


def probe_decoupled():
    print("=" * 74)
    print("(1) psi_ref decoupled: H01 = H02 = 0")
    print("=" * 74)
    print("The 3x3 block-diagonalises. If E_r is the LOWEST eigenvalue, the")
    print("naive 'lowest eigenvector' rule returns psi_ref itself, i.e.")
    print("v1 = v2 = 0 -- the same 0/0 the PT2 formula hits.\n")
    print(f"{'E_r':>8} {'rule':>10} {'idx':>4} {'v (psi_ref, Phi, Phi_ia)':>34} {'theta':>10}")
    print("-" * 74)
    for E_r in (-3.0, -1.0, 0.5):
        H = three_state(E_r=E_r, E_1=-0.6, E_2=-1.0, H01=0.0, H02=0.0, H12=0.15)
        for rule in ("lowest", "weighted"):
            theta, idx, v = three_state_theta(H, rule)
            vs = "(" + ", ".join(f"{x:+.3f}" for x in v) + ")"
            degenerate = abs(v[1]) < 1e-12 and abs(v[2]) < 1e-12
            note = "  <-- 0/0" if degenerate else ""
            print(f"{E_r:>8.1f} {rule:>10} {idx:>4} {vs:>34} {theta:>+10.5f}{note}")
    print("\nRead: 'max overlap with psi_ref' does NOT rescue this either --")
    print("that selector RETURNS psi_ref in exactly this case. The rule that")
    print("works is 'lowest eigenvector with weight in span{Phi, Phi^(ia)}'.")


def probe_large_h12():
    print("\n" + "=" * 74)
    print("(2) theta_3x3 vs arctan(c2/c1) as H12 grows")
    print("=" * 74)
    # E_1 > E_2 so the block angle phi starts at 0 and grows with H12
    # (arctan2(0, E_1-E_2) branches to pi when E_1 < E_2, which reads as
    # phi = pi/2 at H12 = 0 and obscures the trend).
    E_r, E_1, E_2 = -2.0, -0.6, -1.0
    H01, H02 = 0.08, 0.05
    theta_pt, c1, c2 = pt2_theta(E_r, E_1, E_2, H01, H02)
    print(f"E_r={E_r}  E_1={E_1}  E_2={E_2}  H01={H01}  H02={H02}")
    print(f"c1={c1:+.6f}  c2={c2:+.6f}  theta_PT={theta_pt:+.6f} "
          f"(independent of H12 -- that is the point)\n")
    print(f"{'H12':>8} {'phi':>10} {'theta_3x3':>11} {'theta_PT':>10} "
          f"{'diff':>10} {'diff/|phi|':>11}")
    print("-" * 74)
    for H12 in (0.0, 0.001, 0.01, 0.05, 0.2, 0.5, 1.0):
        H = three_state(E_r, E_1, E_2, H01, H02, H12)
        theta3, _, _ = three_state_theta(H, "weighted")
        phi = block_mixing_angle(E_1, E_2, H12)
        diff = theta3 - theta_pt
        rel = abs(diff) / abs(phi) if abs(phi) > 1e-12 else float("nan")
        print(f"{H12:>8.3f} {phi:>+10.5f} {theta3:>+11.5f} {theta_pt:>+10.5f} "
              f"{diff:>+10.5f} {rel:>11.3f}")
    print("\nRead: the two agree only as H12 -> 0. theta_PT is BLIND to H12,")
    print("while theta_3x3 -> phi, the 2x2 variational angle, as H12 grows.")
    print("So 'reduces to c2/c1 to first order' needs H12 small as well --")
    print("which is self-defeating, since a small H12 is precisely the regime")
    print("where no rotation was needed in the first place.")


if __name__ == "__main__":
    probe_decoupled()
    probe_large_h12()
