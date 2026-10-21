"""Recompute the cached closed-shell en-csf angles of one N2 14o geometry (committed code path) and count |theta| > pi/4 by tier."""
import glob, os, sys
from collections import Counter
import numpy as np
W = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # experiments/<this folder>/<script>


def main():
    g = sys.argv[1]
    sys.path.insert(0, W)
    import main as M, per_csf_thetas as T, psi0_referenced_angles as P
    fcidump = f"{W}/hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/n2_{g}_ccpvdz_14o10e_FCIDUMP"
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = M.load_molecular_data(fcidump, orbene_source="sidecar")
    [entry] = glob.glob(f"{W}/experiments/N2_14o_sweep_psi0_referenced_angles/ucsf_cache/ucsf__n2_{g}_*")
    ps = P.read_pickle(f"{entry}/pair_selection.pkl")
    psi_ref, info = M.en_csf_reference_state(False, 0, obt_spatial.shape[0], nelec, 0, 13, Enuc, obt, tbt, 6)
    pool = {tuple(p): a for p, a in zip(ps["sorted_ia"], ps["sorted_ampld"])}
    thetas, summary, rows = T.compute_per_csf_thetas(ps["list_CSF"], ps["list_list_ia"], psi_ref, info, Enuc, obt, tbt,
                                                     obt_spatial.shape[0], nelec, 0, 13, pool, nparal=6, want_rows=True, verbose=False)
    over = Counter(r[8] for r in rows if abs(r[3]) > T.THETA_CAP + 1e-12)
    total = Counter(r[8] for r in rows)
    print(g, "rows by tier", dict(total), "| |theta| > pi/4 by tier", dict(over),
          "| max |theta|", round(max(abs(r[3]) for r in rows), 3), flush=True)


if __name__ == "__main__":
    main()
