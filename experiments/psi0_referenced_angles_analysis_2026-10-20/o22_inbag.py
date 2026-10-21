"""O-22 follow-up: for each bag file, the singlet-targeted psi_0 of the bag and how many bag determinants have h_dd < E_0 (with their
psi_0 weight and open-shell counts). Reuses o22_offline.py's setup up to its result loop.
usage: o22_inbag.py <fcidump> <bag file> [bag file ...]"""
import sys, numpy as np
sys.argv = [sys.argv[0], sys.argv[1], "/dev/null"] + sys.argv[2:]
src = open(sys.argv[0].replace("o22_inbag.py", "o22_offline.py")).read().split("results = []")[0]
exec(src)
for path in sys.argv[3:]:
    bag = load_bag(path); N = na * na
    w_s, v_s = restricted_solve(bag, lambda x: Hv(x) + LAM * S2v(x), k=1)
    psi = np.zeros(N); psi[bag] = v_s[:, 0]; E0 = psi @ Hv(psi)
    below = bag[hdiag[bag] < E0]
    print(f"{path[-12:]} dim {len(bag)} E0_singlet {E0:.6f} bag dets with h_dd < E0: {len(below)}, their psi0 weight {np.sum(psi[below]**2):.2e}, open shells {np.bincount(n_open[below], minlength=9)[:9].tolist()}", flush=True)
