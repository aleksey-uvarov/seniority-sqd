import json, numpy as np
from pathlib import Path
H = Path(__file__).resolve().parent
rows = json.load(open(H / "flat_raw.json"))
idx = {(r["family"], r["arm"], r["group_cap"], r["geometry"], r["adaptive_n_rounds"], r["shots"], r["replicate"]): r for r in rows}
e = lambda r, w="after": 1e3 * (r["E_" + w] - r["E_FCI"])
gm = lambda x: float(np.exp(np.mean(np.log(x))))
print("== O7: Fe2S2 10o, flat (pi/4 records) / |c|^2 at pi/5 (angle-cap-magnitude study), same replicate")
for R in (3, 5):
    for s in (1000, 10000, 100000, 1000000, 10000000):
        fa = [idx.get(("fe2s2_10o", "flat_quarter", "", "fe2s2", R, s, rep)) for rep in (1, 2, 3)]
        p5 = [idx.get(("fe2s2_10o", "capmag", "fifth_pi", "fe2s2", R, s, rep)) for rep in (1, 2, 3)]
        if any(x is None for x in fa + p5): print(f" R={R} shots={s}: missing flat {[x is None for x in fa]} pi/5 {[x is None for x in p5]}"); continue
        ra = [e(a) / e(b) for a, b in zip(fa, p5)]; rb = [e(a, "before") / e(b, "before") for a, b in zip(fa, p5)]
        print(f" R={R} shots={s:>9d}: seeds flat {[a['seed'] for a in fa]} pi/5 {[b['seed'] for b in p5]} same={all(a['seed']==b['seed'] for a,b in zip(fa,p5))}")
        print(f"      flat err mHa [{' '.join(f'{e(a):.4f}' for a in fa)}]  pi/5 |c|^2 err [{' '.join(f'{e(b):.4f}' for b in p5)}]")
        print(f"      ratio flat/pi5 per replicate AFTER [{' '.join(f'{x:.3f}' for x in ra)}] median {np.median(ra):.3f}, ratio of geometric means {gm([e(a) for a in fa])/gm([e(b) for b in p5]):.3f}, ratio of means {np.mean([e(a) for a in fa])/np.mean([e(b) for b in p5]):.3f} | BEFORE rot [{' '.join(f'{x:.3f}' for x in rb)}] GM ratio {gm([e(a,'before') for a in fa])/gm([e(b,'before') for b in p5]):.3f}")
        print(f"      SDs flat {[int(a['dim']) for a in fa]} pi/5 {[int(b['dim']) for b in p5]} ratio of means {np.mean([int(a['dim']) for a in fa])/np.mean([int(b['dim']) for b in p5]):.3f}")
# pi/5 stored vs R0 rerun in the pair-order study (replicates 1-3, R = 3): same seed? same energy?
orows = json.load(open(H / "orders_raw.json"))
oidx = {(r["family"], r["geometry"], r["shots"], r["replicate"]): r for r in orows if r["cap"] == "fifth_pi" and r["rule"] == "global_energy_lowering"}
n = same_seed = same_E = 0; mx = 0.0
for k, r in idx.items():
    if k[1] == "capmag" and k[2] == "fifth_pi" and k[4] == 3:
        o = oidx.get((k[0], k[3], k[5], k[6]))
        if o is None: continue
        n += 1; same_seed += (o["seed"] == r["seed"]); same_E += (o["E_after"] == r["E_after"]); mx = max(mx, abs(1e3 * (o["E_after"] - r["E_after"])))
print(f"\nstored pi/5 headline records vs pair-order-study R0 rerun (R=3, replicates 1-3): {n} pairs, same seed {same_seed}, identical E_after {same_E}, max |dE_after| {mx:.6f} mHa")
for fam, g in (("n2_10o", "1.10"), ("n2_10o", "1.50"), ("n2_10o", "2.50"), ("fe2s2_10o", "fe2s2")):
    for s in (1000, 10000, 100000, 1000000, 10000000):
        pr = []
        for rep in (1, 2, 3):
            a = idx.get((fam, "capmag", "fifth_pi", g, 3, s, rep)); o = oidx.get((fam, g, s, rep))
            if a and o: pr.append(e(o) / e(a))
        if pr: print(f"   {fam} {g} {s:>9d}: error(R0 rerun)/error(stored pi/5), same seed: {' '.join(f'{x:.3f}' for x in pr)}")
