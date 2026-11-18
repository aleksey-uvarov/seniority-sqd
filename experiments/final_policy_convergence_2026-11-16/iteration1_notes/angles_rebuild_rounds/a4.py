import sys, glob, re, os, json, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
L = EXP + "/cheap_pair_excitation_orders_2026-11-15/logs/"
pat = re.compile(r"\[THETA\] direct=(\d+) donor=(\d+) pool=(\d+) discarded=(\d+) ref_sen=(\d+) ref_ndets=(\d+) E_ref=(-?[\d.]+) source=(\w+) intruders_direct=(\d+) intruders_donor=(\d+) capped=(\d+)")
def scan(files, label):
    agg = collections.defaultdict(list)
    for f in sorted(files):
        txt = open(f, errors="replace").read()
        ms = pat.findall(txt)
        b = os.path.basename(f)
        m2 = re.match(r"(fe2s2_10o|n2_10o|n2_14o[^_]*)__(\w+?_pi)__(.+?)__([\w.]+)\.log", b)
        sys_, cap, order, geo = m2.groups() if m2 else (b, "?", "?", "?")
        for m in ms:
            d, dn, pool, disc, rs, rn, eref, src, idr, idn, capped = m
            agg[(sys_, geo, cap)].append((order, int(d), int(dn), int(pool), int(disc), int(capped), int(rs), int(rn), src))
    print("##", label)
    for k in sorted(agg):
        vals = agg[k]
        distinct = sorted(set(v[1:] for v in vals))
        print(" ", k, "n THETA lines:", len(vals), "| distinct (direct, donor, pool, discarded, capped, ref_sen, ref_ndets, source):")
        for dv in distinct:
            orders = sorted(set(v[0] for v in vals if v[1:] == dv))
            tot = dv[0] + dv[1]
            print(f"      direct={dv[0]} donor={dv[1]} pool={dv[2]} discarded={dv[3]} capped={dv[4]} ref_sen={dv[5]} ref_ndets={dv[6]} src={dv[7]} | direct+donor={tot} capped/(direct+donor)={dv[4]/tot if tot else float('nan'):.3f} capped/pool={dv[4]/dv[2] if dv[2] else float('nan'):.3f} | orders: {orders[:4]}{'...' if len(orders) > 4 else ''} ({len(orders)})")
scan(glob.glob(L + "warmups/*.log"), "cheap study warmups (logs/warmups)")
scan(glob.glob(L + "r0_warmup_timing_2026-11-16/*.log"), "r0_warmup_timing_2026-11-16")
# the cap study's and the pi/4 partners' own warm-up records (stderr of the _cache_warmup jsonl) and sample jsonl
print("## cap-study / pi/4 partner own records: THETA lines in the stderr of every jsonl under the root (first line per file)")
for name, root in (("FE_CAP", FE_CAP), ("N2_CAP", N2_CAP), ("FE_E2E psi0", FE_E2E + SUF_PSI0), ("N2_E2E psi0", N2_E2E + SUF_PSI0)):
    c = collections.Counter()
    for p in glob.glob(root + "/**/param_sweep_results*.jsonl", recursive=True):
        rel = os.path.relpath(p, root)
        grp = rel.split(os.sep)[0] if not rel.startswith("_cache") else "_cache_warmup/" + (re.search(r"anglecap-\w+", rel).group(0) if "anglecap" in rel else re.search(r"n2_\d_\d\d|fe2s2", rel).group(0))
        if "/en/" not in "/" + rel and not rel.startswith("_cache"): continue
        for line in open(p):
            if not line.strip(): continue
            r = json.loads(line)
            for m in pat.findall(r.get("stderr") or ""):
                geo = re.search(r"n2_(\d)_(\d\d)", r["config"]["input_molecule"]); geo = f"{geo.group(1)}.{geo.group(2)}" if geo else "fe2s2"
                c[(geo, r["config"].get("en_csf_angle_cap_magnitude", "<absent=pi/4>"), "warmup" if rel.startswith("_cache") else "run", "direct=%s donor=%s pool=%s discarded=%s capped=%s ref_sen=%s" % (m[0], m[1], m[2], m[3], m[10], m[4]))] += 1
    print(" ", name)
    for k in sorted(c, key=str): print("     ", k, c[k])
