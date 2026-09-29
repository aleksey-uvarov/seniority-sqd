"""Oracle-angles SQD experiment: driver, post-processing, ceilings, report.

Question: is the en-csf reference/angle choice what limits the N2 SQD energy at
2.50 A, or something else?  See oracle_fci_angles.py for the angles.

Pipeline per cell, mirroring the en-csf baseline family
``HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only`` (uniform arm):

  stage 1  main.py ... --pair_amplitude_source en-csf --max_seniority 6 --sample_only
           (uniform shot allocation across the 466 UCSFs, so the allocation cannot
           depend on the angles; only the angle source differs between arms)
  stage 2  the SAME steps main.py --read_only --enrich_samples performs before
           its energy is printed (read SDs -> check_and_enrich_ucsf -> pyci
           sparse_op ground state, tol 1e-9), plus <S^2>, dimension and the overlap
           with the spin-pure singlet FCI vector.  No orbital rotation: the
           baseline's calculated_ground_state_energy is the PRE-rotation energy.

Subcommands:  warm | sample | analyze | ceilings | report | all
Everything lives under experiments/N2_sweep/oracle_fci_angles/.
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

# Orbital frame: "saddle" = minimal_examples_no_cheating_orbenes (the frame the stored en-csf
# baselines used; RHF saddle point at 1.50/2.50 A), "stable" = the same geometries after
# following the RHF internal instability. Read from the environment as well as argv so that
# joblib workers, which re-import this module, see the same frame.
FRAME = os.environ.get("ORACLE_FRAME") or (
    sys.argv[sys.argv.index("--frame") + 1] if "--frame" in sys.argv else "saddle")
os.environ["ORACLE_FRAME"] = FRAME
assert FRAME in ("saddle", "stable"), FRAME

_EXP_BASE = os.path.join(ROOT, "experiments/N2_sweep/oracle_fci_angles")
EXP = _EXP_BASE if FRAME == "saddle" else os.path.join(_EXP_BASE, "stable_HF")
_HAM_ROOT = os.path.join(ROOT, "hamiltonians/N2_at_different_stretch_distances/10o")
HAM = os.path.join(_HAM_ROOT, {"saddle": "minimal_examples_no_cheating_orbenes",
                               "stable": "minimal_example_no_cheating_orbenes_ensure_local_HF_stability"}[FRAME])
# n2_1_10's FCIDUMP is byte-identical in both frames (checked with cmp), so the stable frame only
# re-runs the geometries whose orbitals actually differ.
GEOMS = ({"n2_1_10": "1.10 A (control)", "n2_2_50": "2.50 A (main)"} if FRAME == "saddle"
         else {"n2_2_50": "2.50 A (main, stable RHF)"})
FCIDUMP = {g: os.path.join(HAM, f"{g}_ccpvdz_10o10e_FCIDUMP") for g in GEOMS}
PY = os.path.join(ROOT, ".venv/bin/python")

ARMS = {
    "A": dict(label="A  en-csf, --theta_ref_seniority 0 (psi_ref = Aufbau HF) [baseline]", flags=["--theta_ref_seniority", "0"]),
    "B": dict(label="B  oracle-raw", flags=["--oracle_fci_angles", "raw"]),
    "C": dict(label="C  oracle-cap (|theta|<=pi/4)", flags=["--oracle_fci_angles", "cap"]),
    "D": dict(label="D  all theta = 0 (floor)", flags=["--oracle_fci_angles", "zero"]),
    "E": dict(label="E  oracle-joint (product-ansatz optimum)", flags=["--oracle_fci_angles", "joint"]),
    "F": dict(label="F  en-csf, --theta_ref_hf (same HF, no raw-c2 self-row) [extra]", flags=["--theta_ref_hf"]),
    # A0: arm A's configuration, but on the OLD UCSF cache entry (cache_version 1, built before
    # the deterministic pair-order fix) that the stored baseline runs sampled from -- a
    # reproduction check of the stored baseline, not an experimental arm.
    "A0": dict(label="A0 arm A on the OLD (cache v1) UCSFs [reproduction]", flags=["--theta_ref_seniority", "0"],
               cache="ucsf_cache_old_v1_patched"),
}
ARMS_BY_GEOM = {"n2_1_10": ["A", "B", "C", "D", "E", "A0"],
                "n2_2_50": ["A", "B", "C", "D", "E", "F"] + (["A0"] if FRAME == "saddle" else [])}
SHOTS = [10_000, 100_000, 1_000_000, 10_000_000]
SEEDS = [11, 22, 33, 44, 55]
CACHE = os.path.join(EXP, "ucsf_cache")
RESULTS = os.path.join(EXP, "results.jsonl")


def sample_path(geom, arm, shots, seed):
    return os.path.join(EXP, "samples", geom, arm, f"shots{shots}_seed{seed}.txt")


def stage1_cmd(geom, arm, shots, seed, out, nparal=1):
    """Same flags the sweep driver passes for the baseline uniform arm, plus the arm's own."""
    return ([PY, os.path.join(ROOT, "main.py"), FCIDUMP[geom], "0", "9", "0", "9",
             "--mp2_ampld_thrsh", "0.0", "--shots", str(shots), "--max_seniority", "6",
             "--nparal", str(nparal), "--orbene_source", "diag_h1",
             "--pair_amplitude_source", "en-csf"]
            + ARMS[arm]["flags"]
            + ["--cache_dir", os.path.join(EXP, ARMS[arm].get("cache", "ucsf_cache")), "--seed", str(seed), "--sample_only", "--sample_output", out])


def _run(cmd, log):
    os.makedirs(os.path.dirname(log), exist_ok=True)
    env = dict(os.environ, PYTHONPATH=ROOT)
    with open(log, "w") as fh:
        rc = subprocess.run(cmd, cwd=ROOT, stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
    return rc


def cmd_warm(args):
    """Build every (geometry, arm) UCSF cache entry once, so the grid is all cache hits."""
    os.makedirs(CACHE, exist_ok=True)
    jobs = [(g, a) for g in GEOMS for a in ARMS_BY_GEOM[g]]
    # E's joint optimisation is heavy: give it the cores; run the rest side by side.
    light = [j for j in jobs if j[1] != "E"]
    heavy = [j for j in jobs if j[1] == "E"]

    def one(job, nparal):
        g, a = job
        out = os.path.join(EXP, "warm", f"{g}_{a}.txt")
        os.makedirs(os.path.dirname(out), exist_ok=True)
        t0 = time.time()
        rc = _run(stage1_cmd(g, a, 10_000, 0, out, nparal), os.path.join(EXP, "logs", f"warm_{g}_{a}.log"))
        print(f"warm {g} {a}: rc={rc} {time.time() - t0:.0f}s", flush=True)
        return rc

    with ThreadPoolExecutor(max_workers=5) as ex:
        rcs = list(ex.map(lambda j: one(j, 3), light))
    for j in heavy:
        rcs.append(one(j, 14))
    if any(rcs):
        raise SystemExit("some warm-up jobs failed; see logs")


def cmd_sample(args):
    cells = [(g, a, n, s) for g in GEOMS for a in ARMS_BY_GEOM[g] for n in SHOTS for s in SEEDS]
    todo = [c for c in cells if not os.path.exists(sample_path(*c))]
    print(f"{len(cells)} cells, {len(todo)} to sample", flush=True)

    def one(c):
        out = sample_path(*c)
        os.makedirs(os.path.dirname(out), exist_ok=True)
        rc = _run(stage1_cmd(c[0], c[1], c[2], c[3], out), os.path.join(EXP, "logs", f"{c[0]}_{c[1]}_{c[2]}_{c[3]}.log"))
        if rc and os.path.exists(out):
            os.remove(out)
        return c, rc

    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for c, rc in ex.map(one, todo):
            if rc:
                print("FAILED", c, flush=True)


# ------------------------------------------------------------------ stage 2

_FCI = {}


def _fci(geom):
    import oracle_fci_angles as O
    if geom not in _FCI:
        f = O.solve_singlet_fci(FCIDUMP[geom])
        _FCI[geom] = f
    return _FCI[geom]


def _ground_state(fcidump, keys, tol=1e-9):
    """Lowest eigenpair of H in span{(alpha_str, beta_str)}, exactly as main.py does it."""
    import pyci
    ham = pyci.hamiltonian(fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, 5, 5)
    for a, b in keys:
        wfn.add_det([a, b])
    op = pyci.sparse_op(ham, wfn)
    e, v = op.solve(n=1, tol=tol)
    dets = wfn.to_det_array()
    return float(e[0]), np.asarray(v[0]), [(int(dets[k, 0, 0]), int(dets[k, 1, 0])) for k in range(len(wfn))]


def _summarise(geom, keys, with_singlet=False):
    """energy, dimension, S^2 and FCI overlap of the ground state in span(keys)."""
    import pyscf.fci.cistring as cs
    import main as M
    fci = _fci(geom)
    norb = fci["norb"]
    e, v, dets = _ground_state(FCIDUMP[geom], keys)
    civec = fci["civec"]
    ov = 0.0
    for c, (a, b) in zip(v, dets):
        ov += c * civec[cs.str2addr(norb, 5, a), cs.str2addr(norb, 5, b)]
    ss = None
    sds = []
    for (a, b) in dets:
        occ = np.zeros(2 * norb)
        for k in range(norb):
            occ[2 * k], occ[2 * k + 1] = (a >> k) & 1, (b >> k) & 1
        sds.append(occ)
    res = M.compute_spin_expectation(sds, v, norb, 5, 5)
    if res is not None:
        ss = res[0]
    p_support = float(sum(civec[cs.str2addr(norb, 5, a), cs.str2addr(norb, 5, b)] ** 2
                          for a, b in dets))
    out = dict(E=e, err_mHa=(e - fci["E"]) * 1e3, n_dets=len(dets), S2=ss,
               overlap=abs(float(ov)), p_support=p_support)
    if with_singlet:
        out.update(_lowest_singlet(geom, keys, fci["E"]))
    return out


def _lowest_singlet(geom, keys, e_fci, nroots=6, s2_tol=0.1):
    """Lowest of the first `nroots` subspace roots with <S^2> < s2_tol (extra diagnostic).

    The subspace is closed under S^2 (spin completion keeps every M_s = 0
    determinant of each spatial occupation, and S^2 conserves spatial occupation),
    so roots are spin eigenstates; this separates "the singlet is missing from the
    subspace" from "the singlet is there but a triplet/quintet is lower".
    """
    import pyci
    import main as M
    ham = pyci.hamiltonian(FCIDUMP[geom])
    wfn = pyci.fullci_wfn(ham.nbasis, 5, 5)
    for a, b in keys:
        wfn.add_det([a, b])
    op = pyci.sparse_op(ham, wfn)
    n = min(nroots, len(wfn) - 1)
    e, v = op.solve(n=n, tol=1e-9)
    dets = wfn.to_det_array()
    sds = []
    for k in range(len(wfn)):
        a, b = int(dets[k, 0, 0]), int(dets[k, 1, 0])
        sds.append(k_to_onvec((a, b), 10))
    roots = []
    for r in range(n):
        res = M.compute_spin_expectation(sds, v[r], 10, 5, 5)
        roots.append((float(e[r]), None if res is None else float(res[0])))
    singlets = [er for er, s2 in roots if s2 is not None and s2 < s2_tol]
    return dict(roots=[(round(er, 9), None if s2 is None else round(s2, 4)) for er, s2 in roots],
                E_singlet=min(singlets) if singlets else None,
                err_singlet_mHa=(min(singlets) - e_fci) * 1e3 if singlets else None)


def _enrich_keys(sds):
    """check_and_enrich_ucsf over every SD, deduplicated on (alpha, beta) -- as main.py."""
    import utilcsf as U
    keys = {}
    for sd in sds:
        for e in U.check_and_enrich_ucsf(sd):
            keys.setdefault(_key(e[0][0]), None)
    return list(keys)


def _key(onvec):
    onvec = np.asarray(onvec)
    norb = len(onvec) // 2
    mask = 1 << np.arange(norb, dtype=np.uint64)
    return int(mask @ onvec[0::2].astype(np.uint64)), int(mask @ onvec[1::2].astype(np.uint64))


def _enrich_keys_main_style(sds):
    """Dedup exactly as main.py's --read_only path does: on sd[1][0].

    The reader stamps sd[1][0] = _sd_to_decimal (alpha<<norb | beta) while
    check_and_enrich_ucsf stamps int(binary of the interleaved occupation); the
    two schemes collide between DISTINCT determinants, so this drops a few
    (~1-2%) determinants that the (alpha, beta) dedup in _enrich_keys keeps.
    Kept only to quantify that difference per cell.
    """
    import utilcsf as U
    seen = {}
    for sd in sds:
        for e in U.check_and_enrich_ucsf(sd):
            seen.setdefault(e[1][0], e)
    return [_key(e[0][0]) for e in seen.values()]


def postprocess_cell(cell):
    import main as M
    geom, arm, shots, seed = cell
    sds = M.read_sds_from_file(sample_path(*cell))
    rec = _summarise(geom, _enrich_keys(sds), with_singlet=True)
    legacy = _summarise(geom, _enrich_keys_main_style(sds))
    rec.update(geom=geom, arm=arm, shots=shots, seed=seed, n_sampled=len(sds),
               E_main_dedup=legacy["E"], n_dets_main_dedup=legacy["n_dets"],
               S2_main_dedup=legacy["S2"])
    return rec


def cmd_analyze(args):
    done = set()
    if os.path.exists(RESULTS):
        for line in open(RESULTS):
            r = json.loads(line)
            done.add((r["geom"], r["arm"], r["shots"], r["seed"]))
    cells = [(g, a, n, s) for g in GEOMS for a in ARMS_BY_GEOM[g] for n in SHOTS for s in SEEDS
             if os.path.exists(sample_path(g, a, n, s)) and (g, a, n, s) not in done]
    print(f"{len(cells)} cells to post-process", flush=True)
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "PYCI_NUM_THREADS"):
        os.environ[var] = "1"
    from joblib import Parallel, delayed
    out = Parallel(n_jobs=args.jobs, backend="loky", verbose=5)(delayed(postprocess_cell)(c) for c in cells)
    with open(RESULTS, "a") as fh:
        for r in out:
            fh.write(json.dumps(r) + "\n")


# ------------------------------------------------------------------ ceilings

def _find_ucsf_entry(geom, arm):
    import csf_ucsf_cache as C
    fp = C.file_fingerprint(FCIDUMP[geom])
    for d in sorted(glob.glob(os.path.join(CACHE, "ucsf__*"))):
        kf = json.load(open(os.path.join(d, "manifest.json")))["key_fields"]
        if kf.get("molecule_fingerprint") != fp or kf.get("pair_amplitude_source") != "en-csf":
            continue
        want = ARMS[arm]["flags"]
        if arm == "A" and kf.get("theta_ref_seniority") == 0 and "oracle_fci_angles" not in kf:
            return os.path.basename(d)
        if arm == "F" and kf.get("theta_ref_seniority") == "hf":
            return os.path.basename(d)
        if arm in "BCDE" and kf.get("oracle_fci_angles") == want[1]:
            return os.path.basename(d)
    raise FileNotFoundError(f"no cached UCSF entry for {geom} arm {arm} in {CACHE}")


def support_of(ucsfs, tol=1e-14):
    keys = {}
    for onlist, _idx, coefs in ucsfs:
        for onvec, c in zip(onlist, coefs):
            if abs(c) > tol:
                keys.setdefault(_key(onvec), None)
    return list(keys)


def cmd_ceilings(args):
    """Infinite-shot limit: diagonalise H in the union of all UCSF supports."""
    import csf_ucsf_cache as C
    import utilcsf as U
    res = {}
    for g in GEOMS:
        for a in ARMS_BY_GEOM[g]:
            if a == "A0":
                continue          # reproduction arm; its UCSFs are the old cache entry, see report
            key = _find_ucsf_entry(g, a)
            ucsfs, _ = C.load_entries(CACHE, key)
            keys = support_of(ucsfs)
            raw = _summarise(g, keys)
            sds = [[[np.array(k_to_onvec(k, 10))], [0], np.array([1.0])] for k in keys]
            enr = _summarise(g, _enrich_keys(sds))
            res[f"{g}:{a}"] = dict(raw=raw, spin_completed=enr, n_ucsf=len(ucsfs), key=key)
            print(f"{g} {a}: support {raw['n_dets']:6d} dets  err {raw['err_mHa']:8.3f} mHa  "
                  f"P_supp {raw['p_support']:.6f}  |  spin-completed {enr['n_dets']:6d} dets  "
                  f"err {enr['err_mHa']:8.3f} mHa  P_supp {enr['p_support']:.6f}  "
                  f"S2 {enr['S2']:.3f}  ovl {enr['overlap']:.4f}", flush=True)
    with open(os.path.join(EXP, "ceilings.json"), "w") as fh:
        json.dump(res, fh, indent=1)


def k_to_onvec(k, norb):
    a, b = k
    occ = np.zeros(2 * norb)
    for i in range(norb):
        occ[2 * i], occ[2 * i + 1] = (a >> i) & 1, (b >> i) & 1
    return occ


# ------------------------------------------------------------------ report

def cmd_report(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    recs = [json.loads(l) for l in open(RESULTS)]
    ceil = json.load(open(os.path.join(EXP, "ceilings.json"))) if os.path.exists(
        os.path.join(EXP, "ceilings.json")) else {}
    lines = []
    fig, axes = plt.subplots(1, 2, figsize=(14, 7))
    colors = dict(A0="tab:cyan", A="tab:blue", B="tab:red", C="tab:orange", D="0.4", E="tab:green", F="tab:purple")
    for ax, g in zip(axes, GEOMS):
        lines.append(f"\n### {GEOMS[g]}   (error = E_SQD - E_FCI[singlet], mHa; mean +- sd over seeds; "
                     f"'singlet' = seeds whose SQD ground state has <S^2> < 0.1)")
        lines.append("| arm | shots | n | error mHa | min..max | dets | singlet | overlap |FCI> | "
                     "P(FCI in subspace) | lowest-singlet error mHa |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|")
        for a in ARMS_BY_GEOM[g]:
            xs, ys, es = [], [], []
            for n in SHOTS:
                r = [x for x in recs if x["geom"] == g and x["arm"] == a and x["shots"] == n]
                if not r:
                    continue
                err = np.array([x["err_mHa"] for x in r])
                sing = sum(1 for x in r if x["S2"] is not None and x["S2"] < 0.1)
                es_ = [x["err_singlet_mHa"] for x in r if x.get("err_singlet_mHa") is not None]
                lines.append(
                    f"| {a} | {n:.0e} | {len(r)} | {err.mean():.3f} +- {err.std(ddof=1) if len(r) > 1 else 0:.3f} "
                    f"| {err.min():.3f}..{err.max():.3f} | {np.mean([x['n_dets'] for x in r]):.0f} "
                    f"| {sing}/{len(r)} | {np.mean([x['overlap'] for x in r]):.4f} "
                    f"| {np.mean([x['p_support'] for x in r]):.4f} "
                    f"| {('%.3f' % np.mean(es_)) + ('' if len(es_) == len(r) else f' ({len(es_)}/{len(r)} seeds)') if es_ else 'n/a'} |")
                xs.append(n); ys.append(err.mean()); es.append(err.std(ddof=1) if len(r) > 1 else 0)
            if xs:
                ax.errorbar(xs, ys, yerr=es, marker="o", capsize=3, color=colors[a],
                            label=ARMS[a]["label"], ls="--" if a == "A0" else "-")
            c = ceil.get(f"{g}:{a}")
            if c:
                ax.axhline(c["spin_completed"]["err_mHa"], color=colors[a], ls=":", lw=1)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.03, 80)
        ax.set_xlabel("shots"); ax.set_ylabel("E_SQD - E_FCI  (mHa)")
        ax.set_title(GEOMS[g]); ax.grid(alpha=0.3, which="both")
    handles, labels = axes[1].get_legend_handles_labels()       # 2.50 A has every arm
    from matplotlib.lines import Line2D
    handles.append(Line2D([], [], color="k", ls=":", lw=1))
    labels.append("dotted, same colour: spin-completed support ceiling of that arm (infinite shots)")
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8, frameon=False)
    fig.suptitle("Oracle-angle SQD, uniform shot allocation: error vs shots (mean +- sd over 5 seeds)")
    fig.tight_layout(rect=(0, 0.17, 1, 0.96))
    png = os.path.join(EXP, "oracle_fci_error_vs_shots.png")
    fig.savefig(png, dpi=150)
    txt = "\n".join(lines)
    with open(os.path.join(EXP, "results_table.md"), "w") as fh:
        fh.write(txt)
    print(txt); print("\nplot:", png)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cmd", choices=["warm", "sample", "analyze", "ceilings", "report"])
    p.add_argument("--jobs", type=int, default=10)
    p.add_argument("--frame", choices=["saddle", "stable"], default="saddle")
    args = p.parse_args()
    os.makedirs(EXP, exist_ok=True)
    globals()["cmd_" + args.cmd](args)


if __name__ == "__main__":
    main()
