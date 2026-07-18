#!/usr/bin/env python3
"""
bench_reallocation.py
=====================

Benchmark and correctness harness for the adaptive-sampling ground-state
diagonalizer (``make_pyci_diagonalizer``), comparing the from-scratch baseline
against the incremental / warm-started rewrite.

It loads the SAME function from two modules:

    --unopt   utils_sample_reallocation_unoptimized.py   (baseline)
    --opt     utils_sample_reallocation_optimized.py     (incremental + warm start)

and drives both through the determinant-bag growth pattern that
``adaptive_sample`` produces: at round ``r`` the bag is the first
``checkpoints[r]`` determinants of a fixed master bag (monotone growth).

Two things are measured, kept strictly separate:

  1. CORRECTNESS / AGREEMENT (gate).  Both versions are run at a SINGLE matched
     tolerance (default 1e-8) at every checkpoint.  We assert
       * |E_baseline - E_optimized|        is below --e-tol
       * the returned vectors are valid ground eigenpairs:
         ||A v - E v||_inf below --resid-tol  (computed independently via
         sparse_op.matvec, so it does not trust either solver)
       * eigenvector overlap |<v_base|v_opt>| ~ 1  (reported; a low overlap with
         matching energies is flagged as probable degeneracy, not a failure).
     The cold path (the block-scorer's reduced subsets S\\N_alpha and any
     reordering) is exercised separately, and we confirm that a cold call in the
     middle of the chain does not corrupt the subsequent incremental result.

  2. PERFORMANCE.  Wall time of each per-round diagonalize call, repeated
     --repeats times (fresh closures each repeat, so the optimized version
     starts cold every repeat).  Reported per round and cumulatively, with the
     end-to-end speedup.  The optimized version is timed twice:
       * matched tol (isolates the incremental-build + warm-start gain), and
       * the production tol schedule (1e-4 on non-final rounds, 1e-8 on the
         last) which is what the adaptive loop actually uses.

The baseline ``diagonalize`` takes only ``(all_sds)``; the optimized one takes
``(all_sds, tol=...)``.  The harness calls through an adapter that tries the
tol kwarg and falls back, so a single code path drives both.

This file is import-light: the heavy quantum-chemistry deps (pyci, utilcsf) are
imported lazily by the two modules themselves, exactly as on the cluster.

Example (Trillium, real FCIDUMP)
--------------------------------
    python bench_reallocation.py \
        --fcidump /scratch/$USER/qsense/n2.fcidump --nelec 14 \
        --max-bag 4000 --n-rounds 20 --repeats 3 \
        --json bench_results.json

Self-test (no pyci; validates the harness logic with a mock backend)
--------------------------------------------------------------------
    python bench_reallocation.py --self-test
"""
from __future__ import annotations

import argparse
import importlib
import importlib.util
import json
import os
import statistics
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Tuple

# repo root, so name-based imports (e.g. utils_sample_reallocation_optimized,
# utilcsf, main) still resolve now that this script lives one level down in
# benchmark_parallelizations/.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))


# ── the two implementations under comparison ─────────────────────────────────
#
# This harness compares `make_pyci_diagonalizer` from two modules:
#
#     utils_sample_reallocation_unoptimized   (baseline: rebuild + cold solve)
#     utils_sample_reallocation_optimized     (incremental build + warm start)
#
# By default they are imported BY NAME (so they must be importable -- i.e. on
# PYTHONPATH or in the current working directory, which is the normal case when
# you run this from the same folder as the modules).  Pass --unopt / --opt to
# load specific .py files from arbitrary paths instead.
#
# They are loaded in main() rather than at module top because (a) the file paths
# are CLI-configurable, and (b) --self-test installs a mock `pyci`/`utilcsf`
# into sys.modules first, and these modules import those at load time.

DEFAULT_UNOPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils_sample_reallocation_unoptimized.py")
DEFAULT_OPT = "utils_sample_reallocation_optimized"


# ── module loading ───────────────────────────────────────────────────────────

def load_module(ref: str, alias: str):
    """Import the implementation given by `ref`.

    `ref` may be either:
      * a module name  (e.g. 'utils_sample_reallocation_optimized')  -> a normal
        ``importlib.import_module`` by name, the conventional import path; or
      * a path to a .py file (ends in '.py' or contains a path separator) -> a
        from-file import under `alias` (so its @dataclass annotations resolve).
    """
    looks_like_path = ref.endswith(".py") or (os.sep in ref) or ("/" in ref)
    if not looks_like_path:
        # conventional, visible import-by-name
        return importlib.import_module(ref)

    path = os.path.abspath(ref)
    if not os.path.exists(path):
        raise FileNotFoundError(f"module not found: {path}")
    # ensure the module's own directory is importable (for its `from utilcsf ...`)
    pkg_dir = os.path.dirname(path)
    if pkg_dir and pkg_dir not in sys.path:
        sys.path.insert(0, pkg_dir)
    spec = importlib.util.spec_from_file_location(alias, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[alias] = mod          # register BEFORE exec for dataclass typing
    spec.loader.exec_module(mod)
    return mod


# ── determinant-bag generation (triplet format the diagonalizers expect) ─────
#
# A determinant is [[occ], [decimal], amp]:
#   occ      -- spin-orbital occupation vector, length 2*norb, where the
#               diagonalizer reads alpha = occ[0::2], beta = occ[1::2]
#               (see _spinorb_to_ab in the modules under test).
#   decimal  -- any value that is a 1:1 function of the determinant; used only
#               as a dict key for ordering / dedup.  We use (a_bits<<norb)|b_bits.
#   amp      -- placeholder amplitude (unused by the diagonalizer).

def _occ_to_ab(occ, norb: int) -> Tuple[int, int]:
    import numpy as np
    mask = 1 << np.arange(norb, dtype=np.uint64)
    return int(mask @ occ[0::2]), int(mask @ occ[1::2])


def _make_occ(alpha_orbs, beta_orbs, norb: int):
    import numpy as np
    occ = np.zeros(2 * norb, dtype=np.int64)
    for p in alpha_orbs:
        occ[2 * p] = 1
    for p in beta_orbs:
        occ[2 * p + 1] = 1
    return occ


def generate_bag(norb: int, nelec: int, n_target: int, seed: int = 0) -> List[Any]:
    """Deterministically generate ``n_target`` distinct determinants, biased
    toward low excitation order from the closed-shell HF reference.

    The exact chemical content is unimportant for benchmarking the solver; what
    matters is that the bag is fixed, distinct, valid (correct electron count),
    and ordered (so prefixes model the rounds).  HF first, then singles, then
    doubles, then random higher excitations to fill.
    """
    import numpy as np
    nocc = nelec // 2
    assert 0 < nocc <= norb, f"nocc={nocc} out of range for norb={norb}"
    occ_orbs = list(range(nocc))
    vir_orbs = list(range(nocc, norb))
    rng = np.random.default_rng(seed)

    bag: List[Any] = []
    seen = set()

    def add(alpha, beta):
        occ = _make_occ(sorted(alpha), sorted(beta), norb)
        a, b = _occ_to_ab(occ, norb)
        key = (int(a) << norb) | int(b)
        if key in seen:
            return False
        seen.add(key)
        bag.append([[occ], [key], np.array([1.0])])
        return True

    # 0) HF
    add(set(occ_orbs), set(occ_orbs))

    # 1) all single excitations (alpha then beta)
    if vir_orbs:
        for spin in ("a", "b"):
            for i in occ_orbs:
                for a in vir_orbs:
                    if len(bag) >= n_target:
                        return bag[:n_target]
                    al, be = set(occ_orbs), set(occ_orbs)
                    if spin == "a":
                        al.discard(i); al.add(a)
                    else:
                        be.discard(i); be.add(a)
                    add(al, be)

    # 2) all "ab" doubles (one alpha + one beta), capped by target
    if vir_orbs:
        for i in occ_orbs:
            for a in vir_orbs:
                for j in occ_orbs:
                    for b in vir_orbs:
                        if len(bag) >= n_target:
                            return bag[:n_target]
                        al, be = set(occ_orbs), set(occ_orbs)
                        al.discard(i); al.add(a)
                        be.discard(j); be.add(b)
                        add(al, be)

    # 3) random higher excitations to fill any remainder
    guard = 0
    while len(bag) < n_target and vir_orbs and guard < 200 * n_target:
        guard += 1
        order = int(rng.integers(1, min(4, nocc, len(vir_orbs)) + 1))
        al, be = set(occ_orbs), set(occ_orbs)
        for _ in range(order):
            spin = "a" if rng.random() < 0.5 else "b"
            src = al if spin == "a" else be
            occd = [o for o in src if o < nocc] or list(src)
            i = int(rng.choice(occd))
            free = [v for v in range(norb) if v not in src]
            if not free:
                break
            a = int(rng.choice(free))
            src.discard(i); src.add(a)
        add(al, be)

    return bag[:n_target]


def make_checkpoints(max_bag: int, n_rounds: int) -> List[int]:
    """Monotone increasing checkpoint sizes 1..max_bag over n_rounds, matching
    the loop's even shot split (bag grows roughly evenly each round)."""
    if n_rounds <= 1:
        return [max_bag]
    cps = [max(1, round(max_bag * (r + 1) / n_rounds)) for r in range(n_rounds)]
    # enforce strict-ish monotonicity and final == max_bag
    for i in range(1, len(cps)):
        if cps[i] <= cps[i - 1]:
            cps[i] = cps[i - 1] + 1
    cps[-1] = max_bag
    cps[0] = min(cps[0], max_bag)
    return cps


# ── tolerance schedules ──────────────────────────────────────────────────────

def matched_tol_schedule(tol: float):
    return lambda r, n: tol


def production_tol_schedule(coarse: float, fine: float):
    # 1e-4 on every round but the last, 1e-8 on the last -- mirrors the loop.
    return lambda r, n: (fine if r == n - 1 else coarse)


# ── call adapter (baseline has no tol kwarg) ─────────────────────────────────

def call_diag(diag: Callable, sds: List[Any], tol: float):
    try:
        return diag(sds, tol=tol)
    except TypeError:
        return diag(sds)


# ── independent eigenpair validation (does not trust either solver) ──────────

def build_op(pyci, fcidump_path: str, nelec: int, sds: List[Any], spinorb_to_ab):
    occs = (nelec // 2, nelec - nelec // 2)
    ham = pyci.hamiltonian(fcidump_path)
    ecore = getattr(ham, "ecore", 0.0)  # nuclear repulsion / frozen-core constant
    wfn = pyci.fullci_wfn(ham.nbasis, *occs)
    for sd in sds:
        a, b = spinorb_to_ab(sd[0][0])
        wfn.add_det([a, b])
    return pyci.sparse_op(ham, wfn), ecore


def residual_inf(op, E: float, v) -> float:
    """||A v - E v||_inf using the operator's own matvec.  Returns +inf (a
    guaranteed gate failure) if the vector length does not match the operator,
    rather than raising -- a wrong-length eigenvector is a correctness bug we
    want reported, not an exception that aborts the run."""
    import numpy as np
    v = np.asarray(v, dtype=float)
    nrow = op.shape[0] if hasattr(op, "shape") else None
    if nrow is not None and v.shape[0] != nrow:
        return float("inf")
    try:
        Av = op.matvec(v)
    except Exception:
        return float("inf")
    if np.asarray(Av).shape[0] != v.shape[0]:
        return float("inf")
    return float(np.max(np.abs(Av - E * v)))


def overlap(v1, v2) -> float:
    import numpy as np
    v1 = np.asarray(v1, dtype=float); v2 = np.asarray(v2, dtype=float)
    if v1.shape != v2.shape:
        return float("nan")
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 == 0 or n2 == 0:
        return float("nan")
    return float(abs(v1 @ v2) / (n1 * n2))


# ── correctness pass ─────────────────────────────────────────────────────────

def correctness_pass(mk_base, mk_opt, pyci, fcidump, nelec, bag, checkpoints,
                     spinorb_to_ab, *, match_tol, e_tol, resid_tol,
                     resid_at: Optional[List[int]] = None) -> Dict[str, Any]:
    """Run both versions at a single matched tolerance and compare."""
    import numpy as np

    diag_opt = mk_opt(fcidump, nelec)   # ONE closure, reused across rounds
    rows = []
    worst_dE = 0.0
    worst_resid = 0.0
    min_overlap = 1.0
    ok = True

    resid_at = set(resid_at or {checkpoints[0], checkpoints[len(checkpoints) // 2],
                                checkpoints[-1]})

    for r, size in enumerate(checkpoints):
        sub = bag[:size]
        # baseline is stateless: a fresh closure per call is fine and matches
        # how it behaved in production (rebuild every round).
        diag_base = mk_base(fcidump, nelec)
        E_b, v_b = call_diag(diag_base, sub, match_tol)
        E_o, v_o = call_diag(diag_opt,  sub, match_tol)

        dE = abs(E_b - E_o)
        ov = overlap(v_b, v_o)
        len_ok = (len(v_o) == size) and (len(v_b) == size)

        rb = ro = float("nan")
        if size in resid_at and size > 1:
            op, ecore = build_op(pyci, fcidump, nelec, sub, spinorb_to_ab)
            rb = residual_inf(op, E_b - ecore, v_b)
            ro = residual_inf(op, E_o - ecore, v_o)
            worst_resid = max(worst_resid, rb, ro)
            if rb > resid_tol or ro > resid_tol:
                ok = False

        worst_dE = max(worst_dE, dE)
        if not np.isnan(ov):
            min_overlap = min(min_overlap, ov)
        if dE > e_tol or not len_ok:
            ok = False

        rows.append(dict(round=r, size=size, E_base=E_b, E_opt=E_o, dE=dE,
                         overlap=ov, len_ok=len_ok, resid_base=rb, resid_opt=ro))

    return dict(rows=rows, ok=ok, worst_dE=worst_dE, worst_resid=worst_resid,
                min_overlap=min_overlap)


def cold_path_pass(mk_opt, mk_base, pyci, fcidump, nelec, bag, checkpoints,
                   spinorb_to_ab, *, match_tol, e_tol) -> Dict[str, Any]:
    """Exercise the optimized version's cold path (subset / reorder) mid-chain,
    then confirm the chain still extends correctly afterwards."""
    import numpy as np
    diag_opt = mk_opt(fcidump, nelec)

    # Warm the chain up to a mid checkpoint.
    mid = checkpoints[len(checkpoints) // 2]
    call_diag(diag_opt, bag[:mid], match_tol)

    results = {}

    # (a) interior-drop subset -> block-scorer style reduced subspace (cold path)
    if mid >= 4:
        reduced = bag[:mid][:2] + bag[:mid][3:]   # drop one interior det
        E_sub_opt, v_sub_opt = call_diag(diag_opt, reduced, match_tol)
        diag_base = mk_base(fcidump, nelec)
        E_sub_base, v_sub_base = call_diag(diag_base, reduced, match_tol)
        results["subset"] = dict(
            n=len(reduced), dE=abs(E_sub_opt - E_sub_base),
            len_ok=(len(v_sub_opt) == len(reduced)),
            ok=(abs(E_sub_opt - E_sub_base) <= e_tol and len(v_sub_opt) == len(reduced)),
        )

    # (b) reordering of a prefix (also cold path: not a prefix-extension)
    if mid >= 3:
        reordered = list(reversed(bag[:mid]))
        E_ro_opt, v_ro_opt = call_diag(diag_opt, reordered, match_tol)
        diag_base = mk_base(fcidump, nelec)
        E_ro_base, _ = call_diag(diag_base, reordered, match_tol)
        results["reorder"] = dict(
            n=len(reordered), dE=abs(E_ro_opt - E_ro_base),
            len_ok=(len(v_ro_opt) == len(reordered)),
            ok=(abs(E_ro_opt - E_ro_base) <= e_tol and len(v_ro_opt) == len(reordered)),
        )

    # (c) chain integrity: extend to the full bag AFTER the cold calls
    full = checkpoints[-1]
    E_after_opt, v_after_opt = call_diag(diag_opt, bag[:full], match_tol)
    diag_base = mk_base(fcidump, nelec)
    E_after_base, _ = call_diag(diag_base, bag[:full], match_tol)
    results["post_cold_extension"] = dict(
        n=full, dE=abs(E_after_opt - E_after_base),
        len_ok=(len(v_after_opt) == full),
        ok=(abs(E_after_opt - E_after_base) <= e_tol and len(v_after_opt) == full),
    )

    results["ok"] = all(v["ok"] for v in results.values() if isinstance(v, dict))
    return results


# ── timing pass ──────────────────────────────────────────────────────────────

def time_version(make_diag, fcidump, nelec, bag, checkpoints, tol_schedule,
                 repeats: int) -> Dict[str, Any]:
    """Time per-round diagonalize calls; fresh closure each repeat (the
    optimized version starts cold every repeat, as it would per job)."""
    n = len(checkpoints)
    per_round_times = [[] for _ in range(n)]
    for _rep in range(repeats):
        diag = make_diag(fcidump, nelec)      # fresh -> resets warm-start chain
        for r, size in enumerate(checkpoints):
            tol = tol_schedule(r, n)
            sub = bag[:size]
            t0 = time.perf_counter()
            call_diag(diag, sub, tol)
            per_round_times[r].append(time.perf_counter() - t0)
    med = [statistics.median(ts) for ts in per_round_times]
    return dict(checkpoints=list(checkpoints), per_round_median=med,
                cumulative=_cumsum(med), total=sum(med),
                per_round_raw=per_round_times)


def _cumsum(xs):
    out, s = [], 0.0
    for x in xs:
        s += x; out.append(s)
    return out


# ── reporting ────────────────────────────────────────────────────────────────

def print_report(meta, corr, cold, t_base, t_opt_match, t_opt_prod):
    line = "=" * 78
    print("\n" + line)
    print("  ADAPTIVE-SAMPLING DIAGONALIZER BENCHMARK")
    print(line)
    print(f"  fcidump      : {meta['fcidump']}")
    print(f"  norb / nelec : {meta['norb']} / {meta['nelec']}")
    print(f"  max bag      : {meta['max_bag']} dets over {meta['n_rounds']} rounds")
    print(f"  repeats      : {meta['repeats']}")
    print(f"  matched tol  : {meta['match_tol']:.1e}    "
          f"production tol: {meta['coarse']:.1e} (rounds 1..n-1) / "
          f"{meta['fine']:.1e} (final)")

    # ---- correctness ----
    print("\n" + "-" * 78)
    print("  CORRECTNESS / AGREEMENT  (both versions at matched tol)")
    print("-" * 78)
    print(f"  {'round':>5} {'|bag|':>7} {'E_base':>16} {'dE(base,opt)':>14} "
          f"{'overlap':>9} {'resid_opt':>11}")
    for row in corr["rows"]:
        rb = row["resid_opt"]
        rstr = f"{rb:.2e}" if rb == rb else "   --   "   # nan check
        print(f"  {row['round']:>5} {row['size']:>7} {row['E_base']:>16.9f} "
              f"{row['dE']:>14.2e} {row['overlap']:>9.6f} {rstr:>11}")
    print(f"\n  worst |dE|      = {corr['worst_dE']:.2e}   (gate: <= {meta['e_tol']:.1e})")
    print(f"  worst residual  = {corr['worst_resid']:.2e}   (gate: <= {meta['resid_tol']:.1e})")
    print(f"  min overlap     = {corr['min_overlap']:.6f}")
    print(f"  CORRECTNESS     : {'PASS' if corr['ok'] else 'FAIL'}")

    # ---- cold path ----
    print("\n" + "-" * 78)
    print("  COLD-PATH / CHAIN-INTEGRITY  (optimized version)")
    print("-" * 78)
    for name in ("subset", "reorder", "post_cold_extension"):
        if name in cold:
            c = cold[name]
            print(f"  {name:<22} n={c['n']:>6}  dE={c['dE']:.2e}  "
                  f"len_ok={c['len_ok']}  {'PASS' if c['ok'] else 'FAIL'}")
    print(f"  COLD-PATH       : {'PASS' if cold['ok'] else 'FAIL'}")

    # ---- timing ----
    print("\n" + "-" * 78)
    print("  PERFORMANCE  (median wall-time per diagonalize call, seconds)")
    print("-" * 78)
    cps = t_base["checkpoints"]
    print(f"  {'round':>5} {'|bag|':>7} {'baseline':>12} {'opt(match)':>12} "
          f"{'opt(prod)':>12} {'speedup*':>9}")
    for r, size in enumerate(cps):
        b = t_base["per_round_median"][r]
        om = t_opt_match["per_round_median"][r]
        op_ = t_opt_prod["per_round_median"][r]
        sp = (b / op_) if op_ > 0 else float("inf")
        print(f"  {r:>5} {size:>7} {b:>12.4f} {om:>12.4f} {op_:>12.4f} {sp:>8.1f}x")

    tb, tm, tp = t_base["total"], t_opt_match["total"], t_opt_prod["total"]
    print("\n  cumulative wall time:")
    print(f"    baseline (rebuild + cold solve)            : {tb:>12.3f} s")
    print(f"    optimized, matched tol (incr + warm start) : {tm:>12.3f} s  "
          f"({_safe_ratio(tb, tm):.1f}x)")
    print(f"    optimized, production tol schedule         : {tp:>12.3f} s  "
          f"({_safe_ratio(tb, tp):.1f}x)")
    print("\n  * per-round speedup column compares baseline vs opt(prod).")
    print(line + "\n")


def _safe_ratio(a, b):
    return (a / b) if b > 0 else float("inf")


# ── self-test backend (mock pyci) ────────────────────────────────────────────

def install_mock_backend():
    """Install a mock 'pyci' and stub 'utilcsf' so the harness logic can be
    validated without the compiled quantum-chemistry stack.

    The mock's cost model is deliberately ASYMMETRIC to mirror reality:
      * sparse_op(ham, wfn)         (full rebuild)   ~ O(ndet^2)   + fixed reload
      * sparse_op.update(ham, wfn)  (incremental)    ~ O(new * ndet)
      * solve cold (c0 None)        ~ many "iterations"  ~ O(ndet)
      * solve warm (c0 given)       ~ few "iterations"   ~ O(new)
    so the harness should report a clear speedup -- this validates the timing
    logic, NOT any real performance number (that comes from the cluster).
    """
    import types
    import numpy as np

    UNIT = 2e-6   # seconds per simulated work unit (keeps self-test quick)

    class _Ham:
        def __init__(self, path):
            self.nbasis = _Ham._norb
            time.sleep(50 * UNIT)         # simulate FCIDUMP reload from disk
        _norb = 8

    def hamiltonian(path):
        return _Ham(path)

    # one fixed symmetric "universe" matrix, indexed by (a,b) key
    _master: Dict[Tuple[int, int], int] = {}
    _rng = np.random.default_rng(12345)
    _H = {"mat": None}

    def _ensure(keys):
        grew = False
        for k in keys:
            if k not in _master:
                _master[k] = len(_master); grew = True
        n = len(_master)
        if _H["mat"] is None or _H["mat"].shape[0] < n or grew:
            M = _rng.standard_normal((n, n)) * 0.05
            M = (M + M.T) / 2.0
            for i in range(n):
                M[i, i] = -1.0 - 0.03 * i
            _H["mat"] = M

    class _Wfn:
        def __init__(self, nbasis, na, nb):
            self.keys: List[Tuple[int, int]] = []
            self._set = set()
        def add_det(self, ab):
            k = (int(ab[0]), int(ab[1]))
            if k in self._set:
                return -1
            self._set.add(k); self.keys.append(k)
            return len(self.keys) - 1

    def fullci_wfn(nbasis, na, nb):
        return _Wfn(nbasis, na, nb)

    class _Op:
        def __init__(self, ham, wfn):
            self._sync(wfn, full=True)
        def _sync(self, wfn, full):
            _ensure(wfn.keys)
            idx = [_master[k] for k in wfn.keys]
            n = len(idx)
            self.mat = _H["mat"][np.ix_(idx, idx)].copy()
            self._n = n
        def update(self, ham, wfn):
            old = self._n
            new = len(wfn.keys) - old
            time.sleep(max(new, 0) * self._n * UNIT)   # incremental ~ new*ndet
            self._sync(wfn, full=False)
        def get_element(self, i, j):
            return float(self.mat[i, j])
        def matvec(self, x):
            return self.mat @ np.asarray(x, dtype=float)
        def solve(self, n=1, c0=None, ncv=None, maxiter=None, tol=1e-12):
            ndet = self.mat.shape[0]
            # simulate iteration cost: cold solve = many iters, warm = few
            if c0 is None:
                iters = ndet
            else:
                # warm start: cost scales with how "wrong" the seed is (the new,
                # zero-padded tail) and loosens with tol
                tail = max(1, int(np.count_nonzero(np.asarray(c0) == 0)))
                iters = max(2, int(tail * (1.0 + 0.5 * (tol < 1e-6))))
            time.sleep(iters * UNIT)
            w, v = np.linalg.eigh(self.mat)
            order = np.argsort(w)
            es = w[order][:n]
            cs = v[:, order[:n]].T
            return es, cs

    def sparse_op(ham, wfn):
        n = len(wfn.keys)
        time.sleep(n * n * UNIT)          # full build ~ O(ndet^2)
        return _Op(ham, wfn)

    mock = types.ModuleType("pyci")
    mock.hamiltonian = hamiltonian
    mock.fullci_wfn = fullci_wfn
    mock.sparse_op = sparse_op
    mock._Ham = _Ham
    _Ham._norb = 8
    sys.modules["pyci"] = mock

    utilcsf = types.ModuleType("utilcsf")
    utilcsf.Helm_between_SDs = lambda *a, **k: 0.0
    sys.modules["utilcsf"] = utilcsf
    return mock


# ── optional: build a small FCIDUMP with PySCF for a real (non-mock) run ─────

def make_h_chain_fcidump(path: str, n_h: int, basis: str, spacing: float = 1.0):
    """Build a linear H_n chain FCIDUMP via PySCF/RHF.  Returns (norb, nelec)."""
    import pyscf
    import pyscf.tools
    atoms = "; ".join(f"H 0 0 {i * spacing:.4f}" for i in range(n_h))
    mol = pyscf.gto.M(atom=atoms, basis=basis, verbose=0)
    mf = pyscf.scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    nelec = mol.nelectron
    pyscf.tools.fcidump.from_mo(mol, path, mf.mo_coeff)
    return norb, nelec


# ── main ─────────────────────────────────────────────────────────────────────

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--unopt", default=DEFAULT_UNOPT,
                   help="baseline: module name or path to .py "
                        f"(default: {DEFAULT_UNOPT})")
    p.add_argument("--opt", default=DEFAULT_OPT,
                   help="optimized: module name or path to .py "
                        f"(default: {DEFAULT_OPT})")
    p.add_argument("--fcidump", default=None, help="FCIDUMP path (required unless --self-test or --gen-h)")
    p.add_argument("--nelec", type=int, default=None, help="number of electrons")
    p.add_argument("--norb", type=int, default=None,
                   help="number of spatial orbitals (for bag generation; "
                        "default: read from the Hamiltonian)")
    p.add_argument("--max-bag", type=int, default=2000, help="largest bag size (final round)")
    p.add_argument("--n-rounds", type=int, default=20, help="number of adaptive rounds")
    p.add_argument("--repeats", type=int, default=3, help="timing repeats (median reported)")
    p.add_argument("--seed", type=int, default=0, help="bag-generation seed")
    p.add_argument("--match-tol", type=float, default=1e-8, help="matched tol for the agreement gate")
    p.add_argument("--coarse-tol", type=float, default=1e-4, help="production coarse tol (non-final rounds)")
    p.add_argument("--fine-tol", type=float, default=1e-8, help="production fine tol (final round)")
    p.add_argument("--e-tol", type=float, default=1e-6, help="energy-agreement gate")
    p.add_argument("--resid-tol", type=float, default=1e-4, help="eigenpair residual gate")
    p.add_argument("--json", default=None, help="write full results to this JSON file")
    p.add_argument("--skip-timing", action="store_true", help="correctness only")
    p.add_argument("--self-test", action="store_true",
                   help="run with a mock pyci backend to validate the harness")
    p.add_argument("--gen-h", type=int, default=0,
                   help="build a linear H_n chain FCIDUMP via PySCF and use it")
    p.add_argument("--gen-basis", default="sto-3g", help="basis for --gen-h")
    p.add_argument("--gen-out", default="bench_hchain.fcidump", help="output path for --gen-h")
    args = p.parse_args(argv)

    if args.self_test:
        install_mock_backend()
        # mock norb is 8; pick a consistent small system
        args.fcidump = args.fcidump or "MOCK_FCIDUMP"
        args.nelec = args.nelec or 4
        args.norb = args.norb or 8
        args.max_bag = min(args.max_bag, 120)   # keep self-test fast
        args.n_rounds = min(args.n_rounds, 8)
        args.repeats = min(args.repeats, 2)

    if args.gen_h:
        norb, nelec = make_h_chain_fcidump(args.gen_out, args.gen_h, args.gen_basis)
        args.fcidump = args.gen_out
        args.norb = args.norb or norb
        args.nelec = args.nelec or nelec
        print(f"built {args.gen_out}: H_{args.gen_h}/{args.gen_basis} "
              f"-> norb={norb}, nelec={nelec}")

    if args.fcidump is None or args.nelec is None:
        p.error("need --fcidump and --nelec (or --self-test, or --gen-h N)")

    # import the two implementations of make_pyci_diagonalizer
    #   baseline  <- utils_sample_reallocation_unoptimized  (or --unopt)
    #   optimized <- utils_sample_reallocation_optimized     (or --opt)
    print(f"importing baseline  : {args.unopt}")
    base_mod = load_module(args.unopt, "u_unopt")
    print(f"importing optimized : {args.opt}")
    opt_mod = load_module(args.opt, "u_opt")
    mk_base = base_mod.make_pyci_diagonalizer
    mk_opt = opt_mod.make_pyci_diagonalizer
    spinorb_to_ab = getattr(opt_mod, "_spinorb_to_ab")

    import pyci  # whatever is installed (real on cluster, mock in self-test)

    # determine norb for bag generation
    norb = args.norb
    if norb is None:
        norb = pyci.hamiltonian(args.fcidump).nbasis
    if args.self_test:
        pyci._Ham._norb = norb

    print(f"generating bag: norb={norb}, nelec={args.nelec}, "
          f"max_bag={args.max_bag}, seed={args.seed} ...")
    bag = generate_bag(norb, args.nelec, args.max_bag, seed=args.seed)
    if len(bag) < args.max_bag:
        print(f"  note: only {len(bag)} distinct determinants available; "
              f"capping max_bag at {len(bag)}")
        args.max_bag = len(bag)
    checkpoints = make_checkpoints(args.max_bag, args.n_rounds)

    meta = dict(fcidump=args.fcidump, norb=norb, nelec=args.nelec,
                max_bag=args.max_bag, n_rounds=len(checkpoints),
                repeats=args.repeats, match_tol=args.match_tol,
                coarse=args.coarse_tol, fine=args.fine_tol,
                e_tol=args.e_tol, resid_tol=args.resid_tol,
                checkpoints=checkpoints)

    print("running correctness / agreement pass ...")
    corr = correctness_pass(
        mk_base, mk_opt, pyci, args.fcidump, args.nelec, bag, checkpoints,
        spinorb_to_ab, match_tol=args.match_tol, e_tol=args.e_tol,
        resid_tol=args.resid_tol)

    print("running cold-path / chain-integrity pass ...")
    cold = cold_path_pass(
        mk_opt, mk_base, pyci, args.fcidump, args.nelec, bag, checkpoints,
        spinorb_to_ab, match_tol=args.match_tol, e_tol=args.e_tol)

    t_base = t_opt_match = t_opt_prod = None
    if not args.skip_timing:
        print(f"timing baseline ({args.repeats} repeats) ...")
        t_base = time_version(mk_base, args.fcidump, args.nelec, bag, checkpoints,
                              matched_tol_schedule(args.match_tol), args.repeats)
        print(f"timing optimized @ matched tol ...")
        t_opt_match = time_version(mk_opt, args.fcidump, args.nelec, bag, checkpoints,
                                   matched_tol_schedule(args.match_tol), args.repeats)
        print(f"timing optimized @ production tol schedule ...")
        t_opt_prod = time_version(mk_opt, args.fcidump, args.nelec, bag, checkpoints,
                                  production_tol_schedule(args.coarse_tol, args.fine_tol),
                                  args.repeats)
        print_report(meta, corr, cold, t_base, t_opt_match, t_opt_prod)
    else:
        # correctness-only mini report
        print(f"\nCORRECTNESS: {'PASS' if corr['ok'] else 'FAIL'} "
              f"(worst dE={corr['worst_dE']:.2e}, worst resid={corr['worst_resid']:.2e})")
        print(f"COLD-PATH  : {'PASS' if cold['ok'] else 'FAIL'}")

    overall_ok = corr["ok"] and cold["ok"]

    if args.json:
        out = dict(meta=meta, correctness=corr, cold_path=cold,
                   timing=dict(baseline=t_base, opt_matched=t_opt_match,
                               opt_production=t_opt_prod),
                   overall_ok=overall_ok)
        # strip raw per-repeat times to keep the file small-ish
        for tv in (out["timing"]["baseline"], out["timing"]["opt_matched"],
                   out["timing"]["opt_production"]):
            if tv is not None:
                tv.pop("per_round_raw", None)
        with open(args.json, "w") as f:
            json.dump(out, f, indent=2, default=float)
        print(f"wrote {args.json}")

    return 0 if overall_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
