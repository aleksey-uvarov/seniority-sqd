"""Check that the stored SQD arms A and F are reproduced, UCSF for UCSF, by the current code.

Arm A (raw self-row c2 in psi_ref's direct rows, capped donor seeding) and arm F (--theta_ref_hf) were run
before --theta_selfref_rule existed.  Their samples are reused by the self-reference-rule study only if the
current code, asked for the same thing, produces the SAME UCSF coefficients/determinants:
  A_now = --theta_ref_seniority 0 --theta_selfref_rule raw --theta_selfref_rule_seed_only_old   vs the old A entry
  F_now = --theta_ref_hf (new key, self-row clip field)                                          vs the old F entry
Run the driver's `warm --arms A,F` first (it builds the *_now entries next to the old ones), per frame:

    python study_amplitudes/validate_selfref_reproduction.py [--frame saddle|stable]
"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import oracle_fci_experiment as X  # noqa: E402  (reads --frame from argv)
import csf_ucsf_cache as C  # noqa: E402


def entries(geom):
    """{'A_old', 'A_now', 'F_old', 'F_now'} -> cache dir name, from the key fields."""
    fp = C.file_fingerprint(X.FCIDUMP[geom])
    out = {}
    for d in sorted(glob.glob(os.path.join(X.CACHE, "ucsf__*"))):
        kf = json.load(open(os.path.join(d, "manifest.json")))["key_fields"]
        if kf.get("molecule_fingerprint") != fp or kf.get("pair_amplitude_source") != "en-csf" \
                or "oracle_fci_angles" in kf:
            continue
        new = "en_csf_selfrow_clip" in kf or "theta_selfref_rule" in kf
        if kf.get("theta_ref_seniority") == 0 and kf.get("theta_selfref_rule") == "raw" \
                and kf.get("theta_selfref_seed_rule") == "cap":
            out["A_now"] = d
        elif kf.get("theta_ref_seniority") == 0 and not new:
            out["A_old"] = d
        elif kf.get("theta_ref_seniority") == "hf":
            out["F_now" if new else "F_old"] = d
    return out


def same(a, b):
    ca, cb = np.load(os.path.join(a, "coeffs.npy")), np.load(os.path.join(b, "coeffs.npy"))
    da, db = np.load(os.path.join(a, "dets.npy")), np.load(os.path.join(b, "dets.npy"))
    oa = json.load(open(os.path.join(a, "manifest.json")))["offsets"]
    ob = json.load(open(os.path.join(b, "manifest.json")))["offsets"]
    if ca.shape != cb.shape or da.shape != db.shape or oa != ob:
        return "DIFFERENT SHAPE/OFFSETS"
    n_bad = sum(np.abs(ca[oa[k]:oa[k + 1]] - cb[oa[k]:oa[k + 1]]).max() > 1e-12 for k in range(len(oa) - 1))
    return (f"identical ({len(oa) - 1} UCSFs, {len(ca)} determinant entries, max|dcoef| = "
            f"{np.abs(ca - cb).max():.1e}, dets equal = {bool((da == db).all())})" if n_bad == 0
            else f"{n_bad} UCSFs DIFFER, max|dcoef| = {np.abs(ca - cb).max():.3e}")


if __name__ == "__main__":
    for g in X.GEOMS:
        e = entries(g)
        for old, now in (("A_old", "A_now"), ("F_old", "F_now")):
            if old in e and now in e:
                print(f"[{X.FRAME}/{g}] {old} vs {now}: {same(e[old], e[now])}")
            else:
                print(f"[{X.FRAME}/{g}] {old} vs {now}: entry missing ({sorted(e)})")
