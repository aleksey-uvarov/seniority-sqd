"""Admitted labels per round (round_history: active == 1) and rebuild counts (round_summary), arm vs stored reference."""
import glob, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, ".")
from load import run_dir, GROUPS
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
HERE = os.path.dirname(os.path.abspath(__file__))
SHOTS = {"n2_10o": [10**4, 10**5, 10**6, 10**7], "fe2s2_10o": [10**3, 10**4, 10**5, 10**6, 10**7]}

def one(kind, source, family, group, rep, shots, R):
    d = run_dir(source, family, group, rep)
    fs = glob.glob(f"{d}/Results_*/round_{kind}_*_shots{shots}_*_rounds{R}_*.csv")
    assert len(fs) == 1, (kind, source, family, group, rep, shots, R, len(fs))
    return pd.read_csv(fs[0]), os.path.basename(fs[0])

def active_sets(h):
    return {int(r): frozenset(g.uid[g.active.astype(bool)]) for r, g in h.groupby("round")}

rows, reb = [], []
for arm in ["reference_rerun", "admitted_only_rebuild", "fixed_reference"]:
    for family, groups in GROUPS.items():
        for group in groups:
            for rep in ([1] if arm == "reference_rerun" else [1, 2, 3]):
                for shots in SHOTS[family]:
                    for R in [3, 5]:
                        ha, fa = one("history", arm, family, group, rep, shots, R)
                        hr, fr = one("history", "reference", family, group, rep, shots, R)
                        A, B = active_sets(ha), active_sets(hr)
                        assert set(A) == set(B) == set(range(1, R + 1))
                        same = [A[r] == B[r] for r in range(1, R + 1)]
                        jac = [len(A[r] & B[r]) / len(A[r] | B[r]) for r in range(1, R + 1)]
                        first = next((r for r in range(1, R + 1) if not same[r - 1]), 0)
                        # funded labels and shots per label equal?
                        m = ha.merge(hr, on=["round", "uid"], suffixes=("_a", "_r"))
                        shots_equal = bool((m.shots_round_total_a == m.shots_round_total_r).all())
                        sa, sr = ha.admission_support_residual_norm, hr.admission_support_residual_norm
                        rows.append(dict(arm=arm, family=family, group=group, rep=rep, shots=shots, R=R,
                                         all_rounds_same=all(same), first_diff_round=first, min_jaccard=min(jac),
                                         final_jaccard=jac[-1], n_final_arm=len(A[R]), n_final_ref=len(B[R]),
                                         only_arm=len(A[R] - B[R]), only_ref=len(B[R] - A[R]), shots_equal=shots_equal,
                                         token_arm=("donorsadm" if "_donorsadm" in fa else "donorscand" if "_donorscand" in fa else "no_donor_token")
                                                   + ("+anglerefpsi0" if "_anglerefpsi0" in fa else "+no_angleref_token"),
                                         token_ref=("donorsadm" if "_donorsadm" in fr else "donorscand" if "_donorscand" in fr else "no_donor_token")
                                                   + ("+anglerefpsi0" if "_anglerefpsi0" in fr else "+no_angleref_token")))
                        sa_, _ = one("summary", arm, family, group, rep, shots, R)
                        sr_, _ = one("summary", "reference", family, group, rep, shots, R)
                        for nm, s in [("arm", sa_), ("ref", sr_)]:
                            for _, x in s.iterrows():
                                reb.append(dict(arm=arm, which=nm, family=family, group=group, rep=rep, shots=shots, R=R, round=int(x["round"]),
                                                n_candidates=x.get("n_candidates"), n_newly=x.get("n_newly_admitted"), n_admitted=x.get("n_admitted"),
                                                n_active=x.get("n_active"), E0=x.get("E0"), cum_dets=x.get("cumulative_unique_dets"),
                                                rebuilt=x.get("rebuild_rebuilt", np.nan), direct=x.get("rebuild_direct", np.nan),
                                                donor=x.get("rebuild_donor", np.nan), discarded=x.get("rebuild_discarded", np.nan),
                                                capped=x.get("rebuild_capped", np.nan), sec=x.get("rebuild_seconds_total", np.nan),
                                                sec_angles=x.get("rebuild_seconds_angles", np.nan), cache=x.get("rebuild_cache", None),
                                                resid_dets=x.get("rebuild_residual_determinants", np.nan)))
L = pd.DataFrame(rows); Rb = pd.DataFrame(reb)
L.to_pickle(f"{HERE}/labels.pkl"); Rb.to_pickle(f"{HERE}/rebuild.pkl")
print("file-name tokens:"); print(L.groupby(["arm", "token_arm", "token_ref"]).size())
print()
print("admitted label sets equal to the reference's in EVERY round (run-cells):")
print(L.groupby(["arm", "family"]).agg(run_cells=("all_rounds_same", "size"), same=("all_rounds_same", "sum"),
                                         shots_equal=("shots_equal", "sum"), min_jaccard=("min_jaccard", "min"),
                                         min_final_jaccard=("final_jaccard", "min")))
print()
print("fixed_reference: by family/group/R: run-cells with identical admitted sets in all rounds; first round of difference; final Jaccard")
fr = L[L.arm == "fixed_reference"]
print(fr.groupby(["family", "group", "R"]).agg(n=("all_rounds_same", "size"), same=("all_rounds_same", "sum"),
      first_diff_min=("first_diff_round", lambda s: s[s > 0].min() if (s > 0).any() else 0),
      final_jaccard_min=("final_jaccard", "min"), final_jaccard_med=("final_jaccard", "median"),
      n_final_arm=("n_final_arm", "mean"), n_final_ref=("n_final_ref", "mean"), only_arm=("only_arm", "mean"), only_ref=("only_ref", "mean")).round(3))
print()
print("fixed_reference by shots (N2):")
print(fr[fr.family == "n2_10o"].groupby(["group", "shots", "R"]).agg(final_jaccard_med=("final_jaccard", "median"), n_final_arm=("n_final_arm", "mean"),
      n_final_ref=("n_final_ref", "mean"), only_arm=("only_arm", "mean"), only_ref=("only_ref", "mean")).round(3))
print()
ao = L[(L.arm == "admitted_only_rebuild") & ~L.all_rounds_same]
print("admitted_only_rebuild run-cells whose admitted sets differ from the reference in some round:", len(ao))
print(ao[["family", "group", "rep", "shots", "R", "first_diff_round", "min_jaccard", "final_jaccard", "n_final_arm", "n_final_ref", "only_arm", "only_ref", "shots_equal"]].to_string())
