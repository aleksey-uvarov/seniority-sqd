"""Replay the sampling pass of one capped psi_0-angle run (1e7 shots) and capture, at every admission round, the rebuild's
inputs (uids, bag, E_0, psi_0), its summary and the admission scores. Stops after the last admission round.

The doc's § 7.1 numbers came from replaying the pre-O-28 runs (no spin targeting, whole-sector donors) with the code of
2026-10-20 morning. psi_0 angles now require spin targeting, so by default this replays the spin-targeted method instead
(--enforce_spin_symmetry with between-round spin completion, candidate donors); extra main.py flags after the output path
replace that default.

usage: capture_rounds.py <geometry 1.10|1.50|2.50> <seed> <out.pkl> [main.py flags ...]
"""
import os
import pickle
import runpy
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # experiments/<this folder>/<script>
D = f"{REPO}/experiments/N2_14o_sweep_psi0_referenced_angles"


class Done(Exception):
    pass


def main():
    geometry, seed, out = sys.argv[1], sys.argv[2], sys.argv[3]
    extra = sys.argv[4:] or ["--enforce_spin_symmetry", "--enrich_between_rounds", "--en_csf_angle_donor_source",
                             "round_candidates"]
    sys.path.insert(0, REPO)
    os.chdir(REPO)
    import psi0_referenced_angles as P
    import utils_sample_reallocation_optimized as U

    rounds = []
    original_call = P.Psi0ReferencedUcsfBuilder.__call__
    original_score = U._score_admission_candidates

    def call(self, uids, bag, E0, psi0):
        result = original_call(self, uids, bag, E0, psi0)
        rounds.append(dict(uids=list(uids), bag_occupations=np.array([sd[0][0] for sd in bag], dtype=np.int8),
                           E0=float(E0), psi0=np.array(psi0, dtype=float), summary=result[2],
                           builder={k: v for k, v in self.__dict__.items() if k not in ("pair_selection", "index_of_uid")}))
        return result

    def score(scored, state_by_uid, bag, E0, psi0, args, energies):
        result = original_score(scored, state_by_uid, bag, E0, psi0, args, energies)
        if not rounds or "scores" in rounds[-1]:      # no rebuild captured since the last scoring: not a captured round
            return result
        rounds[-1]["scores"] = result
        with open(out, "wb") as f:
            pickle.dump(rounds, f)
        print(f"\n[capture] round {len(rounds) + 1} captured: {len(scored)} candidates", flush=True)
        if len(rounds) == 2:
            raise Done
        return result

    P.Psi0ReferencedUcsfBuilder.__call__ = call
    U._score_admission_candidates = score

    tag = geometry.replace(".", "_")
    sys.argv = ["main.py",
                f"{REPO}/hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/n2_{tag}_ccpvdz_14o10e_FCIDUMP",
                "0", "13", "0", "13", "--mp2_ampld_thrsh", "0.0", "--shots", "10000000", "--max_seniority", "8", "--nparal", "1",
                "--orbene_source", "sidecar", "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0",
                "--eigensolver_tol", "1e-08", "--csf_span_weight_threshold", "1e-12", "--cache_dir", f"{D}/ucsf_cache",
                "--seed", seed, "--enrich_samples", "--export_allocation", "--export_round_history", "--adaptive_sampling",
                "--per_state_seeding", "--adaptive_sampling_scorer", "en", "--exploration", "0.0", "--adaptation", "1.0",
                "--adaptive_n_rounds", "3", "--no_explicit_access_to_qsense_amplitudes", "--gradual_sector_growth",
                "--initial_sectors", "0", "--sector_step", "8", "--sector_admission_scorer", "support_residual_norm",
                "--sector_admission_threshold", "1e-06", "--en_csf_angle_reference", "previous_round_psi0",
                "--sample_only", "--sample_output", out + ".sds.txt", "--output_dir", os.path.dirname(out)] + extra
    try:
        runpy.run_path(f"{REPO}/main.py", run_name="__main__")
    except Done:
        print("[capture] done", flush=True)


if __name__ == "__main__":
    main()
