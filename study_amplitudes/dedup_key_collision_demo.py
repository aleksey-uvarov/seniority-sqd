"""Demonstrate the --read_only --enrich_samples determinant-key collision (ledger O-1).

main.read_sds_from_file stamps each determinant with  _sd_to_decimal = (alpha_str << norb) | beta_str
utilcsf.check_and_enrich_ucsf stamps the partners it creates with int(binary string of the INTERLEAVED
occupation vector).  main.py then deduplicates the union on that stamp (sd[1][0]), so two
DIFFERENT determinants that share a stamp are treated as one and the second is thrown away.

    python study_amplitudes/dedup_key_collision_demo.py [sample_file]
"""
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)
import main as M          # noqa: E402
import utilcsf as U       # noqa: E402

show = lambda sd: "".join(str(int(x)) for x in sd)          # interleaved: a0 b0 a1 b1 ...


def toy():
    print("=== toy: 2 spatial orbitals, occupation vector = [a0, b0, a1, b1] ===")
    X = np.array([1., 0., 0., 1.])     # alpha in orbital 0, beta in orbital 1
    Y = np.array([0., 1., 1., 0.])     # beta in orbital 0, alpha in orbital 1  (X's spin-flip partner)
    kx = M._sd_to_decimal(X)           # what read_sds_from_file stamps on X
    ky = int("".join(str(int(v)) for v in Y), 2)   # what check_and_enrich_ucsf stamps on Y
    print(f"X = {show(X)}  read from file      -> key (alpha<<2)|beta      = {kx}")
    print(f"Y = {show(Y)}  made by enrichment  -> key int('{show(Y)}', 2)   = {ky}")
    sd = [[X], [kx], np.array([1.0])]
    enriched = U.check_and_enrich_ucsf(sd)                       # [X, Y]
    print("check_and_enrich_ucsf(X) returns:", [show(e[0][0]) for e in enriched],
          " keys:", [e[1][0] for e in enriched])
    seen = {}
    for e in enriched:
        seen.setdefault(e[1][0], e)
    kept = [show(e[0][0]) for e in seen.values()]
    print("main.py dedup on sd[1][0] keeps:", kept,
          "-> the partner Y is dropped, although Y != X and Y was never in the file\n" if len(kept) < 2
          else "-> both kept (fixed)\n")


def real(path):
    print(f"=== real data: {os.path.relpath(path, ROOT)} ===")
    sds = M.read_sds_from_file(path)
    read_dets = {M.spinorb_to_ab_bitstrings(sd[0][0]) for sd in sds}
    kept, lost = {}, []
    for sd in sds:
        for e in U.check_and_enrich_ucsf(sd):
            k = e[1][0]
            if k in kept:
                if M.spinorb_to_ab_bitstrings(kept[k][0][0]) != M.spinorb_to_ab_bitstrings(e[0][0]):
                    lost.append((kept[k], e))              # a DIFFERENT determinant, discarded
            else:
                kept[k] = e
    all_dets = {M.spinorb_to_ab_bitstrings(e[0][0]) for sd in sds for e in U.check_and_enrich_ucsf(sd)}
    kept_dets = {M.spinorb_to_ab_bitstrings(e[0][0]) for e in kept.values()}
    print(f"{len(sds)} determinants in the file; {len(all_dets)} distinct after spin-completion")
    print(f"main.py's dedup keeps {len(kept_dets)} distinct determinants "
          f"-> {len(all_dets) - len(kept_dets)} distinct determinants silently dropped "
          f"({100 * (len(all_dets) - len(kept_dets)) / len(all_dets):.2f}%)")
    print(f"(and it keeps {len(kept)} keyed entries, so ~{len(kept) - len(kept_dets)} duplicates of determinants "
          f"it did keep; PyCI's add_det collapses those, which is why the printed dimension is inflated)")
    if lost:
        (a, b) = lost[0]
        print("\nfirst collision:")
        print(f"  kept     {show(a[0][0])}  key {a[1][0]}  (in the file: {M.spinorb_to_ab_bitstrings(a[0][0]) in read_dets})")
        print(f"  dropped  {show(b[0][0])}  key {b[1][0]}  (in the file: {M.spinorb_to_ab_bitstrings(b[0][0]) in read_dets})")


if __name__ == "__main__":
    toy()
    real(sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        ROOT, "experiments/N2_sweep/oracle_fci_angles/samples/n2_2_50/A/shots100000_seed11.txt"))
