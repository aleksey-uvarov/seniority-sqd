"""Build the UCSF cache entries of the current en-csf angle rule (every angle capped at pi/4 after the donor mean, bug ledger
O-31, 2026-10-20) from older en-csf entries that kept their pair selection (pair_selection.pkl), so the pair selection (hours
per 14-orbital entry) is not recomputed.

For each entry of --cache_dir built before the rule (key field en_csf_selfrow_clip) that holds a pair_selection.pkl and whose
molecule fingerprint is one of the --fcidump files, the new key is csf_ucsf_cache.ucsf_cache_key of the old entry's fields
(same prefix, new hash). The script recomputes the fixed reference's angles on the kept pair selection
(main.UCSFs_from_pair_amplitudes(pair_selection=...)), checks that the UCSFs have the old entry's supports, and saves the new
entry with its theta summary and the pair selection (a hard link where the filesystem allows it), both inside the entry's
temporary directory, so the new entry appears complete or not at all (csf_ucsf_cache.save_entries). An existing new entry
is skipped; the old entry is left as it is. Old en-csf entries without a pair selection are listed and skipped.

usage (repo root): python experiments/rebuild_en_csf_ucsf_cache_entries_capped_at_quarter_pi.py --cache_dir DIR
                   --fcidump FCIDUMP [--fcidump FCIDUMP ...] [--nparal N] [--dry_run]
"""
import argparse
import glob
import json
import os
import shutil
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

# the CSF-level fields (csf_ucsf_cache.csf_cache_key) a UCSF key extends
CSF_KEY_FIELDS = ("cache_version", "molecule_fingerprint", "nelec", "n_spatialmo", "lowest_mo_csf", "highest_mo_csf",
                  "seniority_spec", "l_pair_ex", "l_single_spin_coupling")


def new_key_of_old_entry(entry_dir, fields):
    """(new key, new fields) for an old en-csf entry: csf_ucsf_cache.ucsf_cache_key of its recorded fields."""
    import csf_ucsf_cache as cache
    # the entry name is ucsf__<mol_stem>__csf<a>-<b>__... (csf_ucsf_cache.ucsf_cache_key); the stem may hold "__" itself
    name = os.path.basename(entry_dir)
    mol_stem = name[len("ucsf__"):name.index(f"__csf{fields['lowest_mo_csf']}-{fields['highest_mo_csf']}__")]
    key, new_fields = cache.ucsf_cache_key(
        csf_fields={**{k: fields[k] for k in CSF_KEY_FIELDS}, "kind": "csf"}, orbene_source=fields["orbene_source"],
        mo_energy_fingerprint=fields["mo_energy_fingerprint"], lowest_mo_ucsf=fields["lowest_mo_ucsf"],
        highest_mo_ucsf=fields["highest_mo_ucsf"], mp2_ampld_thrsh=fields["mp2_ampld_thrsh"], avo=fields["avo"],
        mol_stem=mol_stem, pair_amplitude_source=fields["pair_amplitude_source"],
        theta_ref_seniority=fields["theta_ref_seniority"], supplement_en_by_mp2=fields["supplement_en_by_mp2"],
        csf_span_weight_threshold=fields.get("csf_span_weight_threshold"))
    # the reconstruction is exact: the new fields are the old ones with the cap field swapped
    expected = {k: v for k, v in fields.items() if k != "en_csf_selfrow_clip"}
    if {k: v for k, v in new_fields.items() if k != "en_csf_angle_cap"} != expected:
        raise RuntimeError(f"{entry_dir}: its fields do not reconstruct through ucsf_cache_key")
    return key, new_fields


def rebuild_entry(cache_dir, entry_dir, fields, fcidump, nparal):
    import main
    import csf_ucsf_cache as cache
    import per_csf_thetas
    from psi0_referenced_angles import PAIR_SELECTION_FILE, read_pickle

    new_key, new_fields = new_key_of_old_entry(entry_dir, fields)
    if os.path.isdir(os.path.join(cache_dir, new_key)):
        print(f"[skip] {new_key} exists")
        return new_key
    pair_selection = read_pickle(os.path.join(entry_dir, PAIR_SELECTION_FILE))
    old = cache.load_entries(cache_dir, os.path.basename(entry_dir))
    if pair_selection is None or old is None:
        raise RuntimeError(f"{entry_dir}: unreadable pair selection or entry")
    old_ucsfs = old[0]
    # en-csf never reads the orbital energies, so no sidecar is needed (diag_h1)
    _, Enuc, obt, tbt, _orbene, nelec, obt_spatial = main.load_molecular_data(fcidump, orbene_source="diag_h1")
    lo, hi = fields["lowest_mo_csf"], fields["highest_mo_csf"]
    theta_ref = fields["theta_ref_seniority"]
    psi_ref, psi_ref_info = main.en_csf_reference_state(theta_ref == "hf", None if theta_ref == "hf" else int(theta_ref),
                                                        obt_spatial.shape[0], nelec, lo, hi, Enuc, obt, tbt, nparal)
    ucsfs, theta_summary = main.UCSFs_from_pair_amplitudes(
        pair_selection["list_CSF"], None, lo, hi, Enuc, obt, tbt, None, fields["mp2_ampld_thrsh"], nparal,
        pair_amplitude_source="en-csf", return_theta_summary=True, psi_ref=psi_ref, psi_ref_info=psi_ref_info,
        n_spatialmo=obt_spatial.shape[0], nelec=nelec, supplement_en_by_mp2=fields["supplement_en_by_mp2"],
        pair_selection=pair_selection)
    if [[int(d) for d in u[1]] for u in ucsfs] != [[int(d) for d in u[1]] for u in old_ucsfs]:
        raise RuntimeError(f"{entry_dir}: the rebuilt UCSFs do not have the old entry's supports")
    per_csf_thetas.print_theta_summary(theta_summary, source="computed", stream=sys.stdout)
    source = os.path.join(entry_dir, PAIR_SELECTION_FILE)

    def link_pair_selection(directory):
        target = os.path.join(directory, PAIR_SELECTION_FILE)
        try:
            os.link(source, target)
        except OSError:
            shutil.copy2(source, target)

    cache.save_entries(cache_dir, new_key, new_fields, ucsfs, theta_summary=theta_summary,
                       write_extra_files=link_pair_selection)
    # save_entries does nothing when another process (a warm-up) published the same key meanwhile; either way it is there
    print(f"[built] {new_key} from {os.path.basename(entry_dir)} (or published meanwhile by another process)")
    return new_key


def main_cli():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache_dir", required=True)
    parser.add_argument("--fcidump", action="append", required=True, help="an FCIDUMP whose entries to rebuild (repeatable)")
    parser.add_argument("--nparal", type=int, default=1, help="workers for the angles (bug ledger O-19: keep it below 15)")
    parser.add_argument("--dry_run", action="store_true", help="list the old entries and their new keys, build nothing")
    args = parser.parse_args()

    import csf_ucsf_cache as cache
    from psi0_referenced_angles import PAIR_SELECTION_FILE
    fcidump_of_fingerprint = {cache.file_fingerprint(path): path for path in args.fcidump}
    failures = []
    for entry_dir in sorted(glob.glob(os.path.join(args.cache_dir, "ucsf__*"))):
        manifest = os.path.join(entry_dir, "manifest.json")
        if not os.path.isfile(manifest):
            continue
        with open(manifest) as f:
            fields = json.load(f)["key_fields"]
        if fields.get("pair_amplitude_source") != "en-csf" or "en_csf_selfrow_clip" not in fields:
            continue
        if not os.path.isfile(os.path.join(entry_dir, PAIR_SELECTION_FILE)):
            print(f"[skip] {os.path.basename(entry_dir)}: no {PAIR_SELECTION_FILE} (the warm-up builds the new entry from scratch)")
            continue
        fcidump = fcidump_of_fingerprint.get(fields["molecule_fingerprint"])
        if fcidump is None:
            print(f"[skip] {os.path.basename(entry_dir)}: none of the --fcidump files")
            continue
        try:
            if args.dry_run:
                print(f"{os.path.basename(entry_dir)} -> {new_key_of_old_entry(entry_dir, fields)[0]}")
            else:
                rebuild_entry(args.cache_dir, entry_dir, fields, fcidump, args.nparal)
        except (KeyError, RuntimeError, ValueError) as error:      # one bad entry does not stop the others
            print(f"[failed] {os.path.basename(entry_dir)}: {error!r}")
            failures.append(entry_dir)
    if failures:
        sys.exit(f"{len(failures)} entr{'y' if len(failures) == 1 else 'ies'} not rebuilt")


if __name__ == "__main__":
    main_cli()
