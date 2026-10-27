"""Check the scratch UCJ-SQD runs of run_ucj_1e8_in_scratch.py, then append their 1e8 rows to the record (owner, 2026-10-26).

    python experiments/manuscript_datapoints_queue_2026-10-26/stitch_ucj_1e8.py <scratch folder> check
    python experiments/manuscript_datapoints_queue_2026-10-26/stitch_ucj_1e8.py <scratch folder> stitch

check: (1) replicate 1 rerun at 1e7 against the record, reps 1-3 at every geometry: the same determinant counts and the energy within the
solver tolerance (1e-8 Ha); (2) the 1e8 runs: every geometry and replicate, reps 1-3, status success, the record's seed.
stitch (only after a check whose 1e8 runs all passed and whose rerun has the record's determinant counts; owner, 2026-10-26: at 2.50 A the
rerun's energies are up to 4.5e-8 Ha below the record's, which is the R-52 solver change, accepted and recorded): for every geometry and replicate, the record's results CSV is copied to backup_before_stitch/, the
scratch CSV's rows are appended to it (same header, the record's rows byte for byte unchanged), the scratch outputs are copied to
ucj_scratch_outputs/, and RECORD/stitched_1e8_2026-10-26.json lists what was appended from which call. The record's sweep_manifest.jsonl is
left as it is (a changed command there would make a later sweep archive the folder). A file already holding 1e8 rows is left alone.
"""
import csv
import io
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RECORD = REPO / "experiments/N2_14o_sweep_sector_growth/n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none"
GEOMETRIES, REPLICATES, REPS = ("1.10", "1.50", "2.50"), range(1, 6), {"1", "2", "3"}
E8, E7, TOL_HA = "100000000", "10000000", 1e-8


def results_csv(folder):
    [path] = folder.glob("Results_*/standard_sqd_results_*.csv")
    return path


def rows(path):
    return list(csv.DictReader(io.StringIO(path.read_text())))


def check(scratch):
    """(passed, the 1e8 runs and determinant counts passed, the energy shifts of the rerun against the record)."""
    ok = runs_and_dets = True
    shifts = []
    print("(1) replicate 1 at 1e7, rerun on current code, against the record")
    for g in GEOMETRIES:
        record = {r["reps"]: r for r in rows(results_csv(RECORD / g / "replicate_1")) if r["shots"] == E7}
        rerun = {r["reps"]: r for r in rows(results_csv(scratch / "reproduction_1e7" / g / "replicate_1"))}
        for reps in sorted(REPS):
            old, new = record[reps], rerun[reps]
            dets = (old["SDs_pre_split"] == new["SDs_pre_split"] and old["SDs_final"] == new["SDs_final"] and old["seed"] == new["seed"]
                    and new["status"] == "success")
            same = dets and abs(float(old["E"]) - float(new["E"])) <= TOL_HA
            ok &= same
            runs_and_dets &= dets
            shifts.append({"geometry": g, "replicate": 1, "shots": int(E7), "reps": int(reps), "E_record": float(old["E"]),
                           "E_rerun": float(new["E"]), "shift_Ha": float(new["E"]) - float(old["E"]), "determinants": int(new["SDs_final"])})
            print(f"  {g} reps {reps}: {'same' if same else 'DIFFERENT'}  E record {old['E']}  rerun {new['E']}  "
                  f"dE {float(new['E']) - float(old['E']):+.2e} Ha  dets {old['SDs_final']} / {new['SDs_final']}")
    print("(2) the 1e8 runs")
    for g in GEOMETRIES:
        for r in REPLICATES:
            folder = scratch / "shots_1e8" / g / f"replicate_{r}"
            found = rows(results_csv(folder)) if any(folder.glob("Results_*/standard_sqd_results_*.csv")) else []
            seed = rows(results_csv(RECORD / g / f"replicate_{r}"))[0]["seed"]
            good = ({x["reps"] for x in found} == REPS and len(found) == 3 and all(x["shots"] == E8 and x["status"] == "success"
                                                                                  and x["seed"] == seed for x in found))
            ok &= good
            runs_and_dets &= good
            print(f"  {g} replicate {r}: {'ok' if good else 'MISSING OR FAILED'}  "
                  + "  ".join(f"reps {x['reps']}: E {x['E']}, {x['SDs_final']} dets, {float(x['execution_time']):.0f} s" for x in found))
    print("check passed" if ok else "check FAILED: do not stitch" if not runs_and_dets else
          "check: 1e8 runs and determinant counts pass; energies differ beyond 1e-8 Ha (see above)")
    return ok, runs_and_dets, shifts


def stitch(scratch):
    _, runs_and_dets, shifts = check(scratch)
    if not runs_and_dets:
        sys.exit(1)
    calls = [json.loads(line) for line in (HERE / "logs" / "ucj" / "ucj_calls.jsonl").read_text().splitlines()]
    appended = []
    for g in GEOMETRIES:
        for r in REPLICATES:
            target = results_csv(RECORD / g / f"replicate_{r}")
            source = results_csv(scratch / "shots_1e8" / g / f"replicate_{r}")
            old, new = target.read_text(), source.read_text()
            if any(x["shots"] == E8 for x in rows(target)):
                print(f"  {g} replicate {r}: already holds 1e8 rows, left alone")
                continue
            old_header, new_header = old.split("\n", 1)[0], new.split("\n", 1)[0]
            assert old_header == new_header, f"{target}: header differs from the scratch CSV's"
            backup = HERE / "backup_before_stitch" / target.relative_to(RECORD)
            backup.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(target, backup)
            body = new.split("\n", 1)[1]
            stitched = old + ("" if old.endswith("\n") else "\n") + body
            target.write_text(stitched)
            assert target.read_text().startswith(old) and len(rows(target)) == len(rows(backup)) + len(rows(source))
            [call] = [c for c in calls if c["kind"] == "shots_1e8" and c["geometry"] == g and c["replicate"] == r and c["exit_code"] == 0]
            appended.append({"file": str(target.relative_to(REPO)), "rows_before": len(rows(backup)), "rows_appended": len(rows(source)),
                             "backup": str(backup.relative_to(REPO)), "call": call})
            print(f"  {g} replicate {r}: appended {len(rows(source))} rows")
    shutil.copytree(scratch, HERE / "ucj_scratch_outputs", dirs_exist_ok=True)
    note = RECORD / "stitched_1e8_2026-10-26.json"
    previous = json.loads(note.read_text()) if note.exists() else {"stitches": []}
    previous["stitches"].append({
        "what": "UCJ-SQD at 1e8 shots, reps 1-3, every geometry and replicate, appended to this record's results CSVs (owner, 2026-10-26)",
        "how": "each replicate's recorded command (sweep_manifest.jsonl) rerun with only --shots and --output_dir changed, then appended; "
               "the sweep manifest is unchanged. Scripts: experiments/manuscript_datapoints_queue_2026-10-26/",
        "reproduction_check": ("replicate 1 at 1e7, reps 1-3, rerun on the stitching code: the record's determinant counts everywhere; energies "
                               "within 1e-8 Ha at 1.10 and 1.50 A, up to 4.5e-8 Ha lower at 2.50 A (the R-52 split-spin solve, lowest of 8 "
                               "roots, where the record's one-root solve stopped marginally above the lowest root; neither constrains the "
                               "spin). Owner, 2026-10-26: stitch with the current solver. logs/stitch_check.txt"),
        "reproduction_shifts": shifts,
        "stitched_at": datetime.now(timezone.utc).isoformat(),
        "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
        "code_diff": "experiments/manuscript_datapoints_queue_2026-10-26/logs/code_diff_at_launch.patch",
        "appended": appended})
    note.write_text(json.dumps(previous, indent=2) + "\n")
    print(f"stitched {len(appended)} files; provenance in {note.relative_to(REPO)}")


if __name__ == "__main__":
    folder, action = Path(sys.argv[1]).resolve(), sys.argv[2]
    {"check": check, "stitch": stitch}[action](folder)
