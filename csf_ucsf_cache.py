"""On-disk, content-addressed cache for CSF/UCSF generation results.

Both `list_CSF` (from `CSFs()`/`generate_CASCI_space`) and the final UCSF
list (from `UCSFs_from_pair_amplitudes()`/`ucsfs_from_avo()`) share the same per-entry
shape: a list of `[dets, decimals, coeffs]` triplets, where `dets` is a list
of 1-D float occupation vectors (all the same length), `decimals` is a list
of plain Python ints (`get_on_idx`'s output — unbounded precision, so it is
never forced into a fixed-width numpy int array), and `coeffs` is a 1-D
float array.

Each cache entry is stored as plain `.npy` arrays plus a small JSON
manifest — never pickle — so a cache directory can be inspected or copied
with nothing but `numpy`/`json`, and never executes arbitrary code on load.

    <cache_dir>/<prefix>__<hash8>/
        manifest.json   # version, key fields (for auditing), n_entries,
                         # norb2, offsets, decimals, and (CSF-level only)
                         # somo_dmo
        dets.npy         # float64, shape (total_dets, norb2)
        coeffs.npy       # float64, shape (total_dets,)
    <cache_dir>/.locks/<key>.lock   # CacheEntryLock: one process builds an entry, the others wait

Every get-or-build site main.py reaches (the CSF and UCSF entries, the CSF-span weights, the psi_0 rebuilds) loads first and,
on a miss, takes the entry's lock and loads again before it builds (lock_then_load): no entry is built twice at once.
"""

import fcntl
import hashlib
import json
import os
import shutil
import sys
import tempfile
import time
import warnings
from typing import Any, Callable, Dict, List, Optional, Sequence, TextIO, Tuple, TypeVar, Union

import numpy as np

from en_csf_angle_options import DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE, EN_CSF_ANGLE_CAP

# 2: UCSF pair order made deterministic (select_ia_pairs_parallel.lowest_eigenpair /
#    order_by_improvement); version-1 entries hold one random draw of that order.
CACHE_VERSION = 2
# the UCSF key's en_csf_angle_donors of sector admission's seed: the donors are the seed states' own rows
# (per_csf_thetas.SEED_STATES_AS_DONORS, the theta summary's "donors")
SEED_STATES_AS_DONORS = "seed_states"
# the entry locks' folder in a cache directory (a dot folder: the globs of entries skip it)
LOCKS_FOLDER = ".locks"
# the key of the entry lock this process holds: never two at once, so no deadlock
_HELD_ENTRY_LOCK: Optional[str] = None
LoadResult = TypeVar("LoadResult")


class CacheEntryLock:
    """An exclusive lock on one cache entry: fcntl.flock on <cache_dir>/.locks/<key>.lock, taken after a miss and held through
    the build and the save, so one process builds the entry and the others wait for it, then load it.

    The kernel releases flock when the holder's process ends (an uncaught exception included); ``with`` releases it on an
    exception too. A lock file that cannot be made (a read-only cache) leaves the build unlocked, as it was before the lock."""

    def __init__(self, cache_dir: str, key: str) -> None:
        self.key = key
        self.path = os.path.join(cache_dir, LOCKS_FOLDER, f"{key}.lock")
        self.handle: Optional[TextIO] = None
        self.waited_seconds = 0.0

    def acquire(self) -> "CacheEntryLock":
        """Takes the lock, waiting while another process holds it; RuntimeError if this process holds another entry's lock."""
        global _HELD_ENTRY_LOCK
        if _HELD_ENTRY_LOCK is not None:
            raise RuntimeError(f"the cache entry lock of {self.key} asked for while {_HELD_ENTRY_LOCK}'s is held: one lock at a "
                               "time, so that no two processes can wait for each other")
        try:
            os.makedirs(os.path.dirname(self.path), exist_ok=True)
            handle = open(self.path, "a")
        except OSError as error:
            print(f"[CACHE] no lock for {self.key} ({error!r}); building without it", file=sys.stderr, flush=True)
            return self
        try:
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:      # another process holds it: wait until it is released
                start = time.perf_counter()
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
                self.waited_seconds = time.perf_counter() - start
        except BaseException:
            handle.close()
            raise
        self.handle, _HELD_ENTRY_LOCK = handle, self.key
        return self

    def report_wait(self, found: bool) -> None:
        """One stderr line when this process waited for the lock: whether the entry was built meanwhile."""
        if self.waited_seconds > 0:
            outcome = "built by another process" if found else "not built by the other process; building it here"
            print(f"[CACHE] waited {self.waited_seconds:.1f} s for {self.key}, {outcome}", file=sys.stderr, flush=True)

    def release(self) -> None:
        """Releases the lock (LOCK_UN, so no inherited descriptor keeps it); a lock not held is left alone."""
        global _HELD_ENTRY_LOCK
        if self.handle is None:
            return
        try:
            fcntl.flock(self.handle.fileno(), fcntl.LOCK_UN)
        finally:
            self.handle.close()
            self.handle, _HELD_ENTRY_LOCK = None, None

    def __enter__(self) -> "CacheEntryLock":
        return self.acquire()

    def __exit__(self, *exception: Any) -> None:
        self.release()


def lock_then_load(cache_dir: str, key: str, load: Callable[[], LoadResult],
                   found: Callable[[LoadResult], bool] = lambda result: result is not None
                   ) -> Tuple[Optional[CacheEntryLock], LoadResult]:
    """After a miss: the entry's lock, then ``load()`` again, since another process may have built the entry meanwhile.
    Found: the lock is released and (None, the entry). Still a miss: (the held lock, the miss); the caller builds and saves
    the entry, then releases the lock."""
    lock = CacheEntryLock(cache_dir, key).acquire()
    try:
        result = load()
    except BaseException:
        lock.release()
        raise
    lock.report_wait(found(result))
    if found(result):
        lock.release()
        return None, result
    return lock, result


def file_fingerprint(path: str) -> str:
    """sha256 hex digest of a file's bytes.

    Used instead of path/mtime so an in-place edit of a FCIDUMP or sidecar
    .npy (same path, new content) correctly invalidates the cache.
    """
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _key_digest(prefix: str, fields: Dict[str, Any]) -> str:
    canonical = json.dumps(fields, sort_keys=True, default=str)
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:8]
    return f"{prefix}__{digest}"


def csf_cache_key(
    molecule_fingerprint: str,
    nelec: int,
    n_spatialmo: int,
    lowest_mo_csf: int,
    highest_mo_csf: int,
    seniorities: Optional[Sequence[int]],
    max_seniority: int,
    mol_stem: str = "mol",
    seed_reference: Optional[str] = None,
) -> Tuple[str, Dict[str, Any]]:
    """Cache key for `CSFs()` output. Mirrors `CSFs()`'s `target_seniorities`
    logic (`main.py`): explicit `seniorities` overrides the contiguous
    `0..max_seniority` range when given. ``seed_reference`` (main.py
    --seed_reference_determinant, over every orbital): the seed is that one
    determinant, not the sector's CSF; a field only when given, so every other
    key is unchanged, and the UCSF key inherits it.
    """
    seniority_spec = (
        sorted(int(s) for s in seniorities) if seniorities is not None
        else ["max", int(max_seniority)]
    )
    fields = {
        "cache_version": CACHE_VERSION,
        "kind": "csf",
        "molecule_fingerprint": molecule_fingerprint,
        "nelec": nelec,
        "n_spatialmo": n_spatialmo,
        "lowest_mo_csf": lowest_mo_csf,
        "highest_mo_csf": highest_mo_csf,
        "seniority_spec": seniority_spec,
        # main.py always calls CSFs() with these; recorded so a future code
        # change that actually varies them can't silently collide with old
        # cache entries.
        "l_pair_ex": False,
        "l_single_spin_coupling": True,
    }
    if seed_reference is not None:
        fields["seed_reference"] = str(seed_reference)
    sen_tag = (
        "-".join(str(s) for s in seniority_spec) if seniorities is not None
        else f"max{max_seniority}"
    )
    prefix = (f"csf__{mol_stem}__csf{lowest_mo_csf}-{highest_mo_csf}__sen{sen_tag}"
              + _seed_reference_prefix_token(fields))
    return _key_digest(prefix, fields), fields


def _seed_reference_prefix_token(fields: Dict[str, Any]) -> str:
    """The readable token of a seed determinant in a key's prefix; empty without one."""
    return f"__seeddet{fields['seed_reference']}" if "seed_reference" in fields else ""


def ucsf_cache_key(
    csf_fields: Dict[str, Any],
    orbene_source: str,
    mo_energy_fingerprint: Optional[str],
    lowest_mo_ucsf: int,
    highest_mo_ucsf: int,
    mp2_ampld_thrsh: float,
    avo: bool,
    mol_stem: str = "mol",
    pair_amplitude_source: str = "mp2",
    theta_ref_seniority: Optional[Union[int, str]] = None,      # a seniority, or "hf"
    supplement_en_by_mp2: bool = False,
    csf_span_weight_threshold: Optional[float] = None,
    en_csf_angle_cap_magnitude: Optional[str] = None,
    ucsf_pair_excitation_order: str = "global_energy_lowering",
    ucsf_pair_excitation_order_seed: Optional[int] = None,
    en_csf_angle_donors: Optional[str] = None,
) -> Tuple[str, Dict[str, Any]]:
    """Cache key for `UCSFs_from_pair_amplitudes()`/`ucsfs_from_avo()` output.

    ``en_csf_angle_donors`` (en-csf only): the donor rule when it is not every sector of the connected seniorities;
    SEED_STATES_AS_DONORS for sector admission's seed. A field and a prefix token only when given, so no other key changes.

    Extends the CSF-level fields (the UCSF generation always starts from a
    `list_CSF`) with everything additional that feeds pair-amplitude
    generation and selection. `nparal` is deliberately excluded: it only
    controls internal worker-process count and must not affect the result.
    `orbene_source`/`mo_energy_fingerprint` only matter for
    `pair_amplitude_source="mp2"`, but are always included: harmless for
    "en" (constant across those runs) and keeps the key trivially exact.
    """
    fields = dict(csf_fields)
    fields.update({
        "cache_version": CACHE_VERSION,
        "kind": "ucsf",
        "orbene_source": orbene_source,
        "mo_energy_fingerprint": mo_energy_fingerprint,
        "lowest_mo_ucsf": lowest_mo_ucsf,
        "highest_mo_ucsf": highest_mo_ucsf,
        "mp2_ampld_thrsh": mp2_ampld_thrsh,
        "avo": bool(avo),
        "pair_amplitude_source": pair_amplitude_source,
        # Only meaningful for pair_amplitude_source="en-csf", but always
        # included: None is constant for every other source, and omitting it
        # would let two en-csf runs with different reference sectors collide
        # in the cache (and in filter_pending_configs' resume logic).
        "theta_ref_seniority": theta_ref_seniority,
    })
    if pair_amplitude_source == "en-csf":
        # Unlike theta_ref_seniority above, this is deliberately NOT always
        # included: it only changes en-csf's `pool`-tier theta (see
        # per_csf_thetas.compute_per_csf_thetas), so adding it unconditionally
        # would invalidate every already-cached mp2/en/avo UCSF entry for a
        # flag that can't even apply to them. Restricting it to en-csf still
        # correctly busts every existing en-csf cache entry once (their
        # cached thetas were built under the old, always-on MP2 pool
        # fallback, which is no longer what an omitted flag means).
        fields["supplement_en_by_mp2"] = bool(supplement_en_by_mp2)
        # Every en-csf angle is capped at pi/4, after the donor mean (per_csf_thetas; bug
        # ledger O-31, 2026-10-20). Entries built before capped only psi_ref's own row
        # (key field en_csf_selfrow_clip, 2026-09-29), and the key encodes inputs, not the
        # angle code (ledger O-8), so it must be busted here. en-csf only, so mp2/en/avo
        # entries stay valid. experiments/rebuild_en_csf_ucsf_cache_entries_capped_at_quarter_pi.py
        # builds the new entries from an old entry's pair_selection.pkl.
        fields["en_csf_angle_cap"] = EN_CSF_ANGLE_CAP
        # main.py --en_csf_angle_cap_magnitude (en_csf_angle_options.EN_CSF_ANGLE_CAP_MAGNITUDES, 2026-11-11): only when not
        # the default pi/4, so every entry built before keeps its key
        if en_csf_angle_cap_magnitude not in (None, DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE):
            fields["en_csf_angle_cap_magnitude"] = str(en_csf_angle_cap_magnitude)
        if en_csf_angle_donors is not None:
            fields["en_csf_angle_donors"] = str(en_csf_angle_donors)
    if csf_span_weight_threshold is not None:
        # main.py --csf_span_weight_threshold drops CSFs before the UCSFs are built. Only present when set, so every
        # unscreened entry keeps its key.
        fields["csf_span_weight_threshold"] = float(csf_span_weight_threshold)
    pair_order_is_default = ucsf_pair_excitation_order == "global_energy_lowering"
    if not pair_order_is_default:
        # main.py --ucsf_pair_excitation_order: the order the (non-commuting) pair rotations are applied in defines the UCSF.
        # Only present when not global_energy_lowering (main.py's default until 2026-11-19), so every existing entry keeps its
        # key and no order can load another's states.
        fields["ucsf_pair_excitation_order"] = ucsf_pair_excitation_order
        if ucsf_pair_excitation_order_seed is not None:      # uniform_random's seed
            fields["ucsf_pair_excitation_order_seed"] = int(ucsf_pair_excitation_order_seed)
    # seniority_spec is inherited from csf_fields (either ["max", N] or a
    # sorted explicit list) -- mirror csf_cache_key's sen_tag so UCSF cache
    # dirs are as distinguishable at a glance as CSF ones, instead of only
    # differing in their trailing hash.
    seniority_spec = fields["seniority_spec"]
    sen_tag = (
        f"max{seniority_spec[1]}" if seniority_spec[0] == "max"
        else "-".join(str(s) for s in seniority_spec)
    )
    prefix = (
        f"ucsf__{mol_stem}__csf{fields['lowest_mo_csf']}-{fields['highest_mo_csf']}"
        f"__ucsf{lowest_mo_ucsf}-{highest_mo_ucsf}__sen{sen_tag}"
        f"__mp2{mp2_ampld_thrsh}__avo{avo}__amp{pair_amplitude_source}"
        + _seed_reference_prefix_token(fields)
        + (f"__donors-{fields['en_csf_angle_donors']}" if "en_csf_angle_donors" in fields else "")
        + (f"__csfspan{float(csf_span_weight_threshold):g}" if csf_span_weight_threshold is not None else "")
        + ("" if pair_order_is_default else f"__pairorder-{ucsf_pair_excitation_order}")
        + ("" if ucsf_pair_excitation_order_seed is None else f"-seed{int(ucsf_pair_excitation_order_seed)}")
    )
    return _key_digest(prefix, fields), fields


def _flatten_entries(
    entries: List[Any],
) -> Tuple[np.ndarray, np.ndarray, List[int], List[int], int]:
    """Flatten a list of [dets, decimals, coeffs] triplets into stacked
    arrays plus CSR-style offsets marking each entry's determinant range."""
    offsets = [0]
    flat_dets: List[np.ndarray] = []
    flat_decimals: List[int] = []
    flat_coeffs: List[float] = []
    norb2 = 0
    for dets, decimals, coeffs in entries:
        if flat_dets == [] and norb2 == 0 and len(dets) > 0:
            norb2 = int(len(dets[0]))
        flat_dets.extend(np.asarray(d, dtype=np.float64) for d in dets)
        flat_decimals.extend(int(d) for d in decimals)
        flat_coeffs.extend(float(c) for c in coeffs)
        offsets.append(offsets[-1] + len(dets))

    dets_arr = (
        np.asarray(flat_dets, dtype=np.float64) if flat_dets
        else np.zeros((0, norb2), dtype=np.float64)
    )
    coeffs_arr = np.asarray(flat_coeffs, dtype=np.float64)
    return dets_arr, coeffs_arr, flat_decimals, offsets, norb2


def save_entries(
    cache_dir: str,
    key: str,
    fields: Dict[str, Any],
    entries: List[Any],
    somo_dmo: Optional[List[Any]] = None,
    theta_summary: Optional[Dict[str, Any]] = None,
    write_extra_files: Optional[Callable[[str], None]] = None,
) -> None:
    """Write a cache entry. No-op if it already exists (another process may
    have won a concurrent write race — a rare double-compute, not a bug).
    ``write_extra_files(directory)`` adds the caller's files to the entry
    before it is renamed into place (main.py: the en-csf pair selection), so
    the entry never appears without them."""
    entry_dir = os.path.join(cache_dir, key)
    if os.path.isdir(entry_dir):
        return

    dets_arr, coeffs_arr, flat_decimals, offsets, norb2 = _flatten_entries(entries)
    manifest: Dict[str, Any] = {
        "cache_version": CACHE_VERSION,
        "key_fields": fields,
        "n_entries": len(entries),
        "norb2": norb2,
        "offsets": offsets,
        "decimals": flat_decimals,
    }
    if somo_dmo is not None:
        manifest["somo_dmo"] = [[list(s), list(d)] for s, d in somo_dmo]
    if theta_summary is not None:
        # Per-CSF-theta tier split (see per_csf_thetas.py). Stored so a cache
        # HIT can still report it: shots/seed/split_spins are all sweep axes
        # that do not affect UCSF content, so in a real grid only the first
        # config computes UCSFs and every later one hits cache -- without
        # this the split would land on 1 JSONL row out of N.
        manifest["theta_summary"] = dict(theta_summary)

    os.makedirs(cache_dir, exist_ok=True)
    tmp_dir = tempfile.mkdtemp(prefix=f".tmp_{key}_", dir=cache_dir)
    try:
        np.save(os.path.join(tmp_dir, "dets.npy"), dets_arr)
        np.save(os.path.join(tmp_dir, "coeffs.npy"), coeffs_arr)
        with open(os.path.join(tmp_dir, "manifest.json"), "w") as f:
            json.dump(manifest, f)
        if write_extra_files is not None:
            write_extra_files(tmp_dir)
        if os.path.isdir(entry_dir):
            # Another process finished writing this exact entry while we
            # were computing/serializing it.
            shutil.rmtree(tmp_dir, ignore_errors=True)
            return
        try:
            os.rename(tmp_dir, entry_dir)
        except OSError:
            # TOCTOU: a second process can still win the rename race in the
            # window between the isdir() check above and this os.rename --
            # both processes computed the identical entry (the cache key
            # excludes shots/seed/scorer/tol, so many concurrent processes
            # can race for the same key on a cold cache), so this is the
            # same benign "already exists" case as line 189, not a new
            # failure mode. Re-raise only if something else actually went
            # wrong (entry_dir still doesn't exist).
            if not os.path.isdir(entry_dir):
                raise
            shutil.rmtree(tmp_dir, ignore_errors=True)
    except Exception:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        raise


def load_entries(
    cache_dir: str, key: str
) -> Optional[Tuple[List[Any], Optional[List[Any]]]]:
    """Load a cache entry. Returns None on any miss (absent, unreadable, or
    stale cache_version) — logged as a warning for anything but a plain
    absent entry, never raised."""
    entry_dir = os.path.join(cache_dir, key)
    manifest_path = os.path.join(entry_dir, "manifest.json")
    if not os.path.isfile(manifest_path):
        return None

    try:
        with open(manifest_path) as f:
            manifest = json.load(f)
        if manifest.get("cache_version") != CACHE_VERSION:
            warnings.warn(f"Cache entry '{entry_dir}' has a stale cache_version; regenerating.")
            return None

        dets_arr = np.load(os.path.join(entry_dir, "dets.npy"))
        coeffs_arr = np.load(os.path.join(entry_dir, "coeffs.npy"))
        offsets = manifest["offsets"]
        decimals = manifest["decimals"]

        entries = []
        for i in range(manifest["n_entries"]):
            lo, hi = offsets[i], offsets[i + 1]
            dets = [dets_arr[j] for j in range(lo, hi)]
            entries.append([dets, decimals[lo:hi], coeffs_arr[lo:hi]])

        somo_dmo = manifest.get("somo_dmo")
        if somo_dmo is not None:
            somo_dmo = [[tuple(s), tuple(d)] for s, d in somo_dmo]

        return entries, somo_dmo
    except Exception as e:
        warnings.warn(f"Failed to load cache entry '{entry_dir}': {e}. Treating as a miss.")
        return None


def load_theta_summary(cache_dir: str, key: str) -> Optional[Dict[str, Any]]:
    """Read only the per-CSF-theta tier split from a cache entry's manifest.

    Deliberately separate from `load_entries` rather than widening its return:
    that returns a 2-tuple which main.py unpacks positionally in two places
    (`filtered_CSFs, filtered_SOMO_DMO = cached_csfs` and
    `cached_ucsfs, _ = loaded`), both of which would break on a 3-tuple. This
    also skips the dets/coeffs .npy loads entirely, which is all a caller
    re-emitting the [THETA] line needs.

    Returns None when the entry is absent, unreadable, stale, or was written
    without a theta_summary (i.e. any pair_amplitude_source but "en-csf").
    """
    manifest_path = os.path.join(cache_dir, key, "manifest.json")
    if not os.path.isfile(manifest_path):
        return None
    try:
        with open(manifest_path) as f:
            manifest = json.load(f)
        if manifest.get("cache_version") != CACHE_VERSION:
            return None
        return manifest.get("theta_summary")
    except Exception as e:
        warnings.warn(f"Failed to read theta_summary from '{manifest_path}': {e}.")
        return None
