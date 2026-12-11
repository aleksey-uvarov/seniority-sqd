"""Admitted sectors' pair selections kept per sector (sector_pair_selection_cache, bug ledger O-65): loads equal the computed
selections byte for byte, only missing sectors are computed, and the key holds every input."""
import os
import pickle
import sys
from typing import Any, Dict, List

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import main  # noqa: E402
import open_shell_sectors  # noqa: E402
import sector_pair_selection_cache as cache  # noqa: E402
from sector_states_at_admission import PER_CSF_FIELDS  # noqa: E402

FCIDUMP = os.path.join(os.path.dirname(__file__), "..", "hamiltonians", "N2_at_different_stretch_distances", "10o",
                       "minimal_examples_no_cheating_orbenes", "n2_1_10_ccpvdz_10o10e_FCIDUMP")
# seniority 0, 2, 4, 6 and 10 sectors of the (10e,10o) window 0-9
MASKS = [0b0, 0b11, 0b1000000001, 0b1111, 0b1010101000, 0b111111, 0b1111111111]

pytestmark = pytest.mark.skipif(not os.path.exists(FCIDUMP), reason="N2 (10e,10o) FCIDUMP not present")


@pytest.fixture(scope="module")
def run() -> Dict[str, Any]:
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(FCIDUMP, orbene_source="sidecar")
    n_spatialmo = obt_spatial.shape[0]
    sectors = [open_shell_sectors.sector_csf(mask, n_spatialmo, nelec, 0, 9) for mask in MASKS]

    def compute(csfs: List[Any], somo_dmo: List[Any]) -> Dict[str, Any]:
        return main.compute_pair_selection(csfs, somo_dmo, 0, 9, Enuc, obt, tbt, orbene, 0.0, 1, excluded_mo=[],
                                           pair_amplitude_source="en-csf", onvec_ref=None,
                                           ucsf_pair_excitation_order="fermi_level_distance",
                                           ucsf_pair_excitation_order_seed=None, fcidump_path=FCIDUMP, nelec=nelec)

    return {"csfs": [csf for csf, _ in sectors], "somo_dmo": [somo_dmo for _, somo_dmo in sectors], "compute": compute}


def counting(compute: Any, calls: List[int]) -> Any:
    def counted(csfs: List[Any], somo_dmo: List[Any]) -> Dict[str, Any]:
        calls.append(len(csfs))
        return compute(csfs, somo_dmo)
    return counted


def per_sector_bytes(selection: Dict[str, Any]) -> List[bytes]:
    return [pickle.dumps([selection[field][k] for field in PER_CSF_FIELDS], protocol=pickle.HIGHEST_PROTOCOL)
            for k in range(len(selection["list_CSF"]))]


def test_loaded_selections_equal_the_computed_ones_byte_for_byte(run: Dict[str, Any], tmp_path: Any) -> None:
    direct = run["compute"](run["csfs"], run["somo_dmo"])
    calls: List[int] = []
    cached = cache.cached_pair_selection_of(counting(run["compute"], calls), str(tmp_path), "key")
    first = cached(run["csfs"], run["somo_dmo"])
    second = cached(run["csfs"], run["somo_dmo"])
    assert calls == [len(MASKS)]
    assert per_sector_bytes(first) == per_sector_bytes(direct) == per_sector_bytes(second)


def test_only_the_missing_sectors_are_computed(run: Dict[str, Any], tmp_path: Any) -> None:
    calls: List[int] = []
    cached = cache.cached_pair_selection_of(counting(run["compute"], calls), str(tmp_path), "key")
    cached(run["csfs"][::2], run["somo_dmo"][::2])
    whole = cached(run["csfs"], run["somo_dmo"])
    assert calls == [len(MASKS[::2]), len(MASKS[1::2])]
    assert per_sector_bytes(whole) == per_sector_bytes(run["compute"](run["csfs"], run["somo_dmo"]))


def test_an_unreadable_entry_is_computed_again(run: Dict[str, Any], tmp_path: Any) -> None:
    calls: List[int] = []
    cached = cache.cached_pair_selection_of(counting(run["compute"], calls), str(tmp_path), "key")
    cached(run["csfs"][:2], run["somo_dmo"][:2])
    folder = tmp_path / cache.SECTOR_PAIR_SELECTIONS_FOLDER / "key"
    first_file = sorted(folder.iterdir())[0]
    first_file.write_bytes(b"truncated")
    again = cached(run["csfs"][:2], run["somo_dmo"][:2])
    assert calls == [2, 1]
    assert per_sector_bytes(again) == per_sector_bytes(run["compute"](run["csfs"][:2], run["somo_dmo"][:2]))


KEY_ARGUMENTS: Dict[str, Any] = dict(molecule_fingerprint="abc", orbene_source="sidecar", mo_energy_fingerprint="def",
                                     nelec=10, n_spatialmo=10, actmo_start=0, actmo_end=9, excluded_mo=[],
                                     mp2_ampld_thrsh=0.0, pair_amplitude_source="en-csf",
                                     ucsf_pair_excitation_order="fermi_level_distance", ucsf_pair_excitation_order_seed=None)
CHANGED: Dict[str, Any] = dict(molecule_fingerprint="abd", orbene_source="diag_h1", mo_energy_fingerprint=None, nelec=8,
                               n_spatialmo=12, actmo_start=1, actmo_end=8, excluded_mo=[0], mp2_ampld_thrsh=1e-6,
                               pair_amplitude_source="mp2", ucsf_pair_excitation_order="diagonal_energy_gap",
                               ucsf_pair_excitation_order_seed=3)


@pytest.mark.parametrize("name", sorted(KEY_ARGUMENTS))
def test_the_key_changes_with_every_input(name: str) -> None:
    assert cache.sector_pair_selection_key(**{**KEY_ARGUMENTS, name: CHANGED[name]}) != \
        cache.sector_pair_selection_key(**KEY_ARGUMENTS)


def test_the_key_refuses_orders_that_read_more_than_the_sector() -> None:
    with pytest.raises(ValueError, match="reads more than the sector"):
        cache.sector_pair_selection_key(**{**KEY_ARGUMENTS, "ucsf_pair_excitation_order": "global_energy_lowering"})
