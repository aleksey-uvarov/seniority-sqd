"""open_shell_sectors: one sector's CSF, rank, determinant count and uid against the list of all sectors
(utilcsf.generate_CASCI_space, as main.py's CSFs(l_single_spin_coupling=True) calls it)."""
import itertools
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import open_shell_sectors as sectors  # noqa: E402
from utilcsf import generate_CASCI_space  # noqa: E402

# (spatial orbitals, electrons, first and last orbital of the CSF window, seniorities in the order they are generated)
SPACES = [(6, 6, 0, 5, [0, 2, 4, 6]), (7, 8, 1, 6, [0, 2, 4, 6]), (6, 4, 0, 5, [4, 0]), (8, 10, 2, 6, [2, 4])]


def _all_sectors(n_spatialmo, nelec, start, end, seniorities):
    return generate_CASCI_space(Norb_total=n_spatialmo, Nel_total=nelec, Nactorb=end - start + 1, Nactel=nelec - 2 * start, S_by2=0,
                                list_seniority=list(seniorities), l_pair_ex=False, l_single_spin_coupling=True)


@pytest.mark.parametrize("space", SPACES)
def test_one_sector_from_its_mask_is_the_entry_of_the_full_list(space):
    n_spatialmo, nelec, start, end, seniorities = space
    csfs, somo_dmo = _all_sectors(*space)
    assert len(csfs) > 3
    for i, (csf, (open_shells, doubly)) in enumerate(zip(csfs, somo_dmo)):
        mask = sum(1 << p for p in open_shells)
        assert sectors.sector_orbitals(mask) == tuple(open_shells)
        assert sectors.sector_rank(mask, n_spatialmo, nelec, start, end, seniorities) == i
        assert sectors.sector_at_rank(i, n_spatialmo, nelec, start, end, seniorities) == mask
        mine, (mine_open, mine_doubly) = sectors.sector_csf(mask, n_spatialmo, nelec, start, end)
        assert mine_open == tuple(open_shells) and mine_doubly == tuple(doubly)
        assert len(mine[0]) == len(csf[0]) and all(np.array_equal(a, b) and a.dtype == b.dtype for a, b in zip(mine[0], csf[0]))
        assert list(mine[1]) == list(csf[1]) and np.array_equal(mine[2], csf[2])
        assert sectors.sector_uid(mask, n_spatialmo, nelec, start, end, seniorities).startswith(f"ucsf_{i}|ndets=")


@pytest.mark.parametrize("space", SPACES)
def test_the_determinant_count_is_every_ms0_determinant_with_that_open_shell_pattern(space):
    n_spatialmo, nelec, start, end, seniorities = space
    active, n_each_spin = range(start, end + 1), (nelec - 2 * start) // 2
    counts = {}
    for alpha, beta in itertools.product(itertools.combinations(active, n_each_spin), repeat=2):
        mask = sum(1 << p for p in set(alpha) ^ set(beta))
        counts[mask] = counts.get(mask, 0) + 1
    _, somo_dmo = _all_sectors(*space)
    for open_shells, _ in somo_dmo:
        mask = sum(1 << p for p in open_shells)
        assert sectors.sector_determinant_count(mask, n_spatialmo, nelec, start, end) == counts[mask]
        assert sectors.sector_uid(mask, n_spatialmo, nelec, start, end, seniorities).endswith(
            f"|ndets={counts[mask]}|lead_sen={len(open_shells)}")


def test_a_sector_outside_the_window_or_the_seniorities_is_refused():
    with pytest.raises(ValueError, match="outside the CSF window"):
        sectors.sector_csf(0b11, 7, 8, 1, 6)                       # orbital 0 is below the window
    with pytest.raises(ValueError, match="cannot hold"):
        sectors.sector_csf(0b111, 6, 6, 0, 5)                      # an odd number of open shells
    with pytest.raises(ValueError, match="not one of"):
        sectors.sector_rank(0b11, 6, 6, 0, 5, [0, 4])
    with pytest.raises(ValueError, match="no sector at that rank"):
        sectors.sector_at_rank(16, 6, 6, 0, 5, [0, 4])             # 1 + 15 sectors
