"""The UCSF states of HCI's spaces (sqdlab.setting_diagnostics, owner 2026-12-10): the distinct open-shell patterns among a set of
determinants, checked on hand-made determinants and by brute force."""
import itertools
import os
import sys

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from sqdlab import setting_diagnostics as sd  # noqa: E402


def brute_force_patterns(determinants: list[tuple[int, int]]) -> int:
    """The distinct open-shell patterns of explicit (alpha, beta) determinants, one at a time."""
    return len({alpha ^ beta for alpha, beta in determinants})


def test_patterns_of_hand_made_determinants():
    # 4 orbitals, 2 alpha and 2 beta electrons; bit p set when orbital p is occupied
    alpha = [0b0011, 0b0011, 0b0101, 0b0011, 0b0110]
    beta = [0b0011, 0b0101, 0b0011, 0b1001, 0b0101]
    # patterns: the closed shell; {1, 2} twice (alpha and beta swapped); {1, 3}; {0, 1}
    assert sd.distinct_open_shell_patterns(alpha, beta) == 4
    assert sd.distinct_open_shell_patterns([0b0011], [0b0011]) == 1         # the closed-shell state counts once
    assert sd.distinct_open_shell_patterns([], []) == 0


def test_patterns_against_brute_force():
    rng = np.random.default_rng(7)
    strings = [sum(1 << p for p in combo) for combo in itertools.combinations(range(6), 3)]
    determinants = [(int(a), int(b)) for a, b in rng.choice(strings, size=(40, 2))]
    assert sd.distinct_open_shell_patterns(*zip(*determinants)) == brute_force_patterns(determinants)
