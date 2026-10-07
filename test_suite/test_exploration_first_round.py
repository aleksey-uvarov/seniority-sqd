"""--exploration_first_round, a legacy option since 2026-10-07 (replaced by --first_round_uniform_frac; the round-1 schedules of old
runs are replayed draw for draw in test_first_round_uniform_frac.py).

What still holds for its old records: the sweep driver keys a flagged row apart from an unflagged one, the round-file token still
parses, and sqdlab refuses the knob in a generated block (read-only).
"""
import os
import sys

import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def test_sweep_keys_old_rows_and_treats_false_and_absent_alike():
    import parameter_sweep_naive_grid_search as sw
    base = {"input_molecule": "x", "shots": 10, "seed": 1}
    assert sw.config_to_key(base) == sw.config_to_key({**base, "exploration_first_round": False})
    assert sw.config_to_key(base) != sw.config_to_key({**base, "exploration_first_round": True})


def test_round_file_name_carries_it():
    from sqdlab.layout import parse_round_file
    stem = "round_history_mol_csf0-9_ucsf0-9_sen6_shots10000_uniform_adaptive_scoreren_expl0.25_adapt0.75_rounds9_tol1e-08"
    assert parse_round_file(stem + "_explfirstround_noqsenseamp.csv")["exploration_first_round"] is True
    assert parse_round_file(stem + "_noqsenseamp.csv")["exploration_first_round"] is False


@pytest.mark.parametrize("knob, value", [("exploration_first_round", True), ("first_round_share", 0.25)])
def test_sweeps_cannot_set_the_legacy_knobs(knob, value):
    from sqdlab.registry import KNOBS, SchemaError
    with pytest.raises(SchemaError, match="legacy knob, read-only"):
        KNOBS[knob].check([value])
