"""main.py and the sweep driver share one set of adaptive-sampling defaults
(exploration 0, adaptation 1, EN-bandit window 1 and beta 0), so a knob a launcher
leaves out means the same thing whichever entry point runs it."""
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _ROOT)
sys.path.insert(0, os.path.join(_ROOT, "experiments"))

import parameter_sweep_naive_grid_search as sweep  # noqa: E402
from main import make_parser  # noqa: E402

EXPECTED = {"exploration": 0.0, "adaptation": 1.0, "en_bandit_window": 1, "en_bandit_beta": 0.0}


def test_main_and_the_sweep_driver_share_the_adaptive_defaults(monkeypatch):
    main_parser = make_parser()
    monkeypatch.setattr(sys, "argv", ["parameter_sweep_naive_grid_search.py"])
    driver_args = sweep.parse_args()
    for knob, value in EXPECTED.items():
        assert main_parser.get_default(knob) == value, knob
        assert [float(v) for v in str(getattr(driver_args, knob)).split(",")] == [value], knob
