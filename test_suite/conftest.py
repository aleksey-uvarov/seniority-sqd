"""Tests marked `long` read stored runs under results/ or experiments/, or take more than 5 s.

They are skipped unless pytest is given --include-long-tests.
"""
import pytest


def pytest_addoption(parser):
    parser.addoption("--include-long-tests", action="store_true", default=False,
                     help="also run the tests marked long (stored runs, or more than 5 s each)")


def pytest_configure(config):
    config.addinivalue_line("markers", "long: reads stored runs or takes more than 5 s; run with --include-long-tests")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--include-long-tests"):
        return
    skip = pytest.mark.skip(reason="long test; run with --include-long-tests")
    for item in items:
        if "long" in item.keywords:
            item.add_marker(skip)
