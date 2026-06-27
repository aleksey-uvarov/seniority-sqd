"""
Drop this in test_suite/ (or merge the marker line into your existing pytest
config). It registers the `slow` marker used by test_orbene.py so pytest stops
emitting PytestUnknownMarkWarning.

Equivalent one-liner for pytest.ini / pyproject.toml [tool.pytest.ini_options]:

    markers =
        slow: heavy regeneration tests (CASSCF on [2Fe-2S])
"""


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "slow: heavy regeneration tests (CASSCF on [2Fe-2S])"
    )