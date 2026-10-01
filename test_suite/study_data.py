"""Load a real study, or skip the test when its data is not checked out.

The studies name experiment directories and notebook summary CSVs that are deliberately not in git (raw run
output), and sqdlab refuses to load a study whose declared paths are missing. Tests that read the real studies
therefore run where the data is on disk and skip on a fresh clone.
"""
import pytest


def load_study_or_skip(path):
    from sqdlab.config import ConfigError, load_study
    try:
        return load_study(path)
    except ConfigError as exc:
        if "does not exist" in str(exc):
            pytest.skip(f"study data not checked out ({exc})")
        raise
