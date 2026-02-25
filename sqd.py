import numpy as np


def expected_unique(p: np.array, n: int) -> int:
    """Give the distribution p, calculated the expected number of
    unique entries in a sample of size n, rounded to the nearest integer."""
    return round(len(p) - np.sum((1 - p)**n))