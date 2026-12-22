"""Allele frequencies, mutation and natural selection."""

import numpy as np


def validate_frequencies(frequencies):
    """Check that allele frequencies form a valid probability distribution."""

    frequencies = np.asarray(frequencies, dtype=float)

    if frequencies.ndim != 1 or frequencies.size == 0:
        raise ValueError("Frequencies must be a non-empty 1D array")

    if not np.all(np.isfinite(frequencies)):
        raise ValueError("Frequencies must be finite numbers")

    if np.any(frequencies < 0) or np.any(frequencies > 1):
        raise ValueError("Frequencies must be between 0 and 1")

    if not np.isclose(frequencies.sum(), 1.0, atol=1e-10, rtol=0):
        raise ValueError("Frequencies must sum to 1")

    return frequencies