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
def introduce_allele(populations, generation, start_time,
                     population, allele_index, initial_frequency):
    """Introduce an allele into a population at a specified generation.

    Index 0 represents the wild-type allele.
    The introduced frequency is taken from the wild type.
    """

    if not isinstance(start_time, (int, np.integer)) or start_time < 0:
        raise ValueError("Start time must be a non-negative integer")

    if not 0 < initial_frequency <= 1:
        raise ValueError("Initial frequency must be between 0 and 1")

    updated = {
        name: validate_frequencies(freq).copy()
        for name, freq in populations.items()
    }

    # Introduce the allele only at the specified generation.
    if generation != start_time:
        return updated

    if population not in updated:
        raise ValueError("Population does not exist at this generation")

    frequencies = updated[population]

    if not isinstance(allele_index, (int, np.integer)):
        raise ValueError("Allele index must be an integer")

    if allele_index <= 0 or allele_index >= len(frequencies):
        raise ValueError("Invalid allele index")

    if frequencies[allele_index] != 0:
        raise ValueError("Allele already exists in this population")

    if frequencies[0] < initial_frequency:
        raise ValueError("Insufficient wild-type frequency")

    # Transfer frequency from the wild type to the new allele.
    frequencies[0] -= initial_frequency
    frequencies[allele_index] = initial_frequency

    validate_frequencies(frequencies)

    return updated