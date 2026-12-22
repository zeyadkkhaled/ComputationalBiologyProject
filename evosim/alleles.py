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
def apply_mutation(frequencies, forward_rates, reverse_rates,
                   generation=None, start_times=None):
    """Apply forward and reverse mutation to allele frequencies.

    Index 0 represents the wild type.
    Mutation rates are specified for non-wild-type alleles only.
    Scheduled alleles cannot arise through mutation before their start time.
    """

    frequencies = validate_frequencies(frequencies)

    forward = np.asarray(forward_rates, dtype=float)
    reverse = np.asarray(reverse_rates, dtype=float)

    num_variants = len(frequencies) - 1

    # Check that each variant has a mutation probability.
    if forward.shape != (num_variants,) or reverse.shape != (num_variants,):
        raise ValueError("Provide one mutation rate per variant")

    # Check mutation probabilities.
    for rates in (forward, reverse):
        if not np.all(np.isfinite(rates)):
            raise ValueError("Mutation rates must be finite")

        if np.any(rates < 0) or np.any(rates > 1):
            raise ValueError("Mutation rates must be between 0 and 1")

    if forward.sum() > 1:
        raise ValueError("Total forward mutation probability exceeds 1")

    # Prevent scheduled alleles from appearing too early.
    if start_times is not None:
        if not isinstance(generation, (int, np.integer)) or generation < 0:
            raise ValueError("A valid generation is required")

        starts = np.asarray(start_times)

        if starts.shape != (num_variants,):
            raise ValueError("Provide one start time per variant")

        if not np.issubdtype(starts.dtype, np.integer) or np.any(starts < 0):
            raise ValueError("Start times must be non-negative integers")

        forward = np.where(generation >= starts, forward, 0.0)

    wild_type = frequencies[0]
    variants = frequencies[1:]

    # Calculate mutation in both directions.
    forward_mutation = wild_type * forward
    reverse_mutation = variants * reverse

    updated = np.empty_like(frequencies)

    # Update wild-type frequency.
    updated[0] = (
        wild_type * (1 - forward.sum())
        + reverse_mutation.sum()
    )

    # Update all variant frequencies simultaneously.
    updated[1:] = variants * (1 - reverse) + forward_mutation

    return validate_frequencies(updated)
def apply_selection(frequencies, selection_coefficients):
    """Apply allele-specific natural selection.

    Relative fitness is calculated as 1 + s.
    The wild type has a selection coefficient of zero.
    Coefficients are provided for non-wild-type alleles only.
    """

    frequencies = validate_frequencies(frequencies)

    coefficients = np.asarray(selection_coefficients, dtype=float)

    num_variants = len(frequencies) - 1

    # Each variant must have one selection coefficient.
    if coefficients.shape != (num_variants,):
        raise ValueError("Provide one selection coefficient per variant")

    if not np.all(np.isfinite(coefficients)):
        raise ValueError("Selection coefficients must be finite")

    # Relative fitness cannot be negative.
    if np.any(coefficients < -1):
        raise ValueError("Selection coefficients cannot be below -1")

    # Wild type has a selection coefficient of zero.
    coefficients = np.insert(coefficients, 0, 0.0)

    # Calculate relative fitness.
    fitness = 1.0 + coefficients

    # Weight each allele by its relative fitness.
    weighted_frequencies = frequencies * fitness

    # Calculate mean population fitness.
    mean_fitness = weighted_frequencies.sum()

    if mean_fitness <= 0:
        raise ValueError("Mean population fitness must be positive")

    # Normalize to obtain valid sampling probabilities.
    updated = weighted_frequencies / mean_fitness

    return validate_frequencies(updated)
def make_frequency_change(selection_coefficients,
                          forward_rates,
                          reverse_rates,
                          start_times=None):
    """Create a callback for the Wright-Fisher simulation engine.

    Apply selection followed by mutation before random sampling.
    """

    def change_frequencies(frequencies, generation, population):

        # Apply natural selection.
        selected = apply_selection(
            frequencies,
            selection_coefficients
        )

        # Apply mutation during reproduction.
        mutated = apply_mutation(
            selected,
            forward_rates,
            reverse_rates,
            generation=generation - 1,
            start_times=start_times
        )

        return mutated

    return change_frequencies