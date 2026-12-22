"""Join the modules: turn the user's settings into one simulation run."""

from evosim.alleles import validate_frequencies
from evosim.demography import load_demography, parent_proportions, population_sizes
from evosim.simulation import simulate


def fixed_demography(size, generations):
    """Sizes and parents of one population, called "pop", of constant size."""
    if size < 1 or generations < 1:
        raise ValueError("size and generations must be at least 1")
    sizes = [{"pop": size}] * (generations + 1)
    parents = [{}] + [{"pop": {"pop": 1.0}}] * generations
    return sizes, parents


def demes_demography(path, generations=None):
    """Sizes and parents of every population in a Demes file."""
    if generations is not None and generations < 1:
        raise ValueError("generations must be at least 1")
    try:
        graph = load_demography(path)
    except OSError as error:
        raise ValueError(f"cannot read {path}: {error.strerror}") from error
    except Exception as error:  # demes raises many types for an invalid file
        raise ValueError(f"{path} is not a valid Demes file: {error}") from error
    sizes = population_sizes(graph, generations)
    return sizes, parent_proportions(graph, sizes)


def run_model(sizes, parents, start, replicates=1, seed=None, change_frequencies=None):
    """Check the settings and run the simulation. Returns the rows of simulate().

    start: {allele: frequency in generation 0}. The first allele is the wild type.
    change_frequencies: optional function(frequencies, generation, population)
        for mutation, selection and new alleles (see docs/simulation.md).
    """
    if len(start) < 2:
        raise ValueError("give at least two alleles")
    validate_frequencies(list(start.values()))
    if replicates < 1:
        raise ValueError("replicates must be at least 1")
    if seed is not None and seed < 0:
        raise ValueError("seed must be 0 or more")
    return simulate(sizes, parents, start, replicates, seed, change_frequencies)
