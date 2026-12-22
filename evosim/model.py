"""Join the modules: turn the user's settings into one simulation run."""

from evosim.alleles import (apply_mutation, apply_selection, introduce_allele,
                            validate_frequencies)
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


def check_alleles(sizes, start, introductions, mutations, selection):
    """Raise ValueError if the allele settings do not fit together.

    This is checked before the run because an introduction in a population that
    does not exist would otherwise be skipped without any message.
    """
    alleles = list(start)
    if len(alleles) < 2:
        raise ValueError("give at least two alleles")
    validate_frequencies(list(start.values()))

    for allele in [*introductions, *mutations, *selection]:
        if allele not in alleles:
            raise ValueError(f"unknown allele {allele!r}; choose from {', '.join(alleles[1:])}")
        if allele == alleles[0]:
            raise ValueError(f"{allele!r} is the wild type; this setting is for other alleles")

    for allele, (population, generation, frequency) in introductions.items():
        if start[allele] != 0:
            raise ValueError(f"allele {allele!r} already exists in generation 0")
        if not 0 < frequency <= 1:
            raise ValueError(f"the frequency of {allele!r} must be above 0 and at most 1")
        if not 1 <= generation < len(sizes):
            raise ValueError(f"allele {allele!r} must be introduced in generation 1 to "
                             f"{len(sizes) - 1}")
        if population not in sizes[generation]:
            raise ValueError(f"population {population!r} does not exist in generation "
                             f"{generation}; choose from {', '.join(sizes[generation])}")


def build_change_frequencies(alleles, introductions, mutations, selection):
    """Build the function that simulate() calls before each random sampling.

    alleles: allele names in order; the first one is the wild type.
    introductions: {allele: (population, generation, frequency)}.
    mutations: {allele: (forward rate, reverse rate)}.
    selection: {allele: selection coefficient}.
    """
    variants = alleles[1:]
    forward = [mutations.get(a, (0, 0))[0] for a in variants]
    reverse = [mutations.get(a, (0, 0))[1] for a in variants]
    coefficients = [selection.get(a, 0) for a in variants]
    # an introduced allele cannot appear by mutation before its generation
    first = [introductions[a][1] if a in introductions else 0 for a in variants]
    # try the rates and coefficients once, so that bad ones stop the program now
    only_wild_type = [1.0] + [0.0] * len(variants)
    apply_mutation(only_wild_type, forward, reverse)
    apply_selection(only_wild_type, coefficients)

    def change_frequencies(frequencies, generation, population):
        # mixing parents can give 1.0000000000000002, which is not a valid frequency
        frequencies = frequencies / frequencies.sum()

        # 1. new alleles
        for allele, (origin, start, amount) in introductions.items():
            if (population, generation) == (origin, start):
                try:
                    frequencies = introduce_allele(
                        {population: frequencies}, generation, start, population,
                        alleles.index(allele), amount)[population]
                except ValueError as error:
                    raise ValueError(f"cannot introduce {allele!r} in generation "
                                     f"{generation}: {error}") from error
        # 2. mutation
        frequencies = apply_mutation(frequencies, forward, reverse, generation, first)
        # 3. selection
        return apply_selection(frequencies, coefficients)

    return change_frequencies


def run_model(sizes, parents, start, replicates=1, seed=None,
              introductions=None, mutations=None, selection=None):
    """Check the settings and run the simulation. Returns the rows of simulate().

    start: {allele: frequency in generation 0}. The first allele is the wild type.
    The last three are explained in build_change_frequencies().
    """
    introductions, mutations, selection = introductions or {}, mutations or {}, selection or {}
    if replicates < 1:
        raise ValueError("replicates must be at least 1")
    if seed is not None and seed < 0:
        raise ValueError("seed must be 0 or more")
    check_alleles(sizes, start, introductions, mutations, selection)

    change = None  # only drift and migration
    if introductions or mutations or selection:
        change = build_change_frequencies(list(start), introductions, mutations, selection)
    return simulate(sizes, parents, start, replicates, seed, change)
