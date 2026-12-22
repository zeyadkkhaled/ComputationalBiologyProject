"""Simulation engine: Wright-Fisher genetic drift."""

import csv

import numpy as np


def simulate(sizes, parents, start_frequencies, replicates=1, seed=None,
             change_frequencies=None):
    """Run the simulation generation by generation.

    sizes: list, item g is {population: N} (see demography.population_sizes).
    parents: list, item g is {population: {old population: fraction}}
             (see demography.parent_proportions).
    start_frequencies: {allele: frequency} in generation 0.
    replicates: how many independent times to run.
    seed: the same seed always gives the same results.
    change_frequencies: optional function(frequencies, generation, population)
        that returns new frequencies before sampling (mutation, selection, ...).
        frequencies is an array in the same order as start_frequencies.

    Returns a list of rows: replicate, generation, population, allele, frequency.
    """
    alleles = list(start_frequencies)
    start = np.array([start_frequencies[a] for a in alleles], dtype=float)
    if np.any(start < 0) or not np.isclose(start.sum(), 1.0):
        raise ValueError("start frequencies must be positive and add up to 1")

    rng = np.random.default_rng(seed)
    rows = []

    for replicate in range(1, replicates + 1):
        previous = {}
        for generation in range(len(sizes)):
            current = {}
            for population, size in sizes[generation].items():
                if generation == 0:
                    current[population] = start
                else:
                    # 1. mix the parents (migration, splits, mergers)
                    p = sum(fraction * previous[old] for old, fraction
                            in parents[generation][population].items())
                    # 2. mutation / selection, if given
                    if change_frequencies is not None:
                        p = change_frequencies(p, generation, population)
                    # 3. genetic drift: pick N individuals at random
                    p = p / p.sum()  # remove tiny rounding errors
                    current[population] = rng.multinomial(size, p) / size

                for allele, frequency in zip(alleles, current[population]):
                    rows.append({
                        "replicate": replicate,
                        "generation": generation,
                        "population": population,
                        "allele": allele,
                        "frequency": float(frequency),
                    })
            previous = current

    return rows


def simulate_fixed(size, start_frequencies, generations, replicates=1,
                   seed=None, change_frequencies=None):
    """One population whose size N never changes."""
    if size < 1 or generations < 1 or replicates < 1:
        raise ValueError("size, generations and replicates must be at least 1")

    sizes = [{"pop": size}] * (generations + 1)
    parents = [{}] + [{"pop": {"pop": 1.0}}] * generations
    return simulate(sizes, parents, start_frequencies, replicates, seed,
                    change_frequencies)


def outcomes(rows):
    """Was each allele fixed or lost at the end of each replicate?

    Looks at the last generation only. "fixed": frequency 1. "lost": frequency
    0. "still segregating": neither yet.
    """
    last = max(row["generation"] for row in rows)
    result = []
    for row in rows:
        if row["generation"] != last:
            continue
        if row["frequency"] == 1.0:
            status = "fixed"
        elif row["frequency"] == 0.0:
            status = "lost"
        else:
            status = "still segregating"
        result.append({
            "replicate": row["replicate"],
            "population": row["population"],
            "allele": row["allele"],
            "outcome": status,
        })
    return result


def save_csv(rows, path):
    """Write the rows of simulate() to a CSV file."""
    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
