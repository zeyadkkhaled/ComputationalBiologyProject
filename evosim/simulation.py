"""Simulation engine: Wright-Fisher genetic drift."""

import csv

import numpy as np

from .alleles import introduce_allele


def simulate(sizes, parents, start_frequencies, replicates=1, seed=None,
             change_frequencies=None, introductions=None):
    """Run the simulation generation by generation.

    sizes: population sizes for every generation.
    parents: parental contributions for every population.
    start_frequencies: initial allele frequencies.
    replicates: number of independent simulations.
    seed: random seed for reproducibility.
    change_frequencies: optional callback for selection and mutation.
    introductions: optional list of scheduled allele introductions.

    Returns a list of dictionaries containing simulation results.
    """

    alleles = list(start_frequencies)

    start = np.asarray(
        list(start_frequencies.values()),
        dtype=float
    )

    if not np.all(np.isfinite(start)):
        raise ValueError("Start frequencies must be finite")

    if np.any(start < 0) or not np.isclose(start.sum(), 1.0):
        raise ValueError("Start frequencies must be non-negative and sum to 1")

    rng = np.random.default_rng(seed)
    rows = []

    # Organize introduction events by generation.
    events = {}
    scheduled = {}

    if introductions is None:
        introductions = []

    for event in introductions:
        g = event["start_time"]
        origin = event["population"]
        index = event["allele_index"]
        frequency = event["initial_frequency"]

        if not isinstance(g, (int, np.integer)):
            raise ValueError("Introduction generation must be an integer")

        if g < 0 or g >= len(sizes):
            raise ValueError("Introduction generation is outside the simulation")

        if origin not in sizes[g]:
            raise ValueError("Population does not exist at introduction time")

        if not isinstance(index, (int, np.integer)):
            raise ValueError("Allele index must be an integer")

        if index <= 0 or index >= len(alleles):
            raise ValueError("Invalid introduction allele index")

        if not 0 < frequency <= 1:
            raise ValueError("Invalid introduction frequency")

        if start[index] != 0:
            raise ValueError("Scheduled allele must initially be absent")

        if index in scheduled:
            raise ValueError("Each allele can have only one origin")

        scheduled[index] = g

        if g not in events:
            events[g] = []

        events[g].append(event)

    # Run independent simulation replicates.
    for replicate in range(1, replicates + 1):

        previous: dict[str, np.ndarray] = {}

        for generation in range(len(sizes)):

            current: dict[str, np.ndarray] = {}

            for population, size in sizes[generation].items():

                # Initialize generation zero.
                if generation == 0:
                    current[population] = start.copy()
                    continue

                # 1. Mix parental contributions.
                p = np.zeros(len(alleles), dtype=float)

                for old, fraction in parents[generation][population].items():
                    p += float(fraction) * previous[old]

                # 2. Apply natural selection and mutation.
                if change_frequencies is not None:
                    p = np.asarray(
                        change_frequencies(
                            p,
                            generation,
                            population
                        ),
                        dtype=float
                    )

                # Validate sampling probabilities.
                if p.shape != start.shape:
                    raise ValueError("Incorrect number of allele frequencies")

                if not np.all(np.isfinite(p)):
                    raise ValueError("Allele frequencies must be finite")

                if np.any(p < 0):
                    raise ValueError("Allele frequencies cannot be negative")

                # Prevent premature allele introduction.
                for index, start_time in scheduled.items():
                    if generation <= start_time and p[index] > 0:
                        raise ValueError(
                            "Scheduled allele appeared before introduction. "
                            "Check mutation start_times."
                        )

                # 3. Normalize the sampling probabilities.
                total_frequency = float(np.sum(p))

                if total_frequency <= 0:
                    raise ValueError("Total allele frequency must be positive")

                p = p / total_frequency

                # 4. Wright-Fisher genetic drift.
                counts = rng.multinomial(size, p)

                current[population] = counts / size

            # 5. Apply scheduled allele introductions.
            for event in events.get(generation, []):

                current = introduce_allele(
                    populations=current,
                    generation=generation,
                    start_time=event["start_time"],
                    population=event["population"],
                    allele_index=event["allele_index"],
                    initial_frequency=event["initial_frequency"]
                )

            # 6. Record allele frequencies.
            for population, frequencies in current.items():

                for allele, frequency in zip(alleles, frequencies):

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
                   seed=None, change_frequencies=None, introductions=None):
    """Simulate a single population with a constant population size.

    Use "pop" as the population name for scheduled introductions.
    """

    if size < 1 or generations < 1 or replicates < 1:
        raise ValueError(
            "Size, generations and replicates must be at least 1"
        )

    sizes = [{"pop": size}] * (generations + 1)

    parents = [{}] + [{"pop": {"pop": 1.0}}] * generations

    return simulate(
        sizes=sizes,
        parents=parents,
        start_frequencies=start_frequencies,
        replicates=replicates,
        seed=seed,
        change_frequencies=change_frequencies,
        introductions=introductions
    )


def outcomes(rows):
    """Determine whether each allele is fixed, lost or still segregating."""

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
    """Save simulation results to a CSV file."""

    with open(path, "w", newline="") as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(rows[0])
        )

        writer.writeheader()
        writer.writerows(rows)