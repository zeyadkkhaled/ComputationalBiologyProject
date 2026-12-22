"""Demography: read a Demes file and put its times on a generation axis."""

import math

import demes


def load_demography(path):
    """Read a Demes YAML file and return a graph whose times are in generations.

    demes.load() checks the file and raises an error if it is not valid.
    """
    return demes.load(path).in_generations()


def total_generations(graph):
    """Number of generations between the oldest event in the file and time 0.

    Demes measures time backwards (0 = present). We simulate forwards, so the
    oldest event becomes generation 0. Returns 0 if the file has no events
    (for example one population of constant size).
    """
    times = []
    for deme in graph.demes:
        times.append(deme.start_time)
        times.extend(epoch.end_time for epoch in deme.epochs)
    for migration in graph.migrations:
        times.extend([migration.start_time, migration.end_time])
    times.extend(pulse.time for pulse in graph.pulses)

    # the first ancestor starts infinitely long ago, so skip infinity
    return round(max(t for t in times if not math.isinf(t)))


def to_generation(time_ago, total):
    """Convert a Demes time (generations ago) to a forward generation number."""
    return total - round(time_ago)


def population_sizes(graph, generations=None):
    """Size of every existing population in every generation.

    Returns a list where item g is a dict {population name: size N} for
    generation g. A population that does not exist in that generation is not
    in the dict.

    generations: last generation to simulate. By default it is taken from the
    file. It must be given if the file has no events. After time 0 (the
    present) the sizes stay as they are at time 0.
    """
    total = total_generations(graph)
    if generations is None:
        if total == 0:
            raise ValueError("this file has no events: give the number of generations")
        generations = total

    sizes = []
    for g in range(generations + 1):
        time_ago = max(total - g, 0)
        current = {}
        for deme in graph.demes:
            # at a split or merge time the ancestor still exists, the child not yet
            if round(deme.end_time) <= time_ago and (
                math.isinf(deme.start_time) or time_ago < round(deme.start_time)
            ):
                # size_at handles constant, exponential and linear epochs
                current[deme.name] = max(1, round(deme.size_at(time_ago)))
        sizes.append(current)
    return sizes
