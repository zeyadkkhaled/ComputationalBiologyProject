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


def parent_proportions(graph, sizes):
    """Where the parents of every population come from, for every generation.

    sizes: the list returned by population_sizes().

    Returns a list where item g (g >= 1) is a dict
        {population at g: {population at g - 1: fraction of parents}}
    The fractions of one population add up to 1. Item 0 is empty because the
    first generation has no parents.
    """
    total = total_generations(graph)
    result = [{}]
    for g in range(1, len(sizes)):
        time_ago = max(total - g, 0)
        current = {}
        for name in sizes[g]:
            # 1. continuous migration: a fraction "rate" comes from "source"
            row = {name: 1.0}
            for m in graph.migrations:
                if m.dest == name and round(m.end_time) <= time_ago and (
                    math.isinf(m.start_time) or time_ago < round(m.start_time)
                ):
                    row[name] -= m.rate
                    row[m.source] = row.get(m.source, 0.0) + m.rate

            # 2. pulses: happen in one generation only, in the order of the file
            for pulse in graph.pulses:
                if pulse.dest == name and g == to_generation(pulse.time, total):
                    stay = 1.0 - sum(pulse.proportions)
                    row = {source: f * stay for source, f in row.items()}
                    for source, p in zip(pulse.sources, pulse.proportions):
                        row[source] = row.get(source, 0.0) + p

            # 3. split / merge: a population that did not exist in the previous
            #    generation takes its parents from its ancestors
            parents = {}
            for source, fraction in row.items():
                if source in sizes[g - 1]:
                    origin = {source: 1.0}
                else:
                    origin = dict(zip(graph[source].ancestors, graph[source].proportions))
                for old, p in origin.items():
                    parents[old] = parents.get(old, 0.0) + fraction * p
            current[name] = parents
        result.append(current)
    return result
