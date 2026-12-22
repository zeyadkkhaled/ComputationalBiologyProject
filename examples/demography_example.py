"""Worked example: what the demography module gives for a split and a merge.

Run from the project folder:  python -m examples.demography_example
"""

from pathlib import Path

from evosim.demography import load_demography, parent_proportions, population_sizes

graph = load_demography(Path(__file__).parent / "split_merge.yaml")
sizes = population_sizes(graph)
parents = parent_proportions(graph, sizes)

for g in [1, 150, 151]:
    print("generation", g)
    print("  sizes:  ", sizes[g])
    print("  parents:", parents[g])
