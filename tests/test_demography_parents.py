from pathlib import Path

import pytest

from evosim.demography import load_demography, parent_proportions, population_sizes

EXAMPLES = Path(__file__).parent.parent / "examples"


def parents_of(name, generations=None):
    graph = load_demography(EXAMPLES / name)
    sizes = population_sizes(graph, generations)
    return sizes, parent_proportions(graph, sizes)


@pytest.mark.parametrize("name", [
    "constant.yaml", "exponential.yaml", "split_merge.yaml", "migration_pulse.yaml",
])
def test_fractions_add_up_to_one(name):
    sizes, parents = parents_of(name, 250)
    for g in range(1, len(sizes)):
        assert parents[g].keys() == sizes[g].keys()
        for row in parents[g].values():
            assert sum(row.values()) == pytest.approx(1.0)
            assert set(row) <= set(sizes[g - 1])


def test_split_and_merge():
    _, parents = parents_of("split_merge.yaml")
    assert parents[1] == {"B": {"ancestor": 1.0}, "C": {"ancestor": 1.0}}
    assert parents[2] == {"B": {"B": 1.0}, "C": {"C": 1.0}}
    assert parents[151]["D"] == pytest.approx({"B": 0.6, "C": 0.4})


def test_migration():
    _, parents = parents_of("migration_pulse.yaml")
    assert parents[10]["B"] == pytest.approx({"B": 0.99, "C": 0.01})
    assert parents[10]["C"] == pytest.approx({"C": 0.99, "B": 0.01})


def test_pulse_happens_once():
    # pulse 30 generations ago = generation 70 of 100
    _, parents = parents_of("migration_pulse.yaml", 120)
    assert parents[70]["C"] == pytest.approx({"C": 0.99 * 0.8, "B": 0.01 * 0.8 + 0.2})
    assert parents[71]["C"] == pytest.approx({"C": 0.99, "B": 0.01})
