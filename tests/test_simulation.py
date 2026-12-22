from pathlib import Path

import pytest

from evosim.demography import load_demography, parent_proportions, population_sizes
from evosim.simulation import outcomes, simulate, simulate_fixed

EXAMPLES = Path(__file__).parent.parent / "examples"
START = {"A": 0.5, "a": 0.5}


def test_same_seed_same_results():
    assert simulate_fixed(100, START, 50, 3, seed=1) == simulate_fixed(100, START, 50, 3, seed=1)


def test_frequencies_add_up_to_one():
    start = {"A": 0.2, "B": 0.3, "C": 0.5}
    rows = simulate_fixed(100, start, 20, seed=1)
    for g in range(21):
        total = sum(r["frequency"] for r in rows if r["generation"] == g)
        assert total == pytest.approx(1.0)


def test_fixed_and_lost():
    rows = simulate_fixed(100, {"A": 1.0, "a": 0.0}, 10, seed=1)
    assert [r["outcome"] for r in outcomes(rows)] == ["fixed", "lost"]


def test_bad_frequencies():
    with pytest.raises(ValueError):
        simulate_fixed(100, {"A": 0.5, "a": 0.1}, 10)


def test_change_frequencies_is_used():
    def only_a(p, generation, population):
        return p * [1, 0]

    rows = simulate_fixed(100, START, 1, seed=1, change_frequencies=only_a)
    assert outcomes(rows)[0]["outcome"] == "fixed"


@pytest.mark.parametrize("name", [
    "constant.yaml", "exponential.yaml", "split_merge.yaml", "migration_pulse.yaml",
])
def test_runs_with_demes_files(name):
    graph = load_demography(EXAMPLES / name)
    sizes = population_sizes(graph, 210)
    rows = simulate(sizes, parent_proportions(graph, sizes), START, seed=1)
    assert rows[-1]["generation"] == 210
