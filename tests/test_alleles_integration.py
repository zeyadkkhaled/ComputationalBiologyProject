from pathlib import Path

import numpy as np
import pytest

from evosim.alleles import make_frequency_change
from evosim.simulation import simulate, simulate_fixed
from evosim.demography import (
    load_demography,
    population_sizes,
    parent_proportions,
)


EXAMPLES = Path(__file__).parent.parent / "examples"


def test_combined_selection_and_mutation():
    change = make_frequency_change(
        selection_coefficients=[0.2],
        forward_rates=[0.1],
        reverse_rates=[0.05]
    )

    result = change(
        np.array([0.5, 0.5]),
        1,
        "pop"
    )

    # Selection followed by mutation.
    selected_wt = 0.5 / 1.1
    selected_a = 0.6 / 1.1

    expected_wt = selected_wt * 0.9 + selected_a * 0.05
    expected_a = selected_a * 0.95 + selected_wt * 0.1

    np.testing.assert_allclose(
        result,
        [expected_wt, expected_a]
    )


def test_neutral_matches_genetic_drift():
    start = {"WT": 0.7, "A": 0.3}

    change = make_frequency_change(
        selection_coefficients=[0.0],
        forward_rates=[0.0],
        reverse_rates=[0.0]
    )

    original = simulate_fixed(
        100, start, 20, seed=42
    )

    integrated = simulate_fixed(
        100, start, 20,
        seed=42,
        change_frequencies=change
    )

    assert original == integrated


def test_integrated_reproducibility():
    change = make_frequency_change(
        selection_coefficients=[0.02, -0.02],
        forward_rates=[0.01, 0.02],
        reverse_rates=[0.001, 0.002]
    )

    start = {"WT": 0.7, "A": 0.2, "B": 0.1}

    first = simulate_fixed(
        100, start, 50, 3,
        seed=42,
        change_frequencies=change
    )

    second = simulate_fixed(
        100, start, 50, 3,
        seed=42,
        change_frequencies=change
    )

    assert first == second


def test_complete_mutation_in_simulation():
    change = make_frequency_change(
        selection_coefficients=[0.0],
        forward_rates=[1.0],
        reverse_rates=[0.0]
    )

    rows = simulate_fixed(
        100,
        {"WT": 1.0, "A": 0.0},
        1,
        seed=42,
        change_frequencies=change
    )

    result = {
        row["allele"]: row["frequency"]
        for row in rows
        if row["generation"] == 1
    }

    assert result == {"WT": 0.0, "A": 1.0}


@pytest.mark.parametrize("name", [
    "constant.yaml",
    "exponential.yaml",
    "split_merge.yaml",
    "migration_pulse.yaml",
])
def test_alleles_with_demography(name):
    graph = load_demography(EXAMPLES / name)

    sizes = population_sizes(graph, 210)
    parents = parent_proportions(graph, sizes)

    change = make_frequency_change(
        selection_coefficients=[0.02, -0.02],
        forward_rates=[0.001, 0.002],
        reverse_rates=[0.0001, 0.0002]
    )

    rows = simulate(
        sizes,
        parents,
        {"WT": 0.7, "A": 0.2, "B": 0.1},
        seed=42,
        change_frequencies=change
    )

    totals = {}

    for row in rows:
        key = (row["generation"], row["population"])

        assert 0 <= row["frequency"] <= 1

        totals[key] = totals.get(key, 0) + row["frequency"]

    assert len(totals) == sum(len(group) for group in sizes)

    for total in totals.values():
        assert total == pytest.approx(1.0)
def test_introduction_at_generation_zero():
    introductions = [
        {
            "start_time": 0,
            "population": "pop",
            "allele_index": 1,
            "initial_frequency": 0.2
        }
    ]

    rows = simulate_fixed(
        100,
        {"WT": 1.0, "A": 0.0},
        10,
        seed=42,
        introductions=introductions
    )

    result = {
        r["allele"]: r["frequency"]
        for r in rows
        if r["generation"] == 0
    }

    assert result == pytest.approx({"WT": 0.8, "A": 0.2})


def test_scheduled_introduction():
    introductions = [
        {
            "start_time": 10,
            "population": "pop",
            "allele_index": 1,
            "initial_frequency": 0.1
        }
    ]

    rows = simulate_fixed(
        100,
        {"WT": 1.0, "A": 0.0},
        20,
        seed=42,
        introductions=introductions
    )

    allele_a = {
        r["generation"]: r["frequency"]
        for r in rows
        if r["allele"] == "A"
    }

    for g in range(10):
        assert allele_a[g] == 0.0

    assert allele_a[10] == pytest.approx(0.1)


def test_introduction_in_specific_population():
    graph = load_demography(EXAMPLES / "split_merge.yaml")

    sizes = population_sizes(graph)
    parents = parent_proportions(graph, sizes)

    introductions = [
        {
            "start_time": 10,
            "population": "B",
            "allele_index": 1,
            "initial_frequency": 0.2
        }
    ]

    rows = simulate(
        sizes,
        parents,
        {"WT": 1.0, "A": 0.0},
        seed=42,
        introductions=introductions
    )

    result = {
        r["population"]: r["frequency"]
        for r in rows
        if r["generation"] == 10 and r["allele"] == "A"
    }

    assert result["B"] == pytest.approx(0.2)
    assert result["C"] == 0.0


def test_introduction_with_mutation_and_selection():
    change = make_frequency_change(
        selection_coefficients=[0.02],
        forward_rates=[0.1],
        reverse_rates=[0.01],
        start_times=[10]
    )

    introductions = [
        {
            "start_time": 10,
            "population": "pop",
            "allele_index": 1,
            "initial_frequency": 0.1
        }
    ]

    rows = simulate_fixed(
        1000,
        {"WT": 1.0, "A": 0.0},
        30,
        seed=42,
        change_frequencies=change,
        introductions=introductions
    )

    allele_a = {
        r["generation"]: r["frequency"]
        for r in rows
        if r["allele"] == "A"
    }

    assert all(allele_a[g] == 0 for g in range(10))
    assert allele_a[10] == pytest.approx(0.1)


def test_introduction_in_every_replicate():
    introductions = [
        {
            "start_time": 5,
            "population": "pop",
            "allele_index": 1,
            "initial_frequency": 0.2
        }
    ]

    rows = simulate_fixed(
        100,
        {"WT": 1.0, "A": 0.0},
        10,
        replicates=5,
        seed=42,
        introductions=introductions
    )

    frequencies = [
        r["frequency"]
        for r in rows
        if r["generation"] == 5 and r["allele"] == "A"
    ]

    assert frequencies == pytest.approx([0.2] * 5)


@pytest.mark.parametrize("time, population", [
    (-1, "pop"),
    (20, "pop"),
    (5, "unknown"),
])
def test_invalid_introduction_event(time, population):
    introductions = [
        {
            "start_time": time,
            "population": population,
            "allele_index": 1,
            "initial_frequency": 0.1
        }
    ]

    with pytest.raises(ValueError):
        simulate_fixed(
            100,
            {"WT": 1.0, "A": 0.0},
            10,
            seed=42,
            introductions=introductions
        )