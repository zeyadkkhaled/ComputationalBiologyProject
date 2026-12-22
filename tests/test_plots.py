import pytest

from evosim.plots import (OTHER, allele_colours, mean_line, plot_by_allele,
                          plot_by_replicate, select)
from evosim.simulation import simulate_fixed


def rows_of(replicates, start=None):
    return simulate_fixed(30, start or {"A": 0.5, "a": 0.5}, 10, replicates, seed=1)


def test_mean_line():
    rows = [{"replicate": r, "generation": g, "population": "pop", "allele": "A",
             "frequency": f}
            for r, values in [(1, [0.5, 0.2]), (2, [0.5, 0.6])]
            for g, f in enumerate(values)]
    generations, means = mean_line(rows, "pop", "A")
    assert generations == [0, 1]
    assert means == pytest.approx([0.5, 0.4])


def test_by_allele_draws_every_replicate_and_the_mean():
    axes = plot_by_allele(rows_of(5)).axes
    assert [ax.get_title(loc="left") for ax in axes] == ["pop: allele A", "pop: allele a"]
    assert [len(ax.lines) for ax in axes] == [6, 6]


def test_by_replicate_says_when_replicates_are_left_out():
    figure = plot_by_replicate(rows_of(6), limit=4)
    assert len(figure.axes) == 4
    assert figure.legends[0].get_title().get_text() == "First 4 of 6 replicates"


def test_select():
    rows = select(rows_of(3), alleles=["a"], replicates=[2])
    assert {(r["allele"], r["replicate"]) for r in rows} == {("a", 2)}
    with pytest.raises(ValueError):
        select(rows, alleles=["A"])


def test_more_than_eight_alleles():
    rows = rows_of(1, {f"a{i}": 0.1 for i in range(10)})
    colours = allele_colours(rows)
    assert colours["a8"] == colours["a9"] == OTHER
    assert len({colours[f"a{i}"] for i in range(8)}) == 8
    plot_by_replicate(rows)


def test_population_of_one_generation_is_visible():
    rows = [row for row in rows_of(1) if row["generation"] == 0]
    assert plot_by_allele(rows).axes[0].lines[0].get_marker() == "o"
