from pathlib import Path

import pytest

from evosim.demography import load_demography, population_sizes

EXAMPLES = Path(__file__).parent.parent / "examples"


def sizes_of(name, generations=None):
    return population_sizes(load_demography(EXAMPLES / name), generations)


def test_constant_size():
    sizes = sizes_of("constant.yaml", 10)
    assert len(sizes) == 11
    assert all(s == {"A": 1000} for s in sizes)


def test_constant_file_needs_generations():
    with pytest.raises(ValueError):
        sizes_of("constant.yaml")


def test_exponential_growth():
    sizes = sizes_of("exponential.yaml")
    assert sizes[0]["A"] == 500
    assert sizes[50]["A"] == 1000   # halfway: 500 * 4 ** 0.5
    assert sizes[100]["A"] == 2000


def test_split_and_merge():
    sizes = sizes_of("split_merge.yaml")
    assert sizes[0] == {"ancestor": 1000}
    assert sizes[1] == {"B": 500, "C": 500}
    assert sizes[150] == {"B": 500, "C": 500}
    assert sizes[151] == {"D": 1000}
    assert sizes[200] == {"D": 1000}
