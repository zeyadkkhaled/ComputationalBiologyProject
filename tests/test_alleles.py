import numpy as np
import pytest

from evosim.alleles import validate_frequencies, introduce_allele


def test_multiple_alleles():
    frequencies = [0.7, 0.2, 0.1]
    result = validate_frequencies(frequencies)

    np.testing.assert_allclose(result, frequencies)


def test_two_alleles():
    result = validate_frequencies([0.6, 0.4])

    np.testing.assert_allclose(result, [0.6, 0.4])


def test_fixed_allele():
    result = validate_frequencies([1.0, 0.0, 0.0])

    np.testing.assert_allclose(result, [1.0, 0.0, 0.0])


@pytest.mark.parametrize("frequencies", [
    [-0.1, 1.1],
    [0.8, 0.5],
    [0.2, 0.3],
    [],
    [np.nan, 0.5],
    [np.inf, 0.0],
    [[0.5, 0.5]],
])
def test_invalid_frequencies(frequencies):
    with pytest.raises(ValueError):
        validate_frequencies(frequencies)
        
def test_allele_introduction():
    populations = {
        "Egypt": [0.8, 0.2, 0.0],
        "Germany": [0.7, 0.3, 0.0]
    }

    result = introduce_allele(
        populations, 50, 50, "Egypt", 2, 0.05
    )

    np.testing.assert_allclose(result["Egypt"], [0.75, 0.2, 0.05])
    np.testing.assert_allclose(result["Germany"], [0.7, 0.3, 0.0])


@pytest.mark.parametrize("generation", [49, 51])
def test_no_introduction_at_other_generations(generation):
    populations = {"Egypt": [1.0, 0.0]}

    result = introduce_allele(
        populations, generation, 50, "Egypt", 1, 0.1
    )

    np.testing.assert_allclose(result["Egypt"], [1.0, 0.0])


def test_introduction_at_generation_zero():
    populations = {"Egypt": [1.0, 0.0]}

    result = introduce_allele(
        populations, 0, 0, "Egypt", 1, 0.1
    )

    np.testing.assert_allclose(result["Egypt"], [0.9, 0.1])


def test_original_population_unchanged():
    populations = {"Egypt": np.array([1.0, 0.0])}

    introduce_allele(populations, 10, 10, "Egypt", 1, 0.1)

    np.testing.assert_allclose(populations["Egypt"], [1.0, 0.0])


def test_unknown_population():
    populations = {"Egypt": [1.0, 0.0]}

    with pytest.raises(ValueError):
        introduce_allele(populations, 10, 10, "Germany", 1, 0.1)


def test_invalid_allele_index():
    populations = {"Egypt": [1.0, 0.0]}

    with pytest.raises(ValueError):
        introduce_allele(populations, 10, 10, "Egypt", 2, 0.1)


def test_insufficient_wild_type():
    populations = {"Egypt": [0.1, 0.9, 0.0]}

    with pytest.raises(ValueError):
        introduce_allele(populations, 10, 10, "Egypt", 2, 0.2)


def test_existing_allele():
    populations = {"Egypt": [0.8, 0.2]}

    with pytest.raises(ValueError):
        introduce_allele(populations, 10, 10, "Egypt", 1, 0.1)


def test_invalid_start_time():
    populations = {"Egypt": [1.0, 0.0]}

    with pytest.raises(ValueError):
        introduce_allele(populations, 10, -1, "Egypt", 1, 0.1)
