import numpy as np
import pytest

from evosim.alleles import validate_frequencies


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