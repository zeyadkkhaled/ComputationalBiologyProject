import numpy as np
import pytest

from evosim.alleles import apply_selection


def test_beneficial_selection():
    result = apply_selection([0.5, 0.5], [0.1])

    assert result[1] > 0.5


def test_deleterious_selection():
    result = apply_selection([0.5, 0.5], [-0.1])

    assert result[1] < 0.5


def test_neutral_selection():
    result = apply_selection(
        [0.7, 0.2, 0.1],
        [0.0, 0.0]
    )

    np.testing.assert_allclose(result, [0.7, 0.2, 0.1])


def test_selection_order():
    result = apply_selection(
        [0.25, 0.25, 0.25, 0.25],
        [0.02, 0.0, -0.02]
    )

    assert result[1] > result[2] > result[3]


def test_exact_selection_values():
    result = apply_selection(
        [0.25, 0.25, 0.25, 0.25],
        [0.02, 0.0, -0.02]
    )

    np.testing.assert_allclose(
        result,
        [0.25, 0.255, 0.25, 0.245]
    )


def test_selection_normalization():
    result = apply_selection(
        [0.5, 0.5],
        [0.2]
    )

    expected = [0.5 / 1.1, 0.6 / 1.1]

    np.testing.assert_allclose(result, expected)


def test_frequency_conservation():
    result = apply_selection(
        [0.4, 0.3, 0.2, 0.1],
        [0.1, -0.05, 0.03]
    )

    assert result.sum() == pytest.approx(1.0)
    assert np.all(result >= 0)


def test_zero_fitness_allele():
    result = apply_selection(
        [0.5, 0.5],
        [-1.0]
    )

    np.testing.assert_allclose(result, [1.0, 0.0])


def test_fixed_allele():
    result = apply_selection(
        [0.0, 1.0],
        [0.2]
    )

    np.testing.assert_allclose(result, [0.0, 1.0])


def test_absent_allele():
    result = apply_selection(
        [1.0, 0.0],
        [0.5]
    )

    np.testing.assert_allclose(result, [1.0, 0.0])


def test_original_frequencies_unchanged():
    frequencies = np.array([0.7, 0.3])

    apply_selection(frequencies, [0.1])

    np.testing.assert_allclose(frequencies, [0.7, 0.3])


def test_zero_mean_fitness():
    with pytest.raises(ValueError):
        apply_selection([0.0, 1.0], [-1.0])


@pytest.mark.parametrize("coefficients", [
    [-1.1],
    [np.nan],
    [np.inf],
    [-np.inf],
    [0.1, 0.2],
    [],
])
def test_invalid_selection_coefficients(coefficients):
    with pytest.raises(ValueError):
        apply_selection([0.7, 0.3], coefficients)