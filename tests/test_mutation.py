import numpy as np
import pytest

from evosim.alleles import apply_mutation


def test_forward_mutation():
    result = apply_mutation(
        [0.8, 0.2],
        [0.1],
        [0.0]
    )

    np.testing.assert_allclose(result, [0.72, 0.28])


def test_reverse_mutation():
    result = apply_mutation(
        [0.8, 0.2],
        [0.0],
        [0.1]
    )

    np.testing.assert_allclose(result, [0.82, 0.18])


def test_bidirectional_mutation():
    result = apply_mutation(
        [0.7, 0.2, 0.1],
        [0.01, 0.03],
        [0.02, 0.05]
    )

    np.testing.assert_allclose(result, [0.681, 0.203, 0.116])


def test_no_mutation():
    result = apply_mutation(
        [0.7, 0.2, 0.1],
        [0.0, 0.0],
        [0.0, 0.0]
    )

    np.testing.assert_allclose(result, [0.7, 0.2, 0.1])


def test_complete_forward_mutation():
    result = apply_mutation(
        [1.0, 0.0],
        [1.0],
        [0.0]
    )

    np.testing.assert_allclose(result, [0.0, 1.0])


def test_complete_reverse_mutation():
    result = apply_mutation(
        [0.0, 1.0],
        [0.0],
        [1.0]
    )

    np.testing.assert_allclose(result, [1.0, 0.0])


def test_frequency_conservation():
    result = apply_mutation(
        [0.4, 0.3, 0.2, 0.1],
        [0.01, 0.02, 0.03],
        [0.04, 0.05, 0.06]
    )

    assert result.sum() == pytest.approx(1.0)
    assert np.all(result >= 0)


def test_mutation_before_start_time():
    result = apply_mutation(
        [1.0, 0.0, 0.0],
        [0.1, 0.2],
        [0.0, 0.0],
        generation=10,
        start_times=[0, 50]
    )

    np.testing.assert_allclose(result, [0.9, 0.1, 0.0])


def test_mutation_at_start_time():
    result = apply_mutation(
        [1.0, 0.0, 0.0],
        [0.1, 0.2],
        [0.0, 0.0],
        generation=50,
        start_times=[0, 50]
    )

    np.testing.assert_allclose(result, [0.7, 0.1, 0.2])


def test_original_frequencies_unchanged():
    frequencies = np.array([0.8, 0.2])

    apply_mutation(frequencies, [0.1], [0.05])

    np.testing.assert_allclose(frequencies, [0.8, 0.2])


@pytest.mark.parametrize("forward, reverse", [
    ([-0.1], [0.0]),
    ([0.0], [-0.1]),
    ([1.1], [0.0]),
    ([0.0], [1.1]),
    ([np.nan], [0.0]),
    ([0.0], [np.inf]),
    ([0.1, 0.2], [0.0]),
])
def test_invalid_mutation_rates(forward, reverse):
    with pytest.raises(ValueError):
        apply_mutation([0.8, 0.2], forward, reverse)


def test_excessive_forward_mutation():
    with pytest.raises(ValueError):
        apply_mutation(
            [0.7, 0.2, 0.1],
            [0.8, 0.6],
            [0.0, 0.0]
        )


def test_missing_generation():
    with pytest.raises(ValueError):
        apply_mutation(
            [1.0, 0.0],
            [0.1],
            [0.0],
            start_times=[10]
        )


def test_invalid_start_times():
    with pytest.raises(ValueError):
        apply_mutation(
            [1.0, 0.0],
            [0.1],
            [0.0],
            generation=5,
            start_times=[-1]
        )