from pathlib import Path

import pytest

from evosim.demography import load_demography, to_generation, total_generations

EXAMPLES = Path(__file__).parent.parent / "examples"


@pytest.mark.parametrize("name, expected", [
    ("constant.yaml", 0),
    ("exponential.yaml", 100),
    ("split_merge.yaml", 200),
    ("migration_pulse.yaml", 100),
])
def test_total_generations(name, expected):
    graph = load_demography(EXAMPLES / name)
    assert total_generations(graph) == expected


def test_to_generation():
    assert to_generation(200, 200) == 0
    assert to_generation(50, 200) == 150
    assert to_generation(0, 200) == 200


def test_years_are_converted(tmp_path):
    path = tmp_path / "years.yaml"
    path.write_text(
        "time_units: years\n"
        "generation_time: 25\n"
        "demes:\n"
        "  - name: A\n"
        "    epochs:\n"
        "      - {start_size: 100, end_time: 2500}\n"
        "      - {start_size: 200, end_time: 0}\n"
    )
    assert total_generations(load_demography(path)) == 100
