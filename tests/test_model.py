from pathlib import Path

import pytest

from evosim.cli import main
from evosim.model import demes_demography, fixed_demography, run_model

SPLIT = Path(__file__).parent.parent / "examples" / "split_merge.yaml"
NEW = {"a": 1.0, "b": 0.0}


def frequency(rows, allele, population, generation):
    return [r["frequency"] for r in rows if (r["allele"], r["population"], r["generation"])
            == (allele, population, generation)]


def test_introduced_allele_appears_only_there_and_then():
    rows = run_model(*demes_demography(SPLIT), NEW, 5, 1, introductions={"b": ("B", 50, 0.5)})
    assert frequency(rows, "b", "B", 49) == [0] * 5
    assert all(f > 0.3 for f in frequency(rows, "b", "B", 50))
    assert frequency(rows, "b", "C", 150) == [0] * 5
    assert any(f > 0 for f in frequency(rows, "b", "D", 151))


def test_mutation_waits_for_the_introduction():
    rows = run_model(*fixed_demography(1000, 20), NEW, 1, 1,
                     introductions={"b": ("pop", 10, 0.1)}, mutations={"b": (0.1, 0.0)})
    assert frequency(rows, "b", "pop", 9) == [0]
    assert frequency(rows, "b", "pop", 20)[0] > 0.5


def test_selection_comes_before_mutation():
    rows = run_model(*fixed_demography(1_000_000, 1), {"A": 0.5, "a": 0.5}, 1, 1,
                     mutations={"a": (0.0, 0.5)}, selection={"a": 1.0})
    # selection gives 2/3, then half of it mutates back; the other order gives 0.4
    assert frequency(rows, "a", "pop", 1)[0] == pytest.approx(1 / 3, abs=0.01)


def test_selection_follows_theory_in_a_large_population():
    rows = run_model(*fixed_demography(1_000_000, 50), {"A": 0.9, "a": 0.1}, 1, 1,
                     selection={"a": 0.05})
    odds = 0.1 / 0.9 * 1.05 ** 50  # each generation multiplies p / (1 - p) by 1 + s
    assert frequency(rows, "a", "pop", 50)[0] == pytest.approx(odds / (1 + odds), abs=0.02)


def test_mutation_reaches_its_balance():
    # forward and reverse are equal once p = forward / (forward + reverse)
    rows = run_model(*fixed_demography(1_000_000, 200), {"A": 1.0, "a": 0.0}, 1, 1,
                     mutations={"a": (0.03, 0.01)})
    assert frequency(rows, "a", "pop", 200)[0] == pytest.approx(0.75, abs=0.01)


def test_fixed_allele_with_migration_is_not_rejected():
    # fractions such as 0.7 + 0.2 + 0.1 do not add up to exactly 1 on a computer
    sizes = [{"x": 10, "y": 10, "z": 10}] * 3
    row = {"x": 0.7, "y": 0.2, "z": 0.1 + 4e-16}
    parents = [{}] + [{"x": row, "y": row, "z": row}] * 2
    rows = run_model(sizes, parents, {"A": 1.0, "a": 0.0}, selection={"a": 0.1})
    assert frequency(rows, "A", "x", 2) == [1]


BASE = ["run", "--size", "10", "--generations", "5", "--alleles", "A=0.5,a=0.5", "--seed", "1"]


@pytest.mark.parametrize("extra, message", [
    (["--introduce", "b:x:2:0.1"], "population 'x' does not exist"),
    (["--introduce", "b:pop:6:0.1"], "generation 1 to 5"),
    (["--introduce", "b:pop:2:0"], "must be above 0"),
    (["--introduce", "a:pop:2:0.1"], "already exists"),
    (["--introduce", "b:pop:2:1"], "cannot introduce 'b' in generation 2"),
    (["--introduce", "b:pop:2:0.1", "--introduce", "b:pop:3:0.1"], "given twice"),
    (["--mutation", "A:0.1:0.1"], "wild type"),
    (["--mutation", "x:0.1:0.1"], "unknown allele"),
    (["--mutation", "a:1.1:0"], "between 0 and 1"),
    (["--selection", "x:0.1"], "unknown allele"),
    (["--selection", "a:-2"], "below -1"),
])
def test_settings_that_do_not_fit(tmp_path, capsys, extra, message):
    assert main(BASE + ["--output", str(tmp_path)] + extra) == 2
    assert message in capsys.readouterr().err


@pytest.mark.parametrize("extra", [
    ["--introduce", "b:pop:2"], ["--introduce", "b:pop:0:0.1"], ["--introduce", "b=:pop:1:0.1"],
    ["--mutation", "a:0.1"], ["--mutation", "a:x:0"], ["--selection", "a"],
    ["--selection", "a:nan"],
])
def test_settings_with_a_bad_form(tmp_path, extra):
    with pytest.raises(SystemExit) as stop:
        main(BASE + ["--output", str(tmp_path)] + extra)
    assert stop.value.code == 2


def test_everything_together(tmp_path):
    assert main(["run", "--demes", str(SPLIT), "--alleles", "A=0.9,a=0.1", "--seed", "1",
                 "--introduce", "b:B:50:0.1", "--mutation", "a:1e-4:1e-5",
                 "--selection", "a:-0.02", "--selection", "b:0.05", "--replicates", "3",
                 "--output", str(tmp_path)]) == 0
    assert (tmp_path / "by_allele.png").exists()
