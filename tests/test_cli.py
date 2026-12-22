import csv
from pathlib import Path

import pytest

from evosim.cli import allele_list, main

EXAMPLES = Path(__file__).parent.parent / "examples"
FIXED = ["run", "--size", "50", "--generations", "20", "--alleles", "A=0.5,a=0.5",
         "--replicates", "3", "--seed", "1"]


def read(path):
    with open(path, newline="") as file:
        return list(csv.DictReader(file))


def test_run_saves_everything(tmp_path, capsys):
    assert main(FIXED + ["--output", str(tmp_path / "new" / "out")]) == 0
    out = tmp_path / "new" / "out"
    rows = read(out / "results.csv")
    assert list(rows[0]) == ["replicate", "generation", "population", "allele", "frequency"]
    assert len(rows) == 3 * 21 * 2
    assert len(read(out / "outcomes.csv")) == 3 * 2
    for name in ["by_allele.png", "by_replicate.png"]:
        assert (out / name).read_bytes().startswith(b"\x89PNG")
    assert "seed 1" in capsys.readouterr().out


def test_same_seed_gives_the_same_file(tmp_path):
    main(FIXED + ["--output", str(tmp_path / "one")])
    main(FIXED + ["--output", str(tmp_path / "two")])
    main(FIXED + ["--seed", "2", "--output", str(tmp_path / "other")])
    one = (tmp_path / "one" / "results.csv").read_bytes()
    assert one == (tmp_path / "two" / "results.csv").read_bytes()
    assert one != (tmp_path / "other" / "results.csv").read_bytes()


def test_random_seed_is_printed_and_repeats_the_run(tmp_path, capsys):
    arguments = ["run", "--size", "50", "--generations", "20", "--alleles", "A=0.5,a=0.5"]
    main(arguments + ["--output", str(tmp_path / "one")])
    seed = capsys.readouterr().out.splitlines()[0].split()[-1]
    main(arguments + ["--seed", seed, "--output", str(tmp_path / "two")])
    assert ((tmp_path / "one" / "results.csv").read_bytes()
            == (tmp_path / "two" / "results.csv").read_bytes())


@pytest.mark.parametrize("name, generations, last", [
    ("constant.yaml", ["--generations", "30"], 30),
    ("exponential.yaml", [], 100),
    ("split_merge.yaml", [], 200),
    ("migration_pulse.yaml", [], 100),
])
def test_demes_examples(tmp_path, name, generations, last):
    assert main(["run", "--demes", str(EXAMPLES / name), "--alleles", "A=0.6,B=0.3,C=0.1",
                 "--replicates", "2", "--seed", "1", "--output", str(tmp_path)]
                + generations) == 0
    assert read(tmp_path / "results.csv")[-1]["generation"] == str(last)


def test_neutral_fixation_matches_theory(tmp_path):
    # without selection an allele is fixed with probability = its start frequency
    main(["run", "--size", "20", "--generations", "300", "--alleles", "A=0.8,a=0.2",
          "--replicates", "400", "--seed", "1", "--output", str(tmp_path)])
    fixed = [r["allele"] for r in read(tmp_path / "outcomes.csv") if r["outcome"] == "fixed"]
    # standard error is sqrt(0.2 * 0.8 / 400) = 0.02; allow four of them
    assert fixed.count("a") / 400 == pytest.approx(0.2, abs=0.08)


def test_allele_list():
    assert allele_list("A=0.5, a=0.5") == {"A": 0.5, "a": 0.5}


@pytest.mark.parametrize("changes, message", [
    (["--size", "0"], "at least 1"),
    (["--size", "2.5"], "whole number"),
    (["--generations", "0"], "at least 1"),
    (["--replicates", "-1"], "at least 1"),
    (["--seed", "-1"], "at least 0"),
    (["--alleles", "A=0.5,a=0.4"], "must add up to 1"),
    (["--alleles", "A=1.5,a=-0.5"], "between 0 and 1"),
    (["--alleles", "A=nan,a=1"], "not a number"),
    (["--alleles", "A=0.5,A=0.5"], "given twice"),
    (["--alleles", "A,a"], "NAME=FREQUENCY"),
    (["--demes", "x.yaml"], "not allowed with"),
])
def test_bad_options(tmp_path, capsys, changes, message):
    with pytest.raises(SystemExit) as stop:
        main(FIXED + ["--output", str(tmp_path)] + changes)
    assert stop.value.code == 2
    assert message in capsys.readouterr().err


def test_errors_found_later(tmp_path, capsys):
    bad = tmp_path / "bad.yaml"
    bad.write_text("time_units: generations\ndemes: 5\n")
    alleles = ["--alleles", "A=0.5,a=0.5", "--output", str(tmp_path / "out")]
    for arguments, message in [
        (["--size", "10"] + alleles, "also needs --generations"),
        (["--size", "10", "--generations", "5", "--alleles", "A=1"], "at least two alleles"),
        (["--demes", str(tmp_path / "none.yaml")] + alleles, "cannot read"),
        (["--demes", str(bad)] + alleles, "not a valid Demes file"),
        (["--demes", str(EXAMPLES / "constant.yaml")] + alleles, "give the number"),
    ]:
        assert main(["run"] + arguments) == 2
        assert message in capsys.readouterr().err


def test_plot_command(tmp_path, capsys):
    main(["run", "--demes", str(EXAMPLES / "split_merge.yaml"), "--alleles", "A=0.5,a=0.5",
          "--replicates", "2", "--seed", "1", "--output", str(tmp_path)])
    table = str(tmp_path / "results.csv")
    for extra in [[], ["--population", "B", "--allele", "a", "--replicate", "2"],
                  ["--by", "replicate"]]:
        picture = tmp_path / "plot.svg"
        assert main(["plot", table, "--output", str(picture)] + extra) == 0
        assert "<svg" in picture.read_text()
        picture.unlink()

    for arguments, message in [
        ([table, "--population", "X"], "choose from ancestor, B, C, D"),
        ([table, "--output", "x.txt"], "must end in"),
        ([str(tmp_path / "outcomes.csv")], "not a results file"),
        ([str(tmp_path / "none.csv")], "No such file"),
    ]:
        capsys.readouterr()
        assert main(["plot"] + arguments) == 2
        assert message in capsys.readouterr().err
