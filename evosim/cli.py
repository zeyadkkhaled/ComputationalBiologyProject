"""Command line of the simulator: `evosim run` and `evosim plot`."""

import argparse
import csv
import math
import secrets
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from evosim.model import demes_demography, fixed_demography, run_model
from evosim.plots import allele_colours, plot_by_allele, plot_by_replicate, select
from evosim.simulation import outcomes, save_csv

COLUMNS = ["replicate", "generation", "population", "allele", "frequency"]


# ---------- reading the values the user types ----------

def positive_int(text):
    try:
        value = int(text)
    except ValueError:
        value = 0
    if value < 1:
        raise argparse.ArgumentTypeError(f"{text!r} is not a whole number of at least 1")
    return value


def seed_number(text):
    try:
        value = int(text)
    except ValueError:
        value = -1
    if value < 0:
        raise argparse.ArgumentTypeError(f"{text!r} is not a whole number of at least 0")
    return value


def number(text):
    try:
        value = float(text)
    except ValueError:
        value = math.nan
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"{text!r} is not a number")
    return value


def allele_list(text):
    """Read "A=0.8,a=0.2" into {"A": 0.8, "a": 0.2}."""
    result = {}
    for part in text.split(","):
        name, equals, value = part.partition("=")
        name = name.strip()
        if not equals or not name or ":" in name:
            raise argparse.ArgumentTypeError(
                f"{part!r} should look like NAME=FREQUENCY, for example A=0.5")
        if name in result:
            raise argparse.ArgumentTypeError(f"allele {name!r} is given twice")
        result[name] = number(value)
        if not 0 <= result[name] <= 1:
            raise argparse.ArgumentTypeError(f"frequency of {name!r} must be between 0 and 1")
    if not math.isclose(sum(result.values()), 1, abs_tol=1e-9):
        raise argparse.ArgumentTypeError(
            f"frequencies add up to {sum(result.values()):g}, they must add up to 1")
    return result


def split_setting(text, form):
    """Split "b:B:50:0.1" at the colons and check that it has the right form."""
    parts = [part.strip() for part in text.split(":")]
    if len(parts) != len(form.split(":")) or not all(parts):
        raise argparse.ArgumentTypeError(f"{text!r} should look like {form}")
    return parts


def introduction(text):
    """Read "b:B:50:0.1" into ("b", ("B", 50, 0.1))."""
    allele, population, generation, frequency = split_setting(
        text, "ALLELE:POPULATION:GENERATION:FREQUENCY")
    if "=" in allele or "," in allele:
        raise argparse.ArgumentTypeError(f"{allele!r} is not a valid allele name")
    return allele, (population, positive_int(generation), number(frequency))


def mutation(text):
    """Read "a:0.001:0.0001" into ("a", (0.001, 0.0001))."""
    allele, forward, reverse = split_setting(text, "ALLELE:FORWARD:REVERSE")
    return allele, (number(forward), number(reverse))


def selection(text):
    """Read "a:0.05" into ("a", 0.05)."""
    allele, coefficient = split_setting(text, "ALLELE:COEFFICIENT")
    return allele, number(coefficient)


def by_allele(pairs, option):
    """Turn repeated options into {allele: values}; each allele at most once."""
    result = dict(pairs)
    if len(result) < len(pairs):
        raise ValueError(f"{option} is given twice for the same allele")
    return result


def build_parser():
    parser = argparse.ArgumentParser(
        prog="evosim", description="Simulate how allele frequencies change over generations.")
    commands = parser.add_subparsers(dest="command", required=True)

    run = commands.add_parser("run", help="run a simulation, save the results and plot them")
    where = run.add_mutually_exclusive_group(required=True)
    where.add_argument("--size", type=positive_int, metavar="N",
                       help="one population of N individuals, whose size never changes")
    where.add_argument("--demes", metavar="FILE", help="read the populations from a Demes file")
    run.add_argument("--generations", type=positive_int, metavar="G",
                     help="generations to simulate (default with --demes: up to the present)")
    run.add_argument("--alleles", type=allele_list, required=True, metavar="A=0.5,a=0.5",
                     help="alleles and their frequencies in generation 0; the first allele "
                          "is the wild type")
    run.add_argument("--introduce", type=introduction, action="append", default=[],
                     metavar="ALLELE:POPULATION:GENERATION:FREQUENCY",
                     help="add a new allele later, in one population; it replaces part of the "
                          "wild type (can be repeated)")
    run.add_argument("--mutation", type=mutation, action="append", default=[],
                     metavar="ALLELE:FORWARD:REVERSE",
                     help="mutation rates per generation: forward is wild type to ALLELE, "
                          "reverse is ALLELE to wild type (can be repeated)")
    run.add_argument("--selection", type=selection, action="append", default=[],
                     metavar="ALLELE:COEFFICIENT",
                     help="selection against the wild type: above 0 is beneficial, 0 neutral, "
                          "below 0 deleterious (can be repeated)")
    run.add_argument("--replicates", type=positive_int, default=10, metavar="R",
                     help="independent runs (default: 10)")
    run.add_argument("--seed", type=seed_number, metavar="S",
                     help="the same seed gives the same results with the same numpy version "
                          "(default: a random seed, which is printed)")
    run.add_argument("--output", type=Path, default=Path("results"), metavar="FOLDER",
                     help="folder for the results (default: results)")
    run.set_defaults(function=run_command)

    plot = commands.add_parser("plot", help="plot part of a saved results.csv")
    plot.add_argument("csv", type=Path, help="a results.csv written by `evosim run`")
    plot.add_argument("--population", action="append", metavar="NAME", help="can be repeated")
    plot.add_argument("--allele", action="append", metavar="NAME", help="can be repeated")
    plot.add_argument("--replicate", action="append", type=positive_int, metavar="R",
                      help="can be repeated")
    plot.add_argument("--by", choices=["allele", "replicate"], default="allele",
                      help="one panel per allele (default) or one panel per replicate")
    plot.add_argument("--output", type=Path, default=Path("plot.png"), metavar="FILE",
                      help="picture to write: .png, .pdf or .svg (default: plot.png)")
    plot.set_defaults(function=plot_command)
    return parser


# ---------- the two commands ----------

def print_outcomes(results, last):
    """Count the replicates in which each allele was fixed, lost or neither."""
    counts = Counter((r["population"], r["allele"], r["outcome"]) for r in results)
    pairs = list(dict.fromkeys((r["population"], r["allele"]) for r in results))
    wide_p = max(len("population"), *(len(p) for p, _ in pairs))
    wide_a = max(len("allele"), *(len(a) for _, a in pairs))
    print(f"\nOutcomes at generation {last} (number of replicates)")
    print(f"{'population':<{wide_p}}  {'allele':<{wide_a}}  fixed  lost  segregating")
    for population, allele in pairs:
        fixed, lost, other = (counts[population, allele, status]
                              for status in ("fixed", "lost", "still segregating"))
        print(f"{population:<{wide_p}}  {allele:<{wide_a}}  {fixed:>5}  {lost:>4}  {other:>11}")


def run_command(args):
    if args.size is not None:
        if args.generations is None:
            raise ValueError("--size also needs --generations")
        sizes, parents = fixed_demography(args.size, args.generations)
    else:
        sizes, parents = demes_demography(args.demes, args.generations)

    introductions = by_allele(args.introduce, "--introduce")
    mutations = by_allele(args.mutation, "--mutation")
    coefficients = by_allele(args.selection, "--selection")
    # an introduced allele does not have to be in --alleles: it starts at 0
    start = dict(args.alleles)
    for allele in introductions:
        start.setdefault(allele, 0.0)
    seed = args.seed if args.seed is not None else secrets.randbelow(2 ** 32)

    # make the folder first: a bad path should not waste a long simulation
    args.output.mkdir(parents=True, exist_ok=True)
    rows = run_model(sizes, parents, start, args.replicates, seed,
                     introductions, mutations, coefficients)
    results = outcomes(rows)

    save_csv(rows, args.output / "results.csv")
    save_csv(results, args.output / "outcomes.csv")
    plot_by_allele(rows).savefig(args.output / "by_allele.png", dpi=150)
    plot_by_replicate(rows).savefig(args.output / "by_replicate.png", dpi=150)

    print(f"Simulated {len(sizes) - 1} generations, {args.replicates} replicates, seed {seed}")
    print(f"numpy version {np.__version__}")  # the same seed needs the same version
    print_outcomes(results, len(sizes) - 1)
    print(f"\nSaved results.csv, outcomes.csv, by_allele.png and by_replicate.png "
          f"in {args.output}")


def read_results(path):
    """Read a results.csv back into the rows that simulate() returned."""
    with open(path, newline="") as file:
        reader = csv.DictReader(file)
        if reader.fieldnames != COLUMNS:
            raise ValueError(f"{path} is not a results file: its columns should be "
                             f"{', '.join(COLUMNS)}")
        try:
            rows = [{**row, "replicate": int(row["replicate"]),
                     "generation": int(row["generation"]),
                     "frequency": float(row["frequency"])} for row in reader]
        except (TypeError, ValueError):
            raise ValueError(f"{path} has a value that is not a number on line "
                             f"{reader.line_num}") from None
    if not rows:
        raise ValueError(f"{path} has no results")
    return rows


def plot_command(args):
    if args.output.suffix.lower() not in (".png", ".pdf", ".svg"):
        raise ValueError("--output must end in .png, .pdf or .svg")
    everything = read_results(args.csv)
    colours = allele_colours(everything)  # a filter must not change the colours
    rows = select(everything, args.population, args.allele, args.replicate)
    draw = plot_by_allele if args.by == "allele" else plot_by_replicate
    args.output.parent.mkdir(parents=True, exist_ok=True)
    draw(rows, colours=colours).savefig(args.output, dpi=150)
    print(f"Saved {args.output}")


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        args.function(args)
    except (ValueError, OSError) as error:
        print(f"evosim: error: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
