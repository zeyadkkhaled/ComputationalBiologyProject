# Evolutionary Simulator

Simulates how the frequencies of alleles change over generations, by genetic
drift (Wright-Fisher model), mutation and natural selection, in populations that
change size, split, merge and exchange migrants. Populations are described in standard
[Demes](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html)
files. The program saves a table of results, reports which alleles were fixed
or lost, and draws plots.

## Install

You need Python 3.10 or newer and Git. In a terminal:

    python -m venv evosim-env

Activate the environment. On macOS or Linux:

    source evosim-env/bin/activate

On Windows (PowerShell):

    evosim-env\Scripts\Activate.ps1

Then install directly from this repository:

    pip install git+https://github.com/zeyadkkhaled/ComputationalBiologyProject.git

This also installs `numpy`, `demes` and `matplotlib`. Check that it works:

    evosim --help

If your system has no `python` command, use `python3` in the first line.

## First run

One population of 50 individuals for 100 generations, starting with 50% of each
allele, repeated 5 times:

    evosim run --size 50 --generations 100 --alleles A=0.5,a=0.5 --replicates 5 --seed 42

It prints how many replicates ended with each allele fixed (frequency 1), lost
(frequency 0) or still segregating, and writes four files in the folder
`results`:

| File | Content |
|---|---|
| `results.csv` | frequency for every replicate, generation, population and allele |
| `outcomes.csv` | `fixed`, `lost` or `still segregating` for every replicate, population and allele |
| `by_allele.png` | one panel per population and allele, one line per replicate, with their mean |
| `by_replicate.png` | one panel per population and replicate (first 4), one line per allele |

Running the same command again gives the same `results.csv`. On another computer
it does too if both have the same version of numpy, which is printed with the
results: other versions may draw different random numbers from the same seed. To
install a certain version, use for example `pip install numpy==2.4.6`.

A new run replaces the files in the folder, so use `--output` to keep several
runs.

## Run with a Demes file

The example files are in the repository, so download it first:

    git clone https://github.com/zeyadkkhaled/ComputationalBiologyProject.git
    cd ComputationalBiologyProject
    evosim run --demes examples/split_merge.yaml --alleles A=0.6,a=0.4 --seed 7 --output split

![Frequencies in a population that splits and merges](docs/images/split_merge.png)

The ancestor splits into B and C after generation 0. They drift apart, then
merge into D after generation 150.

## Add mutation, selection and new alleles

    evosim run --demes examples/split_merge.yaml --alleles A=0.9,a=0.1 --introduce b:B:50:0.1 --mutation a:1e-4:1e-5 --selection a:-0.02 --selection b:0.05 --seed 7 --output selection

- `A` is the wild type, because it is the first allele.
- `b` appears in population B in generation 50, in 10% of the individuals.
- `A` mutates to `a` with probability 0.0001 per generation, and `a` back to `A`
  with probability 0.00001.
- `a` is deleterious (-0.02) and `b` is beneficial (0.05).

![A deleterious allele, and a beneficial allele introduced in B](docs/images/selection.png)

`b` rises in B from generation 50, never appears in C, and reaches D when B and C
merge. `a` tends to disappear.

## Options of `evosim run`

| Option | Meaning |
|---|---|
| `--size N` | one population (called `pop`) of constant size N |
| `--demes FILE` | read the populations from a Demes file; use this or `--size` |
| `--generations G` | generations to simulate; required with `--size` and for Demes files without events, otherwise the file decides |
| `--alleles A=0.5,a=0.5` | two or more alleles with their frequencies in generation 0; they must add up to 1. The first one is the wild type |
| `--introduce ALLELE:POPULATION:GENERATION:FREQUENCY` | a new allele that appears later, in one population, and replaces that part of the wild type. The generation is 1 or later |
| `--mutation ALLELE:FORWARD:REVERSE` | mutation probabilities per generation, from wild type to ALLELE and back |
| `--selection ALLELE:COEFFICIENT` | selection against the wild type: above 0 beneficial, 0 neutral, below 0 deleterious, at least -1 |
| `--replicates R` | independent repeats, default 10 |
| `--seed S` | same seed and numpy version, same results; if you leave it out, a random seed is chosen and printed |
| `--output FOLDER` | where to save, default `results` |

`--introduce`, `--mutation` and `--selection` can be repeated, once per allele.
Mutation cannot create an introduced allele until the generation after it appears.

With a Demes file, all populations that exist in generation 0 start with the
same frequencies.

## Plot part of the results

`evosim plot` draws a saved `results.csv` again. The filters can be repeated:

    evosim plot results/results.csv --allele A --replicate 1 --replicate 2 --output some.png
    evosim plot split/results.csv --population B --by replicate --output B.pdf

`--by allele` (default) gives one panel per allele, `--by replicate` one panel
per replicate. The output can be `.png`, `.pdf` or `.svg`.

## How it works

| Page | Explains |
|---|---|
| [docs/simulation.md](docs/simulation.md) | the Wright-Fisher model, drift, fixed and lost alleles, use from Python |
| [docs/demography.md](docs/demography.md) | Demes files, population sizes, splits, mergers, migration and pulses |
| [docs/interface.md](docs/interface.md) | the plots, the mean, and a check of the simulator against theory |

## Run the tests

In the downloaded repository, with the environment active:

    pip install ".[test]"
    python -m pytest
