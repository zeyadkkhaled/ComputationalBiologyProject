# Simulation engine: genetic drift

Code: `evosim/simulation.py`

## The model (Wright-Fisher)

- A population has N individuals. Each carries one copy of one allele
  (an allele is a version of a gene, for example `A` or `a`).
- Each generation is a new set of N individuals. Each one copies the allele of
  a randomly chosen parent from the previous generation.
- Because the choice is random, frequencies change by chance. This is
  **genetic drift**. It is stronger in small populations.

## Equation

If the alleles have frequencies `p_1 ... p_k` in the parents, the number of
copies of each allele in the next generation is

    (n_1, ..., n_k) ~ Multinomial(N, (p_1, ..., p_k))

and the new frequency of allele `i` is `n_i / N`.

On average the frequency stays the same, and the size of the random change is
given by the variance `p_i (1 - p_i) / N`.

## Fixed and lost

At the last generation an allele is **fixed** if its frequency is 1, **lost**
if it is 0, and **still segregating** otherwise. Without mutation or migration,
a fixed or lost allele stays that way.

## How to use it

Fixed population size:

```python
from evosim.simulation import simulate_fixed, outcomes, save_csv

rows = simulate_fixed(size=50, start_frequencies={"A": 0.5, "a": 0.5},
                      generations=100, replicates=5, seed=42)
print(outcomes(rows))
save_csv(rows, "results.csv")
```

With a demes file (see `demography.md`):

```python
from evosim.demography import load_demography, population_sizes, parent_proportions
from evosim.simulation import simulate

graph = load_demography("examples/split_merge.yaml")
sizes = population_sizes(graph)
rows = simulate(sizes, parent_proportions(graph, sizes),
                {"A": 0.5, "a": 0.5}, replicates=5, seed=42)
```

All populations present in generation 0 start with the same frequencies. The
same seed gives the same results.

## Results format

One row per replicate, generation, population and allele:

| replicate | generation | population | allele | frequency |
|---|---|---|---|---|
| 1 | 0 | pop | A | 0.50 |
| 1 | 0 | pop | a | 0.50 |
| 1 | 10 | pop | A | 0.42 |
| 1 | 10 | pop | a | 0.58 |

## Adding mutation and selection

`simulate` and `simulate_fixed` accept a function
`change_frequencies(frequencies, generation, population)`. It receives the
parents' frequencies (an array in the same order as `start_frequencies`) and
returns new ones, before the random sampling.

## Worked example

    python -m examples.simulation_example

It runs 5 replicates of a population of 50 for 100 generations, starting at
50% `A`. In replicate 1 allele `A` is lost; in replicate 2 it is fixed.
