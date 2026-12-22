# Interface and plots

Code: `evosim/cli.py` (commands), `evosim/model.py` (joins the modules),
`evosim/plots.py` (plots). The commands are listed in the [README](../README.md).

## What `evosim run` does

1. Reads the options and checks them. An error stops the program before
   anything is simulated.
2. Gets the population sizes and the parents of each generation, from `--size`
   or from the Demes file ([demography.md](demography.md)).
3. Runs the simulation ([simulation.md](simulation.md)).
4. Saves the tables and plots, and prints the outcomes.

## Order inside one generation

For every population, in every generation after 0:

1. The parents are mixed: migration, pulses, splits and mergers.
2. New alleles are introduced, if it is their generation.
3. Selection.
4. Mutation.
5. Genetic drift: N individuals are drawn at random.

Steps 2 to 4 use the functions of `evosim/alleles.py`: `introduce_allele`, and
`make_frequency_change` for selection followed by mutation. `build_change_frequencies`
in `evosim/model.py` joins them into the one function that `simulate` calls
before drawing. The order is a choice made by this simulator.

## Equations

**Mean of the replicates** (black line in `by_allele.png`). With R replicates,
and `p_r(g)` the frequency of an allele in replicate `r` at generation `g`:

    mean(g) = (p_1(g) + p_2(g) + ... + p_R(g)) / R

**Fixation probability.** Drift does not change the frequency on average, so the
expected frequency always stays at its starting value `p(0)`. After enough
generations every replicate is either fixed (1) or lost (0), and the average of
these ones and zeros is the fraction of replicates that were fixed. Therefore,
without mutation, selection or migration:

    P(allele is fixed) = p(0)

**Expected error.** The fraction measured from R replicates is not exactly
`p(0)`. Its standard error is

    SE = sqrt(p(0) * (1 - p(0)) / R)

and about 95% of the time the measured value is within 2 SE of `p(0)`.

## Worked example: check the simulator against theory

100 individuals, 200 replicates, allele `a` starts at 0.2:

    evosim run --size 100 --generations 500 --alleles A=0.8,a=0.2 --replicates 200 --seed 42 --output drift

Output (other numpy versions may give slightly different counts):

```
Simulated 500 generations, 200 replicates, seed 42
numpy version 2.5.5

Outcomes at generation 500 (number of replicates)
population  allele  fixed  lost  segregating
pop         A         165    34            1
pop         a          34   165            1

Saved results.csv, outcomes.csv, by_allele.png and by_replicate.png in drift
```

![Drift in 200 replicates](images/drift.png)

- Theory: `a` is fixed in a fraction 0.2 of the replicates, about 40 of 200.
- `SE = sqrt(0.2 * 0.8 / 200) = 0.028`, so 2 SE is 0.057, or about 11 replicates.
- Simulation: `a` was fixed in 34 of 200 = 0.17. The difference of 0.03 is close
  to 1 SE, so the result agrees with theory.

In the plot, single replicates move all the way to 0 or 1, but their mean stays
close to the starting frequency.

## Worked example: check selection against theory

With selection coefficient `s`, an allele with frequency `p` is weighted by
`1 + s` and the wild type by 1. Dividing by the total weight gives

    p' = p (1 + s) / (1 + p s)

With two alleles, the ratio `p / (1 - p)` is therefore multiplied by `1 + s` in
every generation. After `g` generations, without drift:

    p(g) / (1 - p(g)) = (1 + s)^g * p(0) / (1 - p(0))

In a very large population drift is tiny, so the simulator should follow this:

    evosim run --size 1000000 --generations 50 --alleles A=0.9,a=0.1 --selection a:0.05 --replicates 1 --seed 1 --output large

- Theory: `1.05^50 * 0.1 / 0.9 = 1.274`, so `p(50) = 1.274 / 2.274 = 0.560`.
- Simulation: the last row of `large/results.csv` gives 0.559. The small difference
  is the drift that remains.
