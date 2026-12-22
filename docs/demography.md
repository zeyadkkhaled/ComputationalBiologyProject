# Demography and migration

The simulator reads a standard [Demes](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html)
YAML file with the `demes` library, which also checks that the file is valid.

## Time

Demes measures time backwards: 0 is the present. Times in years are converted
to generations using `generation_time`. The simulation runs forwards:

    g = T - t

where `t` is the time in generations ago, `T` is the oldest event in the file and
`g` is the simulated generation (0 to T). Times are rounded to whole generations.

A file with no events (one population of constant size) has `T = 0`, so the
number of generations must be given. After the present (`g > T`) the sizes and
continuous migration stay as they are at time 0.

## Population size

A population exists at time `t` if `end_time <= t < start_time`, so at a split
or merge time the ancestor still exists and the new population appears in the
next generation.

Constant epoch:

    N(t) = start_size

Exponential epoch:

    N(t) = N_start * (N_end / N_start) ^ ((t_start - t) / (t_start - t_end))

`t_start` and `t_end` are the times at which the epoch begins and ends. Linear
epochs are also handled by `demes`. N is rounded to an integer, at least 1.

## Parents of each generation

For each population `d` in generation `g`, `M[d][s]` is the fraction of its
parents that come from population `s` in generation `g - 1`.

1. Continuous migration with rate `m` from `s` to `d`:

       M[d][s] = m_s
       M[d][d] = 1 - sum of all m_s into d

2. A pulse with sources `s_i` and proportions `p_i`, in its generation only:

       M[d][s] = M[d][s] * (1 - sum p_i)      for every s
       M[d][s_i] = M[d][s_i] + p_i

   Several pulses are applied in the order demes lists them. Migration is applied
   before pulses (a choice made by this simulator).

3. A new population (split, branch or merger) has no previous generation, so its
   share is replaced by its ancestors, using the `proportions` in the file.

The fractions of each population add up to 1. The frequency of allele `a` in the
parents of `d` is then

    p_d,a(g) = sum over s of M[d][s] * f_s,a(g - 1)

where `f_s,a(g - 1)` is the frequency of `a` in `s` in the previous generation.

## Example files (folder `examples/`)

| File | Shows |
|---|---|
| `constant.yaml` | one population of constant size |
| `exponential.yaml` | constant size, then exponential growth |
| `split_merge.yaml` | a split followed by a merger |
| `migration_pulse.yaml` | continuous migration and one pulse |

## Worked example

`split_merge.yaml`: an ancestor of 1000 splits into B and C (500 each) 200
generations ago. They merge into D (60% B, 40% C) 50 generations ago.
So `T = 200`, the split is after generation 0 and the merger after generation 150.

    python -m examples.demography_example

Output:

```
generation 1
  sizes:   {'B': 500, 'C': 500}
  parents: {'B': {'ancestor': 1.0}, 'C': {'ancestor': 1.0}}
generation 150
  sizes:   {'B': 500, 'C': 500}
  parents: {'B': {'B': 1.0}, 'C': {'C': 1.0}}
generation 151
  sizes:   {'D': 1000}
  parents: {'D': {'B': 0.6, 'C': 0.4}}
```

If an allele has frequency 0.5 in B and 0.2 in C at generation 150, then the
parents of D at generation 151 have frequency 0.6 * 0.5 + 0.4 * 0.2 = 0.38.
