# Multiple Alleles, Mutation and Natural Selection

Code: `evosim/alleles.py`

Integration: `evosim/simulation.py`

## 1. Overview

The simulator supports multiple alleles within a population, configurable
allele introduction, bidirectional mutation and natural selection.

These mechanisms are integrated with the Wright-Fisher simulation engine
and demographic models.

The simulator uses a haploid population model, where each individual
carries one allele copy.

## 2. Multiple allele representation

Allele frequencies are represented using a one-dimensional NumPy array.

The first element represents the wild-type allele (WT). The remaining
elements represent alternative alleles.

For example:

```python
frequencies = [0.7, 0.2, 0.1]
```

| Allele | Frequency |
|---|---:|
| WT | 0.7 |
| A | 0.2 |
| B | 0.1 |

Each frequency must satisfy:

$$
0 \leq p_i \leq 1
$$

The sum of all allele frequencies must equal one:

$$
\sum_{i=0}^{k} p_i = 1
$$

Here, k is the number of non-wild-type alleles.

The function `validate_frequencies()` checks these conditions and
rejects empty arrays, invalid dimensions, negative frequencies,
non-finite values and invalid frequency sums.

## 3. Configurable allele introduction

The user specifies when and where each new allele appears.

Each introduction event contains four parameters.

| Parameter | Description |
|---|---|
| start_time | Forward generation of introduction |
| population | Population of origin |
| allele_index | Position of the allele in the frequency array |
| initial_frequency | Frequency assigned to the introduced allele |

Example:

```python
introductions = [
    {
        "start_time": 50,
        "population": "pop",
        "allele_index": 2,
        "initial_frequency": 0.05
    }
]
```

This introduces allele B into population `pop` at generation 50
with an initial frequency of 5%, assuming the allele order is WT, A, B.

The introduced frequency is transferred from the wild type.

If f is the introduction frequency:

$$
p_0' = p_0 - f
$$

$$
p_i' = f
$$

All other allele frequencies remain unchanged.

The introduction frequency must satisfy:

$$
0 < f \leq p_0
$$

For a haploid population of size N, the introduction of one allele
copy corresponds to a frequency of:

$$
f = \frac{1}{N}
$$

Users should choose introduction frequencies compatible with whole
allele copies.

Scheduled introductions occur after sampling and before recording
the generation. At generation zero, introductions occur immediately
after initialization.

Scheduled alleles must initially be absent. The population of origin
must exist at the specified generation, and sufficient wild-type
frequency must be available.

Each scheduled allele has one introduction event, repeated independently
for each simulation replicate.

## 4. Mutation

Mutation allows transitions between the wild-type allele and individual
alternative alleles.

The simulator supports:

- Forward mutation from WT to a specific variant.
- Reverse mutation from a specific variant to WT.
- Different mutation probabilities for different variants.
- Simultaneous forward and reverse mutation.
- Mutation activation at specified generations.

### 4.1 Mutation equations

Let:

- $p_0$ be the wild-type frequency.
- $p_i$ be the frequency of variant i.
- $u_i$ be the forward mutation probability from WT to variant i.
- $v_i$ be the reverse mutation probability from variant i to WT.

The updated frequency of each variant is:

$$
p_i' = p_i(1-v_i) + p_0u_i
$$

The updated wild-type frequency is:

$$
p_0' =
p_0\left(1-\sum_{i=1}^{k}u_i\right)
+\sum_{i=1}^{k}p_iv_i
$$

All mutation probabilities must satisfy:

$$
0 \leq u_i,v_i \leq 1
$$

The total forward mutation probability must satisfy:

$$
\sum_{i=1}^{k}u_i \leq 1
$$

All mutation transitions are calculated simultaneously using the
frequencies before mutation.

Direct mutation between two alternative alleles is outside the
implemented model.

### 4.2 Worked mutation example

```python
from evosim.alleles import apply_mutation

result = apply_mutation(
    frequencies=[0.7, 0.2, 0.1],
    forward_rates=[0.01, 0.03],
    reverse_rates=[0.02, 0.05]
)

print(result)
```

Expected output:

```text
[0.681 0.203 0.116]
```

| Allele | Before mutation | After mutation |
|---|---:|---:|
| WT | 0.700 | 0.681 |
| A | 0.200 | 0.203 |
| B | 0.100 | 0.116 |
| Total | 1.000 | 1.000 |

### 4.3 Scheduled mutation

The optional `start_times` parameter prevents forward mutation into
a scheduled allele before its introduction.

For example:

```python
start_times = [0, 50]
```

Allele A is available from generation zero, while allele B becomes
available at generation 50.

The mutation start times must match the scheduled introduction times.
After introduction, forward mutation may occur in other populations.

For a variant that should spread exclusively through inheritance
and migration, set its forward mutation rate to zero.

## 5. Natural selection

Natural selection changes the probability that each allele contributes
to the next generation.

The model assigns each allele a selection coefficient.

| Allele type | Selection coefficient | Relative fitness |
|---|---:|---:|
| Beneficial | +0.02 | 1.02 |
| Neutral | 0.00 | 1.00 |
| Deleterious | -0.02 | 0.98 |
| Zero fitness | -1.00 | 0.00 |

The wild-type allele has a selection coefficient of zero and serves
as the reference allele.

### 5.1 Relative fitness

The relative fitness of allele i is:

$$
w_i = 1+s_i
$$

Where $s_i$ is its selection coefficient.

Selection coefficients must satisfy:

$$
s_i \geq -1
$$

This ensures that relative fitness cannot be negative.

### 5.2 Mean population fitness

Mean population fitness is calculated as:

$$
\bar{w} = \sum_{i=0}^{k}p_iw_i
$$

Mean fitness must be positive.

### 5.3 Updated allele frequencies

The frequency after selection is:

$$
p_i' = \frac{p_iw_i}{\bar{w}}
$$

Equivalently:

$$
p_i' =
\frac{p_i(1+s_i)}
{\sum_{j=0}^{k}p_j(1+s_j)}
$$

Normalization ensures that the resulting frequencies sum to one.

For equal starting frequencies, beneficial alleles receive higher
sampling probabilities than neutral alleles, while deleterious alleles
receive lower probabilities.

Selection is applied deterministically to sampling probabilities.
Random genetic drift occurs subsequently during Wright-Fisher sampling.

### 5.4 Worked selection example

```python
from evosim.alleles import apply_selection

result = apply_selection(
    frequencies=[0.25, 0.25, 0.25, 0.25],
    selection_coefficients=[0.02, 0.0, -0.02]
)

print(result)
```

Expected output:

```text
[0.25  0.255 0.25  0.245]
```

| Allele | Before selection | After selection |
|---|---:|---:|
| WT | 0.250 | 0.250 |
| Beneficial | 0.250 | 0.255 |
| Neutral | 0.250 | 0.250 |
| Deleterious | 0.250 | 0.245 |

### 5.5 Selection coefficient justification

Bersaglieri et al. (2004) investigated genetic evidence of positive
selection associated with lactase persistence.

The authors estimated selection coefficients between 0.014 and 0.15
for lactase persistence in the CEPH population.

The worked example uses a beneficial selection coefficient of +0.02,
which lies within this reported range.

The coefficient of -0.02 is an illustrative deleterious comparison,
and zero represents the neutral baseline.

The simulator applies a simplified haploid selection model.
It does not reproduce the genotype-specific assumptions or demographic
inference model of the original study.

Mutation probabilities used in the examples are illustrative values
selected to demonstrate simulator behaviour.

## 6. Integration with the simulation engine

The function `make_frequency_change()` creates a callback compatible
with `simulate()` and `simulate_fixed()`.

Example:

```python
from evosim.alleles import make_frequency_change

change = make_frequency_change(
    selection_coefficients=[0.02, -0.02],
    forward_rates=[0.001, 0.001],
    reverse_rates=[0.0005, 0.0005],
    start_times=[0, 50]
)
```

The callback applies natural selection followed by mutation.

All parameter arrays follow the order of the alternative alleles,
excluding WT.

The simulation engine performs the following operations for each
generation after initialization:

1. Calculate parental contributions from the demographic model.
2. Apply natural selection.
3. Apply mutation.
4. Normalize sampling probabilities.
5. Perform Wright-Fisher multinomial sampling.
6. Apply scheduled allele introductions.
7. Record allele frequencies.

For a population receiving parental contributions from multiple
source populations, the mixed frequency of allele i is:

$$
p_i^{mix} = \sum_j m_j p_{ij}
$$

Where $m_j$ is the contribution of source population j and
$p_{ij}$ is the frequency of allele i in that source population.

After selection and mutation, the resulting probabilities are used
for Wright-Fisher sampling:

$$
(n_0,n_1,\ldots,n_k)
\sim \operatorname{Multinomial}(N,(q_0,q_1,\ldots,q_k))
$$

The sampled frequency becomes:

$$
p_i^{sampled} = \frac{n_i}{N}
$$

Here, N is the haploid population size and $q_i$ is the probability
after selection and mutation.

See also:

- [Demography documentation](demography.md)
- [Simulation documentation](simulation.md)

## 7. Complete worked example

Example file: [alleles_example.py](../examples/alleles_example.py)

Run from the project root:

```bash
python -m examples.alleles_example
```

### 7.1 Simulation parameters

| Parameter | Value |
|---|---:|
| Population size | 1000 |
| Generations | 200 |
| Replicates | 5 |
| Random seed | 42 |
| Initial WT frequency before introductions | 1.0 |
| Allele A introduction generation | 0 |
| Allele A introduction frequency | 0.10 |
| Allele B introduction generation | 50 |
| Allele B introduction frequency | 0.05 |
| Allele A selection coefficient | +0.02 |
| Allele B selection coefficient | -0.02 |
| Forward mutation probabilities | 0.001, 0.001 |
| Reverse mutation probabilities | 0.0005, 0.0005 |

### 7.2 Observed results

The following results were obtained from the first replicate using
seed 42 with Python 3.13.3 and NumPy 2.5.5.

| Generation | WT | A | B |
|---:|---:|---:|---:|
| 0 | 0.9000 | 0.1000 | 0.0000 |
| 25 | 0.8200 | 0.1800 | 0.0000 |
| 49 | 0.7780 | 0.2220 | 0.0000 |
| 50 | 0.7100 | 0.2400 | 0.0500 |
| 75 | 0.6130 | 0.3190 | 0.0680 |
| 100 | 0.5480 | 0.4340 | 0.0180 |
| 150 | 0.2240 | 0.7760 | 0.0000 |
| 200 | 0.1520 | 0.8480 | 0.0000 |

### 7.3 Final outcomes

| Replicate | WT | A | B |
|---:|---|---|---|
| 1 | Segregating | Segregating | Lost |
| 2 | Segregating | Segregating | Segregating |
| 3 | Segregating | Segregating | Lost |
| 4 | Segregating | Segregating | Lost |
| 5 | Segregating | Segregating | Lost |

### 7.4 Interpretation

Allele A increased from 10% to 84.8% in the first replicate,
consistent with its selective advantage.

Allele B remained absent until generation 50, when it was introduced
at a frequency of 5%.

Despite its negative selection coefficient, allele B temporarily
increased to 6.8% at generation 75. This illustrates the stochastic
effects of genetic drift alongside mutation and selection.

At generation 200, allele B was absent in four of the five replicates.
It remained segregating in the second replicate.

Since forward mutation is enabled, an allele classified as lost at
one generation may reappear in a later generation.

The reported outcomes describe the final generation only.

## 8. Testing

Run the allele-related unit and integration tests from the project root:

```bash
python -m pytest tests/test_alleles.py -v
python -m pytest tests/test_mutation.py -v
python -m pytest tests/test_selection.py -v
python -m pytest tests/test_alleles_integration.py -v
```

Run the complete test suite:

```bash
python -m pytest -q
```

The tests cover:

- Valid and invalid allele frequencies.
- Multiple allele representation.
- Configurable introduction times and populations.
- Generation zero introductions.
- Forward and reverse mutation.
- Mutation probability validation.
- Beneficial, neutral and deleterious selection.
- Frequency conservation.
- Reproducibility using random seeds.
- Integration with demographic scenarios.
- Population splitting, merging and migration.
- Scheduled introductions across multiple replicates.

## 9. Model assumptions and limitations

- The population model is haploid.
- The first allele represents the wild type.
- Selection coefficients remain constant during a simulation.
- Genotype dominance and epistasis are not modelled.
- Mutation occurs between WT and individual variants.
- Each scheduled allele has one introduction origin.
- Introduction frequencies are transferred from WT.
- Mutation and selection parameters are shared across populations
  when using the supplied callback.
- Random sampling can cause beneficial alleles to be lost.
- Fixation and loss may be temporary when mutation or migration
  remains active.

## 10. References

Bersaglieri, T., Sabeti, P. C., Patterson, N., Vanderploeg, T.,
Schaffner, S. F., Drake, J. A., Rhodes, M., Reich, D.,
and Hirschhorn, J. N. (2004).

Genetic signatures of strong recent positive selection at the
lactase gene.

American Journal of Human Genetics, 74(6), 1111-1120.

DOI: https://doi.org/10.1086/421051

PubMed: https://pubmed.ncbi.nlm.nih.gov/15114531/