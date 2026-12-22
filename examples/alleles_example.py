"""Worked example: multiple alleles, mutation and natural selection.

Run from the project folder:
    python -m examples.alleles_example
"""

from evosim.alleles import make_frequency_change
from evosim.simulation import simulate_fixed, outcomes


# Initial allele frequencies.
start_frequencies = {
    "WT": 1.0,
    "A": 0.0,
    "B": 0.0
}


# Introduce two variants at different generations.
introductions = [
    {
        "start_time": 0,
        "population": "pop",
        "allele_index": 1,
        "initial_frequency": 0.10
    },
    {
        "start_time": 50,
        "population": "pop",
        "allele_index": 2,
        "initial_frequency": 0.05
    }
]


# Allele A is beneficial.
# Allele B is deleterious.
# Mutation rates are illustrative.
change = make_frequency_change(
    selection_coefficients=[0.02, -0.02],
    forward_rates=[0.001, 0.001],
    reverse_rates=[0.0005, 0.0005],
    start_times=[0, 50]
)


# Run the simulation.
rows = simulate_fixed(
    size=1000,
    start_frequencies=start_frequencies,
    generations=200,
    replicates=5,
    seed=42,
    change_frequencies=change,
    introductions=introductions
)


# Display selected generations from the first replicate.
print("Allele frequencies - Replicate 1")
print("-" * 48)
print(f"{'Generation':<15}{'WT':<12}{'A':<12}{'B':<12}")
print("-" * 48)

for generation in [0, 25, 49, 50, 75, 100, 150, 200]:

    frequencies = {
        row["allele"]: row["frequency"]
        for row in rows
        if row["replicate"] == 1
        and row["generation"] == generation
    }

    print(
        f"{generation:<15}"
        f"{frequencies['WT']:<12.4f}"
        f"{frequencies['A']:<12.4f}"
        f"{frequencies['B']:<12.4f}"
    )


# Display final outcomes for all replicates.
print("\nFinal allele outcomes")
print("-" * 48)

for result in outcomes(rows):
    print(
        f"Replicate {result['replicate']} | "
        f"Allele {result['allele']} | "
        f"{result['outcome']}"
    )