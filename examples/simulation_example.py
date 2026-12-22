"""Worked example: genetic drift in a population of fixed size.

Run from the project folder:  python -m examples.simulation_example
"""

from evosim.simulation import outcomes, simulate_fixed

rows = simulate_fixed(size=50, start_frequencies={"A": 0.5, "a": 0.5},
                      generations=100, replicates=5, seed=42)

print("replicate 1, allele A")
for row in rows:
    if row["replicate"] == 1 and row["allele"] == "A" and row["generation"] % 10 == 0:
        print("  generation", row["generation"], " frequency", row["frequency"])

print("outcomes for allele A")
for result in outcomes(rows):
    if result["allele"] == "A":
        print("  replicate", result["replicate"], result["outcome"])
