import msprime
import numpy as np
from collections import Counter

# --- Parameters (same as your R code) ---
Ne = 100000
mutation_rate_per_site = 2.8644e-8
sequence_length = 2095
recombination_rate_per_site = 0
total_samples = 50 # Example value
num_simulations = 100

# --- Calculate theta and rho for msprime ---
# msprime uses mutation rate and recombination rate directly,
# but it's good practice to understand the relationship to theta and rho.
# For haploid: theta = 2 * Ne * mu * L, rho = 2 * Ne * r * L
mutation_rate = 2 * Ne * mutation_rate_per_site
recombination_rate = 2 * Ne * recombination_rate_per_site

# --- Define the HKY mutation model parameters ---
hky_kappa = 5.972
hky_base_frequencies = [0.117, 0.393, 0.37, 0.12] # A, C, G, T

# --- Simulate Neutral Evolution using msprime ---

# Store simulated haplotype frequencies
simulated_most_frequent_hap_freqs = []
simulated_num_unique_haplotypes = []

print(f"Simulating with mutation_rate = {mutation_rate} and recombination_rate = {recombination_rate}")

for i in range(num_simulations):
    # 1. Simulate the ancestral history (genealogical trees)
    ts = msprime.sim_ancestry(
        samples=total_samples,
        ploidy=1,
        sequence_length=sequence_length,
        recombination_rate=recombination_rate_per_site,
        population_size=Ne
    )

    # 2. Add mutations on top of the ancestral trees using the HKY model
    mts = msprime.sim_mutations(
        ts,
        rate=mutation_rate_per_site,  # Use the per-site rate
        model=msprime.HKY(kappa=hky_kappa, root_distribution=hky_base_frequencies)
    )

    # 3. Extract and analyze haplotypes
    haplotypes = []
    if mts.num_sites > 0:
        for haplotype_array in mts.genotype_matrix():
            # The HKY model produces A, C, G, T. We join them into a string.
            haplotype_string = "".join(str(allele) for allele in haplotype_array)
            haplotypes.append(haplotype_string)
    else:
        # If no mutations occurred, all haplotypes are the same.
        haplotypes = ["A" * sequence_length] # Use 'A' as an arbitrary base

    if haplotypes:
        haplotype_counts = Counter(haplotypes)
        total_haplotypes = sum(haplotype_counts.values())
        haplotype_freqs = {hap: count / total_haplotypes for hap, count in haplotype_counts.items()}
        
        simulated_most_frequent_hap_freqs.append(max(haplotype_freqs.values()))
        simulated_num_unique_haplotypes.append(len(haplotype_freqs))
    else:
        simulated_most_frequent_hap_freqs.append(0)
        simulated_num_unique_haplotypes.append(0)

print("Simulation complete.")

# --- Analyze and print results ---
print("\nResults from msprime simulations with HKY model:")
print(f"Mean most frequent haplotype frequency: {np.mean(simulated_most_frequent_hap_freqs):.4f}")
print(f"Mean number of unique haplotypes: {np.mean(simulated_num_unique_haplotypes):.2f}")