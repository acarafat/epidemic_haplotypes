import os
import re
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import pearsonr, ttest_1samp


plt.rcParams['pdf.fonttype'] = 42      # embed TrueType fonts, so text stays editable
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['svg.fonttype'] = 'none'  # in SVG output, keep text as <text>, not paths
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']  # use a font installed where Inkscape runs

# --- CONFIGURATION ---
# IMPORTANT: Update these paths to match your actual directory structure.
CORE_DIST_DIR = 'chr_results' # Directory containing core/chromosome gene .dists files
SYM_DIST_DIR = 'sym_results'   # Directory containing symbiosis gene .dists files
# ---------------------

def parse_matrix_to_dict(filepath):
    """
    Parses a single FastME .dists file and stores distances in a dictionary 
    keyed by a standardized tuple of (Taxon1, Taxon2) for alignment.

    Returns: Tuple of (distances_dict, taxon_list)
    """
    distances_dict = {}
    taxon_list = []
    
    try:
        with open(filepath, 'r') as f:
            lines = f.readlines()

        if not lines: return {}, []
        try: num_taxa = int(lines[0].strip())
        except ValueError: return {}, []

        # 1. Extract Taxon Names and Distances
        data_rows = []
        for line in lines[1:]:
            parts = line.split()
            if not parts: continue
            taxon_id = parts[0]
            taxon_list.append(taxon_id)
            try:
                # Distances start from index 1
                row_distances = [float(d) for d in parts[1:]]
                data_rows.append(row_distances)
            except ValueError:
                continue

        # 2. Populate the dictionary with unique, non-self, ordered pairs (TaxonA, TaxonB)
        # We assume the matrix provided in the file is complete or at least row-wise complete.
        for i in range(num_taxa):
            for j in range(i + 1, num_taxa):
                taxon_a = taxon_list[i]
                taxon_b = taxon_list[j]
                
                # Retrieve the distance D(i, j)
                if i < len(data_rows) and j < len(data_rows[i]):
                    distance = data_rows[i][j]
                    
                    # Ensure it's a non-zero distance (not D(i, i))
                    if distance > 1e-9:
                        # Store the pair keyed by standardized ID: T1|T2 where T1 < T2 alphabetically
                        pair_key = tuple(sorted((taxon_a, taxon_b)))
                        distances_dict[pair_key] = distance

    except Exception as e:
        print(f"An error occurred while parsing {filepath}: {e}")
        return {}, []
        
    return distances_dict, taxon_list

def calculate_species_baseline(core_dir):
    """
    Calculates the Species Phylogenetic Distance (D_Species) for every unique 
    pairwise comparison by taking the median distance across ALL core genes.

    Returns: A dictionary {('TaxonA', 'TaxonB'): D_median_species}
    """
    all_core_distances = {} # {('T1', 'T2'): [dist_g1, dist_g2, ...]}
    core_files = [f for f in os.listdir(core_dir) if f.endswith('.dists')]

    if not core_files: return {}
    
    # 1. Collect all distances for every unique pair across all core genes
    for filename in core_files:
        filepath = os.path.join(core_dir, filename)
        gene_distances, _ = parse_matrix_to_dict(filepath)
        
        for pair, distance in gene_distances.items():
            if pair not in all_core_distances:
                all_core_distances[pair] = []
            all_core_distances[pair].append(distance)

    # 2. Calculate the median distance (Species Baseline) for each pair
    species_baseline_dict = {}
    for pair, distances in all_core_distances.items():
        if distances:
            species_baseline_dict[pair] = np.median(distances)
            
    return species_baseline_dict

def perform_phylogenetic_correlation(gene_type, gene_dir, species_baseline_dict):
    """
    Performs the correlation analysis for a set of genes against the species baseline.

    Returns: A dictionary of {gene_name: R_value}
    """
    correlation_results = {}
    gene_files = [f for f in os.listdir(gene_dir) if f.endswith('.dists')]

    if not gene_files:
        print(f"No .dists files found in {gene_dir}.")
        return {}

    for filename in gene_files:
        filepath = os.path.join(gene_dir, filename)
        gene_name = filename.replace('.dists', '')
        
        gene_distances, _ = parse_matrix_to_dict(filepath)
        
        # Vectors to be correlated
        gene_divergence_vector = [] # X-axis data (Gene)
        species_divergence_vector = [] # Y-axis data (Species Baseline)
        
        # Align the distances: Only include pairs present in BOTH the gene and the baseline
        for pair, gene_dist in gene_distances.items():
            if pair in species_baseline_dict:
                species_dist = species_baseline_dict[pair]
                
                # Check for extreme outlier distance values that might skew the correlation
                # (e.g., if one distance is 0 and the other is 10)
                if not np.isclose(gene_dist, 0) and not np.isclose(species_dist, 0):
                    gene_divergence_vector.append(gene_dist)
                    species_divergence_vector.append(species_dist)

        # Calculate Correlation
        if len(gene_divergence_vector) >= 3: # Need at least 3 points for meaningful correlation
            r_value, p_value = pearsonr(gene_divergence_vector, species_divergence_vector)
            correlation_results[gene_name] = r_value
        else:
            # print(f"Skipping {gene_name}: insufficient data ({len(gene_divergence_vector)} pairs).")
            pass
            
    return correlation_results

def main():
    print(f"--- Phylogenetic Correlation Analysis Started ---")
    print(f"Goal: Correlate Gene Pairwise Distances (X) vs. Species Pairwise Distances (Y)\n")

    # 1. Calculate the Species Baseline Distance Matrix (Y-axis for all correlations)
    print("1. Calculating Species Baseline Distance Matrix (D_Species) from Core Genes...")
    species_baseline_dict = calculate_species_baseline(CORE_DIST_DIR)
    num_pairs = len(species_baseline_dict)
    
    if num_pairs == 0:
        print("Error: Could not calculate species baseline. Exiting.")
        return

    print(f"   Baseline calculated successfully based on {num_pairs} unique pairwise comparisons.")

    # 2. Test Correlation for CORE Genes
    print("\n2. Testing Correlation for CORE Genes (Self-check for congruence)...")
    core_corr_results = perform_phylogenetic_correlation("Core", CORE_DIST_DIR, species_baseline_dict)
    
    if core_corr_results:
        avg_core_r = np.mean(list(core_corr_results.values()))
        print(f"   Average R-value for {len(core_corr_results)} Core Genes: {avg_core_r:.4f}")
        
        # We can use one representative core gene for plotting
        core_gene_name = list(core_corr_results.keys())[0]
        core_gene_distances, _ = parse_matrix_to_dict(os.path.join(CORE_DIST_DIR, core_gene_name + '.dists'))
        core_gene_vector = [core_gene_distances[p] for p in core_gene_distances if p in species_baseline_dict]
        baseline_vector = [species_baseline_dict[p] for p in core_gene_distances if p in species_baseline_dict]


    # 3. Perform Correlation for SYMBIOSIS Genes
    print("\n3. Performing Correlation for SYMBIOSIS Genes...")
    sym_corr_results = perform_phylogenetic_correlation("Symbiosis", SYM_DIST_DIR, species_baseline_dict)
    
    if sym_corr_results:
        avg_sym_r = np.mean(list(sym_corr_results.values()))
        print(f"   Average R-value for {len(sym_corr_results)} Symbiosis Genes: {avg_sym_r:.4f}")
        
        # We can use one representative sym gene for plotting
        sym_gene_name = list(sym_corr_results.keys())[0]
        sym_gene_distances, _ = parse_matrix_to_dict(os.path.join(SYM_DIST_DIR, sym_gene_name + '.dists'))
        sym_gene_vector = [sym_gene_distances[p] for p in sym_gene_distances if p in species_baseline_dict]
        
    
    # 4. Visualization (Scatter Plot of the relationship)
    print("\n4. Generating Correlation Plot...")
    
    if 'core_gene_vector' in locals() and 'sym_gene_vector' in locals():
        plt.figure(figsize=(12, 6))

        # Plot 1: Core Gene Correlation (Expected tight cluster along y=x)
        plt.subplot(1, 2, 1)
        plt.scatter(core_gene_vector, baseline_vector, color='#10b981', alpha=0.7)
        max_val = max(max(core_gene_vector), max(baseline_vector)) * 1.05
        plt.plot([0, max_val], [0, max_val], color='black', linestyle='--', label='Y=X (Perfect Congruence)')
        plt.title(f'A. Core Genes\' Congruence (R={avg_core_r:.2f})', fontsize=14)
        plt.xlabel(f'Chromosomal Genes\' Divergence (D_Gene)', fontsize=11)
        plt.ylabel('Species Divergence (D_Species)', fontsize=11)
        plt.xlim(0, max_val)
        plt.ylim(0, max_val)
        plt.grid(True, linestyle=':', alpha=0.6)

        # Plot 2: Sym Gene Correlation (Expected scattered points)
        plt.subplot(1, 2, 2)
        baseline_sym_vector = [species_baseline_dict[p] for p in sym_gene_distances if p in species_baseline_dict]

        plt.scatter(sym_gene_vector, baseline_sym_vector, color='#ef4444', alpha=0.7)
        max_val_sym = max(max(sym_gene_vector), max(baseline_sym_vector)) * 1.05
        plt.plot([0, max_val_sym], [0, max_val_sym], color='black', linestyle='--', label='Y=X (Perfect Congruence)')
        plt.title(f'B. Symbiosis Genes\' Congruence (R={avg_sym_r:.2f})', fontsize=14)
        plt.xlabel(f'Symbiosis Genes\' Divergence (D_Gene)', fontsize=11)
        plt.ylabel('Species Divergence (D_Species)', fontsize=11)
        plt.xlim(0, max_val_sym)
        plt.ylim(0, max_val_sym)
        plt.grid(True, linestyle=':', alpha=0.6)

        plt.tight_layout()
        #plt.savefig('phylogenetic_correlation_comparison.pdf')
        plt.savefig('phylogenetic_correlation_comparison.pdf', bbox_inches='tight')
        plt.savefig('phylogenetic_correlation_comparison.svg', bbox_inches='tight')
        print("Saved Correlation Plot to phylogenetic_correlation_comparison.pdf")
        plt.close()
    else:
         print("Visualization skipped due to missing data.")


    print("\n--- Analysis finished ---")

if __name__ == "__main__":
    main()
