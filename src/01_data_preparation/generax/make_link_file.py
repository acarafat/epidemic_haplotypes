import sys
from Bio import Phylo

def parse_newick_tips(tree_file_path):
    """
    Parses a Newick tree file and returns a list of all tip names using Biopython.
    
    Args:
        tree_file_path (str): The path to the Newick tree file.
        
    Returns:
        list: A list of strings, where each string is a tip name.
    """
    try:
        # Read the tree file using Biopython's Phylo module
        tree = Phylo.read(tree_file_path, 'newick')
        
        # Get all terminal nodes (tips) from the tree and return their names
        return [tip.name for tip in tree.get_terminals()]

    except FileNotFoundError:
        raise FileNotFoundError(f"The file '{tree_file_path}' was not found.")
    except Exception as e:
        raise Exception(f"An unexpected error occurred while parsing {tree_file_path}: {e}")

def create_species_to_gene_mapping(species_tree_path, gene_tree_path, output_path):
    """
    Creates a species-to-gene mapping file by parsing a species tree and a gene tree.
    It first tries to find an exact match for gene tips, then falls back to a 
    partial prefix match if a full match isn't found.
    
    Args:
        species_tree_path (str): Path to the species tree file (Newick format).
        gene_tree_path (str): Path to the gene tree file (Newick format).
        output_path (str): Path to the output mapping file.
    """
    try:
        # Get the tips from both trees
        species_tips = parse_newick_tips(species_tree_path)
        gene_tips = parse_newick_tips(gene_tree_path)
        
        # A dictionary to store the mapping
        species_gene_map = {species: [] for species in species_tips}
        
        # Group gene tips by species
        for gene_name in gene_tips:
            found_match = False
            
            # 1. First, try to find an exact match
            if gene_name in species_gene_map:
                species_gene_map[gene_name].append(gene_name)
                found_match = True
            
            # 2. If no exact match, try to find a partial prefix match
            if not found_match:
                for species_name in species_tips:
                    # Check if the species name is a prefix of the gene name
                    if species_name.startswith(gene_name):
                        species_gene_map[species_name].append(gene_name)
                        found_match = True
                        break # Stop searching after the first prefix match

            if not found_match:
                print(f"Warning: Gene tip '{gene_name}' could not be matched to any species.")
        
        # Write the output to the specified file
        with open(output_path, 'w') as f:
            for species, genes in species_gene_map.items():
                if genes:
                    gene_list_str = ";".join(genes)
                    f.write(f"{species}:{gene_list_str}\n")
        
        print(f"Successfully generated mapping file at: {output_path}")
    
    except Exception as e:
        print(f"An unexpected error occurred: {e}")

# Main execution block using sys.argv
if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python your_script.py <species_tree_file> <gene_tree_file> <output_file>")
        sys.exit(1)
    
    species_tree_file = sys.argv[1]
    gene_tree_file = sys.argv[2]
    output_file = sys.argv[3]
    
    create_species_to_gene_mapping(species_tree_file, gene_tree_file, output_file)
