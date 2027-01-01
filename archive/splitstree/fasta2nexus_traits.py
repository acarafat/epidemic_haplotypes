import argparse
import sys

def convert_fasta_to_nexus_with_traits(fasta_path, nexus_path, delimiter='_'):
    """
    Converts a FASTA file with trait info in headers to a NEXUS file
    with TAXA, CHARACTERS, and TRAITS blocks.

    Args:
        fasta_path (str): Path to the input FASTA file.
        nexus_path (str): Path for the output NEXUS file.
        delimiter (str): The character used to separate taxon ID and traits
                         in the FASTA header (default: '_').
    """
    taxon_data = {}
    taxa_order = []
    current_taxon = None
    trait_names = []
    sequence_length = -1

    print(f"Reading FASTA file: {fasta_path}")

    try:
        with open(fasta_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue

                if line.startswith('>'):
                    # Process previous taxon's sequence
                    if current_taxon and current_taxon in taxon_data:
                        taxon_data[current_taxon]['sequence'] = "".join(taxon_data[current_taxon]['sequence_parts'])
                        del taxon_data[current_taxon]['sequence_parts'] # Clean up temporary list

                        # Check sequence length consistency
                        if sequence_length == -1:
                            sequence_length = len(taxon_data[current_taxon]['sequence'])
                        elif len(taxon_data[current_taxon]['sequence']) != sequence_length:
                            print(f"Warning: Sequence length for {current_taxon} ({len(taxon_data[current_taxon]['sequence'])}) differs from previous sequences ({sequence_length}). NEXUS CHARACTERS block assumes uniform length.", file=sys.stderr)
                            # Decide how to handle this - for now, keep the first length for NCHAR but warn.
                            # A more robust script might stop or use an unaligned block.


                    # Parse new header
                    header = line[1:] # Remove '>'
                    parts = header.split(delimiter)

                    if not parts:
                         print(f"Error: Invalid header line found: {line}", file=sys.stderr)
                         continue # Skip invalid header

                    current_taxon = parts[0]
                    traits = parts[1:] # Remaining parts are traits

                    if current_taxon in taxon_data:
                         print(f"Warning: Duplicate taxon ID found: {current_taxon}. Overwriting data.", file=sys.stderr)


                    taxon_data[current_taxon] = {'traits': traits, 'sequence_parts': []}
                    taxa_order.append(current_taxon)

                    # Determine trait names from the first header encountered
                    if not trait_names:
                        trait_names = [f"trait{i+1}" for i in range(len(traits))] # Use generic names

                elif current_taxon:
                    # Append sequence line to the current taxon
                    taxon_data[current_taxon]['sequence_parts'].append(line)

        # Process the last taxon's sequence after the loop
        if current_taxon and current_taxon in taxon_data:
             taxon_data[current_taxon]['sequence'] = "".join(taxon_data[current_taxon]['sequence_parts'])
             del taxon_data[current_taxon]['sequence_parts']

             if sequence_length == -1:
                sequence_length = len(taxon_data[current_taxon]['sequence'])
             elif len(taxon_data[current_taxon]['sequence']) != sequence_length:
                print(f"Warning: Sequence length for {current_taxon} ({len(taxon_data[current_taxon]['sequence'])}) differs from previous sequences ({sequence_length}). NEXUS CHARACTERS block assumes uniform length.", file=sys.stderr)


    except FileNotFoundError:
        print(f"Error: Input FASTA file not found at {fasta_path}", file=sys.stderr)
        return
    except Exception as e:
        print(f"An error occurred while reading the FASTA file: {e}", file=sys.stderr)
        return

    if not taxon_data:
        print("No valid taxon data found in the FASTA file. Exiting.", file=sys.stderr)
        return

    # Check if number of traits is consistent
    expected_num_traits = len(trait_names)
    for taxon, data in taxon_data.items():
        if len(data['traits']) != expected_num_traits:
             print(f"Warning: Taxon '{taxon}' has {len(data['traits'])} traits, but {expected_num_traits} were expected based on the first header. This might cause issues.", file=sys.stderr)


    print(f"Writing NEXUS file: {nexus_path}")

    try:
        with open(nexus_path, 'w') as f:
            f.write("#NEXUS\n\n")

            # TAXABLOCK
            f.write("BEGIN TAXA;\n")
            f.write(f"    DIMENSIONS NTAX={len(taxa_order)};\n")
            f.write("    TAXLABELS\n")
            for i, taxon in enumerate(taxa_order):
                #f.write(f"        {taxon}{',' if i < len(taxa_order) - 1 else ''}\n")
                f.write(f"        {taxon}\n")
            f.write("    ;\n")
            f.write("END;\n\n")

            # CHARACTERS Block
            # Assuming uniform sequence length for this block type
            if sequence_length > 0:
                f.write("BEGIN CHARACTERS;\n")
                f.write(f"    DIMENSIONS NCHAR={sequence_length};\n")
                # Using DNA as default, adjust DATATYPE if needed (e.g., Protein, Standard)
                f.write("    FORMAT DATATYPE=DNA MISSING=? GAP=-;\n")
                f.write("    MATRIX\n")
                # Find max taxon name length for alignment in output
                max_taxon_len = max(len(taxon) for taxon in taxa_order)
                for taxon in taxa_order:
                    sequence = taxon_data[taxon].get('sequence', '') # Get sequence, default to empty string if missing
                    f.write(f"        {taxon:<{max_taxon_len}}    {sequence}\n")
                f.write("    ;\n")
                f.write("END;\n\n")
            else:
                print("Warning: No sequences found or sequence length is zero. Skipping CHARACTERS block.", file=sys.stderr)


            # TRAITS Block
            if trait_names:
                f.write("BEGIN TRAITS;\n")
                f.write(f"    Dimensions NTRAITS={len(trait_names)};\n")
                # RTREES=NO is standard unless traits are tree-based
                #f.write("    Format RTREES=NO;\n")
                f.write("    TraitLabels\n")
                # Add a comment suggesting manual renaming of generic trait labels
                #f.write("        # Trait labels below are generated from header position.\n")
                #f.write("        # You may want to rename them manually to be more descriptive.\n")
                for i, trait_name in enumerate(trait_names):
                     #f.write(f"        {trait_name}{',' if i < len(trait_names) - 1 else ''}\n")
                     f.write(f"        {trait_name}\n")
                f.write("    ;\n")
                f.write("    Matrix\n")
                # Find max taxon name length for alignment in output
                max_taxon_len = max(len(taxon) for taxon in taxa_order)
                for taxon in taxa_order:
                    traits = taxon_data[taxon].get('traits', []) # Get traits, default to empty list
                    trait_values_str = ",".join(map(str, traits)) # Join trait values with spaces
                    f.write(f"        {taxon:<{max_taxon_len}}    {trait_values_str}\n")
                f.write("    ;\n")
                f.write("END;\n\n")
            else:
                print("Warning: No trait information found in headers. Skipping TRAITS block.", file=sys.stderr)


            f.write("END; [File]\n") # End of the NEXUS file

        print("NEXUS file created successfully.")

    except IOError as e:
        print(f"Error writing NEXUS file: {e}", file=sys.stderr)
    except Exception as e:
        print(f"An error occurred while writing the NEXUS file: {e}", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Convert FASTA file with trait info in headers to NEXUS format with TRAITS block."
    )
    parser.add_argument(
        "fasta_file",
        help="Path to the input FASTA file."
    )
    parser.add_argument(
        "nexus_file",
        help="Path for the output NEXUS file."
    )
    parser.add_argument(
        "-d", "--delimiter",
        default="_",
        help="Delimiter used to separate taxon ID and traits in the FASTA header (default: _)."
    )

    args = parser.parse_args()

    convert_fasta_to_nexus_with_traits(args.fasta_file, args.nexus_file, args.delimiter)