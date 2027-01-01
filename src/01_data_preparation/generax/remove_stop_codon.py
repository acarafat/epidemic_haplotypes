import os
import re
from typing import List, Tuple, Dict

# Define the standard stop codons. These will be replaced if they occur internally.
STOP_CODONS = {"TGA", "TAA", "TAG"}
REPLACEMENT = "---"
FASTA_EXTENSIONS = ('.fasta', '.fa', '.fna', '.txt') # File extensions to look for

def parse_fasta(file_path: str) -> Dict[str, str]:
    """
    Parses a FASTA file and returns a dictionary of {header: sequence}.
    Whitespace and newlines are removed from sequences.
    """
    sequences = {}
    current_header = None
    current_sequence = []

    try:
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue

                if line.startswith('>'):
                    # Save the previous sequence if one exists
                    if current_header and current_sequence:
                        sequences[current_header] = "".join(current_sequence)

                    # Start a new sequence
                    current_header = line
                    current_sequence = []
                elif current_header:
                    # Append sequence line, converting to uppercase for processing
                    current_sequence.append(line.upper())

            # Save the last sequence
            if current_header and current_sequence:
                sequences[current_header] = "".join(current_sequence)

    except IOError as e:
        print(f"Error reading file {file_path}: {e}")
        return {}

    return sequences

def process_sequence(sequence: str) -> str:
    """
    Reads a sequence assuming the correct reading frame (0).
    Replaces any internal stop codon with '---'.
    The final codon is *not* replaced, even if it is a stop codon.
    """
    if len(sequence) < 3:
        return sequence # Sequence is too short to contain a codon

    modified_codons = []
    # Determine the index of the last codon (which should not be replaced)
    last_codon_start = len(sequence) - 3
    
    # Iterate through all codons EXCEPT the last one
    for i in range(0, last_codon_start, 3):
        codon = sequence[i:i+3]
        
        # Check if the codon is a stop codon AND it's not the final codon
        if codon in STOP_CODONS:
            modified_codons.append(REPLACEMENT)
        else:
            modified_codons.append(codon)

    # Append the last codon (from the last_codon_start index)
    # The last codon is always preserved.
    modified_codons.append(sequence[last_codon_start:])

    return "".join(modified_codons)

def process_fasta_file(input_path: str, output_dir: str):
    """
    Processes a single FASTA file, replaces internal stop codons, and writes
    the result to a new file in the output directory.
    """
    print(f"-> Processing: {os.path.basename(input_path)}")
    
    # 1. Parse the input FASTA file
    sequences = parse_fasta(input_path)
    
    if not sequences:
        print(f"   (Skipped: No valid sequences found or file read error)")
        return

    # 2. Process each sequence
    processed_content = []
    for header, sequence in sequences.items():
        processed_sequence = process_sequence(sequence)
        
        # Write the header and the processed sequence
        processed_content.append(header)
        # Sequence is wrapped at 80 characters (standard FASTA format)
        for i in range(0, len(processed_sequence), 80):
            processed_content.append(processed_sequence[i:i+80])

    # 3. Write to the output file
    output_filename = os.path.basename(input_path)
    output_path = os.path.join(output_dir, output_filename)
    
    try:
        with open(output_path, 'w') as out_f:
            out_f.write('\n'.join(processed_content) + '\n')
        print(f"   (Success: Saved to {output_path})")
    except IOError as e:
        print(f"   (Error: Could not write output file {output_path}: {e})")

def process_directory(input_dir: str, output_subdir_name: str = "processed_fasta"):
    """
    Traverses the input directory, processes all recognized FASTA files,
    and saves the modified files to a new subdirectory.
    """
    # Create the output directory if it doesn't exist
    output_dir = os.path.join(input_dir, output_subdir_name)
    os.makedirs(output_dir, exist_ok=True)
    print(f"Output directory created/confirmed: {output_dir}\n")

    found_files = 0
    
    # Iterate over all items in the input directory
    for item in os.listdir(input_dir):
        # Create full path
        input_path = os.path.join(input_dir, item)
        
        # Check if it's a file and has a valid FASTA extension
        if os.path.isfile(input_path) and item.lower().endswith(FASTA_EXTENSIONS):
            process_fasta_file(input_path, output_dir)
            found_files += 1

    if found_files == 0:
        print(f"\nNo FASTA files found in '{input_dir}' with extensions {FASTA_EXTENSIONS}.")
    else:
        print(f"\nFinished processing {found_files} files.")

if __name__ == "__main__":
    # Get the directory path from the user
    target_directory = input("Enter the path to the directory containing FASTA files: ").strip()

    if not os.path.isdir(target_directory):
        print(f"Error: The path '{target_directory}' is not a valid directory. Exiting.")
    else:
        # Normalize the path and start processing
        process_directory(os.path.abspath(target_directory))
