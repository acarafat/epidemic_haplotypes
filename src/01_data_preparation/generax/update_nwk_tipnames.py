import re
import sys

def clean_tree_tips(input_tree_file, output_tree_file):
    """
    Reads a Newick tree file, replaces dots (.) with underscores (_) in tip labels,
    and writes the modified tree to a new file, preserving branch length precision.
    This function uses Python's built-in 're' module and does not require external libraries.

    Args:
        input_tree_file (str): Path to the input tree file in Newick format.
        output_tree_file (str): Path to save the modified tree.
    """
    try:
        with open(input_tree_file, 'r') as f:
            newick_string = f.read().strip()

        # Regular expression to match a tip name and its corresponding branch length.
        pattern = re.compile(r"([A-Za-z0-9\._]+):([0-9\.eE-]+)")

        def replacer(match):
            tip_name = match.group(1).replace('.', '_')
            branch_length = match.group(2)
            return f"{tip_name}:{branch_length}"

        cleaned_string = re.sub(pattern, replacer, newick_string)

        with open(output_tree_file, 'w') as f:
            f.write(cleaned_string)

        print(f"Successfully processed tree. Modified tree saved to '{output_tree_file}'.")

    except FileNotFoundError:
        print(f"Error: The file '{input_tree_file}' was not found.")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")

# The main part of the script that uses sys.argv
if __name__ == "__main__":
    # Check if the correct number of command-line arguments are provided.
    # sys.argv[0] is the script name itself, so we expect 3 arguments in total.
    if len(sys.argv) != 3:
        print("Usage: python your_script.py <input_file> <output_file>")
        sys.exit(1)

    # Get the input and output file paths from the command-line arguments.
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    clean_tree_tips(input_file, output_file)
