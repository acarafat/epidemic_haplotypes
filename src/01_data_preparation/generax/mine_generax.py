import os
import csv
from typing import Dict, Optional, List, Any

# --- Configuration ---
TARGET_FOLDER = "reconciliations"
FILE_SUFFIX = "_eventCounts.txt"
OUTPUT_FILENAME = "event_ratio_report.csv"
# ---------------------

def parse_event_file(file_path: str) -> Optional[Dict[str, int]]:
    """
    Parses a file expected to contain data in the format 'KEY:VALUE'
    (e.g., T:77, Leaf:225) and returns a dictionary with T and Leaf counts.
    """
    counts = {}
    required_keys = {'T', 'Leaf'}
    
    try:
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if ':' in line:
                    key, value_str = line.split(':', 1)
                    key = key.strip()
                    
                    if key in required_keys:
                        try:
                            # Attempt to convert the value string to an integer
                            counts[key] = int(value_str.strip())
                        except ValueError:
                            print(f"Warning: Non-integer value found for key '{key}' in {file_path}. Skipping.")
                            # If conversion fails, we can't use this file
                            return None
        
        # Ensure both required keys (T and Leaf) were found
        if required_keys.issubset(counts.keys()):
            return counts
        else:
            print(f"Warning: File {file_path} is missing required keys ({required_keys}). Skipping.")
            return None

    except IOError as e:
        print(f"Error reading file {file_path}: {e}. Skipping.")
        return None

def generate_report(parent_dir: str):
    """
    Traverses subdirectories one level down, finds the event count files
    inside 'reconciliations' folders, extracts T and Leaf counts, and
    writes a single CSV report to the parent directory.
    """
    data_rows: List[List[Any]] = []
    
    # Header for the CSV file
    data_rows.append(["folder", "T", "Leaf", "T/Leaf ratio"])

    print(f"Starting analysis in parent directory: {parent_dir}")

    # Iterate through all items in the parent directory
    for item in os.listdir(parent_dir):
        # Path to the potential project subdirectory
        sub_dir_name = item
        sub_dir_path = os.path.join(parent_dir, sub_dir_name)
        
        # Check if it's a directory
        if os.path.isdir(sub_dir_path):
            
            # 1. Check for the required TARGET_FOLDER (e.g., 'reconciliations')
            reconciliation_dir = os.path.join(sub_dir_path, TARGET_FOLDER)
            
            if os.path.isdir(reconciliation_dir):
                # 2. Look for the specific file with the suffix
                target_file_path = None
                
                # We need to find the specific file inside the reconciliation directory
                for file_name in os.listdir(reconciliation_dir):
                    if file_name.endswith(FILE_SUFFIX):
                        target_file_path = os.path.join(reconciliation_dir, file_name)
                        break
                
                if target_file_path:
                    # 3. Parse the file to get counts
                    counts = parse_event_file(target_file_path)
                    
                    if counts:
                        t_val = counts['T']
                        leaf_val = counts['Leaf']
                        
                        # 4. Calculate ratio, ensuring division by zero is handled
                        if leaf_val != 0:
                            t_leaf_ratio = t_val / leaf_val
                        else:
                            t_leaf_ratio = 0.0 # Assuming T/Leaf = 0 if Leaf is 0
                            
                        # 5. Add the row to the report
                        data_rows.append([sub_dir_name, t_val, leaf_val, f"{t_leaf_ratio:.4f}"])
                        print(f" - Data collected for {sub_dir_name}")
                    # If counts is None, warnings were printed in parse_event_file
                else:
                    print(f" - Skipped {sub_dir_name}: No file with suffix '{FILE_SUFFIX}' found in '{reconciliation_dir}'")
            else:
                print(f" - Skipped {sub_dir_name}: '{TARGET_FOLDER}' folder not found.")

    # 6. Write the final CSV report
    output_path = os.path.join(parent_dir, OUTPUT_FILENAME)
    
    if len(data_rows) > 1: # Check if we have more than just the header
        try:
            with open(output_path, 'w', newline='') as csvfile:
                writer = csv.writer(csvfile)
                writer.writerows(data_rows)
            
            print(f"\nReport successfully generated with {len(data_rows) - 1} entries at: {output_path}")
        except IOError as e:
            print(f"Error writing CSV report to {output_path}: {e}")
    else:
        print("\nNo data collected. No report file was generated.")


if __name__ == "__main__":
    # Get the parent directory path from the user
    target_directory = input("Enter the path to the parent directory containing all project subfolders: ").strip()

    if not os.path.isdir(target_directory):
        print(f"Error: The path '{target_directory}' is not a valid directory. Exiting.")
    else:
        # Normalize the path and start processing
        generate_report(os.path.abspath(target_directory))

