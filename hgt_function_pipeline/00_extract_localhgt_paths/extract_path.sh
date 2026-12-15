#!/bin/bash

# 1. Top-level directory to search (default: current directory; change to your own path)
SEARCH_DIR="."

# 2. Output file names
OUTPUT_FILE="sample_acc_paths.tsv"
OUTPUT_FILE2="../metadata.txt"

# 3. Write header lines (optional: comment out if you do not want a header)
echo -e "Sample_Name\tAbsolute_Path" > "$OUTPUT_FILE"
echo -e "Sample_Name\tCohort" > "$OUTPUT_FILE2"

# 4. Core command:
#   -L        follow symbolic links
#   -type f   regular files only
#   -name     match the "*acc.csv" suffix
find -L "$SEARCH_DIR" -type f -name "*acc.csv" | while read -r filepath; do

    # Absolute path of the file
    abs_path=$(realpath "$filepath")

    # File name without directory
    filename=$(basename "$filepath")
    # Project / cohort identifier (directory two levels above the file)
    project=$(basename $(dirname $(dirname "$filepath")))
    # Derive the sample name: assumes names like "SAMPLE_acc.csv",
    # "SAMPLE.acc.csv" or "SAMPLEacc.csv". Strip the trailing "acc.csv"
    # together with an optional "." or "_" separator.
    sample_name=${filename%acc.csv}  # strip acc.csv
    sample_name=${sample_name%.}     # strip trailing dot if present
    sample_name=${sample_name%_}     # strip trailing underscore if present

    # Append tab-separated results
    printf "%s\t%s\n" "$sample_name" "$abs_path" >> "$OUTPUT_FILE"
    printf "%s\t%s\n" "$sample_name" "$project" >> "$OUTPUT_FILE2"
done

echo "Done. Results written to: $(realpath $OUTPUT_FILE)"
