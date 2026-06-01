#!/bin/bash

# SRA to FASTQ Conversion Script
# This script recursively processes all .sra files in subdirectories
# using fastq-dump with --split-files option, only if corresponding
# FASTQ files don't already exist

# Function to check if FASTQ files already exist for a given SRA file
check_fastq_exists() {
    local base_name="$1"
    local dir_path="$2"
    
    # Check for various FASTQ file naming patterns
    local patterns=(
        "${base_name}.fastq"
        "${base_name}.fq"
        "${base_name}_1.fastq" "${base_name}_2.fastq"
        "${base_name}_1.fq" "${base_name}_2.fq"
        "${base_name}.fastq.gz"
        "${base_name}.fq.gz"
        "${base_name}_1.fastq.gz" "${base_name}_2.fastq.gz"
        "${base_name}_1.fq.gz" "${base_name}_2.fq.gz"
    )
    
    for pattern in "${patterns[@]}"; do
        if [ -f "${dir_path}/${pattern}" ]; then
            echo "Found existing FASTQ file: ${dir_path}/${pattern}"
            return 0  # FASTQ file exists
        fi
    done
    
    # Check for split files (fastq-dump --split-files output)
    if compgen -G "${dir_path}/${base_name}_*.fastq" > /dev/null || \
       compgen -G "${dir_path}/${base_name}_*.fq" > /dev/null || \
       compgen -G "${dir_path}/${base_name}_*.fastq.gz" > /dev/null || \
       compgen -G "${dir_path}/${base_name}_*.fq.gz" > /dev/null; then
        echo "Found existing split FASTQ files for: ${base_name}"
        return 0  # Split FASTQ files exist
    fi
    
    return 1  # No FASTQ files found
}

# Function to process a single SRA file
process_sra_file() {
    local sra_file="$1"
    local dir_path=$(dirname "$sra_file")
    local base_name=$(basename "$sra_file" .sra)
    
    echo "Checking: $sra_file"
    echo "Output directory: $dir_path"
    
    # Check if FASTQ files already exist
    if check_fastq_exists "$base_name" "$dir_path"; then
        echo "Skipping: FASTQ files already exist for $base_name.sra"
        return 2  # Special return code for skipped files
    fi
    
    # Change to the directory containing the SRA file
    cd "$dir_path" || return 1
    
    # Run fastq-dump command
    echo "Converting $base_name.sra to FASTQ format..."
    fastq-dump --split-files "$base_name.sra"
    
    # Check if conversion was successful
    if [ $? -eq 0 ]; then
        echo "Successfully converted: $base_name.sra"
        # Optional: Remove original SRA file after conversion (uncomment to enable)
        # rm -f "$base_name.sra"
        # echo "Removed original SRA file: $base_name.sra"
    else
        echo "Error: Failed to convert $base_name.sra" >&2
        return 1
    fi
    
    # Return to original directory
    cd - > /dev/null || return 1
}

# Main script execution
main() {
    echo "Starting SRA to FASTQ conversion process..."
    echo "=============================================="
    
    # Check if fastq-dump is available
    if ! command -v fastq-dump &> /dev/null; then
        echo "Error: fastq-dump command not found. Please install SRA Toolkit." >&2
        exit 1
    fi
    
    # Find all .sra files in current directory and subdirectories
    local sra_files
    sra_files=$(find . -name "*.sra" -type f)
    
    # Check if any SRA files were found
    if [ -z "$sra_files" ]; then
        echo "No .sra files found in current directory and subdirectories."
        exit 0
    fi
    
    echo "Found $(echo "$sra_files" | wc -l) .sra file(s) to process:"
    echo "$sra_files"
    echo "=============================================="
    
    # Process each SRA file
    local processed_count=0
    local skipped_count=0
    local failed_count=0
    
    while IFS= read -r sra_file; do
        process_sra_file "$sra_file"
        local result=$?
        
        case $result in
            0) ((processed_count++)) ;;
            1) ((failed_count++)) ;;
            2) ((skipped_count++)) ;;
        esac
        
        echo "----------------------------------------------"
    done <<< "$sra_files"
    
    # Summary report
    echo "Conversion completed!"
    echo "=============================================="
    echo "Summary:"
    echo "Successfully processed: $processed_count file(s)"
    echo "Skipped (FASTQ exists): $skipped_count file(s)"
    echo "Failed: $failed_count file(s)"
    echo "Total SRA files found: $(echo "$sra_files" | wc -l) file(s)"
    
    if [ $failed_count -gt 0 ]; then
        exit 1
    else
        exit 0
    fi
}

# Run the main function
main "$@"
