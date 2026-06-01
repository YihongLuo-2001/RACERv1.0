#!/bin/bash

##############################################################################
# SRA Data Download Script with Resume Capability
# 
# Description: 
#   This script downloads SRA data from NCBI using prefetch with random sleep 
#   intervals between downloads to avoid overloading servers. It includes 
#   resume functionality and handles incomplete downloads.
#
# Usage:
#   ./download_sra.sh -i <input_file> -o <output_directory> [-r <SRR_accession>]
#
# Arguments:
#   -i, --input      - Tab-separated file containing SRR accessions in first column
#   -o, --output     - Directory where SRA files will be downloaded
#   -r, --run        - Single SRR accession to download (alternative to input file)
#
# Input File Format:
#   The input file should be tab-separated with SRR accessions in the first column.
#   Example:
#     Run     Sample    Data
#     SRR001  Sample1   100GB
#     SRR002  Sample2   200GB
#
# Features:
#   - Resume interrupted downloads
#   - Skip already completed downloads
#   - Clean up lock files from failed downloads
#   - Random sleep intervals to be server-friendly
#   - Progress tracking
#
# Dependencies:
#   - SRA Toolkit (prefetch command)
#   - awk, bash, standard Unix utilities
#
# Author: [Your Name]
# Date: $(date +%Y-%m-%d)
##############################################################################

# Initialize variables
input_file=""
output_dir=""
srr_id=""

# Function to display usage information
usage() {
    echo "Usage: $0 -i <input_file> -o <output_directory> [-r <SRR_accession>]"
    echo ""
    echo "Options:"
    echo "  -i, --input FILE    Tab-separated file with SRR accessions in first column"
    echo "  -o, --output DIR    Directory where SRA files will be downloaded"
    echo "  -r, --run SRR_ID    Single SRR accession to download (alternative to -i)"
    echo "  -h, --help          Display this help message"
    echo ""
    echo "Examples:"
    echo "  Download from a list: $0 -i sra_list.txt -o ./sra_data"
    echo "  Download single SRR:  $0 -r SRR1234567 -o ./sra_data"
    echo ""
    echo "Note: Either -i or -r must be specified, but not both"
    echo "Input file should be tab-separated with SRR accessions in first column"
}

# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -i|--input)
            input_file="$2"
            shift 2
            ;;
        -o|--output)
            output_dir="$2"
            shift 2
            ;;
        -r|--run)
            srr_id="$2"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Error: Unknown option $1"
            usage
            exit 1
            ;;
    esac
done

# Validate required arguments and mutual exclusivity
if [[ -z "$output_dir" ]]; then
    echo "Error: Output directory is required"
    usage
    exit 1
fi

if [[ -n "$input_file" && -n "$srr_id" ]]; then
    echo "Error: Cannot use both -i and -r options simultaneously"
    echo "Please specify either an input file or a single SRR accession"
    usage
    exit 1
fi

if [[ -z "$input_file" && -z "$srr_id" ]]; then
    echo "Error: Either input file (-i) or SRR accession (-r) must be specified"
    usage
    exit 1
fi

# Create output directory
echo "Creating output directory: $output_dir"
mkdir -p "$output_dir"

if [ $? -ne 0 ]; then
    echo "Error: Failed to create output directory '$output_dir'"
    exit 1
fi

# Function to download a single SRR
download_single_srr() {
    local srr_id="$1"
    local output_dir="$2"
    
    srr_dir="$output_dir/$srr_id"
    
    echo "Processing: $srr_id"
    
    # Check if download directory exists
    if [ -d "$srr_dir" ]; then
        # Check for existing .sra file
        if ls "$srr_dir"/*.sra 1> /dev/null 2>&1; then
            echo "  ✓ SRA file already exists, skipping download"
            return 0
        fi
        
        # Check for lock files from failed downloads
        lock_files=$(find "$srr_dir" -name ".*sra.lock" -type f)
        if [ -n "$lock_files" ]; then
            echo "  ! Found lock files from previous failed download, cleaning up..."
            rm -f "$srr_dir"/.*sra.lock
            echo "  ✓ Lock files removed"
        fi
        
        # Check for any partial download files that might need cleanup
        partial_files=$(find "$srr_dir" -name "*.sra.*" -type f)
        if [ -n "$partial_files" ]; then
            echo "  ! Found partial download files, cleaning up..."
            rm -f "$srr_dir"/*.sra.*
            echo "  ✓ Partial files removed"
        fi
    fi
    
    # Download the SRA file
    echo "  ↓ Downloading SRA data..."
    if prefetch -O "$output_dir" "$srr_id" 2>/dev/null; then
        echo "  ✓ Download completed successfully"
        return 0
    else
        echo "  ✗ Download failed for $srr_id"
        # Check if directory was created but download failed
        if [ -d "$srr_dir" ]; then
            echo "  ! Cleaning up failed download directory..."
            rm -rf "$srr_dir"
        fi
        return 1
    fi
}

# Main download logic
if [[ -n "$srr_id" ]]; then
    # Single SRR download mode
    echo "=========================================="
    echo "SRA Download Script Started"
    echo "=========================================="
    echo "SRR accession:  $srr_id"
    echo "Output directory: $output_dir"
    echo "Mode: Single download"
    echo "=========================================="
    
    if download_single_srr "$srr_id" "$output_dir"; then
        echo "=========================================="
        echo "Download Summary"
        echo "=========================================="
        echo "✓ Download completed successfully"
        echo "SRR accession: $srr_id"
        echo "Output directory: $output_dir"
        echo "=========================================="
    else
        echo "=========================================="
        echo "Download Summary"
        echo "=========================================="
        echo "✗ Download failed for $srr_id"
        echo "=========================================="
        exit 1
    fi
    
else
    # Batch download from input file mode
    # Validate input file
    if [ ! -f "$input_file" ]; then
        echo "Error: Input file '$input_file' does not exist or is not a regular file"
        exit 1
    fi

    if [ ! -s "$input_file" ]; then
        echo "Error: Input file '$input_file' is empty"
        exit 1
    fi

    # Get total number of SRR accessions for progress tracking
    total=$(awk -F'\t' 'NR>1 && $1 != "" {count++} END {print count+0}' "$input_file")

    if [ "$total" -eq 0 ]; then
        echo "Error: No valid SRR accessions found in input file"
        echo "Please check that the file has data rows and SRR IDs are in the first column"
        exit 1
    fi

    echo "=========================================="
    echo "SRA Download Script Started"
    echo "=========================================="
    echo "Input file:    $input_file"
    echo "Output directory: $output_dir"
    echo "Total SRR accessions: $total"
    echo "Mode: Batch download"
    echo "=========================================="

    current=0
    success_count=0
    skip_count=0

    # Extract SRR accessions and download with sleep intervals
#    awk -F'\t' 'NR>1 && $1 != "" {print $1}' "$input_file" | while read srr_id; do
    awk -F'\t' 'NR==2 && $1 != "" {print $1}' "$input_file" | while read srr_id; do
        if [ -n "$srr_id" ]; then
            ((current++))
            
            echo "[$current/$total] Processing: $srr_id"
            
            if download_single_srr "$srr_id" "$output_dir"; then
                ((success_count++))
            else
                # Error already logged in download_single_srr function
                :
            fi
            
            # Random sleep between 10-60 seconds (except after last download)
            if [ $current -lt $total ]; then
                sleep_time=$((RANDOM % 51 + 10))  # 10-60 seconds
                echo "  ⏳ Waiting $sleep_time seconds before next download..."
                sleep $sleep_time
                echo ""
            fi
        fi
    done

    # Final summary for batch mode
    echo "=========================================="
    echo "Download Summary"
    echo "=========================================="
    echo "Total processed: $current"
    echo "Successfully downloaded: $success_count"
    echo "Skipped (already exists): $((current - success_count))"
    echo "Failed: $((current - success_count - (current - success_count)))"
    echo "Output directory: $output_dir"
    echo "=========================================="

    # Check if all downloads were successful
    if [ $current -eq $success_count ]; then
        echo "✓ All downloads completed successfully or were skipped"
    else
        echo "! Some downloads may have failed. Check the log above."
    fi
fi
