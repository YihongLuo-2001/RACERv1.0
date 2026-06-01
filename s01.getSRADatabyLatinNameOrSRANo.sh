#!/bin/bash

##############################################################################
# s01.getSRADatabyLatinNameOrSRANo.sh
# 
# Description: 
#   This script automates the retrieval of SRA sequencing data by either species Latin name or
#   specific SRR accession number. It uses SRA Toolkit and Biopython to search, download, and
#   decompress Illumina HiSeq data into a default or user-specified output directory. The script
#   supports configurable output paths, process IDs, and dependency directories for flexible 
#   pipeline integration.
#
# Pipeline Steps:
#   1. Search SRA database for relevant sequencing data
#   2. Download SRA files
#   3. Decompress SRA to FASTQ format
#
# Usage:
#   bash ./s01.getSRADatabyLatinNameOrSRANo.sh [OPTIONS]
#
# Options:
#   -s, --species      Species name for SRA search (eg: "Arabidopsis thaliana")
#   -r, --SSR-NO       SSR numbere for SRA search (eg: "SRR30226561")
#   -o, --output       Output directory prefix (default: "dir")
#   -p, --pid          Process ID to append to output directory
#   -b, --bin-dir      Directory containing pipeline scripts (default: "bin")
#   -d, --output-dir   Root directory for output (default: ".")
#   -h, --help         Display this help message
#
# Example:
#   bash ./s01.getSRADatabyLatinNameOrSRANo.sh -s "Arabidopsis thaliana"
#
# Dependencies:
#   - SRA Toolkit (prefetch, fasterq-dump)
#   - Python 3 with Biopython
#
# Output:
#   - SRR accession number for Illumina HiSeq sequencing in the SRA database
#   - Decompressed SRA data
#
# Author: gashen@implad.ac.cn
# Date: $(date +%Y-%m-%d)
##############################################################################

# Default parameters
#OUTPUT_PREFIX="dir"
#PID=""  # New parameter for process ID
BIN_DIR="bin"  # Directory containing pipeline scripts
OUTPUT_ROOT="./output"
SRA_CLEAN_FILE="SRA.result.clean"
SRA_DATA_DIR="SRAdata"
#Directory for input file
INPUT_ROOT="."
# Function to display usage
usage() {
    echo "This script is used to get SRAdata based on specise Latin name or SRAno."
    echo "Usage: $0 [OPTIONS]"
    echo "Options:"
    echo "  -s, --species    Species name for SRA search (eg: 'Arabidopsis thaliana')"
    echo "  -r, --SSR        Data number (eg: 'SRR30226561')"
#    echo "  -o, --output     Output directory prefix (default: '$OUTPUT_PREFIX')"
#    echo "  -p, --pid        Process ID to append to output directory"
#    echo "  -b, --bin-dir    Directory containing pipeline scripts (default: '$BIN_DIR')"
#    echo "  -d, --output-dir Root directory for output (default: '$OUTPUT_ROOT')"
    echo "  -h, --help       Display this help message"
    echo ""
    echo "Example1: bash  $0 -r \"SRR30226561\""
    echo "Example2: bash  $0 -s \"Arabidopsis thaliana\""
    echo ""
}


# Save original argument count before parsing
ORIGINAL_ARG_COUNT=$#

# Initialize variables
SPECIES=""
SSR_NO=""
USE_R_MODE=false
USE_S_MODE=false

# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -s|--species)
            SPECIES="$2"
            USE_S_MODE=true
	    shift 2
            ;;
        -r|--SSR)
            SSR_NO="$2"
	    USE_R_MODE=true
            shift 2
            ;;
        -o|--output)
            OUTPUT_PREFIX="$2"
            shift 2
            ;;
        -p|--pid)
            PID="$2"
            shift 2
            ;;
        -b|--bin-dir)
            BIN_DIR="$2"
            shift 2
            ;;
        -d|--output-dir)
            OUTPUT_ROOT="$2"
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


# =============================================================================
# SRA Database Automated Search Function
# 
# Description: This function automates searching the NCBI SRA database using
#              combinations of a user-provided term and predefined keywords
#              related to prokaryotic and RNA sequencing. It generates both
#              raw results and a cleaned version with extracted information.
# 
# Usage: sra_search "search_term_with_spaces"
#        sra_search -t "search_term" [-o output_prefix] [-k keywords_file] [-l limit]
# 
# Examples: 
#   sra_search "arabidopsis thaliana"
#   sra_search -t "homo sapiens" -o my_results -l 10
#   sra_search -t "escherichia coli" -k my_keywords.txt
# 
# Author: [Your Name]
# Date: $(date +%Y-%m-%d)
# =============================================================================

# Main SRA search function
sra_search() {
    local USER_QUERY=""
    local OUTPUT_PREFIX="SRA"
    local RESULTS_LIMIT=5
    local KEYWORDS_FILE=""
    
    # Default keywords array
    local DEFAULT_KEYWORDS=(
        "lncRNA"
        "prokaryotic library" 
        "prokaryotic genome sequencing"
        "prokaryotic DNA library"
        "RNA-seq"
    )
    
    local KEYWORDS=("${DEFAULT_KEYWORDS[@]}")
    
    # Function to display usage information
    usage() {
        echo "Usage: sra_search [OPTIONS] \"search_term\""
        echo "       sra_search -t \"search_term\" [OPTIONS]"
        echo ""
        echo "Options:"
        echo "  -t, --term TERM      Search term (required)"
        echo "  -o, --output PREFIX  Output file prefix (default: SRA)"
        echo "  -l, --limit NUM      Number of results per keyword (default: 5)"
        echo "  -k, --keywords FILE  File containing custom keywords (one per line)"
        echo "  -h, --help           Display this help message"
        echo ""
        echo "Examples:"
        echo "  sra_search \"arabidopsis thaliana\""
        echo "  sra_search -t \"homo sapiens\" -o my_results -l 10"
        echo "  sra_search -t \"escherichia coli\" -k my_keywords.txt"
        echo ""
        echo "Output files:"
        echo "  PREFIX.result.raw    - Raw SRA search results"
        echo "  PREFIX.result.clean  - Cleaned results with categories"
        echo "  PREFIX.debug.log     - Debug information for 'Other' category"
    }
    
    # Parse command line arguments
    while [[ $# -gt 0 ]]; do
        case $1 in
            -t|--term)
                USER_QUERY="$2"
                shift 2
                ;;
            -o|--output)
                OUTPUT_PREFIX="$2"
                shift 2
                ;;
            -l|--limit)
                RESULTS_LIMIT="$2"
                shift 2
                ;;
            -k|--keywords)
                KEYWORDS_FILE="$2"
                shift 2
                ;;
            -h|--help)
                usage
                return 0
                ;;
            -*)
                echo "Error: Unknown option $1" >&2
                usage
                return 1
                ;;
            *)
                # Assume any non-option argument is the search term
                if [[ -z "$USER_QUERY" ]]; then
                    USER_QUERY="$1"
                else
                    echo "Error: Multiple search terms provided or invalid argument: $1" >&2
                    usage
                    return 1
                fi
                shift
                ;;
        esac
    done
    
    # Validate required parameters
    if [[ -z "$USER_QUERY" ]]; then
        echo "Error: No search term provided!" >&2
        usage
        return 1
    fi
    
    if [[ ! "$RESULTS_LIMIT" =~ ^[0-9]+$ ]] || [[ "$RESULTS_LIMIT" -lt 1 ]]; then
        echo "Error: Limit must be a positive integer" >&2
        return 1
    fi
    
    # Load custom keywords if provided
    if [[ -n "$KEYWORDS_FILE" ]]; then
        if [[ ! -f "$KEYWORDS_FILE" ]]; then
            echo "Error: Keywords file '$KEYWORDS_FILE' not found" >&2
            return 1
        fi
        
        # Read keywords from file
        KEYWORDS=()
        while IFS= read -r line || [[ -n "$line" ]]; do
            # Skip empty lines and comments
            [[ -z "$line" || "$line" =~ ^[[:space:]]*# ]] && continue
            KEYWORDS+=("$line")
        done < "$KEYWORDS_FILE"
        
        if [[ ${#KEYWORDS[@]} -eq 0 ]]; then
            echo "Error: No valid keywords found in file '$KEYWORDS_FILE'" >&2
            return 1
        fi
    fi
    
    # Set output file names
    local RAW_OUTPUT_FILE="${OUTPUT_PREFIX}.result.raw"
    local CLEAN_OUTPUT_FILE="${OUTPUT_PREFIX}.result.clean"
    local DEBUG_FILE="${OUTPUT_PREFIX}.debug.log"
    
    # Function to check and remove existing files
    cleanup_files() {
        local files=("$RAW_OUTPUT_FILE" "$CLEAN_OUTPUT_FILE" "$DEBUG_FILE")
        
        for file in "${files[@]}"; do
            if [ -f "$file" ]; then
                echo "Found existing file: $file"
                rm "$file"
                echo "Removed previous file: $file"
            fi
        done
    }
    
    # Function to analyze why lines are categorized as "Other"
    analyze_other_cases() {
        echo "Analyzing 'Other' category cases..."
        echo "=== DEBUG ANALYSIS ===" > "$DEBUG_FILE"
        
        # Count total lines in raw file
        local total_lines=$(wc -l < "$RAW_OUTPUT_FILE" 2>/dev/null || echo 0)
        echo "Total lines in raw file: $total_lines" >> "$DEBUG_FILE"
        
        # Analyze lines categorized as "Other"
        if [[ -f "$CLEAN_OUTPUT_FILE" ]]; then
            grep -E "^[A-Z][[:alnum:]]+	Other" "$CLEAN_OUTPUT_FILE" | while IFS=$'\t' read -r run_id category; do
                echo "=== Run ID: $run_id ===" >> "$DEBUG_FILE"
                
                # Find the corresponding line in raw file
                local raw_line=$(grep "^$run_id," "$RAW_OUTPUT_FILE" | head -1)
                if [ -n "$raw_line" ]; then
                    echo "Raw data: $raw_line" >> "$DEBUG_FILE"
                    
                    # Check which fields might contain relevant information
                    local library_name=$(echo "$raw_line" | cut -d',' -f12)  # LibraryName
                    local library_strategy=$(echo "$raw_line" | cut -d',' -f13)  # LibraryStrategy
                    local library_selection=$(echo "$raw_line" | cut -d',' -f14)  # LibrarySelection
                    local library_source=$(echo "$raw_line" | cut -d',' -f15)  # LibrarySource
                    
                    echo "LibraryName: $library_name" >> "$DEBUG_FILE"
                    echo "LibraryStrategy: $library_strategy" >> "$DEBUG_FILE"
                    echo "LibrarySelection: $library_selection" >> "$DEBUG_FILE"
                    echo "LibrarySource: $library_source" >> "$DEBUG_FILE"
                    
                    # Check for partial matches
                    local found_partial=false
                    for keyword in "${KEYWORDS[@]}"; do
                        if echo "$library_name $library_strategy $library_selection $library_source" | grep -qi "$keyword"; then
                            echo "PARTIAL MATCH found for: $keyword" >> "$DEBUG_FILE"
                            found_partial=true
                        fi
                    done
                    
                    if [ "$found_partial" = "false" ]; then
                        echo "NO keyword matches found in main fields" >> "$DEBUG_FILE"
                    fi
                else
                    echo "No corresponding raw data found" >> "$DEBUG_FILE"
                fi
                echo "" >> "$DEBUG_FILE"
            done
        fi
        
        echo "Debug analysis saved to: $DEBUG_FILE"
    }
    
    # Enhanced function to process raw results
    process_results() {
        echo "Processing raw results to create clean file..."
        
        # Create header for clean file
        echo -e "Run_ID\tKeyword_Category" > "$CLEAN_OUTPUT_FILE"
        
        # Counter for analysis
        local total_processed=0
        local other_count=0
        
        # Check if raw file exists and has content
        if [[ ! -f "$RAW_OUTPUT_FILE" ]] || [[ ! -s "$RAW_OUTPUT_FILE" ]]; then
            echo "Warning: Raw output file is empty or missing. No results to process." >&2
            return 1
        fi
        
        # Process each line of the raw file
        while IFS= read -r line; do
            # Skip empty lines and separators
            if [[ -z "$line" || "$line" == *"----------------------------------------"* ]]; then
                continue
            fi
            
            # Skip header lines
            if [[ "$line" == "Run,"* && "$line" == *"LibraryName"* ]]; then
                continue
            fi
            
            # Extract the first field (before first comma)
            local run_id=$(echo "$line" | cut -d',' -f1)
            
            # Skip if run_id is empty or doesn't look like a Run ID
            if [[ -z "$run_id" || "$run_id" =~ ^[[:space:]]*$ || ! "$run_id" =~ ^[A-Z][A-Z][A-Z] ]]; then
                continue
            fi
            
            ((total_processed++))
            
            # Enhanced keyword matching - check multiple fields
            local keyword_found=""
            for keyword in "${KEYWORDS[@]}"; do
                # Check multiple fields for better matching
                if echo "$line" | grep -qi "$keyword"; then
                    keyword_found="$keyword"
                    break
                fi
            done
            
            # If no specific keyword found, use "Other"
            if [ -z "$keyword_found" ]; then
                keyword_found="Other"
                ((other_count++))
            fi
            
            # Append to clean file with tab separation
            echo -e "$run_id\t$keyword_found" >> "$CLEAN_OUTPUT_FILE"
            
        done < "$RAW_OUTPUT_FILE"
        
        echo "Clean file created: $CLEAN_OUTPUT_FILE"
        echo "Total entries processed: $total_processed"
        echo "Entries categorized as 'Other': $other_count"
        
        # If there are many "Other" cases, run analysis
        if [ $other_count -gt 0 ]; then
            analyze_other_cases
        fi
        
        return 0
    }
    
    # Main execution starts here
    
    # Clean up existing files
    cleanup_files
    
    # Display script initiation message
    echo "Starting SRA database search..."
    echo "User query term: $USER_QUERY"
    echo "Output prefix: $OUTPUT_PREFIX"
    echo "Results limit per keyword: $RESULTS_LIMIT"
    echo "Number of keywords: ${#KEYWORDS[@]}"
    echo "Raw output file: $RAW_OUTPUT_FILE"
    echo "Clean output file: $CLEAN_OUTPUT_FILE"
    echo "========================================"
    
    # Check if esearch command is available
    if ! command -v esearch &> /dev/null; then
        echo "Error: 'esearch' command not found. Please install NCBI E-utilities." >&2
        return 1
    fi
    
    # Loop through each keyword in the KEYWORDS array
    for keyword in "${KEYWORDS[@]}"; do
        # Display current search combination being executed
        echo "Executing search: \"$USER_QUERY\" AND \"$keyword\""
        
        # Execute the SRA search using esearch and efetch commands
        if esearch -db sra -query "$USER_QUERY AND $keyword" 2>/dev/null | \
           efetch -format runinfo -start 1 -stop "$RESULTS_LIMIT" 2>/dev/null | \
           awk -v kw="$keyword" '{if(NR==2 && $0 != "") print $0 "," kw}' >> "$RAW_OUTPUT_FILE"; then
            echo "  ✓ Search completed for: $keyword"
        else
            echo "  ⚠ Search failed or no results for: $keyword"
        fi
        
        # Add separator between different search results for better readability
        echo "----------------------------------------" >> "$RAW_OUTPUT_FILE"
        
        # Small delay to be respectful to NCBI servers
        sleep 1
    done
    
    # Display search completion message
    echo "========================================"
    echo "SRA search completed!"
    
    # Process the raw results to create clean file
    if process_results; then
        # Display final summary
        echo "========================================"
        echo "PROCESSING SUMMARY"
        echo "========================================"
        echo "User query: $USER_QUERY"
        echo "Output prefix: $OUTPUT_PREFIX"
        echo "Raw results file: $RAW_OUTPUT_FILE"
        echo "Clean results file: $CLEAN_OUTPUT_FILE"
        echo "Debug analysis file: $DEBUG_FILE"
        echo ""
        
        # Show statistics
        if [ -f "$CLEAN_OUTPUT_FILE" ]; then
            local total_entries=$(( $(wc -l < "$CLEAN_OUTPUT_FILE") - 1 ))  # Subtract header
            echo "Total entries in clean file: $total_entries"
            
            if [ $total_entries -gt 0 ]; then
                echo "Keyword category distribution:"
                for keyword in "${KEYWORDS[@]}" "Other"; do
                    local count=$(grep -c "$keyword" "$CLEAN_OUTPUT_FILE" 2>/dev/null || true)
                    if [ "$count" -gt 0 ]; then
                        local percentage=$(( count * 100 / total_entries ))
                        echo "  - $keyword: $count ($percentage%)"
                    fi
                done
            fi
        fi
        
        echo "Processing completed successfully!"
        return 0
    else
        echo "Error: Failed to process results" >&2
        return 1
    fi
}

# Alternative simple function for basic usage
sra_search_simple() {
    local search_term="$*"
    
    if [[ -z "$search_term" ]]; then
        echo "Usage: sra_search_simple \"search_term\""
        echo "Example: sra_search_simple \"arabidopsis thaliana\""
        return 1
    fi
    
    sra_search -t "$search_term"
}

##############################################################################
# SRA Data Download Function with Resume Capability
# 
# Description: 
#   This function downloads SRA data from NCBI using prefetch with random sleep 
#   intervals between downloads to avoid overloading servers. It includes 
#   resume functionality and handles incomplete downloads.
#
# Usage:
#   download_sra -i <input_file> -o <output_directory> [-r <SRR_accession>]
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
##############################################################################

# Convert from search_sra6.sh
# Main download function definition
download_sra() {
    local input_file=""
    local output_dir=""
    local srr_id=""

    # Parse command line arguments using getopt for robust argument handling
    local OPTS=$(getopt -o i:o:r:h --long input:,output:,run:,help -n 'download_sra' -- "$@")
    if [ $? != 0 ] ; then
        echo "Error: Failed to parse command line options." >&2 
        return 1 
    fi
    eval set -- "$OPTS"

    # Process command line arguments
    while true; do
        case "$1" in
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
                # Display help message
                echo "Usage: download_sra -i <input_file> -o <output_directory> [-r <SRR_accession>]"
                echo ""
                echo "Options:"
                echo "  -i, --input FILE    Tab-separated file with SRR accessions in first column"
                echo "  -o, --output DIR    Directory where SRA files will be downloaded"
                echo "  -r, --run SRR_ID    Single SRR accession to download (alternative to -i)"
                echo "  -h, --help          Display this help message"
                shift
                return 0
                ;;
            --)
                shift
                break
                ;;
            *)
                echo "Internal error: Unexpected argument processing" >&2
                return 1
                ;;
        esac
    done

    # Validate that output directory is provided
    if [[ -z "$output_dir" ]]; then
        echo "Error: Output directory is required" >&2
        return 1
    fi

    # Check for mutual exclusivity of input file and single SRR ID
    if [[ -n "$input_file" && -n "$srr_id" ]]; then
        echo "Error: Cannot use both -i and -r options simultaneously" >&2
        echo "Please specify either an input file or a single SRR accession" >&2
        return 1
    fi

    # Ensure at least one of input file or SRR ID is provided
    if [[ -z "$input_file" && -z "$srr_id" ]]; then
        echo "Error: Either input file (-i) or SRR accession (-r) must be specified" >&2
        return 1
    fi

    # Create output directory with error checking
    echo "Creating output directory: $output_dir"
    mkdir -p "$output_dir" || {
        echo "Error: Failed to create output directory '$output_dir'" >&2
        return 1
    }

    # Function to download a single SRR accession
    # @param $1: SRR accession ID
    # @param $2: Output directory path
    # @return: 0 on success, 1 on failure
    download_single_srr() {
        local srr_id="$1"
        local output_dir="$2"
        
        local srr_dir="$output_dir/$srr_id"
        
        echo "Processing: $srr_id"
        
        # Check if download directory already exists
        if [ -d "$srr_dir" ]; then
            # Check for existing .sra file to avoid re-downloading
            if ls "$srr_dir"/*.sra 1> /dev/null 2>&1; then
                echo "  ✓ SRA file already exists, skipping download"
                return 0
            fi
            
            # Clean up lock files from previous failed downloads
            local lock_files=$(find "$srr_dir" -name ".*sra.lock" -type f)
            if [ -n "$lock_files" ]; then
                echo "  ! Found lock files from previous failed download, cleaning up..."
                rm -f "$srr_dir"/.*sra.lock
                echo "  ✓ Lock files removed"
            fi
            
            # Clean up partial download files
            local partial_files=$(find "$srr_dir" -name "*.sra.*" -type f)
            if [ -n "$partial_files" ]; then
                echo "  ! Found partial download files, cleaning up..."
                rm -f "$srr_dir"/*.sra.*
                echo "  ✓ Partial files removed"
            fi
        fi
        
        # Download the SRA file using NCBI's prefetch tool
        echo "  ↓ Downloading SRA data..."
        if prefetch -O "$output_dir" "$srr_id" 2>/dev/null; then
            echo "  ✓ Download completed successfully"
            return 0
        else
            echo "  ✗ Download failed for $srr_id"
            # Clean up directory if download failed
            if [ -d "$srr_dir" ]; then
                echo "  ! Cleaning up failed download directory..."
                rm -rf "$srr_dir"
            fi
            return 1
        fi
    }

    # Main download execution logic
    if [[ -n "$srr_id" ]]; then
        # Single SRR download mode
        echo "=========================================="
        echo "SRA Download Function Started"
        echo "=========================================="
        echo "SRR accession:  $srr_id"
        echo "Output directory: $output_dir"
        echo "Mode: Single download"
        echo "=========================================="
        
        # Download single SRR and display result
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
            return 1
        fi
        
    else
        # Batch download mode from input file
        
        # Validate input file existence and content
        if [ ! -f "$input_file" ]; then
            echo "Error: Input file '$input_file' does not exist or is not a regular file" >&2
            return 1
        fi

        if [ ! -s "$input_file" ]; then
            echo "Error: Input file '$input_file' is empty" >&2
            return 1
        fi

        # Count total number of SRR accessions for progress tracking
        local total=$(awk -F'\t' 'NR>1 && $1 != "" {count++} END {print count+0}' "$input_file")
        if [ "$total" -eq 0 ]; then
            echo "Error: No valid SRR accessions found in input file" >&2
            echo "Please check that the file has data rows and SRR IDs are in the first column" >&2
            return 1
        fi

        # Display batch download header
        echo "=========================================="
        echo "SRA Download Function Started"
        echo "=========================================="
        echo "Input file:    $input_file"
        echo "Output directory: $output_dir"
        echo "Total SRR accessions: $total"
        echo "Mode: Batch download"
        echo "=========================================="

        local current=0
        local success_count=0

        # Process each SRR accession from the input file
        while IFS=$'\t' read -r srr_id _; do
            # Skip empty lines and header row
            if [[ -n "$srr_id" && "$srr_id" != "Run" ]]; then
                ((current++))
                
                echo "[$current/$total] Processing: $srr_id"
                
                # Download current SRR and track success
                if download_single_srr "$srr_id" "$output_dir"; then
                    ((success_count++))
                fi
                
                # Add random sleep interval between downloads (except after last one)
                # to be respectful to NCBI servers
                if [ $current -lt $total ]; then
                    local sleep_time=$((RANDOM % 51 + 10))  # 10-60 seconds
                    echo "  ⏳ Waiting $sleep_time seconds before next download..."
                    sleep $sleep_time
                    echo ""
                fi
            fi
#        done < <(tail -n +2 "$input_file")  # Skip header line
        done < <(awk -F'\t' 'NR==2 && $1 != "" {print $1}' "$input_file")
        # Display final batch download summary
        echo "=========================================="
        echo "Download Summary"
        echo "=========================================="
        echo "Total processed: $current"
        echo "Successfully downloaded: $success_count"
        echo "Skipped (already exists): $((current - success_count))"
        echo "Output directory: $output_dir"
        echo "=========================================="

        # Final status message
        if [ $current -eq $success_count ]; then
            echo "✓ All downloads completed successfully or were skipped"
        else
            echo "! Some downloads may have failed. Check the log above."
        fi
    fi
}

# Simplified version of the function for quick usage
# Usage: download_sra_simple <input_file> <output_dir> [<srr_id>]
download_sra_simple() {
    local input_file="$1"
    local output_dir="$2"
    local srr_id="$3"
    
    # Validate required parameters
    if [[ -z "$output_dir" ]]; then
        echo "Error: Output directory is required" >&2
        return 1
    fi
    
    # Create output directory
    mkdir -p "$output_dir" || return 1
    
    # Inner function for downloading single SRR
    download_one() {
        local srr="$1"
        local out_dir="$2"
        echo "Downloading: $srr"
        
        # Clean up any existing lock or partial files
        find "$out_dir/$srr" -name ".*sra.lock" -delete 2>/dev/null
        find "$out_dir/$srr" -name "*.sra.*" -delete 2>/dev/null
        
        # Skip if file already exists
        if ls "$out_dir/$srr"/*.sra 1>/dev/null 2>&1; then
            echo "  ✓ Already exists, skipping"
            return 0
        fi
        
        # Execute download
        if prefetch -O "$out_dir" "$srr" 2>/dev/null; then
            echo "  ✓ Download successful"
            return 0
        else
            echo "  ✗ Download failed"
            return 1
        fi
    }
    
    # Execute appropriate download mode
    if [[ -n "$srr_id" ]]; then
        # Single download mode
        download_one "$srr_id" "$output_dir"
    else
        # Batch download mode
        while IFS=$'\t' read -r srr _; do
            # Skip empty lines and header
            [[ -n "$srr" && "$srr" != "Run" ]] || continue
            download_one "$srr" "$output_dir"
            # Random sleep to be server-friendly
            sleep $((RANDOM % 51 + 10))
        done < <(tail -n +2 "$input_file")
    fi
}

# SRA to FASTQ Conversion Function
# This function recursively processes all .sra files in subdirectories
# using fastq-dump with --split-files option, only if corresponding
# FASTQ files don't already exist
# Usage: convert_sra_to_fastq [search_directory]
# Default search_directory is current directory (.)
convert_sra_to_fastq() {
    local search_path="${1:-.}"  # Use parameter or default to current directory
    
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

    # Main conversion logic
    echo "Starting SRA to FASTQ conversion process..."
    echo "Search path: $search_path"
    echo "=============================================="
    
    # Check if fastq-dump is available
    if ! command -v fastq-dump &> /dev/null; then
        echo "Error: fastq-dump command not found. Please install SRA Toolkit." >&2
        return 1
    fi
    
    # Find all .sra files in specified directory and subdirectories
    local sra_files
    sra_files=$(find "$search_path" -name "*.sra" -type f)
    
    # Check if any SRA files were found
    if [ -z "$sra_files" ]; then
        echo "No .sra files found in $search_path and subdirectories."
        return 0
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
#    echo "Failed: $failed_count file(s)"
    echo "Total SRA files found: $(echo "$sra_files" | wc -l) file(s)"
    
    if [ $failed_count -gt 0 ]; then
        return 1
    else
        return 0
    fi
}

#####################################################################
# Main Pipeline
#####################################################################

# Validate parameters
if [[ "$USE_DEFAULTS" != "true" && "$ORIGINAL_ARG_COUNT" -eq 0 ]]; then
    echo ""
    echo "Error: No parameters provided."
    echo ""
    usage
    exit 1
fi

# Apply PID to output directory if provided
if [ -n "$PID" ]; then
#    OUTPUT_PREFIX="${OUTPUT_PREFIX}_${PID}"
#    OUTPUT_PREFIX="${OUTPUT_PREFIX}_${PID}"
echo ""
fi

# Construct full output path
#FULL_OUTPUT_PATH="${OUTPUT_ROOT}/${OUTPUT_PREFIX}"
FULL_OUTPUT_PATH="${OUTPUT_ROOT}"

# Check if script directory exists
#if [ ! -d "$BIN_DIR" ]; then
#    echo "Error: Script directory '$BIN_DIR' not found!"
#    exit 1
#fi

# Check if output root directory exists, create if not
if [ ! -d "$OUTPUT_ROOT" ]; then
    echo "Creating output root directory: $OUTPUT_ROOT"
    mkdir -p "$OUTPUT_ROOT"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to create output root directory '$OUTPUT_ROOT'"
        exit 1
    fi
fi

# Create output directories
mkdir -p "${FULL_OUTPUT_PATH}/logs"
mkdir -p "${FULL_OUTPUT_PATH}/results"

# Function to log messages with timestamp
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "${FULL_OUTPUT_PATH_ABS}/logs/pipeline.log"
}

# Function to check command success
check_success() {
    if [ $? -eq 0 ]; then
        log "✓ $1 completed successfully"
    else
        log "✗ $1 failed"
        exit 1
    fi
}

# Function to get absolute path
get_absolute_path() {
    local path="$1"
    if [[ "$path" == /* ]]; then
        echo "$path"
    else
        echo "$(cd "$(dirname "$path")" && pwd)/$(basename "$path")"
    fi
}

# Get absolute paths for important directories
BIN_DIR_ABS=$(get_absolute_path "$BIN_DIR")
OUTPUT_ROOT_ABS=$(get_absolute_path "$OUTPUT_ROOT")
FULL_OUTPUT_PATH_ABS=$(get_absolute_path "$FULL_OUTPUT_PATH")
INPUT_ROOT_ABS=$(get_absolute_path "$INPUT_ROOT")
##############################################################################
# Pipeline Execution
##############################################################################

#log "Starting automatical pipeline for downloading SSR data for $SPECIES from NCBI SRA database"
#log "Script directory: $BIN_DIR_ABS"
log "Output root: $OUTPUT_ROOT_ABS"
log "Full output path: $FULL_OUTPUT_PATH_ABS"
if [ -n "$PID" ]; then
    log "Process ID: $PID"
fi

# Check for conflicting parameters and give warning
if [[ "$USE_R_MODE" == "true" && "$USE_S_MODE" == "true" ]]; then
    echo "Warning: Both -r ($SSR_NO) and -s ($SPECIES) parameters provided."
    echo "Warning: Using -r mode (direct download) and ignoring -s parameter."
    echo ""
fi

# Execute corresponding pipeline based on parameters
if [[ "$USE_R_MODE" == "true" ]]; then
    # Mode 1: Direct download using -r parameter (highest priority)
    log "Using direct download mode for SRR: $SSR_NO"
    
    # Step 2: Download SRA files (skip SRA search)
    log "Step 2/7: Downloading SRA files"
    cd "$FULL_OUTPUT_PATH"
    #bash "${BIN_DIR_ABS}/download_SRR4.sh" -r "$SSR_NO" -o "$SRA_DATA_DIR"
    download_sra -r "$SSR_NO" -o "$SRA_DATA_DIR"
    check_success "SRA file download"
    
elif [[ "$USE_S_MODE" == "true" ]]; then
    # Mode 2: Search and download using -s parameter
    log "Using species search mode for: $SPECIES"
    
    # Step 1: Search SRA database for relevant sequencing data
    log "Step 1/7: Searching SRA database for $SPECIES"
    cd "$FULL_OUTPUT_PATH"
   # bash "${BIN_DIR_ABS}/search_sra6.sh" "$SPECIES"
    sra_search "$SPECIES"
    check_success "SRA database search"
    
    # Step 2: Download SRA files
    log "Step 2/7: Downloading SRA files"
   # bash "${BIN_DIR_ABS}/download_SRR4.sh" -i "$SRA_CLEAN_FILE" -o "$SRA_DATA_DIR"
    download_sra -i "$SRA_CLEAN_FILE" -o "$SRA_DATA_DIR"
    check_success "SRA file download"
    
else
    # Error: Neither parameter provided
    log "Error: Either -r (SRR number) or -s (species) parameter must be provided"
    log "Usage:"
    log "  -r SRR_NUMBER    Direct download of specific SRR accession"
    log "  -s SPECIES       Search and download data for species"
    exit 1
fi

# Step 3: Decompress SRA to FASTQ format
log "Step 3/7: Decompressing SRA files to FASTQ"
cd "$SRA_DATA_DIR"
#bash "${BIN_DIR_ABS}/decompress_sra.sh"

# Convert SRA files in current directory
convert_sra_to_fastq

check_success "SRA file decompression"

# Final organization and summary
log "Organizing final results in ${FULL_OUTPUT_PATH}/"
#mv alignment_results/* "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true
cp "${FULL_OUTPUT_PATH_ABS}/SRA.result.raw" "${FULL_OUTPUT_PATH_ABS}/results/" 2>/dev/null || true
cp "${FULL_OUTPUT_PATH_ABS}/SRA.result.clean" "${FULL_OUTPUT_PATH_ABS}/results/" 2>/dev/null || true
#mv "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt" "${FULL_OUTPUT_PATH_ABS}/results/" 2>/dev/null || true

# Generate summary report
if [ ! -f "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt" ]; then
    touch "${FULL_OUTPUT_PATH_ABS}/logs/pipeline_summary.txt"
#    echo "FULL_OUTPUT_PATH_ABS is: ${FULL_OUTPUT_PATH_ABS}"
fi

log "Generating pipeline summary report"
{
    echo "Annotation Validation Pipeline Summary"
    echo "======================================"
    echo "Species: $SPECIES"
    if [ -n "$PID" ]; then
        echo "Process ID: $PID"
    fi
#    echo "Script directory: $BIN_DIR_ABS"
#    echo "Output root: $OUTPUT_ROOT_ABS"
    echo "Output prefix: $OUTPUT_PREFIX"
    echo "Full output path: $FULL_OUTPUT_PATH_ABS"
    echo "Pipeline completed: $(date '+%Y-%m-%d %H:%M:%S')"
    echo ""
    echo "Output files:"
    find "${FULL_OUTPUT_PATH_ABS}" -type f -name "*.bam" -o -name "*.jpg" -o -name "*.txt" | sort
} > "${FULL_OUTPUT_PATH_ABS}/logs/pipeline_summary.txt"

log "Pipeline completed successfully!"
echo ""
echo "=========================================="
echo "AUTOMATICAL DOWNLOADING PIPELINE COMPLETED"
echo "=========================================="
#echo "Species:        $SPECIES"
if [ -n "$PID" ]; then
    echo "Process ID:     $PID"
fi
#echo "Script directory: $BIN_DIR_ABS"
#echo "Output root:     $OUTPUT_ROOT_ABS"
echo "Results directory: ${FULL_OUTPUT_PATH}/"
#echo "Summary report:  ${FULL_OUTPUT_PATH}/pipeline_summary.txt"
#echo "Log file:        ${FULL_OUTPUT_PATH}/logs/pipeline.log"
echo "=========================================="
