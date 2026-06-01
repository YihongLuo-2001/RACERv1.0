#!/bin/bash

##############################################################################
# search_download_SRA_module.sh
# 
# Description: 
#   Validate gene annotation accuracy by mapping high-throughput sequencing 
#   data to genomic features. This pipeline performs SRA data retrieval,
#   read mapping, and gene expression analysis to assess annotation quality.
#
# Pipeline Steps:
#   1. Search SRA database for relevant sequencing data
#   2. Download SRA files
#   3. Decompress SRA to FASTQ format
#
# Usage:
#   bash ./search_download_SRA_module.sh [OPTIONS]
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
#   bash ./search_download_SRA_module.sh -s "Arabidopsis thaliana" -p "run001" -d "/path/to/output"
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
OUTPUT_ROOT="./output2"
SRA_CLEAN_FILE="SRA.result.clean"
SRA_DATA_DIR="SRAdata"
#Directory for input file
INPUT_ROOT="."
# Function to display usage
usage() {
    echo "Usage: $0 [OPTIONS]"
    echo "Options:"
    echo "  -s, --species    Species name for SRA search (eg: 'Arabidopsis thaliana')"
    echo "  -r, --SSR        Data number (eg: 'SRR30226561')"
#    echo "  -o, --output     Output directory prefix (default: '$OUTPUT_PREFIX')"
#    echo "  -p, --pid        Process ID to append to output directory"
    echo "  -b, --bin-dir    Directory containing pipeline scripts (default: '$BIN_DIR')"
    echo "  -d, --output-dir Root directory for output (default: '$OUTPUT_ROOT')"
    echo "  -h, --help       Display this help message"
    echo ""
    echo "Example: bash  $0 -r \"SRR30226561\""
    echo "Example: bash  $0 -s \"Arabidopsis thaliana\""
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
    echo "Failed: $failed_count file(s)"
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
echo "test"
fi

# Construct full output path
#FULL_OUTPUT_PATH="${OUTPUT_ROOT}/${OUTPUT_PREFIX}"
FULL_OUTPUT_PATH="${OUTPUT_ROOT}"

# Check if script directory exists
if [ ! -d "$BIN_DIR" ]; then
    echo "Error: Script directory '$BIN_DIR' not found!"
    exit 1
fi

# Check if output root directory exists, create if not
if [ ! -d "$OUTPUT_ROOT" ]; then
    echo "Creating output root directory: $OUTPUT_ROOT"
    mkdir -p "$OUTPUT_ROOT"
    if [ $? -ne 0 ]; then
        echo "Error: Failed to create output root directory '$OUTPUT_ROOT'"
        exit 1
    fi
fi

# Check for required script files with detailed reporting
echo "Checking required script files in $BIN_DIR:"

if [ ! -f "$BIN_DIR/search_sra6.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/search_sra6.sh not found - SRA search functionality missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/search_sra6.sh"
fi

if [ ! -f "$BIN_DIR/download_SRR4.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/download_SRR4.sh not found - Download functionality missing" 
    exit 1
else
    echo "  ✓ $BIN_DIR/download_SRR4.sh"
fi

if [ ! -f "$BIN_DIR/decompress_sra.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/decompress_sra.sh not found - SRA decompression missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/decompress_sra.sh"
fi

echo "All required scripts are available."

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

log "Starting automatical pipeline for downloading SSR data for $SPECIES from NCBI SRA database"
log "Script directory: $BIN_DIR_ABS"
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
    bash "${BIN_DIR_ABS}/download_SRR4.sh" -r "$SSR_NO" -o "$SRA_DATA_DIR"
    check_success "SRA file download"
    
elif [[ "$USE_S_MODE" == "true" ]]; then
    # Mode 2: Search and download using -s parameter
    log "Using species search mode for: $SPECIES"
    
    # Step 1: Search SRA database for relevant sequencing data
    log "Step 1/7: Searching SRA database for $SPECIES"
    cd "$FULL_OUTPUT_PATH"
    bash "${BIN_DIR_ABS}/search_sra6.sh" "$SPECIES"
    check_success "SRA database search"
    
    # Step 2: Download SRA files
    log "Step 2/7: Downloading SRA files"
    bash "${BIN_DIR_ABS}/download_SRR4.sh" -i "$SRA_CLEAN_FILE" -o "$SRA_DATA_DIR"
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
mv alignment_results/* "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true
cp "${FULL_OUTPUT_PATH_ABS}/SRA.result.raw" "${FULL_OUTPUT_PATH_ABS}/results/" 2>/dev/null || true
cp "${FULL_OUTPUT_PATH_ABS}/SRA.result.clean" "${FULL_OUTPUT_PATH_ABS}/results/" 2>/dev/null || true
mv "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt" "${FULL_OUTPUT_PATH_ABS}/results/" 2>/dev/null || true

# Generate summary report
if [ ! -f "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt" ]; then
    touch "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt"
    echo "FULL_OUTPUT_PATH_ABS is: ${FULL_OUTPUT_PATH_ABS}"
fi

log "Generating pipeline summary report"
{
    echo "Annotation Validation Pipeline Summary"
    echo "======================================"
    echo "Species: $SPECIES"
    if [ -n "$PID" ]; then
        echo "Process ID: $PID"
    fi
    echo "Script directory: $BIN_DIR_ABS"
    echo "Output root: $OUTPUT_ROOT_ABS"
    echo "Output prefix: $OUTPUT_PREFIX"
    echo "Full output path: $FULL_OUTPUT_PATH_ABS"
    echo "Pipeline completed: $(date '+%Y-%m-%d %H:%M:%S')"
    echo ""
    echo "Output files:"
    find "${FULL_OUTPUT_PATH_ABS}" -type f -name "*.bam" -o -name "*.jpg" -o -name "*.txt" | sort
} > "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt"

log "Pipeline completed successfully!"
echo ""
echo "=========================================="
echo "AUTOMATICAL DOWNLOADING PIPELINE COMPLETED"
echo "=========================================="
echo "Species:        $SPECIES"
if [ -n "$PID" ]; then
    echo "Process ID:     $PID"
fi
echo "Script directory: $BIN_DIR_ABS"
echo "Output root:     $OUTPUT_ROOT_ABS"
echo "Results directory: ${FULL_OUTPUT_PATH}/"
echo "Summary report:  ${FULL_OUTPUT_PATH}/pipeline_summary.txt"
echo "Log file:        ${FULL_OUTPUT_PATH}/logs/pipeline.log"
echo "=========================================="
