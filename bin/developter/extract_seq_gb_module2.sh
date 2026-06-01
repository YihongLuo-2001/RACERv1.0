#!/bin/bash

##############################################################################
# extract_seq_gb_module.sh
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
#   bash ./extract_seq_gb_module.sh [OPTIONS]
#
# Options:
#   -i, --genbank      Genbank file to be extracted  (eg: "example/6342_NC_034327_trans.gb")
#   -g, --name         Specific gene name to be extracted (eg: "rps12")
#   -f, --ext-fasta    Extracted sequence fasta file (eg: "extracted_seq.fasta")
#   -o, --output       Output directory prefix (default: "dir")
#   -p, --pid          Process ID to append to output directory
#   -b, --bin-dir      Directory containing pipeline scripts (default: "bin")
#   -d, --output-dir   Root directory for output (default: ".")
#   -h, --help         Display this help message
#
# Example:
#bash extract_seq_gb_module.sh   -i example/6342_NC_034327_trans.gb -o test -g  rps12
#bash extract_seq_gb_module.sh   -i example/6342_NC_034327_trans.gb -o test
 
#bash ./extract_seq_gb_module.sh -s "Arabidopsis thaliana" -p "run001" -d "/path/to/output"
#
# Dependencies:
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
PID=""  # New parameter for process ID
BIN_DIR="bin"  # Directory containing pipeline scripts
OUTPUT_ROOT="./output2"
SRA_DATA_DIR="SRAdata"
#Directory for input file
INPUT_ROOT="."
# Function to display usage
usage() {
    echo "Usage: $0 [OPTIONS]"
    echo "Options:"
    echo "  -g, --name       Gene name to be extracted from genebank file (eg: 'rps12')"
    echo "  -i, --genbank    Genbank file to be extracted (eg: 'example/6342_NC_034327_trans.gb')"
    echo "  -f, --ext-fasta  Ouput of extracted gene seq fasta file (eg: 'extraced_seq.fasta')"
    echo "  -o, --output     Output directory prefix (default: '$OUTPUT_PREFIX')"
    echo "  -p, --pid        Process ID to append to output directory"
    echo "  -b, --bin-dir    Directory containing pipeline scripts (default: '$BIN_DIR')"
    echo "  -d, --output-dir Root directory for output (default: '$OUTPUT_ROOT')"
    echo "  -h, --help       Display this help message"
    echo ""
    echo "Example: bash  $0 -i example/6342_NC_034327_trans.gb -f extracted_seq.fasta -g rps12"
    echo "Example: bash  $0 -i example/6342_NC_034327_trans.gb -f extracted_seq.fasta"
    echo ""
}


# Save original argument count before parsing
ORIGINAL_ARG_COUNT=$#

# Initialize variables
USE_DEFAULTS=true
# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -f|--extracted_fasta)
	    EXTRACTED_FASTA="$2"
            shift 2
	    ;;
	-i|--genbank)
	    GENBANK_FILE="$2"
            shift 2
	    ;;
	-g|--name)
            GENE_NAME="$2"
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

#echo "GENBANK_FILE GENE_NAME EXTRACTED_FASTA $GENBANK_FILE $GENE_NAME $EXTRACTED_FASTA"

# Validate parameters
if [[ "$USE_DEFAULTS" != "true" && "$ORIGINAL_ARG_COUNT" -eq 0 ]]; then
    echo ""
    echo "Error: No parameters provided 1."
    echo ""
    usage
    exit 1
fi

if [[ -z "$EXTRACTED_FASTA" ]]; then
    echo ""
    echo "Error: Missing required parameter: -f|--ext-fasta"
    echo "Please provide the onput FASTA file using -f or --ext-fasta option"
    echo ""
    usage
    exit 1
fi

# Apply PID to output directory if provided
if [ -n "$PID" ]; then
#    OUTPUT_PREFIX="${OUTPUT_PREFIX}_${PID}"
echo ""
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

if [ ! -f "$BIN_DIR/extract_genes3.py" ]; then
    echo "  ✗ ERROR: $BIN_DIR/extract_genes3.py not found - Gene extraction missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/extract_genes3.py"
fi

if [ ! -f "$BIN_DIR/extract_genes3.py" ]; then
    echo "  ✗ ERROR: $BIN_DIR/extract_all_gene_sequences.py not found - Gene extraction missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/extract_all_gene_sequences.py"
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

log "Extract gene sequecne based on genbank file"
log "Script directory: $BIN_DIR_ABS"
log "Output root: $OUTPUT_ROOT_ABS"
log "Full output path: $FULL_OUTPUT_PATH_ABS"
if [ -n "$PID" ]; then
    log "Process ID: $PID"
fi

echo "GENBANK_FILE GENE_NAME EXTRACTED_FASTA $GENBANK_FILE $GENE_NAME $EXTRACTED_FASTA"

# Check parameter conditions and execute corresponding commands
if [ -n "$GENBANK_FILE" ] && [ -z "$GENE_NAME" ]; then
    # Case 1: -i parameter present (mapped to $GENBANK_FILE_ABS), -g parameter absent (mapped to $GENE_NAME)
    echo "Info: GenBank file detected: $GENBANK_FILE"
    echo "Info: No gene name specified, extracting all gene sequences"
    echo "Info: Output file: $EXTRACTED_FASTA"
    
    # Check if input file exists
    if [ ! -f "$GENBANK_FILE" ]; then
        echo "Error: GenBank file does not exist: $GENBANK_FILE"
        exit 1
    fi
    
    python ${BIN_DIR_ABS}/extract_all_gene_sequences.py -i "$GENBANK_FILE" -o "$EXTRACTED_FASTA"
    
elif [ -n "$GENBANK_FILE" ] && [ -n "$GENE_NAME" ]; then
    # Case 2: Both -i parameter and -g parameter present
    echo "Info: GenBank file detected: $GENBANK_FILE"
    echo "Info: Gene name detected: $GENE_NAME"
    echo "Info: Extracting specified gene sequences"
    echo "Info: Output file: $EXTRACTED_FASTA"
    
    # Check if input file exists
    if [ ! -f "$GENBANK_FILE" ]; then
        echo "Error: GenBank file does not exist: $GENBANK_FILE"
        exit 1
    fi
    
    # Check if script file exists
    if [ ! -f "${BIN_DIR_ABS}/extract_genes3.py" ]; then
        echo "Error: Script file does not exist: ${BIN_DIR_ABS}/extract_genes3.py"
        exit 1
    fi
    
    python "${BIN_DIR_ABS}/extract_genes3.py" -i "$GENBANK_FILE" -g "$GENE_NAME" -o "$EXTRACTED_FASTA"
    
elif [ -z "$GENBANK_FILE" ] && [ -n "$GENE_NAME" ]; then
    # Case 3: Only -g parameter present, no -i parameter
    echo "Error: Please provide genbank file at least 2"
    echo "Usage:"
    echo "  Extract all genes or specific gene from genbank  file, please set genbank file GENBANK_FILE"
    echo "  Extract specific genes: Set both GENBANK_FILE and GENE_NAME"
    exit 1
    
else
    # Case 4: Neither parameter present
    echo "Error: Please provide GenBank file 3"
    echo "Usage:"
    echo "  Extract all genes: Set GENBANK_FILE"
    echo "  Extract specific genes: Set both GENBANK_FILE and GENE_NAME"
    usage
    exit 1
fi

# Check command execution result
if [ $? -eq 0 ]; then
    echo "Success: Gene extraction completed"
else
    echo "Error: Gene extraction process failed"
    exit 1
fi

# Final organization and summary
log "Organizing final results in ${FULL_OUTPUT_PATH}/"
mv alignment_results/* "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true
cp  "${INPUT_ROOT}/${EXTRACTED_FASTA}" "${FULL_OUTPUT_PATH}/${SRA_DATA_DIR}/" 2>/dev/null || true
mv  "${INPUT_ROOT}/${EXTRACTED_FASTA}" "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true
echo "INPUT_ROOT EXTRACTED_FASTA "${INPUT_ROOT}/${EXTRACTED_FILE}""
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
echo "EXTRACT GENE SEQUENCES FROM GENBANK FILE PIPELINE COMPLETED"
echo "=========================================="
echo "Species:        $SPECIES"
if [ -n "$PID" ]; then
    echo "Process ID:     $PID"
fi
echo "Script directory: $BIN_DIR_ABS"
echo "Output root:     $OUTPUT_ROOT_ABS"
echo "Results directory: ${FULL_OUTPUT_PATH}/"
echo "=========================================="
