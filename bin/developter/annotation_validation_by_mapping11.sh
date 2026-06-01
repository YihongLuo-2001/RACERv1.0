#!/bin/bash

##############################################################################
# annotation_validation_by_mapping.sh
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
#   4. Extract gene sequences from GenBank file (if no external FASTA provided)
#   5. Split multi-gene FASTA into subdirectories
#   6. Perform read alignment and mapping
#   7. Collect and organize visualization results
#
# Usage:
#   ./annotation_validation_by_mapping.sh [OPTIONS]
#
# Options:
#   -s, --species      Species name for SRA search (default: "Arabidopsis thaliana")
#   -g, --gene         Gene name to extract (default: "rps12")
#   -i, --genbank      Input GenBank file (default: "6342_NC_034327_trans.gb")
#   -o, --output       Output directory prefix (default: "validation_results")
#   -p, --pid          Process ID to append to output directory
#   -f, --fasta        External FASTA file (if provided, skips gene extraction step)
#   -b, --bin-dir      Directory containing pipeline scripts (default: "bin")
#   -d, --output-dir   Root directory for output (default: ".")
#   -h, --help         Display this help message
#
# Example:
#   ./annotation_validation_by_mapping.sh -s "Arabidopsis thaliana" -g "rps12" -i "6342_NC_034327_trans.gb" -p "run001" -f "my_genes.fasta" -b "/path/to/scripts" -d "/path/to/output"
#
# Dependencies:
#   - SRA Toolkit (prefetch, fasterq-dump)
#   - BWA, HISAT2, or other aligners
#   - Python 3 with Biopython
#   - SAMtools, BEDTools
#
# Output:
#   - Mapped BAM files and alignment statistics
#   - Coverage plots and quality metrics
#   - Gene expression quantification
#   - Annotation validation report
#
# Author: Bioinformatics Pipeline
# Date: $(date +%Y-%m-%d)
##############################################################################

# Default parameters
SPECIES="Arabidopsis thaliana"
GENE_NAME="rps12"
GENBANK_FILE="example/6342_NC_034327_trans.gb"
OUTPUT_PREFIX="dir"
PID=""  # New parameter for process ID
EXTERNAL_FASTA=""  # New parameter for external FASTA file
BIN_DIR="bin"  # Directory containing pipeline scripts
OUTPUT_ROOT="/tmp"  # Root directory for output
SRA_CLEAN_FILE="SRA.result.clean"
SRA_DATA_DIR="SRAdata"
EXTRACTED_FASTA="test.fasta"
#Directory for input of fasta or GenBank file
#INPUT_ROOT="/home/gashen/gashen_data/CPGview2/annotation_validation_by_mapping"
INPUT_ROOT="."
# Function to display usage
usage() {
    echo "Usage: $0 [OPTIONS]"
    echo "Options:"
    echo "  -s, --species    Species name for SRA search (default: '$SPECIES')"
    echo "  -g, --gene       Gene name to extract (default: '$GENE_NAME')"
    echo "  -i, --genbank    Input GenBank file (default: '$GENBANK_FILE')"
    echo "  -o, --output     Output directory prefix (default: '$OUTPUT_PREFIX')"
    echo "  -p, --pid        Process ID to append to output directory"
    echo "  -f, --fasta      External FASTA file (skips gene extraction step)"
    echo "  -b, --bin-dir    Directory containing pipeline scripts (default: '$BIN_DIR')"
    echo "  -d, --output-dir Root directory for output (default: '$OUTPUT_ROOT')"
    echo "  -h, --help       Display this help message"
    echo ""
    echo "Example:"
    echo "  $0 -s \"Oryza sativa\" -g \"rbcL\" -i \"my_genes.gb\" -o \"rice_validation\" -p \"run001\" -f \"my_genes.fasta\" -b \"/path/to/scripts\" -d \"/path/to/output\""
}

# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -s|--species)
            SPECIES="$2"
            shift 2
            ;;
        -g|--gene)
            GENE_NAME="$2"
            shift 2
            ;;
        -i|--genbank)
            GENBANK_FILE="$2"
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
        -f|--fasta)
            EXTERNAL_FASTA="$2"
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
        -t|--test)
            USE_DEFAULTS=true
            shift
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

# Validate parameters
if [[ "$USE_DEFAULTS" != "true" && $# -eq 0 ]]; then
    echo "Error: No parameters provided. Use -t to run with default parameters."
    echo ""
    usage
    exit 1
fi

# Apply PID to output directory if provided
if [ -n "$PID" ]; then
    OUTPUT_PREFIX="${OUTPUT_PREFIX}_${PID}"
fi

# Set EXTRACTED_FASTA if external FASTA file is provided
if [ -n "$EXTERNAL_FASTA" ]; then
    EXTRACTED_FASTA="$EXTERNAL_FASTA"
fi

# Construct full output path
FULL_OUTPUT_PATH="${OUTPUT_ROOT}/${OUTPUT_PREFIX}"

# Validate required files and directories
if [ -n "$EXTERNAL_FASTA" ]; then
    # If external FASTA is provided, check if it exists
    if [ ! -f "$EXTERNAL_FASTA" ]; then
        echo "Error: External FASTA file '$EXTERNAL_FASTA' not found!"
        exit 1
    fi
    echo "Using external FASTA file: $EXTERNAL_FASTA"
else
    # If no external FASTA, check for GenBank file
    if [ ! -f "$GENBANK_FILE" ]; then
        echo "Error: GenBank file '$GENBANK_FILE' not found!"
        exit 1
    fi
    echo "Using GenBank file for gene extraction: $GENBANK_FILE"
fi

# Check if script directory exists
if [ ! -d "$BIN_DIR" ]; then
    echo "Error: Script directory '$BIN_DIR' not found!"
    exit 1
fi

# Check if output root directory exists, create if not
if [ ! -d "$OUTPUT_ROOT" ]; then
    echo "Creating output root directory: $OUTPUT_ROOT"
    #mkdir -p "$OUTPUT_ROOT"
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

if [ ! -f "$BIN_DIR/download_SRR2.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/download_SRR2.sh not found - Download functionality missing" 
    exit 1
else
    echo "  ✓ $BIN_DIR/download_SRR2.sh"
fi

if [ ! -f "$BIN_DIR/decompress_sra.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/decompress_sra.sh not found - SRA decompression missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/decompress_sra.sh"
fi

if [ ! -f "$BIN_DIR/extract_genes3.py" ]; then
    echo "  ✗ ERROR: $BIN_DIR/extract_genes3.py not found - Gene extraction missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/extract_genes3.py"
fi

if [ ! -f "$BIN_DIR/split_fasta_to_subdirs3.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/split_fasta_to_subdirs3.sh not found - FASTA splitting missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/split_fasta_to_subdirs3.sh"
fi

if [ ! -f "$BIN_DIR/main_run_aligment2.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/main_run_aligment2.sh not found - Alignment functionality missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/main_run_aligment2.sh"
fi

if [ ! -f "$BIN_DIR/collect_jpg.sh" ]; then
    echo "  ✗ ERROR: $BIN_DIR/collect_jpg.sh not found - Result collection missing"
    exit 1
else
    echo "  ✓ $BIN_DIR/collect_jpg.sh"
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

log "Starting annotation validation pipeline for $SPECIES, gene $GENE_NAME"
log "Script directory: $BIN_DIR_ABS"
log "Output root: $OUTPUT_ROOT_ABS"
log "Full output path: $FULL_OUTPUT_PATH_ABS"
if [ -n "$PID" ]; then
    log "Process ID: $PID"
fi
if [ -n "$EXTERNAL_FASTA" ]; then
    log "Using external FASTA file: $EXTERNAL_FASTA"
else
    log "Using GenBank file for extraction: $GENBANK_FILE"
fi

# Step 1: Search SRA database for relevant sequencing data
log "Step 1/7: Searching SRA database for $SPECIES"
cd "$FULL_OUTPUT_PATH"
bash "${BIN_DIR_ABS}/search_sra6.sh" "$SPECIES"
check_success "SRA database search"

# Step 2: Download SRA files
log "Step 2/7: Downloading SRA files"
bash "${BIN_DIR_ABS}/download_SRR2.sh" "$SRA_CLEAN_FILE" "$SRA_DATA_DIR"
check_success "SRA file download"

# Step 3: Decompress SRA to FASTQ format
log "Step 3/7: Decompressing SRA files to FASTQ"
cd "$SRA_DATA_DIR"
bash "${BIN_DIR_ABS}/decompress_sra.sh"
check_success "SRA file decompression"

# Step 4: Extract gene sequences from GenBank file (only if no external FASTA provided)
if [ -z "$EXTERNAL_FASTA" ]; then
    log "Step 4/7: Extracting gene $GENE_NAME from $GENBANK_FILE"
    # Get absolute path to GenBank file
    if [[ "$GENBANK_FILE" != /* ]]; then
        GENBANK_FILE_ABS="$INPUT_ROOT_ABS/$GENBANK_FILE"
    else
        GENBANK_FILE_ABS="$INPUT_ROOT_ABS/$GENBANK_FILE"
    fi
    python "${BIN_DIR_ABS}/extract_genes3.py" -i "$GENBANK_FILE_ABS" -g "$GENE_NAME" -o "$EXTRACTED_FASTA"
    check_success "Gene sequence extraction"
else
    log "Step 4/7: Skipping gene extraction - using external FASTA file: $EXTERNAL_FASTA"
    # Copy external FASTA to current directory if it's not already there
    if [ "$EXTERNAL_FASTA" != "$EXTRACTED_FASTA" ]; then
        if [ -f "../$EXTERNAL_FASTA" ]; then
            cp "$INPUT_ROOT_ABS/$EXTERNAL_FASTA" "$FULL_OUTPUT_PATH/$SRA_DATA_DIR/$EXTRACTED_FASTA"
            check_success "Copy external FASTA file"
        elif [ -f "$EXTERNAL_FASTA" ]; then
            cp "$INPUT_ROOT_ABS/$EXTERNAL_FASTA" "$FULL_OUTPUT_PATH_ABS/$SRA_DATA_DIR/$EXTRACTED_FASTA"
            check_success "Copy external FASTA file"
        else
            log "Warning: External FASTA file '$EXTERNAL_FASTA' not found in expected locations"
        fi
    fi
fi

# Step 5: Split multi-gene FASTA into subdirectories
log "Step 5/7: Splitting FASTA file into subdirectories"
bash "${BIN_DIR_ABS}/split_fasta_to_subdirs3.sh" -i "$EXTRACTED_FASTA"
check_success "FASTA file splitting"

# Step 6: Perform read alignment and mapping
log "Step 6/7: Running read alignment and mapping"
bash "${BIN_DIR_ABS}/main_run_aligment2.sh" "$BIN_DIR_ABS" "$FULL_OUTPUT_PATH"
check_success "Read alignment"

# Step 7: Collect and organize visualization results
log "Step 7/7: Collecting visualization results"
bash "${BIN_DIR_ABS}/collect_jpg.sh"
check_success "Result collection"

# Final organization and summary
log "Organizing final results in ${FULL_OUTPUT_PATH}/"
mv "$EXTRACTED_FASTA" "${FULL_OUTPUT_PATH}/" 2>/dev/null || true
mv alignment_results/* "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true
mv *.jpg "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true

# Generate summary report
log "Generating pipeline summary report"
{
    echo "Annotation Validation Pipeline Summary"
    echo "======================================"
    echo "Species: $SPECIES"
    echo "Target gene: $GENE_NAME"
    if [ -n "$PID" ]; then
        echo "Process ID: $PID"
    fi
    if [ -n "$EXTERNAL_FASTA" ]; then
        echo "FASTA source: External file - $EXTERNAL_FASTA"
    else
        echo "GenBank file: $GENBANK_FILE"
        echo "FASTA source: Extracted from GenBank"
    fi
    echo "Script directory: $BIN_DIR_ABS"
    echo "Output root: $OUTPUT_ROOT_ABS"
    echo "Output prefix: $OUTPUT_PREFIX"
    echo "Full output path: $FULL_OUTPUT_PATH_ABS"
    echo "Pipeline completed: $(date '+%Y-%m-%d %H:%M:%S')"
    echo ""
    echo "Output files:"
    find "${FULL_OUTPUT_PATH}" -type f -name "*.bam" -o -name "*.jpg" -o -name "*.txt" | sort
} > "${FULL_OUTPUT_PATH}/pipeline_summary.txt"

log "Pipeline completed successfully!"
echo ""
echo "=========================================="
echo "ANNOTATION VALIDATION PIPELINE COMPLETED"
echo "=========================================="
echo "Species:        $SPECIES"
echo "Target gene:    $GENE_NAME"
if [ -n "$PID" ]; then
    echo "Process ID:     $PID"
fi
if [ -n "$EXTERNAL_FASTA" ]; then
    echo "FASTA source:   External file - $EXTERNAL_FASTA"
else
    echo "GenBank file:   $GENBANK_FILE"
fi
echo "Script directory: $BIN_DIR_ABS"
echo "Output root:     $OUTPUT_ROOT_ABS"
echo "Results directory: ${FULL_OUTPUT_PATH}/"
echo "Summary report:  ${FULL_OUTPUT_PATH}/pipeline_summary.txt"
echo "Log file:        ${FULL_OUTPUT_PATH}/logs/pipeline.log"
echo "=========================================="
