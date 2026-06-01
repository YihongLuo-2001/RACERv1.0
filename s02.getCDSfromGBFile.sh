#!/bin/bash

##############################################################################
# s02.getCDSfromGBFile.sh
# 
# Description: 
#   This script extracts CDS (coding sequence) or specific gene sequences from a Genbank file 
#   and outputs them in FASTA format using Biopython. It allows users to either extract all CDS
#   regions or target a particular gene by name, with flexible options for output directories and
#   file naming. The extracted sequences can be directly used for downstream analyses.
#
# Usage:
#   bash ./s02.getCDSfromGBFile.sh [OPTIONS]
#
# Options:
#   -i, --genbank      Genbank file to be extracted  (eg: "example/6342_NC_034327_trans.gb")
#   -g, --name         Specific gene name to be extracted (eg: "rps12")
#   -fa, --fasta       Extracted sequence fasta file (eg: "extracted_seq.fasta")
#   -o, --output       Output directory prefix (default: "dir")
#   -p, --pid          Process ID to append to output directory
#   -b, --bin-dir      Directory containing pipeline scripts (default: "bin")
#   -d, --output-dir   Root directory for output (default: ".")
#   -h, --help         Display this help message
#
# Example:
#bash s02.getCDSfromGBFile.sh -i example/6342_NC_034327_trans.gb -fa extracted_seq.fasta -g  rps12
#bash s02.getCDSfromGBFile.sh -i example/6342_NC_034327_trans.gb -fa  extracted_seq.fasta
 
# Dependencies:
#   - Python 3 with Biopython
#
# Output:
#   - Extracted gene sequence file as fasta format
#
# Author: gashen@implad.ac.cn
# Date: $(date +%Y-%m-%d)
##############################################################################

# Default parameters
#OUTPUT_PREFIX="dir"
PID=""  # New parameter for process ID
BIN_DIR="bin"  # Directory containing pipeline scripts
OUTPUT_ROOT="./output"
SRA_DATA_DIR="SRAdata"
#Directory for input file
INPUT_ROOT="."
# Function to display usage
usage() {
    echo ""
    echo "This script is used to extract CDS based on genbank file."
    echo "Usage: $0 [OPTIONS]"
    echo "Options:"
    echo "  -g, --name       Gene name to be extracted from genebank file (eg: 'rps12')"
    echo "  -i, --genbank    Genbank file to be extracted (eg: 'example/6342_NC_034327_trans.gb')"
    echo "  -fa,--fasta      Ouput of extracted gene seq fasta file (eg: 'extraced_seq.fasta')"
#    echo "  -o, --output     Output directory prefix (default: '$OUTPUT_PREFIX')"
#    echo "  -p, --pid        Process ID to append to output directory"
#    echo "  -b, --bin-dir    Directory containing pipeline scripts (default: '$BIN_DIR')"
#    echo "  -d, --output-dir Root directory for output (default: '$OUTPUT_ROOT')"
    echo "  -h, --help       Display this help message"
    echo ""
    echo "Example1: bash  $0 -i example/6342_NC_034327_trans.gb -fa extracted_seq.fasta -g rps12"
    echo "Example2: bash  $0 -i example/6342_NC_034327_trans.gb -fa extracted_seq.fasta"
    echo ""
}

# Convert from extract_genes3.py

# =============================================================================
# GenBank Gene Extractor Shell Function
# 
# Description: Extract specific gene sequences from GenBank file and save to FASTA format
#              with sequential numbering for all gene copies.
# 
# Usage: extract_genes -i input.gb -g "GENE1,GENE2" -o output.fasta [OPTIONS]
# 
# Examples:
#   extract_genes -i input.gb -g "COX1" -o output.fasta
#   extract_genes -i genome.gb -g "ATP6,COX1,ND5" -o genes.fasta
#   extract_genes -i sequence.gb -g "rRNA" -o rrna_genes.fasta --feature-type rRNA
# 
# Dependencies: Python 3, Biopython
# =============================================================================

extract_certain_genes() {
    local input_file=""
    local gene_list=""
    local output_file=""
    local feature_type="CDS"
    
    # Function to display usage
    usage() {
        echo ""
        echo "Extract specific gene sequences from GenBank file with numbering for duplicates"
        echo "The extract_certain_genes function has the following usage requirements:"
	echo "Usage: extract_genes -i INPUT -g \"GENE1,GENE2,...\" -o OUTPUT [OPTIONS]"
        echo ""
        echo "Options:"
        echo "  -i, --input FILE       Input GenBank file (required)"
        echo "  -g, --genes GENES      Comma-separated list of gene names to extract (required)"
        echo "  -o, --output FILE      Output FASTA file (required)"
        echo "  --feature-type TYPE    Type of feature to extract: gene, CDS, rRNA, tRNA, all (default: CDS)"
        echo "  -h, --help            Show this help message"
        echo ""
        echo "Examples:"
        echo "  extract_genes -i input.gb -g \"COX1\" -o output.fasta"
        echo "  extract_genes -i genome.gb -g \"ATP6,COX1,ND5\" -o genes.fasta"
        echo "  extract_genes -i sequence.gb -g \"rRNA\" -o rrna_genes.fasta --feature-type rRNA"
    }
    
    # Parse command line arguments
    while [[ $# -gt 0 ]]; do
        case $1 in
            -i|--input)
                input_file="$2"
                shift 2
                ;;
            -g|--genes)
                gene_list="$2"
                shift 2
                ;;
            -o|--output)
                output_file="$2"
                shift 2
                ;;
            --feature-type)
                feature_type="$2"
                shift 2
                ;;
            -h|--help)
                usage
                return 0
                ;;
            *)
                echo "Error: Unknown option $1" >&2
                usage
                return 1
                ;;
        esac
    done
    
    # Validate required arguments
    if [[ -z "$input_file" ]]; then
        echo "Error: Input file is required" >&2
        usage
        return 1
    fi
    
    if [[ -z "$gene_list" ]]; then
        echo "Error: Gene list is required" >&2
        usage
        return 1
    fi
    
    if [[ -z "$output_file" ]]; then
        echo "Error: Output file is required" >&2
        usage
        return 1
    fi
    
    # Validate input file exists
    if [[ ! -f "$input_file" ]]; then
        echo "Error: Input file '$input_file' not found" >&2
        return 1
    fi
    
    # Check if Python and Biopython are available
    if ! command -v python3 &> /dev/null; then
        echo "Error: python3 is required but not installed" >&2
        return 1
    fi
    
    # Test Biopython availability
    if ! python3 -c "import Bio" &> /dev/null; then
        echo "Error: Biopython is required but not installed" >&2
        echo "Install with: pip install biopython" >&2
        return 1
    fi
    
    echo "Extracting genes: $gene_list"
    echo "Input file: $input_file"
    echo "Output file: $output_file"
    echo "Feature type: $feature_type"
    echo "----------------------------------------"
    
    # Execute Python code
    python3 - << EOF
import sys
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import os

def extract_gene_sequences(genbank_file, target_genes, feature_type='CDS'):
    """
    Extract gene sequences from GenBank file.
    """
    gene_records = []
    gene_counts = {}
    processed_locations = set()
    
    try:
        for record in SeqIO.parse(genbank_file, "genbank"):
            for feature in record.features:
                if feature_type != 'all' and feature.type != feature_type:
                    continue
                
                if feature.type not in ['gene', 'CDS', 'rRNA', 'tRNA']:
                    continue
                
                gene_name = None
                if 'gene' in feature.qualifiers:
                    gene_name = feature.qualifiers['gene'][0]
                elif 'product' in feature.qualifiers:
                    product = feature.qualifiers['product'][0]
                    for target_gene in target_genes:
                        if target_gene.lower() in product.lower():
                            gene_name = target_gene
                            break
                
                if gene_name and gene_name in target_genes:
                    location_sig = f"{gene_name}_{feature.location.start}_{feature.location.end}"
                    
                    if location_sig in processed_locations:
                        continue
                    
                    processed_locations.add(location_sig)
                    
                    gene_counts[gene_name] = gene_counts.get(gene_name, 0) + 1
                    suffix = f"_{gene_counts[gene_name]}"
                    
                    if feature.location:
                        try:
                            gene_seq = feature.extract(record.seq)
                            seq_id = f"{gene_name}{suffix}"
                            
                            description_parts = []
                            if 'product' in feature.qualifiers:
                                description_parts.append(f"product={feature.qualifiers['product'][0]}")
                            if 'locus_tag' in feature.qualifiers:
                                description_parts.append(f"locus_tag={feature.qualifiers['locus_tag'][0]}")
                            if 'note' in feature.qualifiers:
                                description_parts.append(f"note={feature.qualifiers['note'][0]}")
                            
                            description = " | ".join(description_parts)
                            
                            gene_record = SeqRecord(
                                gene_seq,
                                id=seq_id,
                                description=description
                            )
                            
                            gene_records.append(gene_record)
                            
                        except Exception as e:
                            print(f"Warning: Could not extract sequence for {gene_name}: {e}", file=sys.stderr)
    
    except Exception as e:
        print(f"Error parsing GenBank file: {e}", file=sys.stderr)
        sys.exit(1)
    
    return gene_records

# Main execution
try:
    # Parse gene names
    target_genes = [gene.strip() for gene in "$gene_list".split(',')]
    
    gene_records = extract_gene_sequences("$input_file", target_genes, "$feature_type")
    
    if not gene_records:
        print(f"Warning: No matching genes found in $input_file", file=sys.stderr)
        print("Available genes in file:", file=sys.stderr)
        
        # List available genes
        try:
            available_genes = set()
            for record in SeqIO.parse("$input_file", "genbank"):
                for feature in record.features:
                    if feature.type in ['gene', 'CDS', 'rRNA', 'tRNA']:
                        if 'gene' in feature.qualifiers:
                            available_genes.add(feature.qualifiers['gene'][0])
            
            if available_genes:
                print("Available genes: " + ", ".join(sorted(available_genes)), file=sys.stderr)
            else:
                print("No genes found in file", file=sys.stderr)
                
        except Exception as e:
            print(f"Could not read file to list available genes: {e}", file=sys.stderr)
        
        sys.exit(1)
    
    # Write output FASTA file
    SeqIO.write(gene_records, "$output_file", "fasta")
    print(f"Successfully extracted {len(gene_records)} sequences to $output_file")
    
    # Print summary
    print("\nExtracted sequences:")
    gene_summary = {}
    for record in gene_records:
        base_gene = record.id.rsplit('_', 1)[0]
        gene_summary[base_gene] = gene_summary.get(base_gene, 0) + 1
        print(f"  {record.id} - {len(record.seq)} bp")
    
    print("\nGene copy summary:")
    for gene, count in gene_summary.items():
        print(f"  {gene}: {count} copy{'ies' if count > 1 else ''}")
        
except Exception as e:
    print(f"Error: {e}", file=sys.stderr)
    sys.exit(1)
EOF
    
    local exit_code=$?
    if [ $exit_code -eq 0 ]; then
        echo "----------------------------------------"
        echo "Gene extraction completed successfully!"
        return 0
    else
        echo "----------------------------------------"
        echo "Gene extraction failed!" >&2
        return $exit_code
    fi
}

# Convert from extract_all_gene_sequences.py

# =============================================================================
# GenBank Gene Extractor Shell Function
# 
# Description: Extract ALL gene sequences from GenBank file and save to FASTA format
#              with sequential numbering for all gene copies.
# 
# Usage: extract_genes -i input.gb -o output.fasta [--feature-type TYPE]
# 
# Examples:
#   extract_genes -i input.gb -o output.fasta
#   extract_genes -i genome.gb -o all_genes.fasta
#   extract_genes -i sequence.gb --feature-type rRNA -o rrna_genes.fasta
# 
# Dependencies: Python 3, Biopython
# =============================================================================

extract_genes() {
    local input_file=""
    local output_file=""
    local feature_type="CDS"
    
    # Function to display usage
    usage() {
	echo "The extract_genes function has the following usage requirements:"
        echo "Usage: extract_genes -i INPUT -o OUTPUT [OPTIONS]"
        echo ""
        echo "Extract ALL gene sequences from GenBank file with numbering for duplicates"
        echo ""
        echo "Options:"
        echo "  -i, --input FILE       Input GenBank file (required)"
        echo "  -o, --output FILE      Output FASTA file (required)"
        echo "  --feature-type TYPE    Type of feature to extract: gene, CDS, rRNA, tRNA, all (default: CDS)"
        echo "  -h, --help            Show this help message"
        echo ""
        echo "Examples:"
        echo "  extract_genes -i input.gb -o output.fasta"
        echo "  extract_genes -i genome.gb -o all_genes.fasta"
        echo "  extract_genes -i sequence.gb --feature-type rRNA -o rrna_genes.fasta"
    }
    
    # Parse command line arguments
    while [[ $# -gt 0 ]]; do
        case $1 in
            -i|--input)
                input_file="$2"
                shift 2
                ;;
            -o|--output)
                output_file="$2"
                shift 2
                ;;
            --feature-type)
                feature_type="$2"
                shift 2
                ;;
            -h|--help)
                usage
                return 0
                ;;
            *)
                echo "Error: Unknown option $1" >&2
                usage
                return 1
                ;;
        esac
    done
    
    # Validate required arguments
    if [[ -z "$input_file" ]]; then
        echo "Error: Input file is required" >&2
        usage
        return 1
    fi
    
    if [[ -z "$output_file" ]]; then
        echo "Error: Output file is required" >&2
        usage
        return 1
    fi
    
    # Validate input file exists
    if [[ ! -f "$input_file" ]]; then
        echo "Error: Input file '$input_file' not found" >&2
        return 1
    fi
    
    # Check if Python and Biopython are available
    if ! command -v python3 &> /dev/null; then
        echo "Error: python3 is required but not installed" >&2
        return 1
    fi
    
    # Test Biopython availability
    if ! python3 -c "import Bio" &> /dev/null; then
        echo "Error: Biopython is required but not installed" >&2
        echo "Install with: pip install biopython" >&2
        return 1
    fi
    
    echo "Extracting ALL genes"
    echo "Input file: $input_file"
    echo "Output file: $output_file"
    echo "Feature type: $feature_type"
    echo "----------------------------------------"
    
    # Execute Python code
    python3 - << EOF
import sys
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import os

def extract_all_gene_sequences(genbank_file, feature_type='CDS'):
    """
    Extract ALL gene sequences from GenBank file.
    """
    gene_records = []
    gene_counts = {}
    processed_locations = set()
    
    try:
        for record in SeqIO.parse(genbank_file, "genbank"):
            for feature in record.features:
                if feature_type != 'all' and feature.type != feature_type:
                    continue
                
                if feature.type not in ['gene', 'CDS', 'rRNA', 'tRNA']:
                    continue
                
                gene_name = None
                if 'gene' in feature.qualifiers:
                    gene_name = feature.qualifiers['gene'][0]
                elif 'product' in feature.qualifiers:
                    gene_name = feature.qualifiers['product'][0]
                elif 'locus_tag' in feature.qualifiers:
                    gene_name = feature.qualifiers['locus_tag'][0]
                else:
                    gene_name = f"unknown_{feature.type}"
                
                location_sig = f"{gene_name}_{feature.location.start}_{feature.location.end}"
                
                if location_sig in processed_locations:
                    continue
                
                processed_locations.add(location_sig)
                
                if gene_name in gene_counts:
                    gene_counts[gene_name] += 1
                else:
                    gene_counts[gene_name] = 1
                
                suffix = f"_{gene_counts[gene_name]}"
                
                if feature.location:
                    try:
                        gene_seq = feature.extract(record.seq)
                        seq_id = f"{gene_name}{suffix}"
                        
                        description_parts = [
                            f"type={feature.type}",
                            f"location={feature.location.start}-{feature.location.end}"
                        ]
                        
                        if 'product' in feature.qualifiers:
                            description_parts.append(f"product={feature.qualifiers['product'][0]}")
                        if 'locus_tag' in feature.qualifiers:
                            description_parts.append(f"locus_tag={feature.qualifiers['locus_tag'][0]}")
                        if 'gene' in feature.qualifiers:
                            description_parts.append(f"gene={feature.qualifiers['gene'][0]}")
                        if 'note' in feature.qualifiers:
                            description_parts.append(f"note={feature.qualifiers['note'][0]}")
                        
                        description = " | ".join(description_parts)
                        
                        gene_record = SeqRecord(
                            gene_seq,
                            id=seq_id,
                            description=description
                        )
                        
                        gene_records.append(gene_record)
                        
                    except Exception as e:
                        print(f"Warning: Could not extract sequence for {gene_name}: {e}", file=sys.stderr)
    
    except Exception as e:
        print(f"Error parsing GenBank file: {e}", file=sys.stderr)
        sys.exit(1)
    
    return gene_records

# Main execution
try:
    gene_records = extract_all_gene_sequences("$input_file", "$feature_type")
    
    if not gene_records:
        print("Warning: No genes found in $input_file", file=sys.stderr)
        
        # List available feature types
        try:
            available_features = set()
            for record in SeqIO.parse("$input_file", "genbank"):
                for feature in record.features:
                    available_features.add(feature.type)
            
            if available_features:
                print("Available feature types: " + ", ".join(sorted(available_features)), file=sys.stderr)
        except Exception as e:
            print(f"Could not read file to list available features: {e}", file=sys.stderr)
        
        sys.exit(1)
    
    # Write output FASTA file
    SeqIO.write(gene_records, "$output_file", "fasta")
    print(f"Successfully extracted {len(gene_records)} sequences to $output_file")
    
    # Print summary
    gene_summary = {}
    for record in gene_records:
        base_id = record.id
        if '_' in base_id and base_id.split('_')[-1].isdigit():
            base_gene = '_'.join(base_id.split('_')[:-1])
        else:
            base_gene = base_id
        
        if base_gene in gene_summary:
            gene_summary[base_gene] += 1
        else:
            gene_summary[base_gene] = 1
        print(f"  {record.id} - {len(record.seq)} bp")
    
    print(f"Gene copy summary (total unique genes: {len(gene_summary)}):")
    for gene, count in sorted(gene_summary.items()):
        print(f"  {gene}: {count} copy{'ies' if count > 1 else ''}")
        
except Exception as e:
    print(f"Error: {e}", file=sys.stderr)
    sys.exit(1)
EOF
    
    local exit_code=$?
    if [ $exit_code -eq 0 ]; then
        echo "----------------------------------------"
        echo "Gene extraction completed successfully!"
        return 0
    else
        echo "----------------------------------------"
        echo "Gene extraction failed!" >&2
        return $exit_code
    fi
}

##########################################################
# Main Pipeline
##########################################################

# Save original argument count before parsing
ORIGINAL_ARG_COUNT=$#

# Initialize variables
USE_DEFAULTS=true
# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -fa|--fasta)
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

# Validate parameters
if [[ "$USE_DEFAULTS" != "true" && "$ORIGINAL_ARG_COUNT" -eq 0 ]]; then
    echo ""
    echo "Error: No parameters provided."
    echo ""
    usage
    exit 1
fi

if [[ -z "$EXTRACTED_FASTA" ]]; then
    echo ""
    echo "Error: Missing required parameter: -fa|--fasta."
    echo "Please provide the onput FASTA file using -fa or --fasta option."
#    echo ""
    usage
    exit 1
fi

# Apply PID to output directory if provided
if [ -n "$PID" ]; then
#    OUTPUT_PREFIX="${OUTPUT_PREFIX}_${PID}"
echo ""
fi

# Construct full output path
FULL_OUTPUT_PATH="${OUTPUT_ROOT}"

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

log "Extract gene sequecne based on genbank file"
#log "Output root: $OUTPUT_ROOT_ABS"
#log "Full output path: $FULL_OUTPUT_PATH_ABS"
if [ -n "$PID" ]; then
    log "Process ID: $PID"
fi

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
    
    #python ${BIN_DIR_ABS}/extract_all_gene_sequences.py -i "$GENBANK_FILE" -o "$EXTRACTED_FASTA"
    extract_genes -i "$GENBANK_FILE" -o "$EXTRACTED_FASTA"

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
    
    #python "${BIN_DIR_ABS}/extract_genes3.py" -i "$GENBANK_FILE" -g "$GENE_NAME" -o "$EXTRACTED_FASTA"
    extract_certain_genes -i "$GENBANK_FILE" -g "$GENE_NAME" -o "$EXTRACTED_FASTA"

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
#mv alignment_results/* "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true
cp  "${INPUT_ROOT}/${EXTRACTED_FASTA}" "${FULL_OUTPUT_PATH}/${SRA_DATA_DIR}/" 2>/dev/null || true
mv  "${INPUT_ROOT}/${EXTRACTED_FASTA}" "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true
#echo "INPUT_ROOT EXTRACTED_FASTA "${INPUT_ROOT}/${EXTRACTED_FILE}""
if [ ! -f "${FULL_OUTPUT_PATH_ABS}/logs/pipeline_summary.txt" ]; then
    touch "${FULL_OUTPUT_PATH_ABS}/logs/pipeline_summary.txt"
#    echo "FULL_OUTPUT_PATH_ABS is: ${FULL_OUTPUT_PATH_ABS}"
fi

log "Generating pipeline summary report"
{
    echo "Annotation Validation Pipeline Summary"
    echo "======================================"
#    echo "Species: $SPECIES"
    if [ -n "$PID" ]; then
        echo "Process ID: $PID"
    fi
#    echo "Script directory: $BIN_DIR_ABS"
#    echo "Output root: $OUTPUT_ROOT_ABS"
#    echo "Output prefix: $OUTPUT_PREFIX"
    echo "Full output path: $FULL_OUTPUT_PATH_ABS"
    echo "Pipeline completed: $(date '+%Y-%m-%d %H:%M:%S')"
    echo ""
    echo "Output files:"
    find "${FULL_OUTPUT_PATH_ABS}" -type f -name "*.bam" -o -name "*.jpg" -o -name "*.txt" | sort
} > "${FULL_OUTPUT_PATH_ABS}/logs/pipeline_summary.txt"

log "Pipeline completed successfully!"
echo ""
echo "=========================================="
echo "EXTRACT GENE SEQUENCES FROM GENBANK FILE PIPELINE COMPLETED"
echo "=========================================="
#echo "Species:        $SPECIES"
if [ -n "$PID" ]; then
    echo "Process ID:     $PID"
fi
#echo "Script directory: $BIN_DIR_ABS"
echo "Output root:     $OUTPUT_ROOT_ABS"
#echo "Results directory: ${FULL_OUTPUT_PATH}/"
echo "=========================================="
