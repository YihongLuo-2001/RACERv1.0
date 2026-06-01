#!/bin/bash

##############################################################################
# s03.mapReads2RefSeq.sh
# 
# Description: 
#   This script performs RNA sequence alignment for sequence correction assessment by 
#   mapping reads from a FASTQ file to a reference gene sequence from a FASTA file. It utilizes
#   BWA and Samtools for alignment processing and generates a visualization output as a JPG
#   file. The script supports flexible input options including Genbank files, FASTA sequences, 
#   and configurable output directories for integration into larger analysis pipelines.
#
# Usage:
#   bash s03.mapReads2RefSeq.sh [OPTIONS]
#
# Options:
#   -i, --genbank      Genbank file to be extracted  (eg: "example/6342_NC_034327_trans.gb")
#   -f, --fasta        Gene sequence fasta file (eg: "extracted_seq.fasta")
#   -o, --output       Output directory prefix (default: "dir")
#   -p, --pid          Process ID to append to output directory
#   -b, --bin-dir      Directory containing pipeline scripts (default: "bin")
#   -d, --output-dir   Root directory for output (default: ".")
#   -h, --help         Display this help message
#
# Example:
#   echo "Example: bash  s03.mapReads2RefSeq.sh -fq example/SRR30226561_1.fastq -fa example/extracted_seq.fasta
#
# Dependencies:
#   - BWA, Samtools, Python
#
# Output:
#   - jpg file
#
# Author: gashen@implad.ac.cn
# Date: $(date +%Y-%m-%d)
##############################################################################

# Default parameters
#OUTPUT_PREFIX="dir"
#PID=""  # New parameter for process ID
BIN_DIR="bin"  # Directory containing pipeline scripts
OUTPUT_ROOT="./output"
SRA_DATA_DIR="SRAdata"
#Directory for input file
INPUT_ROOT="."
# Function to display usage
usage() {
    echo ""
    echo "This script is used to map illumina high-throught sequencing reads to reference gene and draw coverage map."
    echo "Usage: $0 <-fa fasta> <-fq fastq>"
    echo "Options:"
#    echo "  -g, --name       Gene name to be extracted from genebank file (eg: 'rps12')"
    echo "  -fq, --fastq      Fastq file to be mapped (eg: 'example/SRR30226561_1.fastq')"
    echo "  -fa, --fasta      Gene sequence fasta file (eg: 'example/extraced_seq.fasta')"
#    echo "  -o, --output     Output directory prefix (default: '$OUTPUT_PREFIX')"
#    echo "  -p, --pid        Process ID to append to output directory"
#    echo "  -b, --bin-dir    Directory containing pipeline scripts (default: '$BIN_DIR')"
#    echo "  -d, --output-dir Root directory for output (default: '$OUTPUT_ROOT')"
    echo "  -h,  --help       Display this help message"
    echo ""
    echo "Example: bash  $0 -fq example/SRR30226561_1.fastq -fa example/extracted_seq.fasta"
    echo ""
}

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
	-fq|--fastq)
	    FASTQ_FILE="$2"
            shift 2
	    ;;
#	-g|--name)
#            GENE_NAME="$2"
#	    shift 2
#	    ;;
#        -o|--output)
#            OUTPUT_PREFIX="$2"
#            shift 2
#            ;;
#        -p|--pid)
#            PID="$2"
#            shift 2
#            ;;
#        -b|--bin-dir)
#            BIN_DIR="$2"
#            shift 2
#            ;;
#        -d|--output-dir)
#            OUTPUT_ROOT="$2"
#            shift 2
#            ;;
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

# Function:  run_alignment2.pl
run_alignment_workflow_single() {
    # Check number of arguments
    if [ $# -ne 2 ]; then
        echo "Usage: $0 <reference.fasta> <read1.fastq>"
        echo "Example: $0 MT872375.fasta SRR12597239.lite.1_1.fastq"
        return 1
    fi

    # Assign input parameters
    local REFERENCE="$1"    # Reference genome file (FASTA format)
    local READ1="$2"        # First pair of sequencing reads (FASTQ format)
    #local READ2="$3"        # Second pair of sequencing reads (FASTQ format)

    # Define output file names
    local SAM_OUT="out.sam"
    local BAM_OUT="out.bam"
    local FILTERED_BAM="out.12F.bam"
    local SORTED_BAM="sort_out.12F.bam"
    local DEPTH_FILE="sort_out.12F.bam.txt"

    # Set number of threads
    local THREADS=10
    local SORT_THREADS=8

    echo "Starting alignment pipeline..."
    echo "Reference: $REFERENCE"
    echo "Read1: $READ1"
    #echo "Read2: $READ2"

    # Check if input files exist
    if [[ ! -f "$REFERENCE" ]]; then
        echo "Error: Reference file $REFERENCE not found!"
        return 1
    fi
    if [[ ! -f "$READ1" ]]; then
	echo "Current absolute path: $(pwd)"
        echo "Error: Read1 file $READ1 not found!"
        return 1
    fi
    #if [[ ! -f "$READ2" ]]; then
    #    echo "Error: Read2 file $READ2 not found!"
    #    return 1
    #fi

    # Step 0: Index the reference if not already indexed
    echo "Checking reference index..."
    local index_files=("$REFERENCE.amb" "$REFERENCE.ann" "$REFERENCE.bwt" "$REFERENCE.pac" "$REFERENCE.sa")
    local need_index=1

    for index_file in "${index_files[@]}"; do
        if [[ ! -f "$index_file" ]]; then
            need_index=0
            break
        fi
    done

    if [[ $need_index -eq 0 ]]; then
        echo "Indexing reference genome..."
        if ! bwa index "$REFERENCE"; then
            echo "Error: BWA index failed!"
            return 1
        fi
    else
        echo "Reference index files already exist, skipping indexing."
    fi

    # Step 1: Perform alignment using BWA MEM
    echo "Step 1/5: Running BWA alignment..."
    if ! bwa mem -t "$THREADS" "$REFERENCE" "$READ1"> "$SAM_OUT"; then
        echo "Error: BWA alignment failed!"
        return 1
    fi

    # Step 2: Convert SAM to BAM format
    echo "Step 2/5: Converting SAM to BAM..."
    if ! samtools view -bS "$SAM_OUT" > "$BAM_OUT"; then
        echo "Error: SAM to BAM conversion failed!"
        return 1
    fi

    # Step 3: Filter properly paired reads
    echo "Step 3/5: Filtering properly paired reads..."
    if ! samtools view -bF 12 "$BAM_OUT" > "$FILTERED_BAM"; then
        echo "Error: BAM filtering failed!"
        return 1
    fi

    # Step 4: Sort BAM file
    echo "Step 4/5: Sorting BAM file..."
    if ! samtools sort -@ "$SORT_THREADS" -o "$SORTED_BAM" "$FILTERED_BAM"; then
        echo "Error: BAM sorting failed!"
        return 1
    fi

    # Step 5: Calculate sequencing depth
    echo "Step 5/5: Calculating sequencing depth..."
    if ! samtools depth "$SORTED_BAM" > "$DEPTH_FILE"; then
        echo "Error: Depth calculation failed!"
        return 1
    fi

    # Step 6: Run Python script for visualization
    echo "Running Python script for depth visualization..."
    #local python_script="/home/gashen/deepthMap/Draw_SequencingDepth.py"
    local python_script="${BIN_DIR_ABS}/Draw_SequencingDepth.py"

    if [[ -f "$python_script" ]]; then
        if python "$python_script" "$DEPTH_FILE" "$REFERENCE"; then
            echo "Pipeline completed successfully!"
            echo "Output files:"
            echo "  - Alignment: $SAM_OUT, $BAM_OUT"
            echo "  - Filtered & Sorted: $FILTERED_BAM, $SORTED_BAM"
            echo "  - Depth file: $DEPTH_FILE"
        else
            echo "Error: Python visualization script failed!"
            return 1
        fi
    else
        echo "Warning: Draw_SequencingDepth.py not found, skipping visualization step."
        echo "Pipeline completed (without visualization). Depth data saved to $DEPTH_FILE"
    fi

    # Optional cleanup
    # echo "Cleaning up intermediate files..."
    # rm -f "$SAM_OUT" "$BAM_OUT" "$FILTERED_BAM"

    return 0
}

# Function: Run BWA alignment workflow
# Convert from run_alignment.pl
run_alignment_workflow_pair() {
    # Check number of arguments
    if [ $# -ne 3 ]; then
        echo "Usage: $0 <reference.fasta> <read1.fastq> <read2.fastq>"
        echo "Example: $0 MT872375.fasta SRR12597239.lite.1_1.fastq SRR12597239.lite.1_2.fastq"
        return 1
    fi

    # Assign input parameters to variables
    local REFERENCE="$1"    # Reference genome file (FASTA format)
    local READ1="$2"        # First sequencing reads (FASTQ format)
    local READ2="$3"        # Second sequencing reads (FASTQ format)

    # Define output file names
    local SAM_OUT="out.sam"                 # SAM format alignment output
    local BAM_OUT="out.bam"                 # BAM format converted from SAM
    local FILTERED_BAM="out.12F.bam"        # Filtered BAM file (properly paired reads)
    local SORTED_BAM="sort_out.12F.bam"     # Sorted BAM file
    local DEPTH_FILE="sort_out.12F.bam.txt" # Sequencing depth output file

    # Set number of threads for parallel processing
    local THREADS=10        # Threads for BWA alignment
    local SORT_THREADS=8    # Threads for samtools sort

    echo "Starting alignment pipeline..."
    echo "Reference: $REFERENCE"
    echo "Read1: $READ1"
    echo "Read2: $READ2"

    # Check if input files exist
    if [ ! -f "$REFERENCE" ]; then
        echo "Error: Reference file $REFERENCE not found!"
        return 1
    fi
    if [ ! -f "$READ1" ]; then
        echo "Error: Read1 file $READ1 not found!"
        return 1
    fi
    if [ ! -f "$READ2" ]; then
        echo "Error: Read2 file $READ2 not found!"
        return 1
    fi

    # Step 0: Index the reference if not already indexed
    echo "Checking reference index..."
    local ref_base="${REFERENCE%.*}"
    local index_files=(
        "$REFERENCE.amb"
        "$REFERENCE.ann" 
        "$REFERENCE.bwt"
        "$REFERENCE.pac" 
        "$REFERENCE.sa"
    )

    local need_index=1
    for index_file in "${index_files[@]}"; do
        if [ ! -f "$index_file" ]; then
            need_index=0
            break
        fi
    done

    if [ $need_index -eq 0 ]; then
        echo "Indexing reference genome..."
        bwa index "$REFERENCE"
        if [ $? -ne 0 ]; then
            echo "Error: BWA index failed!"
            return 1
        fi
    else
        echo "Reference index files already exist, skipping indexing."
    fi

    # Step 1: Perform alignment using BWA MEM
    echo "Step 1/5: Running BWA alignment..."
    bwa mem -t "$THREADS" "$REFERENCE" "$READ1" "$READ2" > "$SAM_OUT"
    if [ $? -ne 0 ]; then
        echo "Error: BWA alignment failed!"
        return 1
    fi

    # Step 2: Convert SAM format to BAM format (binary format, more efficient)
    echo "Step 2/5: Converting SAM to BAM..."
    samtools view -bS "$SAM_OUT" > "$BAM_OUT"
    if [ $? -ne 0 ]; then
        echo "Error: SAM to BAM conversion failed!"
        return 1
    fi

    # Step 3: Filter BAM file to keep only properly paired reads (FLAG 12 filtering)
    echo "Step 3/5: Filtering properly paired reads..."
    samtools view -bF 12 "$BAM_OUT" > "$FILTERED_BAM"
    if [ $? -ne 0 ]; then
        echo "Error: BAM filtering failed!"
        return 1
    fi

    # Step 4: Sort BAM file by chromosomal coordinates
    echo "Step 4/5: Sorting BAM file..."
    samtools sort -@ "$SORT_THREADS" -o "$SORTED_BAM" "$FILTERED_BAM"
    if [ $? -ne 0 ]; then
        echo "Error: BAM sorting failed!"
        return 1
    fi

    # Step 5: Calculate sequencing depth per base position
    echo "Step 5/5: Calculating sequencing depth..."
    samtools depth "$SORTED_BAM" > "$DEPTH_FILE"
    if [ $? -ne 0 ]; then
        echo "Error: Depth calculation failed!"
        return 1
    fi

    # Step 6: Run Python script for depth visualization (if available)
    echo "Running Python script for depth visualization..."
    #local python_script="/home/gashen/deepthMap/Draw_SequencingDepth.py"
    local python_script="${BIN_DIR_ABS}/Draw_SequencingDepth.py"

    if [ -f "$python_script" ]; then
        python "$python_script" "$DEPTH_FILE" "$REFERENCE"
        echo "Pipeline completed successfully!"
        echo "Output files:"
        echo "  - Alignment: $SAM_OUT, $BAM_OUT"
        echo "  - Filtered & Sorted: $FILTERED_BAM, $SORTED_BAM"
        echo "  - Depth file: $DEPTH_FILE"
    else
        echo "Warning: Draw_SequencingDepth.py not found, skipping visualization step."
        echo "Pipeline completed (without visualization). Depth data saved to $DEPTH_FILE"
    fi

    # Optional: Clean up intermediate files (uncomment to enable)
    # echo "Cleaning up intermediate files..."
    # rm -f "$SAM_OUT" "$BAM_OUT" "$FILTERED_BAM"

    return 0
}

# Convert from main_run_alignment2.sh
process_alignments() {
    # Receive the passed parameters
    local bin_dir="$1"
    local full_output_path="$2"

    # Define the path to the alignment scripts
    local PERL_SCRIPT_SINGLE="run_alignment_workflow_single"  # For single-end data
    local PERL_SCRIPT_PAIRED="run_alignment_workflow_pair"   # For paired-end data
    
    # Find all subdirectories (excluding current directory)
    cd "$full_output_path" || { echo "Error: Cannot enter output directory $full_output_path"; return 1; }
    cd output
    echo "full_output_path $full_output_path"
    cd SRAdata/ || { echo "Error: SRAdata directory not found"; return 1; }
    
    local subdirs
    subdirs=$(find . -maxdepth 1 -type d ! -path . | sort)

    if [ -z "$subdirs" ]; then
        echo "Error: No subdirectories found!"
        return 1
    fi

    # Process each subdirectory
    for dir in $subdirs; do
        echo "=========================================="
        echo "Processing directory for testing: $dir"
        echo "=========================================="
        
        # Change to the subdirectory
        #cd "$dir" || { echo "Error: Cannot enter directory $dir"; continue; }
	if cd "$dir"; then
            echo "Successfully entered directory: $dir"
        else
            echo "Error: Cannot enter directory $dir"
            continue
        fi

        # Find the required files
        local rps12_files=($(find . -maxdepth 1 -name "*fasta" -o -name "*fa"))
        local fastq1_files=($(find . -maxdepth 1 -name "*1.fastq"))
        local fastq2_files=($(find . -maxdepth 1 -name "*2.fastq"))

        # Check if RPS12 files are found
        if [ ${#rps12_files[@]} -eq 0 ]; then
            echo "Warning: No RPS12 sequence file found in $dir"
            cd ..
            continue
        fi

        # Check FASTQ files and determine data type
        local data_type
        local fastq1_file
        local fastq2_file
        local perl_script
        
        if [ ${#fastq1_files[@]} -gt 0 ] && [ ${#fastq2_files[@]} -gt 0 ]; then
            # Paired-end data found
            data_type="paired-end"
            echo "Found paired-end data in $dir:"
            echo "  FASTQ1 files: ${#fastq1_files[@]}"
            echo "  FASTQ2 files: ${#fastq2_files[@]}"
            
            # Use the first pair of FASTQ files
            fastq1_file="${fastq1_files[0]}"
            fastq2_file="${fastq2_files[0]}"
            perl_script="$PERL_SCRIPT_PAIRED"
            
        elif [ ${#fastq1_files[@]} -gt 0 ]; then
            # Single-end data found (only *1.fastq files)
            data_type="single-end"
            echo "Found single-end data in $dir:"
            echo "  FASTQ files: ${#fastq1_files[@]}"
            
            fastq1_file="${fastq1_files[0]}"
            fastq2_file=""  # No second file for single-end
            perl_script="$PERL_SCRIPT_SINGLE"
            
        else
            # No FASTQ files found
            echo "Warning: No FASTQ files found in $dir"
            cd ..
            continue
        fi

        # Process each RPS12 file
        for rps12_file in "${rps12_files[@]}"; do
            echo ""
            echo "Processing RPS12 file: $(basename "$rps12_file")"
            echo "Data type: $data_type"
            echo "RPS12 file: $rps12_file"
            
            if [ "$data_type" = "paired-end" ]; then
                echo "FASTQ1 file: $fastq1_file"
                echo "FASTQ2 file: $fastq2_file"
            else
                echo "FASTQ file: $fastq1_file"
            fi

            # Run the appropriate Perl script
            echo "Running alignment script: $perl_script"
            
            if [ "$data_type" = "paired-end" ]; then
                run_alignment_workflow_pair "$rps12_file" "$fastq1_file" "$fastq2_file"
	    else
                run_alignment_workflow_single "$rps12_file" "$fastq1_file"
	    fi

            # Check if alignment script ran successfully
            if [ $? -eq 0 ]; then
                echo "Alignment completed successfully for $(basename "$rps12_file")"
            else
                echo "Error: Alignment failed for $(basename "$rps12_file")"
            fi
        done

        # Return to the parent directory
        cd ..
        echo ""
    done

    echo "=========================================="
    echo "All directories processed!"
    echo "=========================================="
}

# ==================================================
# Sequence Utilities Library
# Description: Functions for FASTA sequence file operations
# ==================================================

# Function to copy FASTA sequences to subdirectories
# Usage: copy_sequences_to_subdirs [options]
# Options:
#   -i, --input FILE    Input FASTA file (required)
#   -d, --dir DIR       Target directory with subdirectories (default: current dir)
copy_sequences_to_subdirs() {
    local INPUT_FILE=""
    local TARGET_DIR="."
    local LOG_FILE="copy_sequences.log"

    # Parse function arguments
    while [[ $# -gt 0 ]]; do
        case $1 in
            -i|--input)
                INPUT_FILE="$2"
                shift 2
                ;;
            -d|--dir)
                TARGET_DIR="$2"
                shift 2
                ;;
            *)
                echo "Error: Unknown parameter $1 for copy_sequences_to_subdirs"
                return 1
                ;;
        esac
    done
    local PARENT_DIR=$(dirname "$TARGET_DIR")

    # Log messages with timestamp
#    log() {
        #echo "for testing 0000"
#        echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "${PARENT_DIR}/$LOG_FILE"
#    }

    # Format sequence ID
    format_id() {
        local header="$1"
        local counter="$2"
        
        # Remove '>' and get first part before space
        local clean_header="${header#>}"
        local base_id="${clean_header%% *}"
        
        # Use full header if no space found
        if [ -z "$base_id" ] || [ "$base_id" = "$clean_header" ]; then
            base_id="$clean_header"
        fi
        
        # Limit to 10 characters
        base_id="${base_id:0:10}"
        
        # Remove problematic characters
        base_id=$(echo "$base_id" | tr -d '/\\:*?"<>|' | tr ' ' '_')
        
        echo "${base_id}_${counter}"
    }

    # Validate input
    if [ -z "$INPUT_FILE" ]; then
        echo "Error: Input FASTA file is required"
        return 1
    fi

    if [ ! -f "$INPUT_FILE" ]; then
        echo "Error: Input file '$INPUT_FILE' not found"
        return 1
    fi

    if [ ! -d "$TARGET_DIR" ]; then
        echo "Error: Target directory '$TARGET_DIR' not found"
        return 1
    fi

    # Initialize
#    log "Starting sequence copy task"
    log "Input: $INPUT_FILE"
    log "Target: $TARGET_DIR"

    # Find subdirectories
    local subdirs=($(find "$TARGET_DIR" -mindepth 1 -maxdepth 1 -type d))
    if [ ${#subdirs[@]} -eq 0 ]; then
        log "Error: No subdirectories found in $TARGET_DIR"
        return 1
    fi

    log "Found ${#subdirs[@]} subdirectories"

    # Process FASTA file
    local counter=0
    local current_header=""
    local current_sequence=""

    while IFS= read -r line; do
        if [[ "$line" =~ ^\> ]]; then
            # Process previous sequence
            if [ -n "$current_header" ] && [ -n "$current_sequence" ]; then
                counter=$((counter + 1))
                local file_id=$(format_id "$current_header" "$counter")
                local new_header=">${file_id}"
                
                # Copy to each subdirectory
                for subdir in "${subdirs[@]}"; do
                    local output_file="$subdir/${file_id}.fasta"
                    echo "$new_header" > "$output_file"
                    echo "$current_sequence" >> "$output_file"
                done
                
                log "Created: ${file_id}.fasta in ${#subdirs[@]} directories"
            fi
            
            # Start new sequence
            current_header="$line"
            current_sequence=""
        else
            # Add to sequence
            current_sequence="${current_sequence}${line}"
        fi
    done < "$INPUT_FILE"

    # Process last sequence
    if [ -n "$current_header" ] && [ -n "$current_sequence" ]; then
        counter=$((counter + 1))
        local file_id=$(format_id "$current_header" "$counter")
        local new_header=">${file_id}"
        
        for subdir in "${subdirs[@]}"; do
            local output_file="$subdir/${file_id}.fasta"
            echo "$new_header" > "$output_file"
            echo "$current_sequence" >> "$output_file"
        done
        
        log "Created: ${file_id}.fasta in ${#subdirs[@]} directories"
    fi

    # Summary
    log "Task completed: $counter sequences copied to ${#subdirs[@]} subdirectories"
    log "Total files created: $((counter * ${#subdirs[@]}))"
    
    return 0
}

# ==================================================
# File Utilities Library
# Description: Collection of functions for file operations
# ==================================================

# Function to collect JPG files from subdirectories
# Usage: collect_jpg_files [options]
# Options:
#   -d, --dir DIR_NAME    Specify target directory name (default: jpg)
#   -i, --input-dir DIR   Specify input directory (default: current directory)
collect_jpg_files() {
    local TARGET_DIR="jpg"
    local INPUT_DIR="."
#    local LOG_FILE="collect_jpg.log"

    # Parse function arguments
    while [[ $# -gt 0 ]]; do
        case $1 in
            -d|--dir)
                TARGET_DIR="$2"
                shift 2
                ;;
            -i|--input-dir)
                INPUT_DIR="$2"
                shift 2
                ;;
            *)
                echo "Error: Unknown parameter $1 for collect_jpg_files"
                return 1
                ;;
        esac
    done

    local LOG_FILE="collect_jpg.log"
    local LOG_DIR=$(dirname "$INPUT_DIR")

    # Function to log messages with timestamp
#    log() {
#        echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "$LOG_DIR/logs/$LOG_FILE"
#    }

    # Script initialization
    log "Starting JPG file collection task"
    log "Input directory: $INPUT_DIR"
    log "Target directory: $TARGET_DIR"

    # Change to input directory
    if ! cd "$INPUT_DIR"; then
        log "Error: Cannot change to input directory: $INPUT_DIR"
        return 1
    fi

    # Check if subdirectories exist in current directory
    # Exclude current directory (.) and target directory from the search
    local subdirs=$(find . -maxdepth 1 -type d ! -name "." ! -name "$TARGET_DIR" | sed 's|^./||')
    if [ -z "$subdirs" ]; then
        log "Error: No subdirectories found in input directory"
        return 1
    fi

    # Display found subdirectories
    log "Found subdirectories:"
    echo "$subdirs" | while read dir; do
        log "  - $dir"
    done

    # Create target directory if it doesn't exist
    if [ ! -d "$TARGET_DIR" ]; then
        mkdir -p "$TARGET_DIR"
        log "Created target directory: $TARGET_DIR"
    else
        log "Target directory already exists: $TARGET_DIR"
    fi

    # Process each subdirectory
    echo "$subdirs" | while read subdir; do
        log "Processing directory: $subdir"

        # Verify subdirectory exists
        if [ ! -d "$subdir" ]; then
            log "  Warning: Subdirectory $subdir does not exist, skipping"
            continue
        fi

        # Find all JPG files in the subdirectory (case insensitive)
        local jpg_files=$(find "$subdir" -maxdepth 1 -type f \( -iname "*.jpg" -o -iname "*.jpeg" \) | sort)

        # Check if any JPG files were found
        if [ -z "$jpg_files" ]; then
            log "  No JPG files found in directory: $subdir"
            continue
        fi

        # Process each JPG file found
        echo "$jpg_files" | while read file; do
            # Verify file exists
            if [ ! -f "$file" ]; then
                continue
            fi

            # Extract filename without path
            local filename=$(basename "$file")

            # Construct new filename with directory prefix
            local new_filename="${subdir}_${filename}"
            local target_path="$TARGET_DIR/$new_filename"

            # Check if target file already exists
            if [ -f "$target_path" ]; then
                log "  Skipped: $target_path already exists"
            else
                # Copy file to target directory
                if cp "$file" "$target_path"; then
                    log "  Success: $file -> $target_path"
                else
                    log "  Error: Failed to copy $file"
                fi
            fi
        done
    done

    # Final statistics
    log "Generating final statistics..."
    local actual_total=0
    local actual_success=0

    # Count total JPG files in all subdirectories
    for subdir in $subdirs; do
        if [ -d "$subdir" ]; then
            local jpg_count=$(find "$subdir" -maxdepth 1 -type f \( -iname "*.jpg" -o -iname "*.jpeg" \) | wc -l)
            actual_total=$((actual_total + jpg_count))
        fi
    done

    # Count successfully copied files in target directory
    actual_success=$(find "$TARGET_DIR" -maxdepth 1 -type f \( -iname "*.jpg" -o -iname "*.jpeg" \) | wc -l)

    # Display summary report
    log "Task completed!"
    log "Summary Report:"
    log "  - Total JPG files found: $actual_total"
    log "  - Successfully copied: $actual_success"
    log "  - Skipped files: $((actual_total - actual_success))"
    log "  - Detailed log available at: $LOG_FILE"

    # Display contents of target directory
    log "Target directory contents:"
    ls -la "$TARGET_DIR" | tee -a "$LOG_FILE"
    pwd
    mv ${PWD}/$TARGET_DIR/* ../results
    rm -rf ${PWD}/$TARGET_DIR/
    return 0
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

#######################################################################
# Main Pipeline
#######################################################################

# Get absolute paths for important directories
BIN_DIR_ABS=$(get_absolute_path "$BIN_DIR")
OUTPUT_ROOT_ABS=$(get_absolute_path "$OUTPUT_ROOT")
FULL_OUTPUT_PATH_ABS=$(get_absolute_path "$FULL_OUTPUT_PATH")
INPUT_ROOT_ABS=$(get_absolute_path "$INPUT_ROOT")
EXTRACTED_FASTA_ABS=$(get_absolute_path "$EXTRACTED_FASTA")

# Verify input file exists
if [ ! -f "$FASTQ_FILE" ]; then
    echo ""
    echo "No fastq provided.2" >&2
else
    # Check if target file already exists
    if [ -f "${OUTPUT_ROOT}/${SRA_DATA_DIR}/user_data/$(basename "$FASTQ_FILE")" ]; then
        echo "Info: File '$FASTQ_FILE' already exists in ${OUTPUT_ROOT}/${SRA_DATA_DIR}/user_data/ - no action needed"
    else
        mkdir -p "${OUTPUT_ROOT}/${SRA_DATA_DIR}/user_data/"
        # Clean up existing FASTQ files
        echo "Cleaning up existing FASTQ files..."

        if ls *.fastq 2>/dev/null | grep -q .; then
            echo "Removing existing FASTQ files:"
            rm -v *.fastq
            echo "Successfully removed all FASTQ files."
        else
            echo "No FASTQ files found. Nothing to clean up."
        fi
	#rm *fastq
	
        #ln -s "$FASTQ_FILE" "${OUTPUT_ROOT}/${SRA_DATA_DIR}/user_data/"
        cp "$FASTQ_FILE" "${OUTPUT_ROOT}/${SRA_DATA_DIR}/user_data/"
        echo "File copied to ${OUTPUT_ROOT}/${SRA_DATA_DIR}/user_data/$(basename "$FASTQ_FILE")"
    fi
fi

# Verify input file exists
if [ ! -f "$EXTRACTED_FASTA" ]; then
    echo ""
    #echo "No fastq provided.1" >&2
    echo "No extracted fasta file provided.1" >&2
else
    # Check if target file already exists
    if [ -f "${OUTPUT_ROOT}/${SRA_DATA_DIR}/$(basename "$EXTRACTED_FASTA")" ]; then
        echo "Info: File '$EXTRACTED_FASTA' already exists in ${OUTPUT_ROOT}/${SRA_DATA_DIR}/ - no action needed"
    else
        mkdir -p "${OUTPUT_ROOT}/${SRA_DATA_DIR}"
	echo "EXTRACTED_FASTA_ABS $EXTRACTED_FASTA_ABS"
	echo "EXTRACTED_FASTA $EXTRACTED_FASTA"
        cp "$EXTRACTED_FASTA_ABS" "${OUTPUT_ROOT}/${SRA_DATA_DIR}/"
        echo "File copied to ${OUTPUT_ROOT}/${SRA_DATA_DIR}/$(basename "$EXTRACTED_FASTA")"
    fi
fi

# Validate parameters
if [[ "$USE_DEFAULTS" != "true" && "$ORIGINAL_ARG_COUNT" -eq 0 ]]; then
    echo "Error: No parameters provided."
    echo ""
    usage
    exit 1
fi

if [[ -z "$EXTRACTED_FASTA" ]]; then
    echo "Error: Missing required parameter:"
    echo "Please provide the fasta file using -fa and fastq file using -fq option."
    echo ""
    usage
    exit 1
fi

# Apply PID to output directory if provided
if [ -n "$PID" ]; then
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
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "${FULL_OUTPUT_PATH_ABS}/output/logs/pipeline.log"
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
#get_absolute_path() {
#    local path="$1"
#    if [[ "$path" == /* ]]; then
#        echo "$path"
#    else
#        echo "$(cd "$(dirname "$path")" && pwd)/$(basename "$path")"
#    fi
#}

# Get absolute paths for important directories
#BIN_DIR_ABS=$(get_absolute_path "$BIN_DIR")
#OUTPUT_ROOT_ABS=$(get_absolute_path "$OUTPUT_ROOT")
#FULL_OUTPUT_PATH_ABS=$(get_absolute_path "$FULL_OUTPUT_PATH")
#INPUT_ROOT_ABS=$(get_absolute_path "$INPUT_ROOT")
#EXTRACTED_FASTA_ABS=$(get_absolute_path "$EXTRACTED_FASTA")
##############################################################################
# Pipeline Execution
##############################################################################

if [ -n "$PID" ]; then
    log "Process ID: $PID"
fi


# Split multi-gene FASTA into subdirectories
log "Splitting FASTA file into subdirectories"

# Call the function with parsed arguments
# Convert from split_fasta_to_subdirs3.sh
copy_sequences_to_subdirs --input "${FULL_OUTPUT_PATH}/${SRA_DATA_DIR}/$(basename "$EXTRACTED_FASTA")" --dir "${FULL_OUTPUT_PATH}/${SRA_DATA_DIR}/"

# Check the return code
EXIT_CODE=$?
if [ $EXIT_CODE -eq 0 ]; then
    echo "================================================"
    echo "Sequence copy completed successfully!"
    echo "================================================"
else
    echo "================================================"
    echo "Sequence copy failed with errors!"
    echo "================================================"
    exit $EXIT_CODE
fi
# Perform read alignment and mapping
log "Running read alignment and mapping"

# main_run_alignment2.sh
process_alignments "$BIN_DIR_ABS" "$FULL_OUTPUT_PATH_ABS"

result=$?
if [ $result -eq 0 ]; then
    echo "SUCCESS: Alignment processing completed successfully!"
else
    echo "ERROR: Alignment processing failed with exit code $result"
    exit $result
fi

# Collect and organize visualization results
log "Collecting visualization results"

# Call the function with parsed arguments
#collect_jpg_files --input-dir "$FULL_OUTPUT_PATH_ABS/${SRA_DATA_DIR}" --dir "jpg"
collect_jpg_files --input-dir "$FULL_OUTPUT_PATH_ABS/output/${SRA_DATA_DIR}" --dir "jpg"

# Check the return code
if [ $? -eq 0 ]; then
    echo "================================================"
    echo "JPG collection completed successfully!"
else
    echo "================================================"
    echo "JPG collection failed with errors!"
    exit 1
fi

# Final organization and summary
log "Organizing final results in ${FULL_OUTPUT_PATH}/"
mv  "${INPUT_ROOT}/${EXTRACTED_FASTA}" "${FULL_OUTPUT_PATH}/results/" 2>/dev/null || true

if [ ! -f "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt" ]; then
    touch "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt"
    echo "FULL_OUTPUT_PATH_ABS is: ${FULL_OUTPUT_PATH_ABS}"
fi

log "Generating pipeline summary report"
{
    echo "Annotation Validation Pipeline Summary"
    echo "======================================"
    echo "Pipeline completed: $(date '+%Y-%m-%d %H:%M:%S')"
    echo ""
    echo "Output files:"
    find "${FULL_OUTPUT_PATH_ABS}" -type f -name "*.bam" -o -name "*.jpg" -o -name "*.txt" | sort
} > "${FULL_OUTPUT_PATH_ABS}/pipeline_summary.txt"

log "Pipeline completed successfully!"
echo ""
echo "=========================================="
echo "RNA_Alignment_for_Correction_and_Exonic_Refinement PIPELINE COMPLETED"
echo "=========================================="
if [ -n "$PID" ]; then
    echo ""
fi
echo "Results directory: ${FULL_OUTPUT_PATH}/results"
echo "=========================================="


