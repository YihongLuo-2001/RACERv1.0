#!/bin/bash

# ==================================================
# Script Name: copy_sequences.sh
# Description: Copy FASTA sequences to existing subdirectories with formatted names
# Author: Assistant
# Date: $(date +%Y-%m-%d)
# Version: 1.0
# ==================================================

# Configuration
INPUT_FILE=""
TARGET_DIR="."
LOG_FILE="copy_sequences.log"

# Display usage information
usage() {
    echo "Usage: $0 -i input.fasta [-d target_dir]"
    echo ""
    echo "Options:"
    echo "  -i, --input FILE    Input FASTA file (required)"
    echo "  -d, --dir DIR       Target directory with subdirectories (default: current dir)"
    echo "  -h, --help         Show this help message"
    echo ""
    echo "Description:"
    echo "  Copies each sequence from FASTA file to all existing subdirectories"
    echo "  Files are renamed: first 10 chars of sequence ID + counter"
    echo ""
    echo "Example:"
    echo "  $0 -i sequences.fasta -d my_subdirs"
    exit 0
}

# Log messages with timestamp
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "$LOG_FILE"
}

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

# Parse command line arguments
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
        -h|--help)
            usage
            ;;
        *)
            echo "Error: Unknown parameter $1"
            usage
            ;;
    esac
done

# Validate input
if [ -z "$INPUT_FILE" ]; then
    echo "Error: Input FASTA file is required"
    usage
fi

if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: Input file '$INPUT_FILE' not found"
    exit 1
fi

if [ ! -d "$TARGET_DIR" ]; then
    echo "Error: Target directory '$TARGET_DIR' not found"
    exit 1
fi

# Initialize
log "Starting sequence copy task"
log "Input: $INPUT_FILE"
log "Target: $TARGET_DIR"

# Find subdirectories
subdirs=($(find "$TARGET_DIR" -mindepth 1 -maxdepth 1 -type d))
if [ ${#subdirs[@]} -eq 0 ]; then
    log "Error: No subdirectories found in $TARGET_DIR"
    exit 1
fi

log "Found ${#subdirs[@]} subdirectories"

# Process FASTA file
counter=0
current_header=""
current_sequence=""

while IFS= read -r line; do
    if [[ "$line" =~ ^\> ]]; then
        # Process previous sequence
        if [ -n "$current_header" ] && [ -n "$current_sequence" ]; then
            counter=$((counter + 1))
            file_id=$(format_id "$current_header" "$counter")
            new_header=">${file_id}"
            
            # Copy to each subdirectory
            for subdir in "${subdirs[@]}"; do
                output_file="$subdir/${file_id}.fasta"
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
    file_id=$(format_id "$current_header" "$counter")
    new_header=">${file_id}"
    
    for subdir in "${subdirs[@]}"; do
        output_file="$subdir/${file_id}.fasta"
        echo "$new_header" > "$output_file"
        echo "$current_sequence" >> "$output_file"
    done
    
    log "Created: ${file_id}.fasta in ${#subdirs[@]} directories"
fi

# Summary
log "Task completed: $counter sequences copied to ${#subdirs[@]} subdirectories"
log "Total files created: $((counter * ${#subdirs[@]}))"
