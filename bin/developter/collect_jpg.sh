#!/bin/bash

# ==================================================
# Script Name: collect_jpg.sh
# Description: Collect all JPG files from subdirectories into a target folder
#              with filenames prefixed by their parent directory names
# Author: Assistant
# Date: $(date +%Y-%m-%d)
# Version: 1.0
# ==================================================

# Configuration variables
TARGET_DIR="jpg"           # Target directory name
LOG_FILE="collect_jpg.log" # Log file name

# Function to display usage information
usage() {
    echo "================================================"
    echo "Usage: $0 [options]"
    echo ""
    echo "Options:"
    echo "  -d, --dir DIR_NAME    Specify target directory name (default: jpg)"
    echo "  -h, --help           Display this help message"
    echo ""
    echo "Description:"
    echo "  This script collects all JPG files from subdirectories"
    echo "  into a specified target directory, with each filename"
    echo "  prefixed by its parent directory name."
    echo ""
    echo "Examples:"
    echo "  $0                    # Use default target directory 'jpg'"
    echo "  $0 -d my_jpg_files    # Specify target directory 'my_jpg_files'"
    echo "================================================"
    exit 0
}

# Parse command line arguments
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
        -h|--help)
            usage
            ;;
        *)
            echo "Error: Unknown parameter $1"
            usage
            ;;
    esac
done

# Function to log messages with timestamp
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "$LOG_FILE"
}

# Script initialization
log "Starting JPG file collection task"
log "Current working directory: $(pwd)"
log "Target directory: $TARGET_DIR"

cd "${INPUT_DIR}"
echo "INPUT_DIR ${INPUT_DIR} FOR BUG"

# Check if subdirectories exist in current directory
# Exclude current directory (.) and target directory from the search
subdirs=$(find . -maxdepth 1 -type d ! -name "." ! -name "$TARGET_DIR" | sed 's|^./||')
if [ -z "$subdirs" ]; then
    log "Error: No subdirectories found in current directory"
    exit 1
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

# Initialize counters
total_files=0
success_count=0
skip_count=0

#cd "${INPUT_DIR}"
#echo "INPUT_DIR ${INPUT_DIR} FOR BUG"

# Process each subdirectory
echo "$subdirs" | while read subdir; do
    log "Processing directory: $subdir"
    
    # Verify subdirectory exists
    if [ ! -d "$subdir" ]; then
        log "  Warning: Subdirectory $subdir does not exist, skipping"
        continue
    fi
    
    # Find all JPG files in the subdirectory (case insensitive)
    jpg_files=$(find "$subdir" -maxdepth 1 -type f \( -iname "*.jpg" -o -iname "*.jpeg" \) | sort)
    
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
        
        total_files=$((total_files + 1))
        
        # Extract filename without path
        filename=$(basename "$file")
        
        # Construct new filename with directory prefix
        new_filename="${subdir}_${filename}"
        target_path="$TARGET_DIR/$new_filename"
        
        # Check if target file already exists
        if [ -f "$target_path" ]; then
            log "  Skipped: $target_path already exists"
            skip_count=$((skip_count + 1))
        else
            # Copy file to target directory
            if cp "$file" "$target_path"; then
                log "  Success: $file -> $target_path"
                success_count=$((success_count + 1))
            else
                log "  Error: Failed to copy $file"
            fi
        fi
    done
done

# Final statistics (using alternative counting method due to subshell limitations)
log "Generating final statistics..."
actual_total=0
actual_success=0

# Count total JPG files in all subdirectories
for subdir in $subdirs; do
    if [ -d "$subdir" ]; then
        jpg_count=$(find "$subdir" -maxdepth 1 -type f \( -iname "*.jpg" -o -iname "*.jpeg" \) | wc -l)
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
