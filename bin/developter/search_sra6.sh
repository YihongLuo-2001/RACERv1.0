#!/bin/bash

# =============================================================================
# SRA Database Automated Search Script
# 
# Description: This script automates searching the NCBI SRA database using
#              combinations of a user-provided term and predefined keywords
#              related to prokaryotic and RNA sequencing. It generates both
#              raw results and a cleaned version with extracted information.
# 
# Usage: ./sra_search.sh "search_term_with_spaces"
# Example: ./sra_search.sh "arabidopsis thaliana"
#          ./sra_search.sh "homo sapiens"
# 
# Author: [Your Name]
# Date: $(date +%Y-%m-%d)
# =============================================================================

# File definitions
RAW_OUTPUT_FILE="SRA.result.raw"
CLEAN_OUTPUT_FILE="SRA.result.clean"
DEBUG_FILE="SRA.debug.log"

# Array of predefined search keywords for categorization
KEYWORDS=(
    "lncRNA"
    "prokaryotic library" 
    "prokaryotic genome sequencing"
    "prokaryotic DNA library"
    "RNA-seq"
    #"RNAseq"
)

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
    total_lines=$(wc -l < "$RAW_OUTPUT_FILE")
    echo "Total lines in raw file: $total_lines" >> "$DEBUG_FILE"
    
    # Analyze lines categorized as "Other"
    grep -E "^[A-Z]"[[:alnum:]]+"	Other" "$CLEAN_OUTPUT_FILE" | while IFS=$'\t' read run_id category; do
        echo "=== Run ID: $run_id ===" >> "$DEBUG_FILE"
        
        # Find the corresponding line in raw file
        raw_line=$(grep "^$run_id," "$RAW_OUTPUT_FILE" | head -1)
        if [ -n "$raw_line" ]; then
            echo "Raw data: $raw_line" >> "$DEBUG_FILE"
            
            # Check which fields might contain relevant information
            library_name=$(echo "$raw_line" | cut -d',' -f12)  # LibraryName
            library_strategy=$(echo "$raw_line" | cut -d',' -f13)  # LibraryStrategy
            library_selection=$(echo "$raw_line" | cut -d',' -f14)  # LibrarySelection
            library_source=$(echo "$raw_line" | cut -d',' -f15)  # LibrarySource
            
            echo "LibraryName: $library_name" >> "$DEBUG_FILE"
            echo "LibraryStrategy: $library_strategy" >> "$DEBUG_FILE"
            echo "LibrarySelection: $library_selection" >> "$DEBUG_FILE"
            echo "LibrarySource: $library_source" >> "$DEBUG_FILE"
            
            # Check for partial matches
            found_partial=false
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
    
    echo "Debug analysis saved to: $DEBUG_FILE"
}

# Enhanced function to process raw results
process_results() {
    echo "Processing raw results to create clean file..."
    
    # Create header for clean file
    echo -e "Run_ID\tKeyword_Category" > "$CLEAN_OUTPUT_FILE"
    
    # Counter for analysis
    total_processed=0
    other_count=0
    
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
        run_id=$(echo "$line" | cut -d',' -f1)
        
        # Skip if run_id is empty or doesn't look like a Run ID
        if [[ -z "$run_id" || "$run_id" =~ ^[[:space:]]*$ || ! "$run_id" =~ ^[A-Z][A-Z][A-Z] ]]; then
            continue
        fi
        
        ((total_processed++))
        
        # Enhanced keyword matching - check multiple fields
        keyword_found=""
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
}

# Main script execution starts here

# Clean up existing files
cleanup_files

# Check if a search term was provided
if [ $# -eq 0 ]; then
    echo "Error: No search term provided!"
    echo "Usage: $0 \"search_term\""
    echo "Example: $0 \"arabidopsis thaliana\""
    exit 1
fi

# Store the complete user query (all arguments combined)
USER_QUERY="$*"

# Display script initiation message
echo "Starting SRA database search..."
echo "User query term: $USER_QUERY"
echo "Raw output file: $RAW_OUTPUT_FILE"
echo "Clean output file: $CLEAN_OUTPUT_FILE"
echo "========================================"

# Loop through each keyword in the KEYWORDS array
for keyword in "${KEYWORDS[@]}"; do
    # Display current search combination being executed
    echo "Executing search: $USER_QUERY AND $keyword"
    
    # Execute the SRA search using esearch and efetch commands
    #esearch -db sra -query "$USER_QUERY AND $keyword" | efetch -format runinfo -start 1 -stop 5 >> "$RAW_OUTPUT_FILE" 2>/dev/null
    esearch -db sra -query "$USER_QUERY AND $keyword" | efetch -format runinfo -start 1 -stop 5 2>/dev/null | awk -v kw="$keyword" '{print $0 "," kw}' >> "$RAW_OUTPUT_FILE"
    # Add separator between different search results for better readability
    echo "----------------------------------------" >> "$RAW_OUTPUT_FILE"
done

# Display search completion message
echo "========================================"
echo "SRA search completed successfully!"
echo "Raw results saved to: $RAW_OUTPUT_FILE"

# Process the raw results to create clean file
process_results

# Display final summary
echo "========================================"
echo "PROCESSING SUMMARY"
echo "========================================"
echo "User query: $USER_QUERY"
echo "Raw results file: $RAW_OUTPUT_FILE"
echo "Clean results file: $CLEAN_OUTPUT_FILE"
echo "Debug analysis file: $DEBUG_FILE"
echo ""

# Show statistics
if [ -f "$CLEAN_OUTPUT_FILE" ]; then
    total_entries=$(( $(wc -l < "$CLEAN_OUTPUT_FILE") - 1 ))  # Subtract header
    echo "Total entries in clean file: $total_entries"
    
    if [ $total_entries -gt 0 ]; then
        echo "Keyword category distribution:"
        for keyword in "${KEYWORDS[@]}" "Other"; do
            count=$(grep -c "$keyword" "$CLEAN_OUTPUT_FILE" || true)
            if [ "$count" -gt 0 ]; then
                percentage=$(( count * 100 / total_entries ))
                echo "  - $keyword: $count ($percentage%)"
            fi
        done
    fi
fi

echo "Processing completed!"
