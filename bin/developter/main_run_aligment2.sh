#!/bin/bash

# Script to process subdirectories with run_alignment.sh
# Finds rps12*fasta, *1.fastq, and *2.fastq files in each subdirectory

# Receive the passed parameters
bin_dir="$1"
full_output_path="$2"

echo "$bin_dir"
echo "$full_output_path"

# Define the path to the alignment scripts
PERL_SCRIPT_SINGLE="run_alignment2.pl"  # For single-end data
PERL_SCRIPT_PAIRED="run_alignment.pl"   # For paired-end data

# Check if the Perl scripts exist
cd $bin_dir
if [ ! -f "$PERL_SCRIPT_SINGLE" ]; then
    echo "Error: Single-end alignment script $PERL_SCRIPT_SINGLE not found!"
    exit 1
fi

if [ ! -f "$PERL_SCRIPT_PAIRED" ]; then
    echo "Error: Paired-end alignment script $PERL_SCRIPT_PAIRED not found!"
    exit 1
fi

# Find all subdirectories (excluding current directory)
echo "for testdd"
pwd
echo "for testdd"
cd $full_output_path
cd SRAdata/
subdirs=$(find . -maxdepth 1 -type d ! -path . | sort)

if [ -z "$subdirs" ]; then
    echo "Error: No subdirectories found!"
    exit 1
fi

# Process each subdirectory
for dir in $subdirs; do
    echo "=========================================="
    echo "Processing directory for testing: $dir"
    echo "=========================================="
    
    # Change to the subdirectory
    cd "$dir" || { echo "Error: Cannot enter directory $dir"; continue; }

    # Find the required files
    rps12_files=($(find . -maxdepth 1 -name "*fasta" -o -name "*fa"))
    fastq1_files=($(find . -maxdepth 1 -name "*1.fastq"))
    fastq2_files=($(find . -maxdepth 1 -name "*2.fastq"))

    # Check if RPS12 files are found
    if [ ${#rps12_files[@]} -eq 0 ]; then
        echo "Warning: No RPS12 sequence file found in $dir"
        cd ..
        continue
    fi

    # Check FASTQ files and determine data type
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
            perl "$bin_dir/$perl_script" "$rps12_file" "$fastq1_file" "$fastq2_file"
        else
            perl "$bin_dir/$perl_script" "$rps12_file" "$fastq1_file"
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
