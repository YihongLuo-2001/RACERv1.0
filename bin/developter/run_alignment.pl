#!/usr/bin/perl
use strict;
use warnings;
use Cwd;
use File::Basename;

# Check the number of input arguments
if (@ARGV != 3) {
    print "Usage: $0 <reference.fasta> <read1.fastq> <read2.fastq>\n";
    print "Example: $0 MT872375.fasta SRR12597239.lite.1_1.fastq SRR12597239.lite.1_2.fastq\n";
    exit 1;
}

# Assign input parameters to variables
my $REFERENCE = $ARGV[0];    # Reference genome file (FASTA format)
my $READ1 = $ARGV[1];        # First pair of sequencing reads (FASTQ format)
my $READ2 = $ARGV[2];        # Second pair of sequencing reads (FASTQ format)

# Define output file names
my $SAM_OUT = "out.sam";                 # SAM format alignment output
my $BAM_OUT = "out.bam";                 # BAM format converted from SAM
my $FILTERED_BAM = "out.12F.bam";        # Filtered BAM file (properly paired reads)
my $SORTED_BAM = "sort_out.12F.bam";     # Sorted BAM file
my $DEPTH_FILE = "sort_out.12F.bam.txt"; # Sequencing depth output file

# Set number of threads for parallel processing
my $THREADS = 10;        # Threads for BWA alignment
my $SORT_THREADS = 8;    # Threads for samtools sort

print "Starting alignment pipeline...\n";
print "Reference: $REFERENCE\n";
print "Read1: $READ1\n";
print "Read2: $READ2\n";

# Step 0: Index the reference if not already indexed
# Check if index files exist, if not create them
my $ref_base = $REFERENCE;
$ref_base =~ s/\.(fasta|fa|fn)$//i;
my @index_files = ("$REFERENCE.amb", "$REFERENCE.ann", "$REFERENCE.bwt", 
                   "$REFERENCE.pac", "$REFERENCE.sa");

my $need_index = 0;
foreach my $index_file (@index_files) {
    if (!-e $index_file) {
        $need_index = 1;
        last;
    }
}

if ($need_index) {
    print "Indexing reference genome...\n";
    system("bwa index \"$REFERENCE\"");
    if ($? != 0) {
        print "Error: BWA index failed!\n";
        exit 1;
    }
} else {
    print "Reference index files already exist, skipping indexing.\n";
}

# Step 1: Perform alignment using BWA MEM
print "Step 1/5: Running BWA alignment...\n";
system("bwa mem -t $THREADS \"$REFERENCE\" \"$READ1\" \"$READ2\" > \"$SAM_OUT\"");

# Check if previous command executed successfully
if ($? != 0) {
    print "Error: BWA alignment failed!\n";
    exit 1;
}

# Step 2: Convert SAM format to BAM format (binary format, more efficient)
print "Step 2/5: Converting SAM to BAM...\n";
system("samtools view -bS \"$SAM_OUT\" > \"$BAM_OUT\"");

if ($? != 0) {
    print "Error: SAM to BAM conversion failed!\n";
    exit 1;
}

# Step 3: Filter BAM file to keep only properly paired reads (FLAG 12 filtering)
print "Step 3/5: Filtering properly paired reads...\n";
system("samtools view -bF 12 \"$BAM_OUT\" > \"$FILTERED_BAM\"");

if ($? != 0) {
    print "Error: BAM filtering failed!\n";
    exit 1;
}

# Step 4: Sort BAM file by chromosomal coordinates
print "Step 4/5: Sorting BAM file...\n";
system("samtools sort -@ $SORT_THREADS -o \"$SORTED_BAM\" \"$FILTERED_BAM\"");

if ($? != 0) {
    print "Error: BAM sorting failed!\n";
    exit 1;
}

# Step 5: Calculate sequencing depth per base position
print "Step 5/5: Calculating sequencing depth...\n";
system("samtools depth \"$SORTED_BAM\" > \"$DEPTH_FILE\"");

if ($? != 0) {
    print "Error: Depth calculation failed!\n";
    exit 1;
}

# Step 6: Run Python script for depth visualization (if available)
print "Running Python script for depth visualization...\n";
my $python_script = "/home/gashen/deepthMap/Draw_SequencingDepth.py";

if (-e $python_script) {
    system("python \"$python_script\" \"$DEPTH_FILE\" \"$REFERENCE\"");
    print "Pipeline completed successfully!\n";
    print "Output files:\n";
    print "  - Alignment: $SAM_OUT, $BAM_OUT\n";
    print "  - Filtered & Sorted: $FILTERED_BAM, $SORTED_BAM\n";
    print "  - Depth file: $DEPTH_FILE\n";
} else {
    print "Warning: Draw_SequencingDepth.py not found, skipping visualization step.\n";
    print "Pipeline completed (without visualization). Depth data saved to $DEPTH_FILE\n";
}

# Optional: Clean up intermediate files (uncomment to enable)
# print "Cleaning up intermediate files...\n";
# unlink($SAM_OUT, $BAM_OUT, $FILTERED_BAM);

exit 0;
