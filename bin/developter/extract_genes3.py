#!/usr/bin/env python3
"""
GenBank Gene Extractor

Description: Extract gene sequences from GenBank file and save to FASTA format
             with sequential numbering for all gene copies.

Author: Assistant
Date: 2024-01-01
Version: 1.1
"""

import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import sys
import os

def parse_arguments():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='Extract gene sequences from GenBank file with numbering for duplicates',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -i input.gb -g "COX1" -o output.fasta
  %(prog)s -i genome.gb -g "ATP6,COX1,ND5" -o genes.fasta
  %(prog)s -i sequence.gb -g "rRNA" -o rrna_genes.fasta
        """
    )
    
    parser.add_argument('-i', '--input', required=True,
                       help='Input GenBank file')
    parser.add_argument('-g', '--genes', required=True,
                       help='Gene names to extract (comma-separated)')
    parser.add_argument('-o', '--output', required=True,
                       help='Output FASTA file')
    parser.add_argument('--feature-type', default='CDS',
                       choices=['gene', 'CDS', 'rRNA', 'tRNA', 'all'],
                       help='Type of feature to extract (default: CDS)')
    
    return parser.parse_args()

def extract_gene_sequences(genbank_file, target_genes, feature_type='CDS'):
    """
    Extract gene sequences from GenBank file.
    
    Args:
        genbank_file (str): Path to GenBank file
        target_genes (list): List of gene names to extract
        feature_type (str): Type of feature to extract
    
    Returns:
        list: List of SeqRecord objects with numbered duplicates
    """
    gene_records = []
    gene_counts = {}
    processed_locations = set()  # Track processed features to avoid duplicates
    
    try:
        for record in SeqIO.parse(genbank_file, "genbank"):
            for feature in record.features:
                # Filter by feature type
                if feature_type != 'all' and feature.type != feature_type:
                    continue
                
                # Only process specific feature types
                if feature.type not in ['gene', 'CDS', 'rRNA', 'tRNA']:
                    continue
                
                # Get gene name from qualifiers
                gene_name = None
                if 'gene' in feature.qualifiers:
                    gene_name = feature.qualifiers['gene'][0]
                elif 'product' in feature.qualifiers:
                    # Check if product contains target gene name
                    product = feature.qualifiers['product'][0]
                    for target_gene in target_genes:
                        if target_gene.lower() in product.lower():
                            gene_name = target_gene
                            break
                
                # Check if this is a target gene
                if gene_name and gene_name in target_genes:
                    # Create location signature to avoid duplicates
                    location_sig = f"{gene_name}_{feature.location.start}_{feature.location.end}"
                    
                    if location_sig in processed_locations:
                        continue  # Skip if already processed
                    
                    processed_locations.add(location_sig)
                    
                    # Update gene count and create suffix
                    if gene_name in gene_counts:
                        gene_counts[gene_name] += 1
                    else:
                        gene_counts[gene_name] = 1
                    
                    # Always add number for all copies
                    suffix = f"_{gene_counts[gene_name]}"
                    
                    # Extract sequence
                    if feature.location:
                        try:
                            gene_seq = feature.extract(record.seq)
                            
                            # Create sequence ID with number
                            seq_id = f"{gene_name}{suffix}"
                            
                            # Create description
                            description_parts = []
                            if 'product' in feature.qualifiers:
                                description_parts.append(f"product={feature.qualifiers['product'][0]}")
                            if 'locus_tag' in feature.qualifiers:
                                description_parts.append(f"locus_tag={feature.qualifiers['locus_tag'][0]}")
                            if 'note' in feature.qualifiers:
                                description_parts.append(f"note={feature.qualifiers['note'][0]}")
                            
                            description = " | ".join(description_parts)
                            
                            # Create SeqRecord
                            gene_record = SeqRecord(
                                gene_seq,
                                id=seq_id,
                                description=description
                            )
                            
                            gene_records.append(gene_record)
                            
                        except Exception as e:
                            print(f"Warning: Could not extract sequence for {gene_name}: {e}", 
                                  file=sys.stderr)
        
    except Exception as e:
        print(f"Error parsing GenBank file: {e}", file=sys.stderr)
        sys.exit(1)
    
    return gene_records

def main():
    """Main function."""
    args = parse_arguments()
    
    # Validate input file
    if not os.path.exists(args.input):
        print(f"Error: Input file '{args.input}' not found", file=sys.stderr)
        sys.exit(1)
    
    # Parse gene names
    target_genes = [gene.strip() for gene in args.genes.split(',')]
    
    print(f"Extracting genes: {', '.join(target_genes)}")
    print(f"Input file: {args.input}")
    print(f"Output file: {args.output}")
    print(f"Feature type: {args.feature_type}")
    print("-" * 50)
    
    # Extract gene sequences
    gene_records = extract_gene_sequences(args.input, target_genes, args.feature_type)
    
    # Check if any genes were found
    if not gene_records:
        print(f"Warning: No matching genes found in {args.input}", file=sys.stderr)
        print("Available genes in file:", file=sys.stderr)
        
        # List available genes
        try:
            available_genes = set()
            for record in SeqIO.parse(args.input, "genbank"):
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
    try:
        SeqIO.write(gene_records, args.output, "fasta")
        print(f"Successfully extracted {len(gene_records)} sequences to {args.output}")
        
        # Print summary with duplicate information
        print("\nExtracted sequences:")
        gene_summary = {}
        for record in gene_records:
            base_gene = record.id.rsplit('_', 1)[0]  # Remove the number suffix
            if base_gene in gene_summary:
                gene_summary[base_gene] += 1
            else:
                gene_summary[base_gene] = 1
            print(f"  {record.id} - {len(record.seq)} bp")
        
        # Show duplicate summary
        print("\nGene copy summary:")
        for gene, count in gene_summary.items():
            print(f"  {gene}: {count} copy{'ies' if count > 1 else ''}")
            
    except Exception as e:
        print(f"Error writing output file: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()
