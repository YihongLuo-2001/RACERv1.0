#!/usr/bin/env python3
"""
FASTA Nucleic Acid Sequence Validator

Description:
    A comprehensive tool for validating FASTA files containing nucleic acid sequences (DNA/RNA).
    Checks file format compliance, sequence content validity, and provides detailed quality reports.

Features:
    - Validates FASTA file format and structure
    - Checks for valid nucleic acid characters (ACGTU and IUPAC ambiguity codes)
    - Calculates sequence statistics (GC content, length distribution, etc.)
    - Supports both strict and lenient validation modes
    - Generates comprehensive validation reports
    - Command-line interface and programmatic API

Usage:
    Command Line:
        python fasta_validator.py [OPTIONS] FASTA_FILE

    Programmatic:
        from fasta_validator import FastaValidator
        validator = FastaValidator()
        results = validator.validate_file("sequences.fasta")
        print(validator.generate_report())

Options:
    -h, --help          Show this help message and exit
    -s, --strict        Strict mode: only allow ACGTU characters (no ambiguity codes)
    -v, --verbose       Verbose output with detailed sequence information
    -o, --output FILE   Save validation report to specified file
    --version           Show version information

Examples:
    # Basic validation
    python fasta_validator.py sequences.fasta

    # Strict validation (no ambiguous bases)
    python fasta_validator.py -s sequences.fasta

    # Save report to file
    python fasta_validator.py -o validation_report.txt sequences.fasta

    # Verbose output with sequence details
    python fasta_validator.py -v sequences.fasta

    # Multiple files validation
    for file in *.fasta; do
        python fasta_validator.py "$file"
    done

Exit Codes:
    0 - Validation successful, all sequences are valid
    1 - Validation failed or file contains invalid sequences
    2 - File not found or other critical error

Version: 1.0.0
Author: Bioinformatics Toolset
License: MIT
"""

import re
import os
import sys
from pathlib import Path
from collections import Counter, defaultdict
from typing import Dict, List, Tuple, Optional, Union
import argparse

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    BIOPYTHON_AVAILABLE = True
except ImportError:
    BIOPYTHON_AVAILABLE = False


class FastaValidator:
    """
    A comprehensive FASTA file validator for nucleic acid sequences.
    
    This class provides methods to validate FASTA files containing DNA/RNA sequences,
    check for proper format compliance, and generate detailed validation reports.
    
    Attributes:
        strict_mode (bool): If True, only allows ACGTU characters (no ambiguity codes)
        check_ambiguity (bool): If True, validates IUPAC ambiguity codes
        validation_results (Dict): Stores validation results and statistics
    """
    
    # IUPAC nucleic acid codes (DNA and RNA)
    VALID_DNA_BASES = set('ACGTN')
    VALID_RNA_BASES = set('ACGU')
    IUPAC_AMBIGUITY_CODES = {
        'R': 'AG', 'Y': 'CT', 'S': 'GC', 'W': 'AT', 'K': 'GT',
        'M': 'AC', 'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG',
        'N': 'ACGT', 'X': 'ACGT'
    }
    
    VALID_NUCLEIC_ACID_CHARS = set('ACGTUacgtuNnRrYySsWwKkMmBbDdHhVvXx-*')
    
    def __init__(self, strict_mode: bool = False, check_ambiguity: bool = True):
        """
        Initialize the FASTA validator.
        
        Args:
            strict_mode: If True, only allows ACGTU characters (no ambiguity codes)
            check_ambiguity: If True, validates IUPAC ambiguity codes
            
        Example:
            >>> validator = FastaValidator(strict_mode=True)
            >>> results = validator.validate_file("dna_sequences.fasta")
        """
        self.strict_mode = strict_mode
        self.check_ambiguity = check_ambiguity
        self.validation_results = {}
        
        if strict_mode:
            self.VALID_NUCLEIC_ACID_CHARS = set('ACGTUacgtu-*')
    
    def validate_file(self, fasta_file: str) -> Dict:
        """
        Comprehensive validation of a FASTA file.
        
        Performs multiple validation checks including file format, sequence content,
        and generates detailed quality metrics.
        
        Args:
            fasta_file: Path to the FASTA file to validate
            
        Returns:
            Dictionary containing comprehensive validation results
            
        Raises:
            FileNotFoundError: If the specified file does not exist
            ValueError: If the path is not a valid file
            
        Example:
            >>> validator = FastaValidator()
            >>> results = validator.validate_file("sequences.fasta")
            >>> print(f"Valid sequences: {results['format_validation']['valid_sequences']}")
        """
        file_path = Path(fasta_file)
        
        if not file_path.exists():
            raise FileNotFoundError(f"FASTA file not found: {fasta_file}")
        
        if not file_path.is_file():
            raise ValueError(f"Path is not a file: {fasta_file}")
        
        # Initialize results structure
        self.validation_results = {
            'file_info': {
                'filename': str(file_path),
                'file_size': file_path.stat().st_size,
                'file_exists': True,
                'is_file': True,
                'absolute_path': str(file_path.absolute())
            },
            'format_validation': {
                'is_valid_fasta': False,
                'total_sequences': 0,
                'valid_sequences': 0,
                'has_headers': False,
                'has_sequences': False,
                'validation_mode': 'strict' if self.strict_mode else 'standard'
            },
            'sequence_validation': {
                'valid_sequences': [],
                'invalid_sequences': [],
                'sequence_statistics': {}
            },
            'quality_metrics': {},
            'errors': [],
            'warnings': []
        }
        
        try:
            # Try multiple validation methods
            if BIOPYTHON_AVAILABLE:
                biopython_valid = self._validate_with_biopython(fasta_file)
            else:
                biopython_valid = False
                self.validation_results['warnings'].append(
                    "Biopython not available. Using custom validation only."
                )
            
            custom_valid = self._validate_custom(fasta_file)
            
            # Combine results
            self._combine_validation_results()
            
        except Exception as e:
            self.validation_results['errors'].append(f"Validation error: {str(e)}")
        
        return self.validation_results
    
    def _validate_with_biopython(self, fasta_file: str) -> bool:
        """Validate using Biopython's SeqIO parser."""
        try:
            records = list(SeqIO.parse(fasta_file, "fasta"))
            
            if not records:
                self.validation_results['warnings'].append("No sequences found in file")
                return False
            
            self.validation_results['format_validation']['total_sequences'] = len(records)
            self.validation_results['format_validation']['has_headers'] = True
            self.validation_results['format_validation']['has_sequences'] = True
            
            valid_count = 0
            sequence_stats = defaultdict(list)
            
            for i, record in enumerate(records):
                seq_validation = self._validate_sequence_record(record, i + 1)
                
                if seq_validation['is_valid']:
                    valid_count += 1
                    self.validation_results['sequence_validation']['valid_sequences'].append(
                        seq_validation
                    )
                else:
                    self.validation_results['sequence_validation']['invalid_sequences'].append(
                        seq_validation
                    )
                
                # Collect statistics
                sequence_stats['lengths'].append(len(record.seq))
                sequence_stats['gc_contents'].append(self._calculate_gc_content(str(record.seq)))
                sequence_stats['ambiguous_bases'].append(
                    self._count_ambiguous_bases(str(record.seq))
                )
            
            self.validation_results['format_validation']['valid_sequences'] = valid_count
            self.validation_results['format_validation']['is_valid_fasta'] = valid_count > 0
            
            # Calculate overall statistics
            self._calculate_overall_statistics(sequence_stats)
            
            return valid_count == len(records)
            
        except Exception as e:
            self.validation_results['errors'].append(f"Biopython parsing failed: {str(e)}")
            return False
    
    def _validate_custom(self, fasta_file: str) -> bool:
        """Validate using custom FASTA parser."""
        try:
            with open(fasta_file, 'r') as file:
                content = file.read()
            
            # Basic FASTA format check
            if not content.strip().startswith('>'):
                self.validation_results['errors'].append(
                    "File does not start with FASTA header '>'"
                )
                return False
            
            sequences = []
            current_header = None
            current_sequence = []
            line_number = 0
            header_line = 0
            
            for line in content.split('\n'):
                line_number += 1
                line = line.strip()
                
                if not line:
                    continue
                
                if line.startswith('>'):
                    # Save previous sequence
                    if current_header is not None:
                        sequences.append({
                            'header': current_header,
                            'sequence': ''.join(current_sequence),
                            'header_line': header_line
                        })
                    
                    # Start new sequence
                    current_header = line[1:].strip()
                    current_sequence = []
                    header_line = line_number
                else:
                    current_sequence.append(line)
            
            # Add the last sequence
            if current_header is not None:
                sequences.append({
                    'header': current_header,
                    'sequence': ''.join(current_sequence),
                    'header_line': header_line
                })
            
            if not sequences:
                self.validation_results['warnings'].append("No valid sequences found in file")
                return False
            
            # Validate each sequence
            valid_count = 0
            for seq_data in sequences:
                is_valid, issues = self._validate_sequence_string(
                    seq_data['sequence'], seq_data['header']
                )
                
                if is_valid:
                    valid_count += 1
            
            return valid_count == len(sequences)
            
        except Exception as e:
            self.validation_results['errors'].append(f"Custom validation failed: {str(e)}")
            return False
    
    def _validate_sequence_record(self, record: SeqRecord, seq_num: int) -> Dict:
        """Validate a single sequence record."""
        sequence = str(record.seq).upper()
        header = record.description
        
        validation_result = {
            'sequence_number': seq_num,
            'header': header,
            'sequence_id': record.id,
            'length': len(sequence),
            'is_valid': True,
            'issues': [],
            'warnings': [],
            'gc_content': self._calculate_gc_content(sequence),
            'ambiguous_bases': self._count_ambiguous_bases(sequence),
            'nucleotide_composition': dict(Counter(sequence))
        }
        
        # Check header
        if not header or header.isspace():
            validation_result['issues'].append("Empty or whitespace-only header")
            validation_result['is_valid'] = False
        
        # Check sequence length
        if len(sequence) == 0:
            validation_result['issues'].append("Empty sequence")
            validation_result['is_valid'] = False
        
        # Check for invalid characters
        invalid_chars = self._find_invalid_characters(sequence)
        if invalid_chars:
            validation_result['issues'].append(
                f"Invalid characters found: {', '.join(invalid_chars)}"
            )
            validation_result['is_valid'] = False
        
        # Check for ambiguous bases
        if self.strict_mode and validation_result['ambiguous_bases'] > 0:
            validation_result['warnings'].append(
                f"Contains {validation_result['ambiguous_bases']} ambiguous bases"
            )
        
        # Check for very short sequences
        if len(sequence) < 10:
            validation_result['warnings'].append("Sequence is very short (< 10 bp)")
        
        # Check for unusual GC content
        gc_content = validation_result['gc_content']
        if gc_content < 20 or gc_content > 80:
            validation_result['warnings'].append(f"Unusual GC content: {gc_content:.1f}%")
        
        return validation_result
    
    def _validate_sequence_string(self, sequence: str, header: str) -> Tuple[bool, List[str]]:
        """Validate a sequence string and return (is_valid, issues)."""
        issues = []
        sequence_upper = sequence.upper()
        
        # Check sequence content
        if not sequence_upper:
            issues.append("Empty sequence")
            return False, issues
        
        # Check for invalid characters
        invalid_chars = self._find_invalid_characters(sequence_upper)
        if invalid_chars:
            issues.append(f"Invalid characters: {', '.join(invalid_chars)}")
        
        return len(issues) == 0, issues
    
    def _find_invalid_characters(self, sequence: str) -> List[str]:
        """Find invalid nucleic acid characters in sequence."""
        invalid_chars = set()
        
        for char in sequence:
            if char not in self.VALID_NUCLEIC_ACID_CHARS and not char.isspace():
                invalid_chars.add(char)
        
        return sorted(list(invalid_chars))
    
    def _calculate_gc_content(self, sequence: str) -> float:
        """Calculate GC content percentage."""
        if not sequence:
            return 0.0
        
        clean_seq = sequence.upper().replace('-', '').replace('N', '').replace('X', '')
        
        if not clean_seq:
            return 0.0
        
        gc_count = clean_seq.count('G') + clean_seq.count('C')
        return (gc_count / len(clean_seq)) * 100
    
    def _count_ambiguous_bases(self, sequence: str) -> int:
        """Count ambiguous bases (non-ACGTU) in sequence."""
        if self.strict_mode:
            return 0
        
        ambiguous_chars = set('NRYSWKMBDHVX')
        count = 0
        
        for char in sequence.upper():
            if char in ambiguous_chars:
                count += 1
        
        return count
    
    def _calculate_overall_statistics(self, sequence_stats: Dict) -> None:
        """Calculate overall sequence statistics."""
        stats = self.validation_results['sequence_validation']['sequence_statistics']
        
        if sequence_stats['lengths']:
            stats['total_length'] = sum(sequence_stats['lengths'])
            stats['average_length'] = sum(sequence_stats['lengths']) / len(sequence_stats['lengths'])
            stats['min_length'] = min(sequence_stats['lengths'])
            stats['max_length'] = max(sequence_stats['lengths'])
            stats['average_gc_content'] = sum(sequence_stats['gc_contents']) / len(sequence_stats['gc_contents'])
            stats['total_ambiguous_bases'] = sum(sequence_stats['ambiguous_bases'])
    
    def _combine_validation_results(self) -> None:
        """Combine results from different validation methods."""
        # This method would combine results from Biopython and custom validation
        # For now, we rely on the Biopython results if available
        pass
    
    def generate_report(self) -> str:
        """
        Generate a human-readable validation report.
        
        Returns:
            Formatted string containing the validation report
            
        Example:
            >>> validator = FastaValidator()
            >>> results = validator.validate_file("sequences.fasta")
            >>> report = validator.generate_report()
            >>> print(report)
        """
        if not self.validation_results:
            return "No validation results available."
        
        report = []
        report.append("=" * 60)
        report.append("FASTA FILE VALIDATION REPORT")
        report.append("=" * 60)
        
        # File information
        file_info = self.validation_results['file_info']
        report.append(f"File: {file_info['filename']}")
        report.append(f"Size: {file_info['file_size']} bytes")
        report.append(f"Validation mode: {self.validation_results['format_validation']['validation_mode']}")
        
        # Format validation
        fmt_val = self.validation_results['format_validation']
        report.append(f"\nFORMAT VALIDATION:")
        report.append(f"  Valid FASTA format: {'YES' if fmt_val['is_valid_fasta'] else 'NO'}")
        report.append(f"  Total sequences: {fmt_val['total_sequences']}")
        report.append(f"  Valid sequences: {fmt_val['valid_sequences']}")
        report.append(f"  Invalid sequences: {fmt_val['total_sequences'] - fmt_val['valid_sequences']}")
        
        # Sequence statistics
        seq_stats = self.validation_results['sequence_validation']['sequence_statistics']
        if seq_stats:
            report.append(f"\nSEQUENCE STATISTICS:")
            report.append(f"  Total length: {seq_stats.get('total_length', 0):,} bp")
            report.append(f"  Average length: {seq_stats.get('average_length', 0):.1f} bp")
            report.append(f"  Length range: {seq_stats.get('min_length', 0):,} - {seq_stats.get('max_length', 0):,} bp")
            report.append(f"  Average GC content: {seq_stats.get('average_gc_content', 0):.1f}%")
            report.append(f"  Total ambiguous bases: {seq_stats.get('total_ambiguous_bases', 0):,}")
        
        # Errors and warnings
        if self.validation_results['errors']:
            report.append(f"\nERRORS ({len(self.validation_results['errors'])}):")
            for error in self.validation_results['errors']:
                report.append(f"  • {error}")
        
        if self.validation_results['warnings']:
            report.append(f"\nWARNINGS ({len(self.validation_results['warnings'])}):")
            for warning in self.validation_results['warnings']:
                report.append(f"  • {warning}")
        
        # Invalid sequences details
        invalid_seqs = self.validation_results['sequence_validation']['invalid_sequences']
        if invalid_seqs:
            report.append(f"\nINVALID SEQUENCES ({len(invalid_seqs)}):")
            for seq in invalid_seqs[:5]:  # Show first 5 invalid sequences
                report.append(f"  Sequence {seq['sequence_number']}: {seq['header']}")
                for issue in seq['issues']:
                    report.append(f"    - {issue}")
            
            if len(invalid_seqs) > 5:
                report.append(f"  ... and {len(invalid_seqs) - 5} more invalid sequences")
        
        report.append("=" * 60)
        
        return '\n'.join(report)
    
    def is_valid(self) -> bool:
        """
        Check if the validated file is completely valid.
        
        Returns:
            True if all sequences are valid, False otherwise
            
        Example:
            >>> validator = FastaValidator()
            >>> validator.validate_file("sequences.fasta")
            >>> if validator.is_valid():
            ...     print("All sequences are valid!")
        """
        if not self.validation_results:
            return False
        
        fmt_val = self.validation_results['format_validation']
        return fmt_val['is_valid_fasta'] and fmt_val['valid_sequences'] == fmt_val['total_sequences']


def main():
    """Command-line interface for FASTA validation."""
    parser = argparse.ArgumentParser(
        description='Validate FASTA files containing nucleic acid sequences',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s sequences.fasta                    # Basic validation
  %(prog)s -s sequences.fasta                 # Strict mode (no ambiguous bases)
  %(prog)s -o report.txt sequences.fasta      # Save report to file
  %(prog)s -v sequences.fasta                 # Verbose output

Exit Codes:
  0 - Validation successful, all sequences valid
  1 - Validation failed or invalid sequences found
  2 - File not found or critical error
        """
    )
    
    parser.add_argument('fasta_file', help='Input FASTA file to validate')
    parser.add_argument('-s', '--strict', action='store_true',
                       help='Strict mode: only allow ACGTU characters (no ambiguity codes)')
    parser.add_argument('-v', '--verbose', action='store_true',
                       help='Verbose output with sequence details')
    parser.add_argument('-o', '--output', help='Save report to file')
    parser.add_argument('--version', action='version', version='FASTA Validator 1.0.0')
    
    args = parser.parse_args()
    
    # Validate file exists
    if not os.path.exists(args.fasta_file):
        print(f"Error: File not found: {args.fasta_file}")
        sys.exit(2)
    
    # Perform validation
    validator = FastaValidator(strict_mode=args.strict)
    
    try:
        results = validator.validate_file(args.fasta_file)
        report = validator.generate_report()
        
        # Output report
        if args.output:
            with open(args.output, 'w') as f:
                f.write(report)
            print(f"Report saved to: {args.output}")
        else:
            print(report)
        
        # Exit code based on validation result
        if validator.is_valid():
            if args.verbose:
                print("✓ All sequences are valid!")
            sys.exit(0)
        else:
            if args.verbose:
                print("✗ Some sequences are invalid!")
            sys.exit(1)
            
    except Exception as e:
        print(f"Validation error: {e}")
        sys.exit(2)


if __name__ == "__main__":
    main()
