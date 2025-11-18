#!/usr/bin/env python
"""
validate_tss_sequences.py

Quick validation script to check TSS sequence extraction results.
"""

import argparse
from pathlib import Path
import gzip


def validate_fasta(fasta_file, expected_length=524288):
    """Validate FASTA file format and sequences."""
    print(f"\nValidating FASTA file: {fasta_file}")
    print("-" * 60)

    if not Path(fasta_file).exists():
        print(f"❌ ERROR: File not found: {fasta_file}")
        return False

    stats = {
        'num_sequences': 0,
        'correct_length': 0,
        'incorrect_length': 0,
        'plus_strand': 0,
        'minus_strand': 0
    }

    current_seq = ""
    current_header = ""

    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # Process previous sequence
                if current_seq:
                    seq_len = len(current_seq)
                    if seq_len == expected_length:
                        stats['correct_length'] += 1
                    else:
                        stats['incorrect_length'] += 1
                        print(f"  ⚠️  Warning: {current_header.split('|')[0]} has length {seq_len}")

                # Start new sequence
                stats['num_sequences'] += 1
                current_header = line[1:]
                current_seq = ""

                # Check strand
                if '|+|' in line:
                    stats['plus_strand'] += 1
                elif '|-|' in line:
                    stats['minus_strand'] += 1

            else:
                current_seq += line

        # Process last sequence
        if current_seq:
            seq_len = len(current_seq)
            if seq_len == expected_length:
                stats['correct_length'] += 1
            else:
                stats['incorrect_length'] += 1

    # Print statistics
    print(f"Total sequences:        {stats['num_sequences']:>8,}")
    print(f"Correct length:         {stats['correct_length']:>8,}")
    print(f"Incorrect length:       {stats['incorrect_length']:>8,}")
    print(f"Plus strand genes:      {stats['plus_strand']:>8,}")
    print(f"Minus strand genes:     {stats['minus_strand']:>8,}")

    if stats['incorrect_length'] == 0:
        print("\n✓ All sequences have correct length!")
    else:
        print(f"\n⚠️  {stats['incorrect_length']} sequences have incorrect length")

    return stats['incorrect_length'] == 0


def validate_bed(bed_file, expected_length=524288):
    """Validate BED file format."""
    print(f"\nValidating BED file: {bed_file}")
    print("-" * 60)

    if not Path(bed_file).exists():
        print(f"❌ ERROR: File not found: {bed_file}")
        return False

    stats = {
        'num_entries': 0,
        'correct_length': 0,
        'incorrect_length': 0
    }

    with open(bed_file, 'r') as f:
        for i, line in enumerate(f, 1):
            cols = line.strip().split('\t')

            if len(cols) < 6:
                print(f"  ⚠️  Line {i}: Expected 6 columns, got {len(cols)}")
                continue

            stats['num_entries'] += 1

            # Check interval length
            try:
                start = int(cols[1])
                end = int(cols[2])
                length = end - start

                if length == expected_length:
                    stats['correct_length'] += 1
                else:
                    stats['incorrect_length'] += 1
                    if i <= 10:  # Only show first 10 warnings
                        print(f"  ⚠️  Line {i} ({cols[3]}): Length is {length}, expected {expected_length}")

            except ValueError:
                print(f"  ⚠️  Line {i}: Invalid coordinates")

    print(f"Total entries:          {stats['num_entries']:>8,}")
    print(f"Correct length:         {stats['correct_length']:>8,}")
    print(f"Incorrect length:       {stats['incorrect_length']:>8,}")

    if stats['incorrect_length'] == 0:
        print("\n✓ All intervals have correct length!")
    else:
        print(f"\n⚠️  {stats['incorrect_length']} intervals have incorrect length")

    return stats['incorrect_length'] == 0


def check_sequence_content(fasta_file, num_samples=10):
    """Check nucleotide composition of sample sequences."""
    print(f"\nChecking sequence content (first {num_samples} sequences)...")
    print("-" * 60)

    current_seq = ""
    seq_count = 0

    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_seq and seq_count < num_samples:
                    # Calculate composition
                    seq_upper = current_seq.upper()
                    a_count = seq_upper.count('A')
                    c_count = seq_upper.count('C')
                    g_count = seq_upper.count('G')
                    t_count = seq_upper.count('T')
                    n_count = seq_upper.count('N')
                    total = len(seq_upper)

                    gc_content = (g_count + c_count) / total * 100
                    n_percent = n_count / total * 100

                    print(f"  Sequence {seq_count + 1}:")
                    print(f"    GC content: {gc_content:.2f}%")
                    print(f"    N content:  {n_percent:.2f}%")

                    seq_count += 1

                current_seq = ""
            else:
                current_seq += line

        # Process last sequence
        if current_seq and seq_count < num_samples:
            seq_upper = current_seq.upper()
            gc_content = (seq_upper.count('G') + seq_upper.count('C')) / len(seq_upper) * 100
            n_percent = seq_upper.count('N') / len(seq_upper) * 100
            print(f"  Sequence {seq_count + 1}:")
            print(f"    GC content: {gc_content:.2f}%")
            print(f"    N content:  {n_percent:.2f}%")

    print("\n✓ Sequence content check complete")


def main():
    parser = argparse.ArgumentParser(
        description='Validate TSS sequence extraction results',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument(
        'output_dir',
        help='Directory containing tss_sequences.fa and tss_sequences.bed'
    )
    parser.add_argument(
        '--length',
        type=int,
        default=524288,
        help='Expected sequence length (default: 524288)'
    )
    parser.add_argument(
        '--check-content',
        action='store_true',
        help='Check nucleotide composition of sample sequences'
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    fasta_file = output_dir / 'tss_sequences.fa'
    bed_file = output_dir / 'tss_sequences.bed'

    print("=" * 60)
    print("TSS SEQUENCE VALIDATION")
    print("=" * 60)

    # Validate files
    fasta_valid = validate_fasta(fasta_file, args.length)
    bed_valid = validate_bed(bed_file, args.length)

    if args.check_content:
        check_sequence_content(fasta_file)

    # Summary
    print("\n" + "=" * 60)
    print("VALIDATION SUMMARY")
    print("=" * 60)

    if fasta_valid and bed_valid:
        print("✓ All validation checks passed!")
        print("\nYour TSS sequences are ready for analysis.")
    else:
        print("⚠️  Some validation checks failed.")
        print("\nPlease review the warnings above.")

    print("=" * 60)


if __name__ == '__main__':
    main()
