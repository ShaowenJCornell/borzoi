#!/usr/bin/env python
# Copyright 2024
# Data preparation script for extracting TSS-centered sequences from mm10 genome

"""
prepare_tss_sequences.py

Download mm10 genome and extract 524kb sequences centered at gene TSS.
All sequences are oriented in the transcription direction (+ strand).
"""

import argparse
import gzip
import os
import sys
import urllib.request
from pathlib import Path

import pyfaidx
import pandas as pd
from tqdm import tqdm

# Add the parent directory to path for pygene import
script_dir = Path(__file__).parent
sys.path.append(str(script_dir))
from pygene import GTF

################################################################################
# Constants
################################################################################

# UCSC mm10 genome URLs (chromosome by chromosome)
MM10_CHROMOSOMES = [f'chr{i}' for i in range(1, 20)] + ['chrX', 'chrY', 'chrM']
MM10_GENOME_BASE_URL = 'https://hgdownload.soe.ucsc.edu/goldenPath/mm10/chromosomes/'

# GENCODE mouse annotation
GENCODE_GTF_URL = 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz'

# Sequence parameters
SEQUENCE_LENGTH = 524288  # 524 kb in bp


################################################################################
# Helper functions
################################################################################

def reverse_complement(seq):
    """Return reverse complement of DNA sequence."""
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N',
                  'a': 't', 'c': 'g', 'g': 'c', 't': 'a', 'n': 'n'}
    return ''.join(complement.get(base, 'N') for base in reversed(seq))


def download_file(url, output_path, desc=None):
    """Download a file with progress bar."""
    print(f"Downloading {desc or url}...")

    if os.path.exists(output_path):
        print(f"  File already exists: {output_path}")
        return output_path

    try:
        urllib.request.urlretrieve(url, output_path)
        print(f"  Saved to: {output_path}")
        return output_path
    except Exception as e:
        print(f"  Error downloading {url}: {e}")
        return None


def download_mm10_genome(output_dir):
    """Download mm10 genome from UCSC."""
    genome_dir = Path(output_dir) / 'mm10_genome'
    genome_dir.mkdir(parents=True, exist_ok=True)

    # Download individual chromosomes
    chr_files = []
    for chrom in tqdm(MM10_CHROMOSOMES, desc="Downloading mm10 chromosomes"):
        chr_file = genome_dir / f'{chrom}.fa.gz'
        chr_url = f'{MM10_GENOME_BASE_URL}{chrom}.fa.gz'

        if chr_file.exists():
            print(f"  {chrom} already downloaded")
            chr_files.append(str(chr_file))
            continue

        result = download_file(chr_url, str(chr_file), desc=chrom)
        if result:
            chr_files.append(result)

    # Combine into single FASTA
    combined_fa = genome_dir / 'mm10.fa'
    if not combined_fa.exists():
        print("\nCombining chromosomes into single FASTA...")
        with open(combined_fa, 'w') as outf:
            for chr_file in tqdm(chr_files, desc="Combining"):
                with gzip.open(chr_file, 'rt') as inf:
                    outf.write(inf.read())
        print(f"Combined genome saved to: {combined_fa}")
    else:
        print(f"Combined genome already exists: {combined_fa}")

    # Create FASTA index
    print("Creating FASTA index...")
    fasta = pyfaidx.Fasta(str(combined_fa))
    print(f"FASTA index created: {combined_fa}.fai")

    return str(combined_fa)


def download_gtf(output_dir, gtf_url=GENCODE_GTF_URL):
    """Download GTF annotation file."""
    gtf_dir = Path(output_dir) / 'annotations'
    gtf_dir.mkdir(parents=True, exist_ok=True)

    gtf_file = gtf_dir / 'gencode.vM25.annotation.gtf.gz'
    download_file(gtf_url, str(gtf_file), desc="GENCODE GTF")

    return str(gtf_file)


def extract_tss_sequences(genome_fa, gtf_file, output_fasta, output_bed,
                          seq_length=SEQUENCE_LENGTH, protein_coding_only=True):
    """
    Extract sequences centered at TSS for each gene.

    Args:
        genome_fa: Path to genome FASTA file
        gtf_file: Path to GTF annotation file
        output_fasta: Output FASTA file path
        output_bed: Output BED file path
        seq_length: Length of sequence to extract (default: 524288 bp)
        protein_coding_only: Only extract protein-coding genes (default: True)
    """
    print("\n" + "="*80)
    print("EXTRACTING TSS-CENTERED SEQUENCES")
    print("="*80)

    # Load genome
    print(f"Loading genome: {genome_fa}")
    genome = pyfaidx.Fasta(genome_fa)

    # Parse GTF
    print(f"Parsing GTF: {gtf_file}")
    gtf = GTF(gtf_file)

    # Prepare output files
    fasta_out = open(output_fasta, 'w')
    bed_out = open(output_bed, 'w')

    # Track statistics
    stats = {
        'total_genes': 0,
        'extracted': 0,
        'skipped_boundaries': 0,
        'skipped_type': 0,
        'skipped_no_transcripts': 0
    }

    half_length = seq_length // 2

    print(f"\nExtracting {seq_length:,} bp sequences centered at TSS...")
    print(f"  Flanking: {half_length:,} bp upstream and downstream")
    print(f"  Protein coding only: {protein_coding_only}\n")

    # Process each gene
    for gene_id, gene in tqdm(gtf.genes.items(), desc="Processing genes"):
        stats['total_genes'] += 1

        # Skip if no transcripts
        if not gene.transcripts:
            stats['skipped_no_transcripts'] += 1
            continue

        # Get a representative transcript (use the first one)
        tx_id = list(gene.transcripts.keys())[0]
        tx = gene.transcripts[tx_id]

        # Filter by gene type if requested
        if protein_coding_only:
            gene_type = tx.kv.get('gene_type', tx.kv.get('gene_biotype', ''))
            if gene_type != 'protein_coding':
                stats['skipped_type'] += 1
                continue

        # Get TSS position
        tss_pos = tx.tss()
        chrom = tx.chrom
        strand = tx.strand
        gene_name = tx.kv.get('gene_name', gene_id)

        # Calculate extraction boundaries
        start = tss_pos - half_length
        end = tss_pos + half_length

        # Check chromosome boundaries
        if chrom not in genome:
            stats['skipped_boundaries'] += 1
            continue

        chr_len = len(genome[chrom])
        if start < 0 or end > chr_len:
            stats['skipped_boundaries'] += 1
            continue

        # Extract sequence (0-based for pyfaidx)
        seq = genome[chrom][start-1:end-1].seq.upper()

        # Reverse complement if on negative strand
        # This makes all sequences oriented in transcription direction
        if strand == '-':
            seq = reverse_complement(seq)

        # Write FASTA
        header = f">{gene_id}|{gene_name}|{chrom}:{start}-{end}|{strand}|TSS:{tss_pos}"
        fasta_out.write(f"{header}\n")

        # Write sequence in 80 character lines
        for i in range(0, len(seq), 80):
            fasta_out.write(f"{seq[i:i+80]}\n")

        # Write BED (0-based start, 1-based end)
        bed_line = f"{chrom}\t{start-1}\t{end}\t{gene_id}\t{gene_name}\t{strand}\n"
        bed_out.write(bed_line)

        stats['extracted'] += 1

    fasta_out.close()
    bed_out.close()

    # Print statistics
    print("\n" + "="*80)
    print("EXTRACTION COMPLETE")
    print("="*80)
    print(f"Total genes in GTF:            {stats['total_genes']:>8,}")
    print(f"Successfully extracted:        {stats['extracted']:>8,}")
    print(f"Skipped (no transcripts):      {stats['skipped_no_transcripts']:>8,}")
    print(f"Skipped (non protein-coding):  {stats['skipped_type']:>8,}")
    print(f"Skipped (boundary issues):     {stats['skipped_boundaries']:>8,}")
    print("="*80)
    print(f"\nOutput files:")
    print(f"  FASTA: {output_fasta}")
    print(f"  BED:   {output_bed}")
    print("\nNote: All sequences are oriented in the transcription direction.")
    print("      Negative strand sequences have been reverse complemented.")


################################################################################
# Main
################################################################################

def main():
    parser = argparse.ArgumentParser(
        description='Prepare TSS-centered sequences from mm10 genome for gene correlation analysis',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Download genome and GTF, then extract sequences
  python prepare_tss_sequences.py -o ./data/tss_sequences

  # Use existing genome and GTF files
  python prepare_tss_sequences.py -o ./data/tss_sequences \\
      --genome /path/to/mm10.fa \\
      --gtf /path/to/gencode.gtf.gz

  # Include all genes (not just protein-coding)
  python prepare_tss_sequences.py -o ./data/tss_sequences --all-genes

  # Custom sequence length
  python prepare_tss_sequences.py -o ./data/tss_sequences --length 1048576
""")

    parser.add_argument(
        '-o', '--output-dir',
        required=True,
        help='Output directory for all files'
    )
    parser.add_argument(
        '--genome',
        default=None,
        help='Path to mm10 genome FASTA (will download if not provided)'
    )
    parser.add_argument(
        '--gtf',
        default=None,
        help='Path to GTF annotation file (will download GENCODE if not provided)'
    )
    parser.add_argument(
        '--length',
        type=int,
        default=SEQUENCE_LENGTH,
        help=f'Length of sequence to extract around TSS (default: {SEQUENCE_LENGTH:,} bp = 524 kb)'
    )
    parser.add_argument(
        '--all-genes',
        action='store_true',
        help='Include all genes (default: protein-coding only)'
    )
    parser.add_argument(
        '--skip-download',
        action='store_true',
        help='Skip download steps (genome and GTF must be provided)'
    )

    args = parser.parse_args()

    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print("="*80)
    print("TSS SEQUENCE PREPARATION FOR MM10 GENOME")
    print("="*80)
    print(f"Output directory: {output_dir}")
    print(f"Sequence length: {args.length:,} bp ({args.length/1000:.1f} kb)")
    print(f"Gene filter: {'All genes' if args.all_genes else 'Protein-coding only'}")
    print("="*80 + "\n")

    # Get or download genome
    if args.genome:
        genome_fa = args.genome
        print(f"Using provided genome: {genome_fa}")
        if not os.path.exists(genome_fa):
            print(f"ERROR: Genome file not found: {genome_fa}")
            sys.exit(1)
    elif args.skip_download:
        print("ERROR: --skip-download requires --genome to be specified")
        sys.exit(1)
    else:
        genome_fa = download_mm10_genome(output_dir)

    # Get or download GTF
    if args.gtf:
        gtf_file = args.gtf
        print(f"\nUsing provided GTF: {gtf_file}")
        if not os.path.exists(gtf_file):
            print(f"ERROR: GTF file not found: {gtf_file}")
            sys.exit(1)
    elif args.skip_download:
        print("ERROR: --skip-download requires --gtf to be specified")
        sys.exit(1)
    else:
        gtf_file = download_gtf(output_dir)

    # Define output files
    output_fasta = output_dir / 'tss_sequences.fa'
    output_bed = output_dir / 'tss_sequences.bed'

    # Extract sequences
    extract_tss_sequences(
        genome_fa=genome_fa,
        gtf_file=gtf_file,
        output_fasta=str(output_fasta),
        output_bed=str(output_bed),
        seq_length=args.length,
        protein_coding_only=not args.all_genes
    )

    print("\n✓ Data preparation complete!")
    print(f"\nNext steps:")
    print(f"  1. Use the FASTA file for sequence analysis: {output_fasta}")
    print(f"  2. Use the BED file for genomic coordinates: {output_bed}")
    print(f"  3. All sequences are oriented in transcription direction (+ strand)")


if __name__ == '__main__':
    main()
