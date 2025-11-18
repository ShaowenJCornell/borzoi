# Data Preparation for Gene-Gene Correlation Analysis

This guide explains how to prepare TSS-centered sequences from the mouse mm10 genome for Borzoi gene correlation analysis.

## Overview

The data preparation pipeline extracts 524 kb sequences centered at the Transcription Start Site (TSS) for each gene. All sequences are oriented in the transcription direction (forward strand), with negative strand sequences being reverse complemented.

## Quick Start

### Option 1: Automatic Download (Recommended)

The script will automatically download the mm10 genome and GENCODE annotations:

```bash
cd /home/user/borzoi
python src/scripts/prepare_tss_sequences.py -o ./data/tss_sequences
```

This will:
1. Download mm10 genome from UCSC (~3 GB)
2. Download GENCODE vM25 mouse annotations (~50 MB)
3. Extract 524 kb sequences centered at each gene's TSS
4. Save results to `./data/tss_sequences/`

### Option 2: Use Existing Files

If you already have genome and annotation files:

```bash
python src/scripts/prepare_tss_sequences.py \
    -o ./data/tss_sequences \
    --genome /path/to/mm10.fa \
    --gtf /path/to/gencode.vM25.annotation.gtf.gz
```

## Script Features

### Key Parameters

- `-o, --output-dir`: Output directory (required)
- `--genome`: Path to mm10 genome FASTA (optional, will download if not provided)
- `--gtf`: Path to GTF annotation (optional, will download GENCODE if not provided)
- `--length`: Sequence length to extract (default: 524288 bp = 524 kb)
- `--all-genes`: Include all gene types (default: protein-coding only)
- `--skip-download`: Skip downloads (requires --genome and --gtf)

### Examples

**Extract sequences for all genes (not just protein-coding):**
```bash
python src/scripts/prepare_tss_sequences.py \
    -o ./data/tss_sequences \
    --all-genes
```

**Use custom sequence length (1 Mb):**
```bash
python src/scripts/prepare_tss_sequences.py \
    -o ./data/tss_sequences \
    --length 1048576
```

**Skip downloads and use existing files:**
```bash
python src/scripts/prepare_tss_sequences.py \
    -o ./data/tss_sequences \
    --genome ./data/mm10_genome/mm10.fa \
    --gtf ./data/annotations/gencode.vM25.annotation.gtf.gz \
    --skip-download
```

## Output Files

The script generates two main output files:

### 1. `tss_sequences.fa` - FASTA Format

Contains 524 kb sequences for each gene. Header format:
```
>GENE_ID|GENE_NAME|CHR:START-END|STRAND|TSS:POSITION
```

Example:
```
>ENSMUSG00000000001|Gnai3|chr3:108107280-108631568|+|TSS:108369424
ATCGATCG...
```

### 2. `tss_sequences.bed` - BED Format

Genomic coordinates for each extracted sequence:
```
CHR    START      END        GENE_ID              GENE_NAME    STRAND
chr3   108107279  108631568  ENSMUSG00000000001   Gnai3        +
```

## Important Notes

### Strand Orientation

⚠️ **All sequences are oriented in the transcription direction!**

- **Positive strand genes**: Sequence is extracted as-is from the genome
- **Negative strand genes**: Sequence is **reverse complemented**

This ensures that for all genes, the TSS is at the center and transcription proceeds in the same direction (left to right in the sequence).

### Sequence Structure

For a 524 kb sequence:
- **262 kb upstream** of TSS
- **TSS** at center (position 262,144)
- **262 kb downstream** of TSS

```
|-------- 262 kb --------|TSS|-------- 262 kb --------|
|      Upstream          | . |      Downstream        |
|                   524 kb total                       |
```

### Gene Filtering

By default, only **protein-coding genes** are extracted. This typically includes:
- ~22,000 protein-coding genes from GENCODE vM25
- Excludes lncRNAs, pseudogenes, and other non-coding genes

Use `--all-genes` to include all gene types.

### Boundary Handling

Genes near chromosome ends are **skipped** if the 524 kb window would extend beyond chromosome boundaries. The script reports how many genes were skipped.

## Dependencies

The script requires the following Python packages:
- `pyfaidx` - FASTA file handling
- `pandas` - Data manipulation
- `tqdm` - Progress bars

Install via:
```bash
pip install pyfaidx pandas tqdm
```

These are already included in the Borzoi environment.

## Troubleshooting

### Download Issues

If downloads fail, you can manually download files:

**mm10 Genome:**
```bash
mkdir -p data/mm10_genome
cd data/mm10_genome
wget https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.fa.gz
gunzip mm10.fa.gz
```

**GENCODE Annotations:**
```bash
mkdir -p data/annotations
cd data/annotations
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz
```

Then use the script with `--genome` and `--gtf` options.

### Memory Issues

The script loads the entire genome into memory. If you encounter memory issues:
1. Ensure you have at least 8 GB of available RAM
2. Close other applications
3. Process chromosomes separately (contact maintainer for script modifications)

### File Permissions

If you get permission errors, ensure the output directory is writable:
```bash
chmod 755 ./data/tss_sequences
```

## Data Sources

- **Genome**: UCSC mm10 (GRCm38)
- **Annotations**: GENCODE vM25 (Ensembl-based)
- Alternative: You can use Ensembl or RefSeq annotations instead

## Expected Runtime

On a typical workstation:
- **Genome download**: 10-30 minutes (depends on connection speed)
- **GTF download**: 1-2 minutes
- **Sequence extraction**: 5-10 minutes
- **Total**: ~20-40 minutes for first run

Subsequent runs with existing files: ~5-10 minutes

## Expected Output Size

- **mm10 genome**: ~3 GB
- **GENCODE GTF**: ~50 MB (compressed)
- **Output FASTA**: ~11-13 GB (uncompressed)
- **Output BED**: ~2-3 MB

Ensure you have at least **20 GB** of free disk space.

## Integration with Borzoi

After generating the sequences, you can use them with Borzoi models:

1. **For predictions**: Use the FASTA file as input to Borzoi
2. **For correlation analysis**: The BED file provides gene identifiers and coordinates
3. **For spatial data integration**: Match gene IDs to your spatial transcriptomics data

## Next Steps

After preparing the data:

1. **Quality check**: Verify output files contain expected number of sequences
2. **Run Borzoi predictions**: Use sequences as model input
3. **Correlation analysis**: Compute gene-gene correlations using predictions
4. **Spatial integration**: Map to spatial transcriptomics data

## Support

For issues or questions:
- Check that all dependencies are installed
- Verify input files are not corrupted
- Review error messages for specific issues
- Ensure sufficient disk space and memory

## Citation

If using GENCODE annotations:
- Frankish A, et al. (2021) GENCODE reference annotation for the human and mouse genomes. Nucleic Acids Res. 49(D1):D916-D923.

If using mm10 genome:
- Mouse Genome Sequencing Consortium (2002) Initial sequencing and comparative analysis of the mouse genome. Nature 420:520-562.
