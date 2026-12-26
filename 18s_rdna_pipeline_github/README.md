# T2T-CHM13 18S rDNA Ratio Extraction Pipeline

This repository contains Bash scripts to identify 18S rDNA analogue regions on the T2T-CHM13 reference genome and compute normalized 18S rDNA read ratios from whole-genome sequencing (CRAM) cohorts (e.g., 1000 Genomes, HGDP, SGDP, and KPGP).

## Requirements

- `bash`
- `python3`
- `BLAST+` (`makeblastdb`, `blastn`)
- `samtools`
- Standard POSIX utilities (`awk`, `find`, `sort`, `gzip`)

## Reference Data

The human 45S pre-ribosomal RNA (rDNA) reference sequence (`KY962518.1`) can be downloaded directly from NCBI GenBank:

```bash
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=KY962518.1&rettype=fasta&retmode=text" \
    -o KY962518.1.fasta
```

## Usage

First, make the scripts executable:

```bash
chmod +x extract_18s_analogues.sh calculate_18s_ratios.sh
```

### 1. Identify 18S rDNA Analogue Regions (`extract_18s_analogues.sh`)

Builds a local BLAST database from the reference genome, extracts the 18S rDNA subunit (default positions 3,658–5,526, 1-based inclusive) from `KY962518.1`, aligns it with `blastn`, and exports a 0-based sorted BED file.

```bash
./extract_18s_analogues.sh \
    -r /path/to/chm13v2.0.fa.gz \
    -q ./KY962518.1.fasta \
    -o ./results_18s_blast \
    -t 8
```

**Options:**
- `-r, --ref`: Reference genome FASTA (`.fa`, `.fasta`, `.fa.gz`, or `.fasta.gz`) *(required)*
- `-q, --query`: Query reference FASTA (e.g., `KY962518.1.fasta`) *(required)*
- `-o, --outdir`: Output directory (default: `./results_18s_blast`)
- `-s, --start`: 1-based start position (default: `3658`)
- `-e, --end`: 1-based end position (default: `5526`)
- `-n, --name`: Header name for extracted query (default: `18S_KY962518.1`)
- `-t, --threads`: CPU threads for `blastn` (default: `8`)

### 2. Calculate Normalized 18S Read Ratios (`calculate_18s_ratios.sh`)

Batch-processes CRAM files in a directory, counting reads overlapping the target BED regions and normalizing by total autosome-mapped reads (`chr1`–`chr22`).

```bash
./calculate_18s_ratios.sh \
    -i /path/to/cohort/CRAM \
    -b ./results_18s_blast/18s_analogues.bed \
    -o ./results/18S_Ratios.tsv \
    -r /path/to/chm13v2.0.fa \
    -t 8
```

**Options:**
- `-i, --input`: Base directory containing `.cram` files *(required)*
- `-b, --bed`: Target regions BED file *(required)*
- `-o, --output`: Output TSV file path (default: `18S_Ratios.tsv`)
- `-r, --ref`: Reference FASTA (optional; needed only if `samtools` cannot auto-resolve CRAM)
- `-t, --threads`: CPU threads for `samtools` (default: `8`)
- `-d, --depth`: Max subdirectory depth to search for `.cram` files (default: `4`)

## Output Format

`calculate_18s_ratios.sh` outputs a tab-separated file (`.tsv`) with the following columns:

| Column | Description |
| :--- | :--- |
| `SampleID` | Sample identifier parsed from the CRAM filename |
| `Total_18S_Reads` | Read count overlapping the target BED regions |
| `Autosome_Base_Reads` | Total mapped reads across autosomes (`chr1`–`chr22`) |
| `18S_Ratio` | Normalized ratio (`Total_18S_Reads / Autosome_Base_Reads`) |

## License

MIT License
