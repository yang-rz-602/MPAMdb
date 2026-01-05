# Paper Scripts

Author: Runze Yang

This folder contains helper scripts used in the manuscript workflow. Script names and in-file comments are standardized, and machine-specific paths are removed.

## Scripts

- `autometa_pipe_minimap2_qc.sh`: Metagenomics/WGS pipeline (fastp → minimap2 host removal → Kraken2/Bracken → MetaPhlAn) with a live terminal dashboard.
- `download_ncbi_assembly_fasta.sh`: Download a genome FASTA from NCBI by assembly accession (no index building).
- `download_fastq_sra_gsa.py`: Download FASTQ data from NCBI/ENA (SRA/ENA) or CNCB (GSA), with optional `gzip -t` verification.
- `qiime2_asv.py`: Generate taxonomy/tree/ASV exports from existing QIIME 2 DADA2 outputs (`table.qza`, `rep-seqs.qza`).

## Usage

### `autometa_pipe_minimap2_qc.sh`

This script is designed for a Linux environment with the required bioinformatics tools installed.

Required configuration (either environment variables or flags):

- `SSD_BASE_DIR`: temp directory on fast storage
- `HOST_INDEX_COMMON`: minimap2 index (`*.mmi`) for common host removal
- `KRAKEN_DB`: Kraken2 database directory
- `METAPHLAN_DB_DIR`: MetaPhlAn database directory
- `METAPHLAN_INDEX`: MetaPhlAn index name

Example (environment variables):

```bash
export SSD_BASE_DIR="/path/to/ssd_tmp"
export HOST_INDEX_COMMON="/path/to/common_db.mmi"
export KRAKEN_DB="/path/to/kraken_db"
export METAPHLAN_DB_DIR="/path/to/metaphlan_db"
export METAPHLAN_INDEX="mpa_vXXXX_CHOCOPhlAnSGB_YYYY"

bash autometa_pipe_minimap2_qc.sh -i /path/to/input_fastq -o /path/to/output -j 4 -p 16
```

### `download_ncbi_assembly_fasta.sh`

```bash
bash download_ncbi_assembly_fasta.sh -a GCF_009362435.1 -o /path/to/output_dir
```

### `download_fastq_sra_gsa.py`

NCBI/ENA via SRA Toolkit:

```bash
python3 download_fastq_sra_gsa.py -p PRJNAxxxxxx -o . --method sra -t 8
```

NCBI/ENA via Aspera:

```bash
python3 download_fastq_sra_gsa.py -p PRJNAxxxxxx -o . --method aspera --aspera-key /path/to/asperaweb_id_dsa.openssh
```

CNCB (GSA) via Aspera:

```bash
python3 download_fastq_sra_gsa.py -p CRAxxxxxx -o . --gsa-key /path/to/aspera_gsa.openssh
```

Verify existing `.gz` files:

```bash
python3 download_fastq_sra_gsa.py --verify-dir /path/to/dir --delete-bad
```

### `qiime2_asv.py`

```bash
python3 qiime2_asv.py /path/to/qza_dir /path/to/classifier.qza
```

Dry run:

```bash
python3 qiime2_asv.py /path/to/qza_dir /path/to/classifier.qza --dry-run
```

## Publish to GitHub

From this folder:

```bash
git init
git add .
git commit -m "Initial commit"
git branch -M main
git remote add origin https://github.com/<user>/<repo>.git
git push -u origin main
```

