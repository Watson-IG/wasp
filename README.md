# WASP: Immune Receptor Genomics Pipeline

![f706849b-0f9b-47fe-b0da-a0d612153eaa-1](https://github.com/user-attachments/assets/1813908b-760e-432c-b6e6-c0e9bd26cd2a)

## Overview

WASP is a containerized pipeline designed to process, assemble, and annotate PacBio HiFi reads for immune receptor loci (IG/TR). It performs read mapping, assembly (via `hifiasm`), and highly specific allele annotation.

## Prerequisites

1. **Allele Directory** (`allele_dir`):  
   - A directory containing reference FASTA files of V/D/J alleles, required for annotating the closest allele matches.  
   - A curated reference set can be found in this [GitHub Repository](https://github.com/Watson-IG/immune_receptor_genomics/tree/main).

2. **Container**:  
   - A WASP Singularity container image (SIF) is required to run the pipeline. 

## Usage

The primary execution script is `wasp.sh`. You run it through Singularity:

```bash
singularity exec --bind /home:/home ${container_path} /opt/wasp/scripts/wasp.sh -f ${CONFIG_FILE} -s ${sample} -r ${ccs} [options]
```

### Required Arguments
- `-f, --config` : Path to the configuration file.
- `-s, --sample` : Name of the sample.
- `-r, --reads`  : Path to the HiFi reads (PacBio BAM, FASTQ, or FASTA).

### Analysis Modes (`-m, --mode`)
The pipeline supports three annotation modes (default is `combined`):
- **`ref` (Reference-guided)**: Maps the assembled contigs against known allele references to annotate genes and alleles.
- **`denovo` (De novo)**: Uses `digger` to perform *de novo* motif-based annotation directly on the assembled contigs, which is useful for discovering novel alleles or structural variations.
- **`combined`**: Runs both `ref` and `denovo` modes. The results are merged into a unified allele table, keeping reference annotations when overlapping with digger annotations.

### Bypassing Assembly with Pre-binned Contigs
If you already have assembled contigs and want to skip the built-in `hifiasm` assembly step, you can pass them directly to the pipeline using the `--locus_fasta` flag.
- **Format**: `LOCUS=FILE`
- **Example**: `--locus_fasta IGH=/path/to/igh.fasta --locus_fasta IGK=/path/to/igk.fasta`

*Note: Supplying pre-binned contigs will automatically force the pipeline into `denovo` mode, as it skips the standard assembly and reference-mapping steps, running `digger` directly on your supplied FASTA files.*

### Additional Options
- `--species` : Species name (default: `Homo_sapiens`).
- `--motif_dir` : Optional path to a custom digger motif directory (useful for unsupported species).
- `--cut [int]` : Optional. Trims contigs down to just the IG/TR loci regions using a reference-independent BLAST search against the allele database. You must specify a buffer distance in bp to keep around the locus (e.g., `--cut 20000`). If a contig spans multiple loci, it will be accurately split into locus-specific sub-contigs.

## Output

1. **Intermediary Files**:  
   Stored in `${PWD}/run_wasp/${sample}` and include raw outputs from tools like `hifiasm` and `digger`.

2. **Final Results**:  
   The final results are stored in `${PWD}/results/${sample}`. Key directories include:
   - `alignments/`: Sorted BAM files and indices.
   - `alleles/`: Annotated allele tables (e.g., `_combined_annotated-alleles.csv`) with read support.
   - `reads/`: Filtered contigs and CCS reads.
   - `stats/`: Assembly statistics and depth information.
   - `variants/`: Annotated VCF files.

## Read support metrics

   - Total_Positions – number of reference positions examined
   - Total_Reads_by_Positions – sum of per-position coverage
   - Average_Coverage – mean coverage across the region
   - Mismatched_Positions – count of positions with >20% mismatches
   - Matched_Positions – count of positions with >80% matches
   - Position_Mismatches – colon separated mismatches at each position
   - Position_Matches – colon separated matches at each position
   - Percent_Accuracy – (Matched_Positions / Total_Positions) * 100
   - Positions_With_At_Least_10x_Coverage – number of positions with coverage ≥10
   - Fully_Spanning_Reads – reads that span the entire region
   - Fully_Spanning_Reads_100%_Match – fully spanning reads with a perfect match

## Watson Lab Human Reference

If you need a reliable human reference FASTA for downstream analysis or mapping outside of the core WASP allele annotation:
- [Watson Lab Human Reference FASTA](http://immunogenomics.louisville.edu/immune_receptor_genomics/current/reference.fasta)

