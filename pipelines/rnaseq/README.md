# Bulk RNA-seq pipeline

FastQC → fastp → Salmon → MultiQC, written in Nextflow DSL2.

## Input

A CSV samplesheet with paired-end reads:

```
sample,fastq_1,fastq_2
ctrl_1,data/ctrl_1_R1.fastq.gz,data/ctrl_1_R2.fastq.gz
treat_1,data/treat_1_R1.fastq.gz,data/treat_1_R2.fastq.gz
```

## Run

```bash
docker build -t bio_codebase:latest containers/

nextflow run pipelines/rnaseq/main.nf \
    --samplesheet samples.csv \
    --transcriptome gencode.v44.transcripts.fa.gz \
    --outdir results \
    -profile docker
```

Use `--salmon_index` instead of `--transcriptome` if you already built the index. Use `-profile slurm,singularity` on HPC.

## Output

| Folder | What's in it |
|---|---|
| `results/fastqc/` | raw read QC |
| `results/fastp/` | trimming reports |
| `results/salmon/<sample>/quant.sf` | transcript counts |
| `results/multiqc/` | one combined QC report |

Next step: `scripts/deseq2_analysis.R` for differential expression.
