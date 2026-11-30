# bio_codebase

Reproducible bioinformatics pipelines and analysis scripts for sequencing data — bulk RNA-seq, single-cell RNA-seq, variant calling, and TCR/BCR immune-repertoire analysis.

This repo collects the workflows and helper code I use day to day for genomics and immunogenomics work. The focus is on pipelines that are easy to rerun, easy to read, and give the same result every time.

## What's covered

| Area | Typical steps | Main tools |
|---|---|---|
| Bulk RNA-seq | QC, alignment, quantification, differential expression, pathway analysis | FastQC, STAR, HISAT2, Salmon, DESeq2 |
| Single-cell RNA-seq | QC, normalization, clustering, cell-type annotation, integration | Scanpy, Seurat |
| Immune repertoire (TCR/BCR) | Clonotype calling, diversity, clonal expansion | Python, R |
| Variant analysis (WGS/WES) | Alignment, variant calling, filtering, annotation | GATK, samtools, bcftools |
| Reporting | Summary tables, plots, project reports | pandas, tidyverse |

## Tech stack

- **Languages:** Python, R, Bash, SQL
- **Workflows:** Nextflow, Snakemake
- **Environment:** Docker, Linux, HPC, AWS
- **Libraries:** pandas, NumPy, Biopython, tidyverse

## Repo layout

```
bio_codebase/
├── pipelines/     # Nextflow / Snakemake workflows
├── scripts/       # Python and R analysis scripts
├── notebooks/     # exploratory analysis
├── containers/    # Dockerfiles
├── docs/          # notes and how-tos
└── README.md
```

Folders are added as each workflow is cleaned up and moved in.

## Getting started

```bash
git clone https://github.com/sakamotokenji54-svg/bio_codebase.git
cd bio_codebase
```

Each pipeline folder has its own README with inputs, parameters and how to run it.

## Principles

- Version-controlled and containerized, so reruns match
- Clear QC checkpoints before any downstream analysis
- Documented parameters and filtering decisions
- Uses public or de-identified data only

## Author

**Kenji Sakamoto** — Bioinformatics Scientist, Computational Genomics (Osaka, Japan)
[LinkedIn](https://www.linkedin.com/in/kenji-sakamoto-65a167453)

## License

MIT — see [LICENSE](LICENSE).
