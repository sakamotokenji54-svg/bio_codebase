#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Bulk RNA-seq: FastQC -> fastp trimming -> Salmon quant -> MultiQC
 *
 * nextflow run pipelines/rnaseq/main.nf \
 *     --samplesheet samples.csv \
 *     --transcriptome gencode.transcripts.fa.gz \
 *     --outdir results -profile docker
 *
 * samplesheet columns: sample,fastq_1,fastq_2
 */

params.samplesheet   = null
params.transcriptome = null
params.salmon_index  = null
params.outdir        = 'results'

if (!params.samplesheet) error "Please give --samplesheet"
if (!params.transcriptome && !params.salmon_index) error "Please give --transcriptome or --salmon_index"

process FASTQC {
    tag "$sample"
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample), path(reads)

    output:
    path "*_fastqc.{zip,html}"

    script:
    """
    fastqc -t ${task.cpus} ${reads}
    """
}

process FASTP {
    tag "$sample"
    publishDir "${params.outdir}/fastp", mode: 'copy', pattern: '*.{json,html}'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}_R{1,2}.trim.fastq.gz"), emit: reads
    path "${sample}.fastp.json", emit: json
    path "${sample}.fastp.html"

    script:
    """
    fastp -w ${task.cpus} \\
        -i ${reads[0]} -I ${reads[1]} \\
        -o ${sample}_R1.trim.fastq.gz -O ${sample}_R2.trim.fastq.gz \\
        --detect_adapter_for_pe \\
        -j ${sample}.fastp.json -h ${sample}.fastp.html
    """
}

process SALMON_INDEX {
    input:
    path transcriptome

    output:
    path 'salmon_index'

    script:
    """
    salmon index -p ${task.cpus} -t ${transcriptome} -i salmon_index
    """
}

process SALMON_QUANT {
    tag "$sample"
    publishDir "${params.outdir}/salmon", mode: 'copy'

    input:
    tuple val(sample), path(reads)
    path index

    output:
    path "${sample}"

    script:
    """
    salmon quant -p ${task.cpus} -i ${index} -l A \\
        -1 ${reads[0]} -2 ${reads[1]} \\
        --validateMappings --gcBias \\
        -o ${sample}
    """
}

process MULTIQC {
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path '*'

    output:
    path 'multiqc_report.html'
    path 'multiqc_data'

    script:
    """
    multiqc .
    """
}

workflow {
    reads = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, [file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)]) }

    index = params.salmon_index
        ? Channel.value(file(params.salmon_index, checkIfExists: true))
        : SALMON_INDEX(file(params.transcriptome, checkIfExists: true))

    FASTQC(reads)
    FASTP(reads)
    SALMON_QUANT(FASTP.out.reads, index)

    MULTIQC(
        FASTQC.out.collect()
            .mix(FASTP.out.json.collect())
            .mix(SALMON_QUANT.out.collect())
            .collect()
    )
}
