#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// Transcript quantification of paired-end reads with salmon

process SALMON_QUANT {
    tag "$sample"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(sample), path(reads)
    path index

    output:
    path "${sample}"

    script:
    """
    salmon quant -i ${index} -l A -p ${task.cpus} --gcBias \\
        -1 ${reads[0]} -2 ${reads[1]} --validateMappings \\
        --numGibbsSamples 20 --thinningFactor 100 \\
        -o ${sample}
    """

    stub:
    """
    mkdir ${sample}
    touch ${sample}/quant.sf
    """
}

workflow {
    // Pairs <sample>.1.fastq.gz with <sample>.2.fastq.gz
    reads_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)
    index_ch = file(params.index, checkIfExists: true)

    SALMON_QUANT(reads_ch, index_ch)
}
