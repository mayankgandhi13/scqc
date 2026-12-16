#!/usr/bin/env nextflow

/*
 * scqc Nextflow pipeline
 *   1. SCQC     - per-cell QC + doublet flagging (Rust binary)
 *   2. PLOT_QC  - QC histograms (plot_qc.py)
 */

process SCQC {
    publishDir params.outdir, mode: 'copy'

    input:
    // scqc reads fixed paths, so stage the 10x folder exactly where it expects it
    path mtx, stageAs: 'data/filtered_gene_bc_matrices/hg19'

    output:
    path 'data/*.tsv', emit: tables
    path 'scqc.log'

    script:
    """
    scqc > scqc.log
    """
}

process PLOT_QC {
    publishDir params.outdir, mode: 'copy'

    input:
    path tables, stageAs: 'data/*'
    path plot_script

    output:
    path 'data/qc_histograms.png'

    script:
    """
    MPLBACKEND=Agg python3 ${plot_script}
    """
}

workflow {
    SCQC(channel.fromPath(params.matrix_dir, type: 'dir', checkIfExists: true))
    PLOT_QC(SCQC.out.tables, file("${projectDir}/plot_qc.py", checkIfExists: true))
}
