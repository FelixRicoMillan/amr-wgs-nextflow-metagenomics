// Fase 2, segunda pasada: las muestras con muchas lecturas sin alinear al panel se revisan contra la base
// grande ref_prok_rep_genomes (índices de minimap2 por volumen, anexos/construir_refprok.py).
process REFPROK_REVIEW {
    tag "$sample_id"
    label 'refprok'
    publishDir "${params.outdir}/microbioma/revision_base_grande", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(reads), path(panel_todas), val(panel_pct), val(index_dir), val(index_key)

    output:
    path "${sample_id}.refprok_resumen.tsv", emit: resumen
    path "${sample_id}.refprok_especies.tsv", emit: especies
    path "${sample_id}.refprok_ambiguas.tsv", emit: ambiguas

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_refprok_review.py"
    // index_key (tamaño y fecha de taxonomia.tsv) solo sirve para que -resume repita el mapeo si se reconstruyen los índices
    """
    # índices ${index_key}
    python '${helper}' \\
      --sample '${sample_id}' \\
      --reads '${reads}' \\
      --index-dir '${index_dir}' \\
      --panel-todas '${panel_todas}' \\
      --panel-unaligned-pct '${panel_pct}' \\
      --threads ${task.cpus} \\
      --min-aligned-fraction ${params.panel_min_aligned_fraction} \\
      --min-identity ${params.panel_min_identity} \\
      --ambiguity-ratio ${params.panel_ambiguity_ratio} \\
      --min-reads ${params.refprok_min_reads} \\
      --min-ref-len ${params.refprok_min_ref_len}
    """

    stub:
    """
    printf 'sample\\treads_total\\n${sample_id}\\t0\\n' > ${sample_id}.refprok_resumen.tsv
    printf 'sample\\tspecies\\n' > ${sample_id}.refprok_especies.tsv
    printf 'especies\\tlecturas\\n' > ${sample_id}.refprok_ambiguas.tsv
    """
}

process REFPROK_SUMMARY {
    publishDir "${params.outdir}/microbioma/revision_base_grande", mode: 'copy', overwrite: true

    input:
    path(resumenes)
    path(especies)

    output:
    path "revision_base_grande_resumen.tsv", emit: resumen
    path "revision_base_grande_especies.tsv", emit: especies

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_target_summary.py"
    """
    python '${helper}' --out revision_base_grande_resumen.tsv ${resumenes}
    python '${helper}' --out revision_base_grande_especies.tsv ${especies}
    """

    stub:
    """
    touch revision_base_grande_resumen.tsv revision_base_grande_especies.tsv
    """
}
