// Fase 2, método minimap2: perfil por mapeo contra un panel de genomas.
process PANEL_PROFILE {
    tag "$sample_id"
    label 'panel'
    publishDir "${params.outdir}/microbioma/perfil_mapeo", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(sample_type), path(reads), val(panel), val(panel_index), val(panel_key)

    output:
    path "${sample_id}.panel_profile.tsv", emit: profile
    path "${sample_id}.panel_summary.tsv", emit: summary
    path "${sample_id}.panel_ambiguas.tsv", emit: ambiguas
    path "${sample_id}.panel_todas.tsv", emit: todas

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_panel_profile.py"
    def idx = panel_index ? "--index '${panel_index}'" : ''
    // panel_key (tamaño y fecha del panel) solo sirve para que -resume repita el mapeo si el panel cambia
    """
    # panel ${panel_key}
    # nf_panel_profile.py v3 (guarda TODOS los conjuntos de empate): este comentario fuerza a repetir el mapeo en -resume
    python '${helper}' \\
      --sample '${sample_id}' \\
      --sample-type '${sample_type}' \\
      --reads '${reads}' \\
      --panel '${panel}' ${idx} \\
      --threads ${task.cpus} \\
      --min-aligned-fraction ${params.panel_min_aligned_fraction} \\
      --min-identity ${params.panel_min_identity} \\
      --ambiguity-ratio ${params.panel_ambiguity_ratio} \\
      --min-reads ${params.panel_min_reads} \\
      --min-depth ${params.target_min_depth} \\
      --min-breadth ${params.target_min_breadth}
    """

    stub:
    """
    printf 'sample\\tspecies\\n' > ${sample_id}.panel_profile.tsv
    printf 'sample\\treads_total\\n${sample_id}\\t0\\n' > ${sample_id}.panel_summary.tsv
    printf 'especies\\tlecturas\\n' > ${sample_id}.panel_ambiguas.tsv
    printf 'sample\\tspecies\\treads\\n' > ${sample_id}.panel_todas.tsv
    """
}

process PANEL_SUMMARY {
    publishDir "${params.outdir}/microbioma/perfil_mapeo", mode: 'copy', overwrite: true

    input:
    path(profiles)

    output:
    path "perfil_panel.tsv", emit: table

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_target_summary.py"
    """
    python '${helper}' --out perfil_panel.tsv ${profiles}
    """

    stub:
    """
    touch perfil_panel.tsv
    """
}
