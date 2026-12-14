// Fase 2: genes marcadores de Shigella / E. coli enteroinvasiva (ipaH y plásmido de invasión).
// Es una comprobación aparte del perfil: se ejecuta con cualquier método si hay --marcadores.
process MARKER_CHECK {
    tag "$sample_id"
    label 'mapeo'
    publishDir "${params.outdir}/microbioma/marcadores", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(reads), path(markers)

    output:
    path "${sample_id}.marcadores.tsv", emit: table

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_marker_check.py"
    """
    python '${helper}' \\
      --sample '${sample_id}' \\
      --reads '${reads}' \\
      --markers '${markers}' \\
      --threads ${task.cpus} \\
      --min-identity ${params.marker_min_identity} \\
      --min-block ${params.marker_min_block} \\
      --min-reads ${params.marker_min_reads}
    """

    stub:
    """
    printf 'sample\\tgrupo\\n' > ${sample_id}.marcadores.tsv
    """
}
