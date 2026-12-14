// Capa 5: mutaciones puntuales de resistencia (cambios de aminoácido, p. ej. gyrA S83L) en las lecturas sin humano.
// Solo se miran las especies que la capa 4 da por presentes en la muestra (resistoma_especies.tsv).
process MUTACIONES {
    tag "$sample_id"
    label 'mapeo'
    publishDir "${params.outdir}/microbioma/mutaciones", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(reads), path(species), val(mut_genes), val(mut_table), val(db_key)

    output:
    path "${sample_id}.mutaciones.tsv", emit: table

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_mutaciones.py"
    // db_key (tamaño y fecha de la base de mutaciones) solo sirve para que -resume repita si cambia
    """
    # base ${db_key}
    python '${helper}' \\
      --sample '${sample_id}' \\
      --reads '${reads}' \\
      --genes '${mut_genes}' \\
      --table '${mut_table}' \\
      --species '${species}' \\
      --threads ${task.cpus} \\
      --min-identity ${params.mut_min_identity} \\
      --min-reads ${params.mut_min_reads} \\
      --min-alt ${params.mut_min_alt} \\
      --min-frac ${params.mut_min_frac}
    """

    stub:
    """
    printf 'sample\\tmutation\\n' > ${sample_id}.mutaciones.tsv
    """
}

process MUTACIONES_SUMMARY {
    publishDir "${params.outdir}/microbioma/mutaciones", mode: 'copy', overwrite: true

    input:
    path(tables)

    output:
    path "mutaciones.tsv", emit: table

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_target_summary.py"
    """
    python '${helper}' --out mutaciones.tsv ${tables}
    """

    stub:
    """
    touch mutaciones.tsv
    """
}
