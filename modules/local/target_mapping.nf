// Fase 3: cobertura de las especies pedidas, por mapeo contra su referencia.
process TARGET_MAPPING {
    tag "${sample_id}:${species}"
    label 'mapeo'
    // Solo la tabla va a results/; las lecturas mapeadas se quedan en work/ para la comparación de cepas.
    publishDir "${params.outdir}/microbioma/especies_objetivo", mode: 'copy', overwrite: true,
        saveAs: { fn -> fn.endsWith('.cobertura.tsv') ? fn : null }

    input:
    tuple val(sample_id), val(sample_type), path(reads), val(species), path(reference)

    output:
    tuple val(sample_id), val(species), path("*.cobertura.tsv"), path("*.mapped.fastq.gz"), emit: mapped
    path "*.cobertura.tsv", emit: coverage

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_target_mapping.py"
    """
    python '${helper}' \\
      --sample '${sample_id}' \\
      --sample-type '${sample_type}' \\
      --species '${species}' \\
      --reference '${reference}' \\
      --reads '${reads}' \\
      --threads ${task.cpus} \\
      --min-mapq ${params.target_min_mapq} \\
      --min-aligned-fraction ${params.target_min_aligned_fraction} \\
      --min-identity ${params.target_min_identity} \\
      --min-depth ${params.target_min_depth} \\
      --min-breadth ${params.target_min_breadth}
    """

    stub:
    """
    printf 'sample\\tspecies\\tstatus\\n${sample_id}\\t${species}\\tsin_lecturas\\n' > ${sample_id}.stub.cobertura.tsv
    touch ${sample_id}.stub.mapped.fastq.gz
    """
}

process TARGET_SUMMARY {
    publishDir "${params.outdir}/microbioma/especies_objetivo", mode: 'copy', overwrite: true

    input:
    path(tables)

    output:
    path "cobertura_especies.tsv", emit: table

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_target_summary.py"
    """
    python '${helper}' ${tables}
    """

    stub:
    """
    touch cobertura_especies.tsv
    """
}
