process TAXONOMIC_PROFILE {
    tag "$sample_id"
    label 'taxonomia'
    publishDir "${params.outdir}/microbioma/taxonomia", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(sample_type), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}.taxonomic_profile.tsv"), path("${sample_id}.profile_summary.tsv"), emit: profile
    path "${sample_id}.kraken2.report.txt", optional: true, emit: report

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_taxonomic_profile.py"
    def mmap = params.kraken_memory_mapping.toString().toBoolean() ? '--kraken-memory-mapping' : ''
    def cfg = file("${projectDir}/config/databases.yaml")
    def cfgkey = cfg.exists() ? "${cfg.size()}-${cfg.lastModified()}" : 'sin-config'
    """
    # base de Kraken2/Bracken (config/databases.yaml, ${cfgkey}): si cambia, -resume repite Kraken2
    python '${helper}' \\
      --sample '${sample_id}' \\
      --sample-type '${sample_type}' \\
      --reads '${reads}' \\
      --threads ${task.cpus} \\
      --min-reads ${params.taxonomy_min_reads} \\
      --min-fraction ${params.taxonomy_min_fraction} \\
      ${mmap}
    """

    stub:
    """
    printf 'sample\\tsample_type\\ttaxid\\tspecies\\tkraken_reads\\tkraken_fraction\\tbracken_reads\\tbracken_fraction_classified\\n' > ${sample_id}.taxonomic_profile.tsv
    printf 'sample\\treads_total\\n${sample_id}\\t0\\n' > ${sample_id}.profile_summary.tsv
    """
}

process PROFILE_SUMMARY {
    publishDir "${params.outdir}/microbioma/taxonomia", mode: 'copy', overwrite: true

    input:
    path(profiles)

    output:
    path "perfil_microbioma.tsv", emit: long
    path "perfil_matriz.tsv", emit: matrix

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_profile_summary.py"
    """
    python '${helper}' ${profiles}
    """

    stub:
    """
    touch perfil_microbioma.tsv perfil_matriz.tsv
    """
}
