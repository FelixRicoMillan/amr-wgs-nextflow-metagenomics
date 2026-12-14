process HOST_DEPLETION {
    tag "$sample_id"
    label 'hospedador'
    // El FASTQ sin humano solo se copia a results/ si --publish_clean_fastq true
    publishDir "${params.outdir}/microbioma/host_depletion", mode: 'copy', overwrite: true,
        saveAs: { fn -> (!params.publish_clean_fastq.toString().toBoolean() && (fn.endsWith('.fastq.gz') || fn.endsWith('.fq.gz'))) ? null : fn }

    input:
    tuple val(sample_id), val(sample_type), path(reads)

    output:
    tuple val(sample_id), val(sample_type), path("${sample_id}.nohuman.fastq.gz"), path("${sample_id}.host_depletion.tsv"), emit: nohuman

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_host_depletion.py"
    def kfilter = params.human_kraken_filter.toString().toBoolean()
    def kargs = kfilter ? "--kraken-filter --kraken-confidence ${params.human_kraken_confidence}" +
        (params.kraken_memory_mapping.toString().toBoolean() ? ' --kraken-memory-mapping' : '') : ''
    // si cambia config/databases.yaml (referencia humana o base de Kraken2), -resume repite la capa 1
    def cfg = file("${projectDir}/config/databases.yaml")
    def cfgkey = cfg.exists() ? "${cfg.size()}-${cfg.lastModified()}" : 'sin-config'
    """
    # segunda criba con Kraken2: ${kfilter} (config/databases.yaml: ${cfgkey})
    python '${helper}' \\
      --sample '${sample_id}' \\
      --reads '${reads}' \\
      --threads ${task.cpus} \\
      --min-aligned-fraction ${params.human_min_aligned_fraction} \\
      ${kargs}
    """

    stub:
    """
    touch ${sample_id}.nohuman.fastq.gz
    printf 'sample\\treads_total\\n${sample_id}\\t0\\n' > ${sample_id}.host_depletion.tsv
    """
}
