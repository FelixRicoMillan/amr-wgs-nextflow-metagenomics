// Capa 4: resistoma. Genes de resistencia (AMRFinderPlus) en las lecturas sin humano de cada muestra.
// Con panel de genomas, el ADN que rodea a cada gen en la misma lectura se mapea al panel para decir
// qué especie lo lleva (cuando el flanco alcanza).
process RESISTOMA {
    tag "$sample_id"
    label 'mapeo'
    publishDir "${params.outdir}/microbioma/resistoma", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(sample_type), path(reads), val(amr_fasta), val(amr_catalog), val(panel), val(db_key)

    output:
    path "${sample_id}.resistoma.tsv", emit: genes
    path "${sample_id}.resistoma_lecturas.tsv", emit: reads_table
    path "${sample_id}.resistoma_especies.tsv", optional: true, emit: species

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_resistoma.py"
    def pan = panel ? "--panel '${panel}'" : ''
    // db_key (tamaño y fecha de la base y del panel) solo sirve para que -resume repita si cambian
    """
    # base ${db_key}
    python '${helper}' \\
      --sample '${sample_id}' \\
      --reads '${reads}' \\
      --amr-fasta '${amr_fasta}' \\
      --catalog '${amr_catalog}' ${pan} \\
      --threads ${task.cpus} \\
      --min-identity ${params.amr_min_identity} \\
      --min-aligned ${params.amr_min_aligned} \\
      --min-flank ${params.amr_min_flank} \\
      --presence-min-reads ${params.amr_presence_min_reads} \\
      --min-reads ${params.amr_min_reads}
    """

    stub:
    """
    printf 'sample\\tgene\\n' > ${sample_id}.resistoma.tsv
    printf 'sample\\tread\\n' > ${sample_id}.resistoma_lecturas.tsv
    printf 'especie\\tlecturas\\n' > ${sample_id}.resistoma_especies.tsv
    """
}

process RESISTOMA_SUMMARY {
    publishDir "${params.outdir}/microbioma/resistoma", mode: 'copy', overwrite: true

    input:
    path(tables)

    output:
    path "resistoma_genes.tsv", emit: table

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_target_summary.py"
    """
    python '${helper}' --out resistoma_genes.tsv ${tables}
    """

    stub:
    """
    touch resistoma_genes.tsv
    """
}
