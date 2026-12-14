// Capa 2, método BLASTn: tercer perfil, siempre junto a Kraken2 y minimap2 en --perfil_metodo tres.
// Los filtros son los del paper (identidad, cobertura de la lectura y longitud). La especie sale del título del hit.

process BLAST_PROFILE {
    tag "${sid}"
    label 'blast'
    publishDir "${params.outdir}/microbioma/perfil_blast", mode: 'copy'

    input:
    // db_key no se usa en el script: sirve para que la caché se invalide si cambia la base de datos
    tuple val(sid), val(stype), path(fq), val(db), val(db_key)

    output:
    tuple val(sid), path("${sid}.blast_summary.tsv"), emit: summary
    path "${sid}.blast_profile.tsv", emit: profile
    path "${sid}.blast_ambiguas.tsv", emit: ambiguas
    path "${sid}.blast_todas.tsv", emit: todas

    script:
    """
    # blast_profile.py v3 (guarda TODOS los conjuntos de empate; lee cabeceras Genero_especie|GCF|NC): este comentario fuerza a repetir BLASTn en -resume
    blast_profile.py \\
        --sample '${sid}' --reads '${fq}' --db '${db}' --threads ${task.cpus} \\
        --max-reads ${params.blast_max_reads} \\
        --min-identity ${params.blast_min_identity} \\
        --min-coverage ${params.blast_min_coverage} \\
        --min-length ${params.blast_min_length} \\
        --word-size ${params.blast_word_size} \\
        --evalue ${params.blast_evalue} \\
        --max-target-seqs ${params.blast_max_target_seqs} \\
        --ambiguity-ratio ${params.blast_ambiguity_ratio} \\
        --min-reads ${params.blast_min_reads}
    """
}

// Tabla única con todas las muestras (las tablas por muestra ya se publican arriba)
process BLAST_SUMMARY {
    publishDir "${params.outdir}/microbioma/perfil_blast", mode: 'copy'

    input:
    path summaries

    output:
    path 'perfil_blast_resumen.tsv'

    script:
    """
    set -euo pipefail
    first=\$(ls *.blast_summary.tsv | head -n 1)
    head -n 1 "\$first" > perfil_blast_resumen.tsv
    for f in *.blast_summary.tsv; do tail -n +2 "\$f" >> perfil_blast_resumen.tsv; done
    """
}
