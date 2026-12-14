// Pipeline de muestras de microbioma (esputo, orina...).
// Se construye por fases; cada fase se prueba antes de añadir la siguiente.
//   Fase 1: quitar lecturas humanas y medir cuántas quedan.
//   Fase 2: perfil de lo que hay, con --perfil_metodo kraken | minimap2 | ambos | tres (el blanco es una muestra más).
//           tres = Kraken2 + minimap2 + BLASTn (se comparan en el informe).
//           kraken = Kraken2/Bracken; minimap2 = mapeo contra un panel de genomas (--panel).
//           Con minimap2 y --refprok_umbral_pct > 0, las muestras con más de ese % de lecturas sin alinear al panel
//           se revisan además contra la base grande ref_prok_rep_genomes (--refprok_index_dir; segunda pasada).
//   Fase 3: especies pedidas: cobertura por mapeo contra su referencia (comparable / no comparable).
//   Fase 4: resistoma: genes de resistencia (AMRFinderPlus) por muestra y, por el flanco de cada lectura, especie.
include { HOST_DEPLETION } from '../modules/local/host_depletion'
include { TAXONOMIC_PROFILE; PROFILE_SUMMARY } from '../modules/local/taxonomic_profile'
include { PANEL_PROFILE; PANEL_SUMMARY } from '../modules/local/panel_profile'
include { BLAST_PROFILE; BLAST_SUMMARY } from '../modules/local/blast_profile'
include { REFPROK_REVIEW; REFPROK_SUMMARY } from '../modules/local/refprok_review'
include { MARKER_CHECK } from '../modules/local/marker_check'
include { TARGET_MAPPING; TARGET_SUMMARY } from '../modules/local/target_mapping'
include { RESISTOMA; RESISTOMA_SUMMARY } from '../modules/local/resistoma'
include { MUTACIONES; MUTACIONES_SUMMARY } from '../modules/local/mutaciones'

workflow MICROBIOMA {
    main:
    if (!params.samplesheet) {
        error 'MICROBIOMA: indica --samplesheet (columnas: sample, fastq, sample_type).'
    }
    def allowed = ['esputo', 'orina', 'blanco', 'control_positivo', 'otro']
    def samples = channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            assert row.sample && row.fastq : 'Faltan columnas sample o fastq'
            def stype = (row.sample_type ?: 'otro').toString().trim().toLowerCase()
            assert stype in allowed : "sample_type '${stype}' no válido; usa uno de: ${allowed.join(', ')}"
            def fq = file(row.fastq.toString().trim())
            assert fq.exists() : "No existe el archivo: ${fq}"
            tuple(row.sample.toString(), stype, fq)
        }

    // Capas: 1 = quitar humano, 2 = perfil taxonómico, 3 = especies pedidas, 4 = resistoma, 5 = mutaciones puntuales. --hasta N ejecuta las capas 1..N.
    def hasta = params.hasta.toString().toInteger()
    if (hasta < 1 || hasta > 5) {
        error "MICROBIOMA: --hasta debe ser 1, 2, 3, 4 o 5 (recibido: ${params.hasta})."
    }

    HOST_DEPLETION(samples)

    if (hasta >= 2) {
        def metodo = params.perfil_metodo.toString()
        if (!(metodo in ['kraken', 'minimap2', 'ambos', 'tres'])) {
            error "MICROBIOMA: --perfil_metodo debe ser kraken, minimap2, ambos o tres (recibido: ${metodo})."
        }
        def clean = HOST_DEPLETION.out.nohuman
            .map { sid, stype, fq, _tsv -> tuple(sid, stype, fq) }
        if (metodo in ['kraken', 'ambos', 'tres']) {
            TAXONOMIC_PROFILE(clean)
            PROFILE_SUMMARY(TAXONOMIC_PROFILE.out.profile.map { _sid, prof, _sum -> prof }.collect())
        }
        if (metodo in ['minimap2', 'ambos', 'tres']) {
            if (!params.panel) {
                error 'MICROBIOMA: el método minimap2 necesita --panel (FASTA del panel de genomas).'
            }
            def panel_file = file(params.panel.toString(), checkIfExists: true)
            def panel = panel_file.toString()
            def panel_key = "${panel_file.size()}-${panel_file.lastModified()}".toString()
            def panel_index = params.panel_index ? params.panel_index.toString() : ''
            PANEL_PROFILE(clean.map { sid, stype, fq -> tuple(sid, stype, fq, panel, panel_index, panel_key) })
            PANEL_SUMMARY(PANEL_PROFILE.out.profile.collect())
            // Segunda pasada: muestras con muchas lecturas sin alinear al panel -> base grande (índices por volumen)
            def refprok_umbral = params.refprok_umbral_pct ? params.refprok_umbral_pct.toString().toDouble() : 0.0
            if (refprok_umbral > 0) {
                if (!params.refprok_index_dir) {
                    error 'MICROBIOMA: --refprok_umbral_pct necesita --refprok_index_dir (carpeta de anexos/construir_refprok.py).'
                }
                def rp_dir = file(params.refprok_index_dir.toString(), checkIfExists: true)
                def rp_tax = file("${rp_dir}/taxonomia.tsv", checkIfExists: true)
                def rp_key = "${rp_tax.size()}-${rp_tax.lastModified()}".toString()
                def flagged = PANEL_PROFILE.out.summary
                    .map { f ->
                        def lines = f.readLines()
                        def h = lines[0].split('\t') as List
                        def r = lines[1].split('\t') as List
                        tuple(r[h.indexOf('sample')], r[h.indexOf('reads_total')].toLong(), r[h.indexOf('reads_unaligned')].toLong())
                    }
                    .filter { _sid, total, unal -> total > 0 && 100.0 * unal / total > refprok_umbral }
                    .map { sid, total, unal -> tuple(sid, (Math.round(10000.0 * unal / total) / 100.0).toString()) }
                def panel_todas = PANEL_PROFILE.out.todas.map { f -> tuple(f.name.replace('.panel_todas.tsv', ''), f) }
                def rp_in = flagged
                    .join(clean.map { sid, _stype, fq -> tuple(sid, fq) })
                    .join(panel_todas)
                REFPROK_REVIEW(rp_in.map { sid, pct, fq, todas -> tuple(sid, fq, todas, pct, rp_dir.toString(), rp_key) })
                REFPROK_SUMMARY(REFPROK_REVIEW.out.resumen.collect(), REFPROK_REVIEW.out.especies.collect())
            }
        }
        // BLASTn: tercer método, siempre junto a Kraken2 y minimap2 (--perfil_metodo tres)
        if (metodo == 'tres') {
            if (!params.blast_db) {
                error 'MICROBIOMA: el método tres necesita --blast_db (prefijo de la base de BLAST; anexos/construir_blast_db.py).'
            }
            def blast_db = params.blast_db.toString()
            def blast_ref = file("${blast_db}.nin").exists() ? file("${blast_db}.nin") : file("${blast_db}.nal")
            if (!blast_ref.exists()) {
                error "MICROBIOMA: no encuentro la base de BLAST ${blast_db} (.nin/.nal). Constrúyela con anexos/construir_blast_db.py."
            }
            // la clave invalida la caché si se reconstruye la base
            def blast_key = "${blast_ref.size()}-${blast_ref.lastModified()}".toString()
            BLAST_PROFILE(clean.map { sid, stype, fq -> tuple(sid, stype, fq, blast_db, blast_key) })
            BLAST_SUMMARY(BLAST_PROFILE.out.summary.map { _sid, f -> f }.collect())
        }
        // Marcadores de Shigella/EIEC (ipaH...): opcional, independiente del método del perfil
        if (params.marcadores) {
            def marker_file = file(params.marcadores.toString(), checkIfExists: true)
            MARKER_CHECK(clean.map { sid, _stype, fq -> tuple(sid, fq, marker_file) })
        }
    }

    if (hasta >= 3) {
        if (!params.targets) {
            error 'MICROBIOMA: la capa 3 necesita --targets (TSV con columnas: especie, referencia).'
        }
        def targets = channel.fromPath(params.targets, checkIfExists: true)
            .splitCsv(header: true, sep: '\t')
            .map { row ->
                assert row.especie && row.referencia : 'targets.tsv necesita las columnas especie y referencia'
                def ref = file(row.referencia.toString().trim())
                assert ref.exists() : "No existe la referencia: ${ref}"
                tuple(row.especie.toString().trim(), ref)
            }
        def clean3 = HOST_DEPLETION.out.nohuman
            .map { sid, stype, fq, _tsv -> tuple(sid, stype, fq) }
        TARGET_MAPPING(clean3.combine(targets))
        TARGET_SUMMARY(TARGET_MAPPING.out.coverage.collect())
    }

    if (hasta >= 4) {
        if (!params.amr_fasta || !params.amr_catalog) {
            error 'MICROBIOMA: la capa 4 necesita --amr_fasta (AMR_CDS.fa) y --amr_catalog (fam.tsv) de AMRFinderPlus.'
        }
        def amr_fa = file(params.amr_fasta.toString(), checkIfExists: true)
        def amr_cat = file(params.amr_catalog.toString(), checkIfExists: true)
        // Atribución de especie por el flanco (opcional): índice o FASTA del panel de genomas
        def flank_panel = params.panel_index ? file(params.panel_index.toString(), checkIfExists: true)
            : (params.panel ? file(params.panel.toString(), checkIfExists: true) : null)
        def db_key = "${amr_fa.size()}-${amr_fa.lastModified()}-${amr_cat.lastModified()}-${flank_panel ? flank_panel.size() : 0}".toString()
        def clean4 = HOST_DEPLETION.out.nohuman
            .map { sid, stype, fq, _tsv -> tuple(sid, stype, fq) }
        RESISTOMA(clean4.map { sid, stype, fq ->
            tuple(sid, stype, fq, amr_fa.toString(), amr_cat.toString(), flank_panel ? flank_panel.toString() : '', db_key) })
        RESISTOMA_SUMMARY(RESISTOMA.out.genes.collect())
    }

    if (hasta >= 5) {
        if (!params.mut_genes || !params.mut_table) {
            error 'MICROBIOMA: la capa 5 necesita --mut_genes (genes.fa) y --mut_table (mutaciones.tsv) de anexos/construir_mutaciones.py.'
        }
        if (!(params.panel_index || params.panel)) {
            error 'MICROBIOMA: la capa 5 necesita el panel de genomas: usa las especies presentes que da la capa 4.'
        }
        def mut_fa = file(params.mut_genes.toString(), checkIfExists: true)
        def mut_tab = file(params.mut_table.toString(), checkIfExists: true)
        def mut_key = "${mut_fa.size()}-${mut_fa.lastModified()}-${mut_tab.lastModified()}".toString()
        def clean5 = HOST_DEPLETION.out.nohuman
            .map { sid, stype, fq, _tsv -> tuple(sid, fq) }
        def especies = RESISTOMA.out.species
            .map { f -> tuple(f.name.replace('.resistoma_especies.tsv', ''), f) }
        MUTACIONES(clean5.join(especies).map { sid, fq, sp ->
            tuple(sid, fq, sp, mut_fa.toString(), mut_tab.toString(), mut_key) })
        MUTACIONES_SUMMARY(MUTACIONES.out.table.collect())
    }

    emit:
    nohuman = HOST_DEPLETION.out.nohuman
}
