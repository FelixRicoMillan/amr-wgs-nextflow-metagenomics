#!/usr/bin/env python3
"""Añade BLASTn como tercer método de la capa 2 (Kraken2 + minimap2 + BLASTn).

Uso, desde la carpeta del repositorio (con todos estos ficheros ya copiados en anexos/):
    python3 anexos/aplicar_blast.py            # aplica los cambios
    python3 anexos/aplicar_blast.py --probar   # solo comprueba que encajan, no escribe nada

Qué hace:
  * copia anexos/blast_profile.nf  -> modules/local/blast_profile.nf
  * copia anexos/blast_profile.py  -> bin/blast_profile.py (ejecutable)
  * modifica workflows/microbioma.nf, nextflow.config, menu_microbioma.py y nextflow_scripts/nf_report.py
Antes de tocar un fichero guarda una copia <fichero>.antes_blast. Es repetible: si ya está aplicado, lo salta.
Si algún fragmento no se encuentra exactamente una vez (el fichero cambió), no escribe NADA y lo dice.
"""
from __future__ import annotations

import argparse
import shutil
import stat
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parent.parent

EDITS = {
    'workflows/microbioma.nf': ('BLAST_PROFILE', [
        ("include { PANEL_PROFILE; PANEL_SUMMARY } from '../modules/local/panel_profile'\n",
         "include { PANEL_PROFILE; PANEL_SUMMARY } from '../modules/local/panel_profile'\ninclude { BLAST_PROFILE; BLAST_SUMMARY } from '../modules/local/blast_profile'\n"),
        ('//   Fase 2: perfil de lo que hay, con --perfil_metodo kraken | minimap2 | ambos (el blanco es una muestra más).\n',
         '//   Fase 2: perfil de lo que hay, con --perfil_metodo kraken | minimap2 | ambos | tres (el blanco es una muestra más).\n//           tres = Kraken2 + minimap2 + BLASTn (se comparan en el informe).\n'),
        ('        if (!(metodo in [\'kraken\', \'minimap2\', \'ambos\'])) {\n            error "MICROBIOMA: --perfil_metodo debe ser kraken, minimap2 o ambos (recibido: ${metodo})."\n',
         '        if (!(metodo in [\'kraken\', \'minimap2\', \'ambos\', \'tres\'])) {\n            error "MICROBIOMA: --perfil_metodo debe ser kraken, minimap2, ambos o tres (recibido: ${metodo})."\n'),
        ("        if (metodo in ['kraken', 'ambos']) {\n",
         "        if (metodo in ['kraken', 'ambos', 'tres']) {\n"),
        ("        if (metodo in ['minimap2', 'ambos']) {\n",
         "        if (metodo in ['minimap2', 'ambos', 'tres']) {\n"),
        ('        // Marcadores de Shigella/EIEC (ipaH...): opcional, independiente del método del perfil\n',
         '        // BLASTn: tercer método, siempre junto a Kraken2 y minimap2 (--perfil_metodo tres)\n        if (metodo == \'tres\') {\n            if (!params.blast_db) {\n                error \'MICROBIOMA: el método tres necesita --blast_db (prefijo de la base de BLAST; anexos/construir_blast_db.py).\'\n            }\n            def blast_db = params.blast_db.toString()\n            def blast_ref = file("${blast_db}.nin").exists() ? file("${blast_db}.nin") : file("${blast_db}.nal")\n            if (!blast_ref.exists()) {\n                error "MICROBIOMA: no encuentro la base de BLAST ${blast_db} (.nin/.nal). Constrúyela con anexos/construir_blast_db.py."\n            }\n            // la clave invalida la caché si se reconstruye la base\n            def blast_key = "${blast_ref.size()}-${blast_ref.lastModified()}".toString()\n            BLAST_PROFILE(clean.map { sid, stype, fq -> tuple(sid, stype, fq, blast_db, blast_key) })\n            BLAST_SUMMARY(BLAST_PROFILE.out.summary.map { _sid, f -> f }.collect())\n        }\n        // Marcadores de Shigella/EIEC (ipaH...): opcional, independiente del método del perfil\n'),
    ]),
    'nextflow.config': ('blast_db', [
        ("    perfil_metodo = 'kraken'    // capa 2: kraken, minimap2 o ambos\n",
         "    perfil_metodo = 'kraken'    // capa 2: kraken, minimap2, ambos o tres (Kraken2 + minimap2 + BLASTn)\n"),
        ('    panel_index = null          // y su índice .mmi (opcional)\n',
         '    panel_index = null          // y su índice .mmi (opcional)\n    blast_db    = null          // capa 2 (BLASTn): prefijo de la base de BLAST (anexos/construir_blast_db.py)\n'),
        ('    // Fase 2, marcadores de Shigella/EIEC (ipaH y plásmido de invasión). Valores iniciales, a calibrar.\n',
         "    // Fase 2, método BLASTn (tercer método, --perfil_metodo tres). Filtros del paper (identidad, cobertura, longitud).\n    blast_max_reads        = 20000  // lecturas por muestra que se envían a BLAST (0 = todas; BLASTn es lento)\n    blast_min_identity     = 0.80   // identidad mínima del hit\n    blast_min_coverage     = 0.65   // fracción mínima de la lectura cubierta por el hit\n    blast_min_length       = 200    // longitud mínima alineada (nt)\n    blast_word_size        = 28\n    blast_evalue           = '1e-6'\n    blast_max_target_seqs  = 150\n    blast_ambiguity_ratio  = 0.98   // otra especie con bitscore >= 98 % del mejor: lectura ambigua\n    blast_min_reads        = 10     // lecturas mínimas para informar una especie\n\n    // Fase 2, marcadores de Shigella/EIEC (ipaH y plásmido de invasión). Valores iniciales, a calibrar.\n"),
        ("    withLabel: 'mapeo' {\n",
         "    withLabel: 'blast' {\n        cpus   = { params.threads as int }\n        memory = { 8.GB * task.attempt }\n    }\n    withLabel: 'mapeo' {\n"),
    ]),
    'menu_microbioma.py': ('blast_db_prefix', [
        ("           ('ambos', 'Los dos (se comparan en el informe)')]\n",
         "           ('ambos', 'Los dos (se comparan en el informe)'),\n           ('tres', 'Los tres: Kraken2 + minimap2 + BLASTn (se comparan en el informe)')]\n"),
        ('def ask_method(proj: Path) -> str:\n',
         'def blast_db_prefix() -> Path:\n    """Prefijo de la base de BLAST del método BLASTn (CONFIG[\'blast\'][\'database\']; por defecto la del panel)."""\n    sys.path.insert(0, str(PROJECT / \'bin\'))\n    from pipeline_config import CONFIG, project_path\n    cfg = CONFIG.get(\'blast\') or {}\n    return project_path(cfg.get(\'database\', \'db/blast/panel/panel\'))\n\n\ndef blast_db_lista(prefix: Path) -> bool:\n    return any(prefix.with_name(prefix.name + ext).is_file() for ext in (\'.nin\', \'.nal\'))\n\n\ndef ask_method(proj: Path) -> str:\n'),
        ('    """Método del perfil (capa 2). Por defecto el último usado; si no, los dos si hay panel, si no Kraken2."""\n    last = read_info(proj).get(\'metodo\')\n    values = [m for m, _ in METHODS]\n    if last in values:\n        default = values.index(last) + 1\n    else:\n        default = 3 if panel_paths()[0].is_file() else 1\n',
         '    """Método del perfil (capa 2). Por defecto los tres (Kraken2 + minimap2 + BLASTn)."""\n    values = [m for m, _ in METHODS]\n    default = values.index(\'tres\') + 1\n'),
        ("    if hasta >= 2 and metodo in ('kraken', 'ambos'):\n",
         "    if hasta >= 2 and metodo in ('kraken', 'ambos', 'tres'):\n"),
        ("    if hasta >= 2 and metodo in ('minimap2', 'ambos'):\n",
         "    if hasta >= 2 and metodo in ('minimap2', 'ambos', 'tres'):\n"),
        ('    if hasta >= 2:\n        mk = markers_path()\n',
         "    if hasta >= 2 and metodo == 'tres':\n        if not shutil.which('blastn'):\n            print('ERROR (capa 2, BLASTn): blastn no está disponible en el entorno activo.')\n            print('  Instálalo con: mamba install -n microbioma -c bioconda blast')\n            ok = False\n        else:\n            prefix = blast_db_prefix()\n            if prefix.resolve() == (PROJECT / 'db' / 'blast' / 'panel' / 'panel').resolve() and panel_paths()[0].is_file():\n                # Base del panel: se (re)construye en segundos y no hace nada si ya está al día.\n                rc = subprocess.run([sys.executable, str(PROJECT / 'anexos' / 'construir_blast_db.py')],\n                                    cwd=PROJECT, check=False).returncode\n                if rc != 0 or not blast_db_lista(prefix):\n                    print('ERROR (capa 2, BLASTn): no se pudo preparar la base de BLAST del panel.')\n                    ok = False\n            elif not blast_db_lista(prefix):\n                print(f'ERROR (capa 2, BLASTn): falta la base de BLAST {prefix}.')\n                print('  Constrúyela con: python3 anexos/construir_blast_db.py [--base panel|refprok]')\n                ok = False\n    if hasta >= 2:\n        mk = markers_path()\n"),
        ("        if metodo in ('minimap2', 'ambos'):\n            fasta, index = panel_paths()\n",
         "        if metodo in ('minimap2', 'ambos', 'tres'):\n            fasta, index = panel_paths()\n"),
        ("                cmd += ['--panel_index', str(index)]\n",
         "                cmd += ['--panel_index', str(index)]\n        if metodo == 'tres':\n            cmd += ['--blast_db', str(blast_db_prefix())]\n"),
        ("'Repetir el perfil (capa 2) con otro método: Kraken2, minimap2 o los dos'",
         "'Repetir el perfil (capa 2) con otro método: Kraken2, minimap2, los dos o los tres (con BLASTn)'"),
        ("    if not shown:\n        print('Todavía no hay resultados de ninguna capa.')\n",
         "    bdir = base / 'perfil_blast'\n    files = sorted(bdir.glob('*.blast_summary.tsv')) if bdir.is_dir() else []\n    if files:\n        shown = True\n        records = []\n        for f in files:\n            with f.open(encoding='utf-8', newline='') as fh:\n                records.extend(csv.DictReader(fh, delimiter='\\t'))\n        print(f'\\n[capa 2, BLASTn] Perfil por BLASTn  ({len(records)} muestras)')\n        cols = [('muestra', lambda r: r['sample']), ('lecturas', lambda r: r['reads_total']),\n                ('enviadas', lambda r: r['reads_queried']), ('asignadas', lambda r: r['reads_assigned']),\n                ('ambiguas', lambda r: r['reads_ambiguous']), ('sin hit', lambda r: r['reads_nohit']),\n                ('especie principal', lambda r: r['top_species'] or '-'),\n                ('%', lambda r: _pct(r['top_fraction']) if r['top_species'] else ''),\n                ('aviso', lambda r: _short_status(r['status']))]\n        print_compact([[h for h, _ in cols]] + [[fn(r) for _, fn in cols] for r in records])\n        print(f'  Tablas completas: {bdir}')\n    if not shown:\n        print('Todavía no hay resultados de ninguna capa.')\n"),
    ]),
    'nextflow_scripts/nf_report.py': ('compare3_section', [
        ('def parse_kraken_report(path):\n',
         '# --- BLASTn (tercer método de la capa 2) ---------------------------------------------------------\ndef read_ambiguas_blast(folder):\n    """{muestra: [(especies, lecturas)]} a partir de <muestra>.blast_ambiguas.tsv."""\n    out = {}\n    if folder.is_dir():\n        for f in sorted(folder.glob("*.blast_ambiguas.tsv")):\n            out[f.name[: -len(".blast_ambiguas.tsv")]] = [(r["especies"], r["lecturas"]) for r in read_tsv(f)]\n    return out\n\n\ndef blast_section(summaries, profiles, ambiguas):\n    by_sample = {}\n    for r in profiles:\n        by_sample.setdefault(r["sample"], []).append(r)\n    dbs = sorted({s.get("database", "") for s in summaries if s.get("database")})\n    out = [\'<h2>Capa 2 · Perfil por BLASTn</h2>\',\n           \'<p class="meta">Cada lectura se compara con BLASTn contra la base de datos\'\n           + (f\' (<code>{esc(", ".join(dbs))}</code>)\' if dbs else \'\') + \' y se asigna a la especie de su mejor hit. \'\n           \'Un hit vale con identidad ≥ 80 %, cobertura de la lectura ≥ 65 % y longitud ≥ 200 nt (filtros del paper). \'\n           \'<b>Ambiguas</b> = hits de dos o más especies casi igual de buenos (por ejemplo <i>E. coli</i> y \'\n           \'<i>Shigella</i>): no se reparten. <b>Sin hit</b> = ningún hit pasa los filtros. Los porcentajes son sobre \'\n           \'las lecturas enviadas a BLAST (si la muestra tiene más que el máximo configurado, se usan las primeras).</p>\',\n           \'<table><tr><th>Muestra</th><th class="n">Lecturas</th><th class="n">Enviadas</th><th class="n">Asignadas</th>\'\n           \'<th class="n">Ambiguas</th><th class="n">Sin hit</th><th>Especie principal</th><th class="n">% enviadas</th>\'\n           \'<th>Avisos</th></tr>\']\n    for s in summaries:\n        q = fnum(s["reads_queried"])\n        warns = []\n        if 0 < q < MIN_READS_PANEL:\n            warns.append("pocas lecturas")\n        if q and fnum(s["reads_ambiguous"]) / q > MAX_AMBIGUOUS_OK:\n            warns.append(f"{pct(fnum(s[\'reads_ambiguous\']) / q, 0)} ambiguas: la especie principal no es fiable")\n        if s.get("status") not in ("ok", "") and not (warns and s["status"] == "sin_especies"):\n            warns.append(s["status"])\n        warn_html = " ".join(f\'<span class="tag warn">{esc(w)}</span>\' for w in warns)\n        out.append(\n            f\'<tr><td>{esc(s["sample"])}</td><td class="n">{esc(s["reads_total"])}</td><td class="n">{esc(s["reads_queried"])}</td>\'\n            f\'<td class="n">{pct(fnum(s["reads_assigned"]) / q) if q else ""}</td>\'\n            f\'<td class="n">{pct(fnum(s["reads_ambiguous"]) / q) if q else ""}</td>\'\n            f\'<td class="n">{pct(fnum(s["reads_nohit"]) / q) if q else ""}</td>\'\n            f\'<td>{esc(s["top_species"] or "—")}</td>\'\n            f\'<td class="n">{pct(s["top_fraction"]) if s["top_species"] else ""}</td><td>{warn_html}</td></tr>\')\n    out.append(\'</table>\')\n    for s in summaries:\n        rows = by_sample.get(s["sample"], [])\n        amb = ambiguas.get(s["sample"], [])\n        if not rows and not amb:\n            continue\n        d = [f\'<details><summary>{esc(s["sample"])} · perfil por BLASTn</summary><table>\'\n             \'<tr><th>Especie</th><th class="n">Lecturas</th><th class="n">% enviadas</th>\'\n             \'<th class="n">Identidad media</th><th class="n">Cobertura media de la lectura</th></tr>\']\n        for r in rows:\n            d.append(f\'<tr><td><i>{esc(r["species"])}</i></td><td class="n">{esc(r["reads"])}</td>\'\n                     f\'<td class="n">{pct(r["fraction_reads"], 2)}</td><td class="n">{pct(r["mean_identity"])}</td>\'\n                     f\'<td class="n">{pct(r["mean_coverage"])}</td></tr>\')\n        d.append(\'</table>\')\n        if amb:\n            d.append(\'<p class="meta">Lecturas ambiguas (no se pudieron separar): \'\n                     + "; ".join(f\'{esc(sp)}: {esc(n)}\' for sp, n in amb[:5]) + \'</p>\')\n        d.append(\'</details>\')\n        out.append("".join(d))\n    return out\n\n\ndef _grupo_especie(sp):\n    """E. coli y Shigella no se separan por lecturas: cuentan como el mismo grupo al comparar métodos."""\n    genero = (sp or "").split()[0] if sp else ""\n    return "Escherichia/Shigella" if genero in ("Escherichia", "Shigella") else sp\n\n\ndef compare3_section(kraken_sum, kraken_profile, panel_sum, panel_profiles, blast_sum, blast_profiles):\n    """Kraken2, mapeo y BLASTn, muestra por muestra: especie principal de cada uno y acuerdo."""\n    metodos = []  # (nombre, {muestra: (especie principal, fracción)}, {muestra: {especie: fracción}})\n    kp, mp, bp = {}, {}, {}\n    for r in kraken_profile:\n        kp.setdefault(r["sample"], {})[r["species"]] = fnum(r["kraken_fraction"])\n    for r in panel_profiles:\n        mp.setdefault(r["sample"], {})[r["species"]] = fnum(r["fraction_reads"])\n    for r in blast_profiles:\n        bp.setdefault(r["sample"], {})[r["species"]] = fnum(r["fraction_reads"])\n    for nombre, summ, prof in (("Kraken2", kraken_sum, kp), ("minimap2", panel_sum, mp), ("BLASTn", blast_sum, bp)):\n        if summ:\n            tops = {s["sample"]: (s.get("top_species", ""), fnum(s.get("top_fraction"))) for s in summ}\n            metodos.append((nombre, tops, prof))\n    n = len(metodos)\n    muestras = []\n    for _, tops, _ in metodos:\n        for s in tops:\n            if s not in muestras:\n                muestras.append(s)\n    out = [\'<h2>Comparación de métodos · Kraken2, mapeo y BLASTn</h2>\',\n           \'<p class="meta">Tres formas independientes de mirar las mismas lecturas: k-meros (Kraken2), alineamiento \'\n           \'contra un panel (minimap2) y BLASTn. Donde coinciden los tres, la identificación es más sólida; donde \'\n           \'discrepan, conviene mirar la lista de especies de la muestra. <i>Escherichia</i> y <i>Shigella</i> cuentan \'\n           \'como el mismo grupo (las lecturas no las separan: mira los marcadores <i>ipaH</i>). Los porcentajes no son \'\n           \'estrictamente comparables entre métodos (cada uno tiene sus filtros); lo que se compara es qué especies salen.</p>\',\n           \'<table><tr><th>Muestra</th>\' + "".join(f\'<th>{esc(m[0])}</th>\' for m in metodos) + \'<th>Acuerdo</th></tr>\']\n    for s in muestras:\n        cells, tops_norm = [], {}\n        for nombre, tops, _ in metodos:\n            sp, fr = tops.get(s, ("", 0.0))\n            if sp:\n                cells.append(f\'<td><i>{esc(sp)}</i> <span class="meta">{pct(fr)}</span></td>\')\n                tops_norm[nombre] = _grupo_especie(sp)\n            else:\n                cells.append(\'<td class="meta">—</td>\')\n        vals = set(tops_norm.values())\n        if not tops_norm:\n            tag, cls = "ninguno informa especie", ""\n        elif len(vals) == 1 and len(tops_norm) == n:\n            tag, cls = f"coinciden los {n}", "ok"\n        elif len(vals) == 1:\n            tag, cls = f"coinciden {len(tops_norm)} de {n}", "warn"\n        else:\n            tag, cls = "discrepan", "warn"\n        out.append(f\'<tr><td>{esc(s)}</td>{"".join(cells)}<td><span class="tag {cls}">{tag}</span></td></tr>\')\n    out.append(\'</table>\')\n    for s in muestras:\n        sp_all = set()\n        for _, _, prof in metodos:\n            sp_all |= set(prof.get(s, {}))\n        if not sp_all:\n            continue\n        order = sorted(sp_all, key=lambda x: -max(prof.get(s, {}).get(x, 0) for _, _, prof in metodos))[:15]\n        d = [f\'<details><summary>{esc(s)} · especies por método</summary><table>\'\n             \'<tr><th>Especie</th>\' + "".join(f\'<th class="n">{esc(m[0])}</th>\' for m in metodos) + \'<th>Acuerdo</th></tr>\']\n        for sp in order:\n            vistos = [m[0] for m in metodos if sp in m[2].get(s, {})]\n            if len(vistos) == n:\n                tag, cls = f"los {n} la ven", "ok"\n            elif len(vistos) == 1:\n                tag, cls = f"solo {vistos[0]}", "warn"\n            else:\n                tag, cls = " + ".join(vistos), "warn"\n            cols = "".join(f\'<td class="n">{pct(m[2][s][sp], 2) if sp in m[2].get(s, {}) else "—"}</td>\' for m in metodos)\n            d.append(f\'<tr><td><i>{esc(sp)}</i></td>{cols}<td><span class="tag {cls}">{esc(tag)}</span></td></tr>\')\n        d.append(\'</table></details>\')\n        out.append("".join(d))\n    return out\n\n\ndef parse_kraken_report(path):\n'),
        ('    m_amb = read_ambiguas(mdir)\n',
         '    m_amb = read_ambiguas(mdir)\n    bdir = base / "perfil_blast"\n    b_sum = read_dir(bdir, "*.blast_summary.tsv")\n    b_prof = read_dir(bdir, "*.blast_profile.tsv")\n    b_amb = read_ambiguas_blast(bdir)\n'),
        ('        mk = [r for r in mk if r["sample"] in wanted]\n',
         '        mk = [r for r in mk if r["sample"] in wanted]\n        b_sum = [r for r in b_sum if r["sample"] in wanted]\n        b_prof = [r for r in b_prof if r["sample"] in wanted]\n        b_amb = {k: v for k, v in b_amb.items() if k in wanted}\n'),
        ('    if l2s and m_sum:\n        body += compare_section(l2p, m_prof, l2s)\n',
         '    if b_sum:\n        body += blast_section(b_sum, b_prof, b_amb)\n    if b_sum and (l2s or m_sum):\n        body += compare3_section(l2s, l2p, m_sum, m_prof, b_sum, b_prof)\n    elif l2s and m_sum:\n        body += compare_section(l2p, m_prof, l2s)\n'),
        ('    n = len(l1 or l2s or m_sum)\n',
         '    n = len(l1 or l2s or m_sum or b_sum)\n'),
        ('(2, l2s or m_sum)',
         '(2, l2s or m_sum or b_sum)'),
    ]),
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--probar', action='store_true', help='comprobar sin escribir')
    a = ap.parse_args()

    nuevos = [('anexos/blast_profile.nf', 'modules/local/blast_profile.nf'),
              ('anexos/blast_profile.py', 'bin/blast_profile.py')]
    for origen, _ in nuevos:
        if not (PROJECT / origen).is_file():
            print(f'ERROR: falta {origen}. Copia aquí los ficheros nuevos antes de aplicar.')
            return 1

    plan, problemas = [], []
    for rel, (marca, cambios) in EDITS.items():
        path = PROJECT / rel
        if not path.is_file():
            problemas.append(f'{rel}: no existe')
            continue
        texto = path.read_text(encoding='utf-8')
        if marca in texto:
            print(f'= {rel}: ya tenía los cambios, se salta')
            continue
        for i, (viejo, nuevo) in enumerate(cambios, 1):
            n = texto.count(viejo)
            if n != 1:
                problemas.append(f'{rel}: el fragmento {i} aparece {n} veces (debería ser 1); empieza por: {viejo.strip()[:70]!r}')
            else:
                texto = texto.replace(viejo, nuevo)
        plan.append((path, texto))
    if problemas:
        print('NO se ha modificado nada. Problemas:')
        for p in problemas:
            print('  -', p)
        print('Seguramente el fichero se ha cambiado desde la versión que yo vi: pásamelo y lo adapto.')
        return 1

    if a.probar:
        print(f'Todo encaja: se modificarían {len(plan)} ficheros y se copiarían {len(nuevos)} nuevos.')
        return 0
    for origen, destino in nuevos:
        d = PROJECT / destino
        d.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(PROJECT / origen, d)
        if destino.endswith('.py'):
            d.chmod(d.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        print(f'+ {destino}')
    for path, texto in plan:
        copia = path.with_name(path.name + '.antes_blast')
        if not copia.exists():
            shutil.copy2(path, copia)
        path.write_text(texto, encoding='utf-8')
        print(f'~ {path.relative_to(PROJECT)}  (copia: {copia.name})')
    print('\nListo. Instala BLAST+ si falta (mamba install -n microbioma -c bioconda blast) y lanza el menú:'
          ' al elegir método, «Los tres» ya sale por defecto.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
