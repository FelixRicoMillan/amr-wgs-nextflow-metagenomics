#!/usr/bin/env python3
"""Informe HTML autocontenido de un proyecto de AMR-MICROBIOMA-NEXTFLOW.

Lee las tablas ya calculadas (no ejecuta ningún análisis):
  <results>/microbioma/host_depletion/*.host_depletion.tsv      capa 1
  <results>/microbioma/taxonomia/*.profile_summary.tsv          capa 2
  <results>/microbioma/taxonomia/perfil_microbioma.tsv          capa 2 (formato largo)
Una capa sin resultados se omite. Sin dependencias externas: un solo .html con CSS y barras en línea.

Uso: nf_report.py --results RESULTS_DIR --out informe.html [--title TITULO]
"""
import argparse
import csv
import html
import re
from datetime import datetime
from pathlib import Path

PALETTE = ["#2a6f97", "#e07a1f", "#3a9d5d", "#b5486b", "#7a5ea8", "#c9a227", "#1f9ea3", "#8a6d3b",
           "#d1495b", "#4f7942", "#5b6abf", "#a05a2c"]
OTHER_COLOR = "#8e9aa4"
ABOVE_COLOR = "#c3cbd2"
UNCLASSIFIED_COLOR = "#e3e7ea"

CSS = """
.tl{margin-bottom:6px}.nota{color:#8a6d3b}
table.cmp td.cm .meta.nota{white-space:normal;max-width:200px;font-size:12px}
body{font:15px/1.5 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;margin:0;background:#f6f7f8;color:#1d2429}
main{max-width:1100px;margin:0 auto;padding:24px 20px 60px}
h1{font-size:24px;margin:0 0 4px}h2{font-size:18px;margin:34px 0 8px;border-bottom:1px solid #d5dade;padding-bottom:6px}
.meta{color:#5a6670;font-size:13px}
table{border-collapse:collapse;width:100%;background:#fff;border:1px solid #d5dade;font-size:14px}
th,td{padding:6px 10px;text-align:left;border-bottom:1px solid #eceff1;vertical-align:middle}
th{background:#eef1f3;font-weight:600}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
.bar{background:#e8ecef;border-radius:3px;height:12px;min-width:120px;position:relative}
.bar>i{display:block;height:100%;border-radius:3px;background:#2a6f97}
.stack{display:flex;height:22px;border-radius:4px;overflow:hidden;background:#e3e7ea;min-width:260px}
.stack>span{display:block;height:100%}
.legend{display:flex;flex-wrap:wrap;gap:6px 16px;margin:10px 0 14px;font-size:13px}
.legend b{display:inline-block;width:11px;height:11px;border-radius:2px;margin-right:5px;vertical-align:-1px}
.note{background:#fff;border:1px solid #d5dade;border-left:4px solid #c9a227;padding:10px 14px;margin:12px 0;font-size:14px}
.tag{display:inline-block;padding:1px 8px;border-radius:10px;font-size:12px;background:#eef1f3}
.warn{background:#fdecea;color:#8a2a21}.ok{background:#e6f4ea;color:#1e6b3a}
details{background:#fff;border:1px solid #d5dade;border-radius:4px;margin:6px 0;padding:4px 12px}
summary{cursor:pointer;padding:4px 0;font-weight:600}
details.sub{background:#fafbfc;margin:10px 0}details.sub>summary{font-size:15px}
details.capa{margin:18px 0;border:1px solid #c5ccd3;border-radius:6px;padding:4px 14px;background:#fbfcfd}
details.capa>summary{font-size:20px;padding:10px 0;cursor:pointer}
details.capa>summary .meta{font-size:13px;margin-left:10px;font-weight:normal}
details.capa[open]>summary{border-bottom:1px solid #d5dade;margin-bottom:8px}
.barra{margin:10px 0}.barra button{margin-right:8px;padding:4px 12px;cursor:pointer}
details.seccion{margin:26px 0 10px;padding:6px 16px}
details.seccion>summary{font-size:18px;padding:8px 0}
details.seccion[open]>summary{border-bottom:1px solid #d5dade;margin-bottom:10px}
h3{font-size:16px;margin:24px 0 6px}
td .meta{font-size:12px;line-height:1.35}
tr.multi>td{background:#f1ecfb}tr.multi>td:first-child{border-left:4px solid #7a5ea8}
table.cmp td:first-child{white-space:nowrap}
table.cmp td.cm{min-width:150px;max-width:230px}table.cmp td.cm .meta{white-space:nowrap;margin-top:2px}
table.cmp td:nth-child(5){white-space:nowrap}
.tag.enaonly{background:#eef1f3;color:#5a6670;margin-left:4px}
.r0{color:#98a2aa}.r1{background:#fff4d6;color:#7a5b00;font-weight:600;border-radius:4px;padding:1px 7px}
.r2{background:#e6f4ea;color:#1e6b3a;font-weight:600;border-radius:4px;padding:1px 7px}
table.sm td[rowspan]{vertical-align:top}table.sm td.rs{white-space:nowrap}
table.sm td.p{white-space:nowrap;text-align:center;color:#5a6670;font-size:12px}table.sm td.pf{text-align:center;white-space:nowrap}
table.sm td.cm{min-width:165px}table.sm td.cm .meta{white-space:nowrap;margin-top:2px}
table.sm tr.fuera>td{background:#fafbfc;font-size:13px}table.sm tr.multi.fuera>td{background:#f7f3fc}
table.sm tr.multi>td:first-child{border-left:none}table.sm tr.multi>td.rs:first-child{border-left:4px solid #7a5ea8}
.leyenda-multi{display:inline-block;width:12px;height:12px;background:#f1ecfb;border-left:4px solid #7a5ea8;vertical-align:-2px;margin-right:4px}
"""


def esc(x):
    return html.escape(str(x))


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_dir(folder, pattern):
    rows = []
    if folder.is_dir():
        for f in sorted(folder.glob(pattern)):
            rows.extend(read_tsv(f))
    return rows


def fnum(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def pct(x, digits=1):
    return f"{fnum(x) * 100:.{digits}f}%"


def bar(fraction, color="#2a6f97"):
    w = max(0.0, min(1.0, fraction)) * 100
    return f'<div class="bar"><i style="width:{w:.1f}%;background:{color}"></i></div>'


def layer1_section(rows):
    out = ['<h2>Capa 1 · Lecturas humanas</h2>',
           '<p class="meta">Lecturas que mapean contra el genoma humano en al menos la fracción indicada de su longitud '
           'se descartan; no se guarda ninguna lectura humana. El resto pasa a las capas siguientes.</p>',
           '<table><tr><th>Muestra</th><th class="n">Lecturas</th><th class="n">Bases</th>'
           '<th>Humano (lecturas)</th><th class="n">Humano (bases)</th><th class="n">Quedan</th><th>Estado</th></tr>']
    for r in rows:
        status = r.get("status", "")
        tag = "ok" if status == "ok" else "warn"
        out.append(
            f'<tr><td>{esc(etq(r["sample"]))}</td><td class="n">{esc(r["reads_total"])}</td>'
            f'<td class="n">{int(fnum(r["bases_total"])):,}</td>'
            f'<td>{bar(fnum(r["human_read_fraction"]), "#b5486b")}<span class="meta">{pct(r["human_read_fraction"])}</span></td>'
            f'<td class="n">{pct(r["human_base_fraction"])}</td><td class="n">{esc(r["reads_kept"])}</td>'
            f'<td><span class="tag {tag}">{esc(status)}</span></td></tr>')
    out.append('</table>')
    if rows and all(fnum(r["human_read_fraction"]) == 0 for r in rows if r.get("status") == "ok"):
        out.append('<div class="note">Ninguna muestra tiene lecturas humanas. Puede ser real, o que los FASTQ ya vengan '
                   'sin humano (por ejemplo, datos públicos filtrados por los autores). Comprueba el control positivo '
                   '(<code>anexos/control_humano.sh</code>) para descartar que el mapeo falle.</div>')
    return out


STATUS_L3 = {"comparable": ("ok", "comparable"),
             "detectada_no_comparable": ("warn", "detectada, no comparable"),
             "no_detectada": ("", "no detectada"),
             "sin_lecturas": ("", "sin lecturas")}


def layer3_section(rows):
    out = ['<h2>Capa 3 · Especies pedidas (cobertura por mapeo)</h2>',
           '<p class="meta">Las lecturas sin humano se mapean contra la referencia de cada especie pedida. '
           'La decisión sale de la <b>cobertura del genoma</b>, no de Kraken2. <b>Genoma ≥ N×</b> = parte de la '
           'referencia cubierta por al menos N lecturas. Una especie es «comparable» si el porcentaje a la '
           'profundidad mínima llega al umbral; si no, hay presencia pero no base para comparar cepas.</p>',
           '<table><tr><th>Muestra</th><th>Especie</th><th class="n">Lecturas mapeadas</th>'
           '<th class="n">% de las lecturas</th><th class="n">Profundidad media</th>'
           '<th>Genoma ≥ mín. (profundidad)</th><th class="n">≥1×</th><th class="n">≥5×</th><th class="n">≥10×</th>'
           '<th class="n">≥20×</th><th>Estado</th></tr>']
    for r in rows:
        cls, label = STATUS_L3.get(r.get("status", ""), ("warn", r.get("status", "")))
        min_depth = int(fnum(r.get("min_depth"), 10))
        key = {1: "breadth_1x", 5: "breadth_5x", 10: "breadth_10x", 20: "breadth_20x"}.get(min_depth, "breadth_10x")
        out.append(
            f'<tr><td>{esc(etq(r["sample"]))}</td><td><i>{esc(r["species"])}</i></td>'
            f'<td class="n">{esc(r["reads_mapped"])}</td><td class="n">{pct(r["fraction_reads"], 2)}</td>'
            f'<td class="n">{fnum(r["mean_depth"]):.1f}×</td>'
            f'<td>{bar(fnum(r[key]), "#2a6f97")}<span class="meta">{pct(r[key])} a ≥{min_depth}×</span></td>'
            f'<td class="n">{pct(r["breadth_1x"])}</td><td class="n">{pct(r["breadth_5x"])}</td>'
            f'<td class="n">{pct(r["breadth_10x"])}</td><td class="n">{pct(r["breadth_20x"])}</td>'
            f'<td><span class="tag {cls}">{esc(label)}</span></td></tr>')
    out.append('</table>')
    if rows:
        out.append('<div class="note">Filtros de mapeo: MAPQ, fracción alineada de la lectura e identidad mínima '
                   '(valores iniciales, a calibrar con muestras reales). La profundidad se estima con los intervalos '
                   'alineados. La amplitud máxima alcanzable contra una sola referencia es menor del 100 % porque '
                   'cada cepa tiene genes propios.</div>')
    return out


FLANCO_ETQ = {"sin_flanco": "flanco corto", "sin_hit": "sin hit en el panel", "varias_especies": "varias especies",
              "flanco_movil": "elemento móvil, no identifica especie"}


def _flancos(txt):
    """«Escherichia coli:7;sin_flanco:3» -> HTML legible (especies en cursiva)."""
    partes = []
    for item in [x for x in (txt or "").split(";") if x]:
        nombre, _, n = item.rpartition(":")
        if nombre in FLANCO_ETQ:
            partes.append(f'<span class="meta">{esc(FLANCO_ETQ[nombre])} {esc(n)}</span>')
        else:
            partes.append(f'<i>{esc(nombre)}</i> {esc(n)}')
    return " · ".join(partes) or "-"


def cargar_ast(tsv):
    """{nº de paciente: [fila]} desde anexos/ast_vitek.tsv (antibiograma VITEK 2 del paper, anexos/construir_ast_vitek.py)."""
    out = {}
    if tsv and Path(tsv).is_file():
        for r in read_tsv(Path(tsv)):
            if str(r.get("muestra", "")).strip().isdigit():
                out.setdefault(int(r["muestra"]), []).append(r)
    return out


def ast_html(filas):
    """Una línea por patógeno cultivado: «organismo: antibióticos resistentes» (o sensible / sin antibiograma)."""
    partes = []
    for r in filas:
        org = f'<i>{esc(r.get("organismo", ""))}</i>'
        est = r.get("estado")
        if est == "resistente":
            partes.append(f'{org}: {esc((r.get("resistencias") or "").replace(" ; ", ", "))}')
        elif est == "sensible":
            partes.append(f'{org}: <span class="tag ok">sensible</span>')
        else:
            partes.append(f'{org}: <span class="meta">sin antibiograma</span>')
    return "<br>".join(partes)


def layer4_section(rows, n_muestras=0, ast=None, analizadas=None):
    """Capa 4: genes de resistencia adquirida por muestra (el resto de categorías queda en las tablas).
    ast: {muestra: [filas del Vitek]}; analizadas: todas las muestras con resultados de la capa 4."""
    ast = ast or {}
    adq = [r for r in rows if r.get("categoria") == "adquirida"]
    con_gen = {r["sample"] for r in adq}
    out = ['<h2>Capa 4 · Resistoma (genes de resistencia)</h2>',
           '<p class="meta">Las lecturas sin humano se mapean contra los genes de AMRFinderPlus. Aquí solo se muestra '
           'la <b>resistencia adquirida</b>; la virulencia, el estrés y el eflujo intrínseco de <i>E. coli</i> '
           '(<i>acrF</i>, <i>emrD</i>…) quedan en las tablas de la carpeta <code>resistoma</code>. '
           '<b>Especie (flanco)</b>: el ADN que rodea al gen en la misma lectura se mapea contra el panel; '
           'solo se nombra una especie si la propia muestra la tiene. Si el flanco es corto, cae en plásmidos o transposones que el panel no tiene, '
           'o su mejor hit es una especie ausente de la muestra («elemento móvil»), no se puede atribuir.</p>']
    if n_muestras:
        out.append(f'<p class="meta">{n_muestras} muestras analizadas · {len(con_gen)} con algún gen de resistencia '
                   f'adquirida · {len(adq)} genes en total.</p>')
    if not adq:
        out.append('<div class="note">Ninguna muestra tiene genes de resistencia adquirida detectados.</div>')
        return out
    col_ast = '<th>Resistencias en el Vitek (paper)</th>' if ast else ''
    out.append('<table><tr><th>Muestra</th><th>Gen</th><th>Clase</th><th class="n">Lecturas</th>'
               '<th class="n">Profundidad sobre el gen</th><th>Especie (flanco)</th><th>Estado</th>' + col_ast + '</tr>')
    prev = None
    for r in adq:
        amb = r.get("alelo_ambiguo") == "1"
        gen = f'<i>{esc(r["gene"])}</i>' + ("<sup>*</sup>" if amb else "")
        cls = "ok" if r.get("status") == "detectado" else "warn"
        nueva = r["sample"] != prev
        etiqueta = etq(r["sample"]) if nueva else ""
        prev = r["sample"]
        celda_ast = (f'<td>{ast_html(ast[r["sample"]]) if nueva and r["sample"] in ast else ""}</td>') if ast else ''
        out.append(
            f'<tr><td>{esc(etiqueta)}</td><td>{gen}</td><td>{esc((r.get("clase") or "").lower())}</td>'
            f'<td class="n">{esc(r["reads"])}</td><td class="n">{fnum(r["mean_depth_gene"]):.1f}×</td>'
            f'<td>{_flancos(r.get("especies_flanco"))}</td>'
            f'<td><span class="tag {cls}">{esc(r.get("status", ""))}</span></td>{celda_ast}</tr>')
    out.append('</table>')
    # muestras con resistencia en el Vitek y ningún gen adquirido detectado: necesarias para comparar
    sin_gen = [m for m in (analizadas or []) if m not in con_gen and any(
        f.get("estado") == "resistente" for f in ast.get(m, []))]
    if sin_gen:
        out.append('<h3>Resistencia en el Vitek sin gen adquirido detectado</h3>'
                   '<p class="meta">Muestras analizadas en la capa 4 donde el antibiograma del paper da resistencia y no '
                   'apareció ningún gen de resistencia adquirida. Puede ser poca profundidad, o una resistencia por '
                   'mutación (quinolonas, mecilinam…) o intrínseca, que esta capa no evalúa.</p>'
                   '<table><tr><th>Muestra</th><th>Resistencias en el Vitek (paper)</th></tr>')
        for m in sin_gen:
            out.append(f'<tr><td>{esc(etq(m))}</td><td>{ast_html(ast[m])}</td></tr>')
        out.append('</table>')
    out.append('<div class="note">* alelo ambiguo: varios alelos de la familia empatan (p. ej. <i>blaTEM</i>) y las '
               'lecturas largas de nanoporo no los separan; se informa la familia. Una «traza» es una sola lectura. '
               'Que un gen no aparezca <b>no</b> significa que falte: con poca profundidad solo se ven los genes '
               'cubiertos por alguna lectura. Las mutaciones puntuales (quinolonas, mecilinam…) no se evalúan aquí.</div>')
    return out


ESTADO_MUT = {"detectada": ("ok", "detectada"), "no_detectada": ("meta", "no detectada"),
              "no_evaluable": ("warn", "no evaluable")}


def layer5_section(rows, n_muestras=0, ast=None):
    """Capa 5: mutaciones puntuales de resistencia (cambio de aminoácido). rows = filas de <muestra>.mutaciones.tsv."""
    ast = ast or {}
    det = [r for r in rows if r.get("estado") == "detectada"]
    out = ['<h2>Capa 5 · Mutaciones puntuales de resistencia</h2>',
           '<p class="meta">Resistencia por cambio de aminoácido (<i>gyrA</i> S83L, <i>parC</i> S80I…), que la capa 4 no ve. '
           'Solo se miran las especies que la capa 4 da por presentes en la muestra y las tres con lista de mutaciones '
           'construida (<i>E. coli</i>, <i>K. pneumoniae</i>, <i>E. faecalis</i>). Cada lectura lee el codón de la posición; '
           'con nanoporo un 20–40 % de las lecturas muestran un cambio al azar, así que se pide que el cambio esté en '
           'la mayoría de las lecturas de esa posición y en al menos unas pocas. Es un cribado, no un genotipado.</p>']
    if n_muestras:
        con = {r["sample"] for r in det}
        out.append(f'<p class="meta">{n_muestras} muestras analizadas · {len(con)} con alguna mutación detectada · '
                   f'{len(det)} cambios en total.</p>')
    if not det:
        out.append('<div class="note">Ninguna muestra tiene mutaciones de resistencia detectadas.</div>')
    else:
        col_ast = '<th>Resistencias en el Vitek (paper)</th>' if ast else ''
        out.append('<table><tr><th>Muestra</th><th>Especie</th><th>Mutación</th><th>Clase</th>'
                   '<th class="n">Lecturas en la posición</th><th class="n">Con el cambio</th>'
                   '<th class="n">Fracción</th>' + col_ast + '</tr>')
        prev = None
        for r in det:
            nueva = r["sample"] != prev
            prev = r["sample"]
            celda = (f'<td>{ast_html(ast[r["sample"]]) if nueva and r["sample"] in ast else ""}</td>') if ast else ''
            out.append(f'<tr><td>{esc(etq(r["sample"]) if nueva else "")}</td><td><i>{esc(r["especie"])}</i></td>'
                       f'<td>{esc(r["mutation"])}</td><td>{esc(r.get("class", ""))}</td>'
                       f'<td class="n">{esc(r["reads_position"])}</td><td class="n">{esc(r["reads_alt"])}</td>'
                       f'<td class="n">{pct(r["alt_fraction"])}</td>{celda}</tr>')
        out.append('</table>')
    # quinolonas: qué posiciones se pudieron mirar en cada muestra y especie
    q = {}
    for r in rows:
        if r.get("class") == "quinolone" and r.get("gene") in ("gyrA", "parC"):
            d = q.setdefault((r["sample"], r["especie"]), {"n": 0, "ev": 0, "det": []})
            d["n"] += 1
            if r["estado"] != "no_evaluable":
                d["ev"] += 1
            if r["estado"] == "detectada":
                d["det"].append(r["mutation"])
    if q:
        out.append('<h3>Quinolonas: posiciones de <i>gyrA</i> y <i>parC</i> que se pudieron leer</h3>'
                   '<p class="meta">«No evaluable» = menos de 5 lecturas cubren la posición: no se puede decir si hay '
                   'mutación. Solo las muestras con mucha profundidad de la especie llegan a leerse.</p>'
                   '<table><tr><th>Muestra</th><th>Especie</th><th class="n">Cambios evaluables</th>'
                   '<th>Detectados</th>' + ('<th>Quinolonas en el Vitek</th>' if ast else '') + '</tr>')
        prev = None
        for (sm, esp), d in sorted(q.items(), key=lambda kv: ((_num_muestra(kv[0][0]) or 0), kv[0])):
            nueva = sm != prev
            prev = sm
            celda = ''
            if ast:
                rq = [x for f in ast.get(sm, []) if f.get("estado") == "resistente"
                      for x in (f.get("resistencias") or "").split(" ; ")
                      if re.search(r"floxacin|quinol|nalid", x, re.I)]
                celda = f'<td>{esc(", ".join(rq)) if rq else ""}</td>'
            cls = "ok" if d["ev"] else "warn"
            out.append(f'<tr><td>{esc(etq(sm) if nueva else "")}</td><td><i>{esc(esp)}</i></td>'
                       f'<td class="n"><span class="tag {cls}">{d["ev"]} de {d["n"]}</span></td>'
                       f'<td>{esc(", ".join(d["det"])) if d["det"] else "-"}</td>{celda}</tr>')
        out.append('</table>')
    out.append('<div class="note">Algunos cambios de la lista (p. ej. <i>uhpT</i>, <i>cyaA</i>) son variantes frecuentes '
               'en cepas sanas respecto a la referencia: que salgan con el 100 % de las lecturas es compatible con la '
               'cepa y no implica por sí solo resistencia clínica. Si la identidad del nanoporo (~92 %) '
               'confunde un codón, la posición queda «no detectada»; un cambio detectado con pocas lecturas es una '
               'pista, no una confirmación.</div>')
    return out


STATUS_PANEL = {"comparable": ("ok", "comparable"),
                "detectada_no_comparable": ("warn", "detectada, no comparable"),
                "evidencia_baja": ("warn", "evidencia baja")}
MIN_READS_PANEL = 100   # igual que MIN_READS_FOR_PROFILE: con menos lecturas no se interpreta la composición


def read_ambiguas(folder):
    """{muestra: [(especies, lecturas)]} a partir de <muestra>.panel_ambiguas.tsv."""
    out = {}
    if folder.is_dir():
        for f in sorted(folder.glob("*.panel_ambiguas.tsv")):
            out[f.name[: -len(".panel_ambiguas.tsv")]] = [(r["especies"], r["lecturas"]) for r in read_tsv(f)]
    return out


def panel_section(summaries, profiles, ambiguas):
    by_sample = {}
    for r in profiles:
        by_sample.setdefault(r["sample"], []).append(r)
    out = ['<h2>Capa 2 · Perfil por mapeo (minimap2)</h2>',
           '<p class="meta">Cada lectura se asigna a la especie de un panel de genomas donde alinea mejor. '
           '<b>Asignadas</b> = lecturas con una especie clara. <b>Ambiguas</b> = alinean casi igual con dos o más '
           'especies del panel (por ejemplo <i>E. coli</i> y <i>Shigella</i>) y no se reparten. <b>Sin alinear</b> = '
           'no alinean con nada del panel: pueden ser bacterias que no están en él. Solo se ve lo que hay en el panel.</p>',
           '<table><tr><th>Muestra</th><th class="n">Lecturas</th><th class="n">Asignadas</th><th class="n">Ambiguas</th>'
           '<th class="n">Sin alinear</th><th>Especie principal</th><th class="n">% del total</th><th>Avisos</th></tr>']
    for s in summaries:
        total = fnum(s["reads_total"])
        warns = []
        if 0 < total < MIN_READS_PANEL:
            warns.append("pocas lecturas")
        if total and fnum(s["reads_ambiguous"]) / total > MAX_AMBIGUOUS_OK:
            warns.append(f"{pct(fnum(s['reads_ambiguous']) / total, 0)} ambiguas: la especie principal no es fiable")
        if s.get("status") not in ("ok", "") and not (warns and s["status"] == "sin_especies"):
            warns.append(s["status"])
        warn_html = " ".join(f'<span class="tag warn">{esc(w)}</span>' for w in warns)
        out.append(
            f'<tr><td>{esc(etq(s["sample"]))}</td><td class="n">{esc(s["reads_total"])}</td>'
            f'<td class="n">{pct(fnum(s["reads_assigned"]) / total) if total else ""}</td>'
            f'<td class="n">{pct(fnum(s["reads_ambiguous"]) / total) if total else ""}</td>'
            f'<td class="n">{pct(fnum(s["reads_unaligned"]) / total) if total else ""}</td>'
            f'<td>{esc(s["top_species"] or "—")}</td>'
            f'<td class="n">{pct(s["top_fraction"]) if s["top_species"] else ""}</td><td>{warn_html}</td></tr>')
    out.append('</table>')
    dets = []
    for s in summaries:
        rows = by_sample.get(s["sample"], [])
        amb = ambiguas.get(s["sample"], [])
        if not rows and not amb:
            continue
        d = [f'<details><summary>{esc(etq(s["sample"]))} · perfil por mapeo</summary><table>'
             '<tr><th>Especie</th><th class="n">Lecturas</th><th class="n">% del total</th>'
             '<th class="n">Prof. media</th><th class="n">Genoma ≥1×</th><th class="n">≥10×</th>'
             '<th class="n">Identidad media</th><th>Referencia</th><th>Estado</th></tr>']
        for r in rows:
            cls, label = STATUS_PANEL.get(r["status"], ("warn", r["status"]))
            d.append(f'<tr><td><i>{esc(r["species"])}</i></td><td class="n">{esc(r["reads"])}</td>'
                     f'<td class="n">{pct(r["fraction_reads"], 2)}</td><td class="n">{fnum(r["mean_depth"]):.1f}×</td>'
                     f'<td class="n">{pct(r["breadth_1x"])}</td><td class="n">{pct(r["breadth_10x"])}</td>'
                     f'<td class="n">{pct(r["mean_identity"])}</td><td class="meta">{esc(r.get("reference", ""))}</td>'
                     f'<td><span class="tag {cls}">{esc(label)}</span></td></tr>')
        d.append('</table>')
        if amb:
            d.append('<p class="meta">Lecturas ambiguas (no se pudieron separar): '
                     + "; ".join(f'{esc(sp)}: {esc(n)}' for sp, n in amb[:5]) + '</p>')
        d.append('</details>')
        dets.append("".join(d))
    if dets:
        out.append(f'<details class="sub"><summary>Perfil por muestra ({len(dets)} muestras)</summary>' + "".join(dets) + '</details>')
    out.append('<div class="note">Una especie real cubre el genoma de forma repartida; si las lecturas se concentran en '
               'una región pequeña («evidencia baja») suele ser un gen compartido con otra especie. «Comparable» = '
               'al menos la mitad del genoma con profundidad suficiente para comparar cepas (valores iniciales, a '
               'calibrar con muestras reales).</div>')
    return out


def marker_section(rows, ginfo=None, estados=None, umbral=None):
    """Estudio previo a la comparación: ¿hay Shigella/EIEC (ipaH) o los empates E. coli/Shigella son E. coli?"""
    ginfo, estados = ginfo or {}, estados or {}
    umbral = IPAH_MIN_GRUPO if umbral is None else umbral
    by_sample = {}
    for r in rows:
        by_sample.setdefault(r["sample"], {})[r["grupo"]] = r
    cuenta = {}
    for sample in by_sample:
        e = estados.get(sample, "")
        cuenta[e] = cuenta.get(e, 0) + 1
    out = ['<h2>Capa 2 · ¿<i>Shigella</i> o <i>E. coli</i>? Marcadores (<i>ipaH</i>) antes de comparar</h2>',
           '<p class="meta"><i>E. coli</i> y <i>Shigella</i> son genómicamente casi la misma especie: las lecturas no las '
           'separan y BLASTn y el mapeo las dejan <b>empatadas</b>. Lo que sí las distingue es <i>ipaH</i> (presente en '
           'todas las <i>Shigella</i> y EIEC) y los genes del plásmido de invasión. Por eso este estudio va primero: '
           'decide cómo se leen los empates en la comparación de métodos de más abajo.</p>',
           f'<p class="meta"><b>Regla.</b> Si <i>ipaH</i> no se detecta (mínimo {MIN_MARCADOR} lecturas) y la muestra tiene al menos '
           f'<b>{umbral} lecturas de <i>Escherichia/Shigella</i></b>, los empates <i>E. coli</i>/<i>Shigella</i> y las '
           'lecturas asignadas a <i>Shigella</i> cuentan como <i>E. coli</i>. Con menos lecturas, «no detectado» no '
           'dice nada (con 100 lecturas la probabilidad de ver <i>ipaH</i> en una <i>Shigella</i> pura es ~0,3 %; con '
           f'{umbral}, ~83 %; estimación) y el empate se muestra sin resolver. Si hay <i>ipaH</i> o genes del plásmido, '
           'tampoco se resuelve. No se agrupa ninguna otra especie.</p>']
    nombres = {"resuelto": "resueltas como E. coli", "poca": "sin resolver por pocas lecturas",
               "plasmido": "con genes del plásmido sin ipaH (revisar)", "trazas": "con trazas de ipaH",
               "shigella": "con ipaH detectado", "sin_es": "sin Escherichia/Shigella", "": "sin datos"}
    out.append('<p class="meta"><b>Resumen de ' + str(len(by_sample)) + ' muestras:</b> '
               + " · ".join(f'{n} {nombres[e]}' for e, n in sorted(cuenta.items(), key=lambda x: -x[1])) + '.</p>')
    out.append('<table><tr><th>Muestra</th><th class="n">Lecturas totales</th><th class="n">Escherichia/Shigella<br>'
               '<span class="meta">BLASTn · minimap2</span></th><th class="n">Empates E. coli/Shigella<br>'
               '<span class="meta">BLASTn · minimap2</span></th><th class="n"><i>ipaH</i></th>'
               '<th class="n">Identidad</th><th>Plásmido de invasión</th><th>Resultado</th></tr>')
    for sample, groups in by_sample.items():
        ipah = groups.get("ipaH")
        plasmid = [g for g in groups.values() if g["grupo"] != "ipaH" and fnum(g["lecturas"]) > 0]
        n = fnum(ipah["lecturas"]) if ipah else 0
        total = ipah["reads_total"] if ipah else ""
        est = estados.get(sample, "")
        cls, texto = ESTADOS_IPAH[est]
        g = ginfo.get(sample, {})
        def par(i):
            if i == 0:   # lecturas de Escherichia/Shigella = asignadas + empatadas solo entre ellas
                return " · ".join(str(sum(g[m])) if m in g else "—" for m in ("BLASTn", "minimap2"))
            return " · ".join(str(g[m][1]) if m in g else "—" for m in ("BLASTn", "minimap2"))
        pl = ", ".join(f'{esc(x["grupo"])} ({esc(x["lecturas"])})' for x in plasmid) or "—"
        sombra = ' class="meta"' if est == "sin_es" else ""
        out.append(f'<tr{sombra}><td>{esc(etq(sample))}</td><td class="n">{esc(total)}</td>'
                   f'<td class="n">{par(0)}</td><td class="n">{par(1)}</td><td class="n">{int(n)}</td>'
                   f'<td class="n">{pct(ipah["identidad_media"]) if ipah and n else ""}</td>'
                   f'<td>{pl}</td><td><span class="tag {cls}">{texto}</span></td></tr>')
    out.append('</table>')
    out.append('<div class="note"><i>ipaH</i> detectado + genes del plásmido de invasión es lo esperable en <i>Shigella</i> '
               'o EIEC; con solo <i>ipaH</i> también cabe <i>Shigella</i> que perdió el plásmido. Confirmar siempre con '
               'cultivo o PCR. Los recuentos de <i>Escherichia/Shigella</i> son lecturas asignadas más lecturas '
               f'empatadas solo entre ellas. Umbral de la regla: {umbral} lecturas (parámetro '
               '<code>--ipah-min-reads</code>; valor inicial, a calibrar).</div>')
    return out


def compare_section(kraken_profile, panel_profiles, summaries):
    """Kraken2 frente a mapeo, especie por especie y muestra por muestra."""
    k = {}
    for r in kraken_profile:
        k.setdefault(r["sample"], {})[r["species"]] = fnum(r["kraken_fraction"])
    m = {}
    for r in panel_profiles:
        m.setdefault(r["sample"], {})[r["species"]] = r
    out = ['<h2>Comparación de métodos · Kraken2 frente a mapeo</h2>',
           '<p class="meta">Las dos columnas de porcentaje son sobre todas las lecturas de la muestra. «Solo Kraken2» '
           'puede ser una especie que no está en el panel o un falso positivo de k-meros; «solo mapeo» puede ser una '
           'especie que Kraken2 reparte entre otras. Donde coinciden las dos, la identificación es más sólida.</p>']
    for s in summaries:
        sample = s["sample"]
        sp_all = set(k.get(sample, {})) | set(m.get(sample, {}))
        if not sp_all:
            continue
        order = sorted(sp_all, key=lambda x: -max(k.get(sample, {}).get(x, 0), fnum(m.get(sample, {}).get(x, {}).get("fraction_reads"))))
        d = [f'<details><summary>{esc(etq(sample))} · Kraken2 frente a mapeo</summary><table>'
             '<tr><th>Especie</th><th class="n">Kraken2</th><th class="n">Mapeo</th><th class="n">Genoma ≥10×</th>'
             '<th>Acuerdo</th></tr>']
        for sp in order:
            kv = k.get(sample, {}).get(sp)
            mv = m.get(sample, {}).get(sp)
            if kv is not None and mv is not None:
                mf = fnum(mv["fraction_reads"])
                if kv > 0 and mf > 0 and max(kv, mf) / min(kv, mf) > 3:
                    tag, cls = "presente en ambos, abundancia distinta", "warn"
                else:
                    tag, cls = "coinciden", "ok"
            elif kv is not None:
                tag, cls = "solo Kraken2", "warn"
            else:
                tag, cls = "solo mapeo", "warn"
            d.append(f'<tr><td><i>{esc(sp)}</i></td><td class="n">{pct(kv, 2) if kv is not None else "—"}</td>'
                     f'<td class="n">{pct(mv["fraction_reads"], 2) if mv else "—"}</td>'
                     f'<td class="n">{pct(mv["breadth_10x"]) if mv else "—"}</td>'
                     f'<td><span class="tag {cls}">{tag}</span></td></tr>')
        d.append('</table></details>')
        out.append("".join(d))
    return out


# --- BLASTn (tercer método de la capa 2) ---------------------------------------------------------
def read_ambiguas_blast(folder):
    """{muestra: [(especies, lecturas)]} a partir de <muestra>.blast_ambiguas.tsv."""
    out = {}
    if folder.is_dir():
        for f in sorted(folder.glob("*.blast_ambiguas.tsv")):
            out[f.name[: -len(".blast_ambiguas.tsv")]] = [(r["especies"], r["lecturas"]) for r in read_tsv(f)]
    return out


def blast_section(summaries, profiles, ambiguas):
    by_sample = {}
    for r in profiles:
        by_sample.setdefault(r["sample"], []).append(r)
    dbs = sorted({s.get("database", "") for s in summaries if s.get("database")})
    out = ['<h2>Capa 2 · Perfil por BLASTn</h2>',
           '<p class="meta">Cada lectura se compara con BLASTn contra la base de datos'
           + (f' (<code>{esc(", ".join(dbs))}</code>)' if dbs else '') + ' y se asigna a la especie de su mejor hit. '
           'Un hit vale con identidad ≥ 80 %, cobertura de la lectura ≥ 65 % y longitud ≥ 200 nt (filtros del paper). '
           '<b>Ambiguas</b> = hits de dos o más especies casi igual de buenos (por ejemplo <i>E. coli</i> y '
           '<i>Shigella</i>): no se reparten. <b>Sin hit</b> = ningún hit pasa los filtros. Los porcentajes son sobre '
           'las lecturas enviadas a BLAST (si la muestra tiene más que el máximo configurado, se usan las primeras).</p>',
           '<table><tr><th>Muestra</th><th class="n">Lecturas</th><th class="n">Enviadas</th><th class="n">Asignadas</th>'
           '<th class="n">Ambiguas</th><th class="n">Sin hit</th><th>Especie principal</th><th class="n">% enviadas</th>'
           '<th>Avisos</th></tr>']
    for s in summaries:
        q = fnum(s["reads_queried"])
        warns = []
        if 0 < q < MIN_READS_PANEL:
            warns.append("pocas lecturas")
        if q and fnum(s["reads_ambiguous"]) / q > MAX_AMBIGUOUS_OK:
            warns.append(f"{pct(fnum(s['reads_ambiguous']) / q, 0)} ambiguas: la especie principal no es fiable")
        if s.get("status") not in ("ok", "") and not (warns and s["status"] == "sin_especies"):
            warns.append(s["status"])
        warn_html = " ".join(f'<span class="tag warn">{esc(w)}</span>' for w in warns)
        out.append(
            f'<tr><td>{esc(etq(s["sample"]))}</td><td class="n">{esc(s["reads_total"])}</td><td class="n">{esc(s["reads_queried"])}</td>'
            f'<td class="n">{pct(fnum(s["reads_assigned"]) / q) if q else ""}</td>'
            f'<td class="n">{pct(fnum(s["reads_ambiguous"]) / q) if q else ""}</td>'
            f'<td class="n">{pct(fnum(s["reads_nohit"]) / q) if q else ""}</td>'
            f'<td>{esc(s["top_species"] or "—")}</td>'
            f'<td class="n">{pct(s["top_fraction"]) if s["top_species"] else ""}</td><td>{warn_html}</td></tr>')
    out.append('</table>')
    dets = []
    for s in summaries:
        rows = by_sample.get(s["sample"], [])
        amb = ambiguas.get(s["sample"], [])
        if not rows and not amb:
            continue
        d = [f'<details><summary>{esc(etq(s["sample"]))} · perfil por BLASTn</summary><table>'
             '<tr><th>Especie</th><th class="n">Lecturas</th><th class="n">% enviadas</th>'
             '<th class="n">Identidad media</th><th class="n">Cobertura media de la lectura</th></tr>']
        for r in rows:
            d.append(f'<tr><td><i>{esc(r["species"])}</i></td><td class="n">{esc(r["reads"])}</td>'
                     f'<td class="n">{pct(r["fraction_reads"], 2)}</td><td class="n">{pct(r["mean_identity"])}</td>'
                     f'<td class="n">{pct(r["mean_coverage"])}</td></tr>')
        d.append('</table>')
        if amb:
            d.append('<p class="meta">Lecturas ambiguas (no se pudieron separar): '
                     + "; ".join(f'{esc(sp)}: {esc(n)}' for sp, n in amb[:5]) + '</p>')
        d.append('</details>')
        dets.append("".join(d))
    if dets:
        out.append(f'<details class="sub"><summary>Perfil por muestra ({len(dets)} muestras)</summary>' + "".join(dets) + '</details>')
    return out


def _grupo_especie(sp):
    """E. coli y Shigella no se separan por lecturas: cuentan como el mismo grupo al comparar métodos."""
    genero = (sp or "").split()[0] if sp else ""
    return "Escherichia/Shigella" if genero in ("Escherichia", "Shigella") else sp


# --- Regla ipaH: ¿los empates E. coli/Shigella cuentan como E. coli? -------------------------------
IPAH_MIN_GRUPO = 1500   # lecturas de Escherichia/Shigella a partir de las cuales un «ipaH no detectado» es fiable
                        # (≈ 80 % de probabilidad de ver ≥ 3 lecturas de ipaH en una Shigella pura; estimación).
                        # Se puede cambiar con --ipah-min-reads.


def _es_nucleo(sp):
    """E. coli y Shigella: genómicamente la misma especie; solo ipaH las separa. Otras Escherichia no."""
    return sp == "Escherichia coli" or sp.startswith("Shigella ")


def _empate_nucleo(especies):
    return all(_es_nucleo(x) for x in especies.split(" / "))


def lecturas_nucleo(asignadas, empates):
    """(lecturas asignadas a E. coli/Shigella, lecturas empatadas solo entre ellas) de un método y una muestra."""
    a = sum(n for sp, n in (asignadas or {}).items() if _es_nucleo(sp))
    t = sum(int(fnum(n)) for e, n in (empates or []) if _empate_nucleo(e))
    return a, t


ESTADOS_IPAH = {
    "resuelto": ("ok", "<i>ipaH</i> no detectado con lecturas suficientes: los empates cuentan como <i>E. coli</i>"),
    "poca": ("", "<i>ipaH</i> no detectado, pero pocas lecturas de <i>Escherichia</i>: empate sin resolver"),
    "trazas": ("", "trazas de <i>ipaH</i>: no concluyente, empate sin resolver"),
    "plasmido": ("warn", "genes del plásmido sin <i>ipaH</i>: revisar, empate sin resolver"),
    "shigella": ("warn", "posible <i>Shigella</i>/EIEC: confirmar; empate sin resolver"),
    "sin_es": ("", "sin <i>Escherichia</i>/<i>Shigella</i>"),
    "": ("", "sin datos de marcadores"),
}


def decision_ipah(groups, g_reads, umbral):
    """Estado de la muestra según ipaH. groups = {gen: fila del TSV de marcadores}; g_reads = lecturas de
    Escherichia/Shigella (el mejor de los métodos con empates)."""
    if not groups:
        return ""
    ipah = groups.get("ipaH")
    n = fnum(ipah["lecturas"]) if ipah else 0
    if ipah and ipah["estado"] == "detectado":
        return "shigella"
    if n > 0:
        return "trazas"
    if any(g["estado"] == "detectado" for k, g in groups.items() if k != "ipaH"):
        return "plasmido"
    if g_reads <= 0:
        return "sin_es"
    return "resuelto" if g_reads >= umbral else "poca"


def _lineas_top(prof_s, ties_s, den, estado):
    """Especies de un método y muestra, de más a menos abundantes. E. coli y Shigella se funden en una línea; si
    ipaH lo permite (estado «resuelto») se suman los empates entre ellas y la línea se llama Escherichia coli."""
    nucleo = {sp: fr for sp, fr in prof_s.items() if _es_nucleo(sp)}
    lin = [(sp, fr) for sp, fr in prof_s.items() if not _es_nucleo(sp)]
    frac = sum(nucleo.values())
    if estado == "resuelto" and den:
        frac += sum(int(fnum(n)) for e, n in ties_s if _empate_nucleo(e)) / den
    if frac > 0 and (nucleo or not den or frac * den >= MIN_INFORMADA):
        if estado == "resuelto" or len(nucleo) <= 1 and nucleo:
            nombre = "Escherichia coli" if estado == "resuelto" else next(iter(nucleo))
        else:
            nombre = "Escherichia / Shigella"
        lin.append((nombre, frac))
    return sorted(lin, key=lambda x: -x[1])


def _nota_empate(ties_s, den, estado):
    if not ties_s or not den:
        return ""
    nuc = sum(int(fnum(n)) for e, n in ties_s if _empate_nucleo(e))
    otros = sum(int(fnum(n)) for e, n in ties_s) - nuc
    partes = []
    if nuc >= MIN_INFORMADA_EMPATE:
        if estado == "resuelto":
            partes.append(f"{nuc} lect. empatadas <i>E. coli</i>/<i>Shigella</i> → <i>E. coli</i> (ipaH −)")
        else:
            partes.append(f"{nuc} lect. empatadas <i>E. coli</i>/<i>Shigella</i>, sin resolver")
    if otros / den >= 0.10:
        partes.append(f"{pct(otros / den, 0)} en otros empates (ver detalle)")
    return "".join(f'<div class="meta nota">{x}</div>' for x in partes)


MIN_INFORMADA_EMPATE = 10
MIN_MARCADOR = 3   # lecturas de ipaH para decir «detectado» (igual que marker_min_reads)


# --- Respuesta del artículo (cultivo de referencia) ----------------------------------------------
ETIQUETAS = {}   # {muestra: etiqueta corta}, se rellena en main() con los metadatos
METODOS = {}     # {muestra: método de extracción}, también desde los metadatos
METODO_OPTIMO = "M-BB-NB"   # el método optimizado del paper (M+BB+NB)


def es_optimizado(sample):
    """True si la muestra se extrajo con el método optimizado (metadatos; si faltan, la etiqueta)."""
    m = METODOS.get(sample)
    if m is None:
        mm = re.match(r"^[A-Z]+[0-9]+_[0-9]+_(.+)-[0-9]+$", sample)
        m = mm.group(1) if mm else ""
    return m.replace(" ", "").replace("+", "-").upper() == METODO_OPTIMO


def etq_html(sample):
    """Etiqueta en dos líneas para las tablas anchas: «P9 · HL-NB» y debajo el run."""
    t = etq(sample)
    if " · " in t:
        a, b = t.rsplit(" · ", 1)
        return f'<b>{esc(a)}</b><div class="meta">{esc(b)}</div>'
    return esc(t)


def etq(sample):
    """Etiqueta que se ve en el informe: «P<paciente> · <método> · <run>». Solo cambia lo que se muestra:
    los ficheros y las tablas originales siguen con el nombre completo de la muestra."""
    if sample in ETIQUETAS:
        return ETIQUETAS[sample]
    m = re.match(r"^([A-Z]+[0-9]+)_[0-9]+_(.+)-([0-9]+)$", sample)
    return f"P{int(m.group(3))} · {m.group(2)} · {m.group(1)}" if m else sample


def _num_muestra(sample):
    m = re.search(r"(\d+)$", sample)
    return int(m.group(1)) if m else None


def _lista(x):
    return [s.strip() for s in (x or "").split(";") if s.strip()]


def cargar_respuesta(samples, tsv_articulo, tsv_meta):
    """{muestra: respuesta}. Con fila en respuesta_articulo.tsv (Fig. 2 del paper) la lista de especies es
    completa; si no, solo se conoce el organismo principal del cultivo que da ENA (Scientific_Name)."""
    art = {}
    if tsv_articulo and tsv_articulo.is_file():
        for r in read_tsv(tsv_articulo):
            if str(r.get("muestra", "")).strip().isdigit():
                art[int(r["muestra"])] = r
    ena = {}
    if tsv_meta and tsv_meta.is_file():
        for r in read_tsv(tsv_meta):
            ena[r["sample"]] = r
    out = {}
    for s in samples:
        meta = ena.get(s, {})
        num = int(meta["muestra_paciente"]) if str(meta.get("muestra_paciente", "")).isdigit() else _num_muestra(s)
        especie_ena = (meta.get("especie_cultivo") or "").strip()
        a = art.get(num)
        if a:
            out[s] = {"num": num, "completa": True, "negativa": a.get("negativa", "").strip().lower() in ("si", "sí", "yes"),
                      "cultivo": _lista(a.get("cultivo")), "solo_mngs": _lista(a.get("solo_mngs")),
                      "fallo_mngs": _lista(a.get("fallo_mngs")), "ena": especie_ena, "nota": (a.get("nota") or "").strip(),
                      "fuente": (a.get("fuente") or "").strip()}
        elif especie_ena:
            out[s] = {"num": num, "completa": False, "negativa": False, "cultivo": [especie_ena], "solo_mngs": [],
                      "fallo_mngs": [], "ena": especie_ena, "nota": "", "fuente": "ENA"}
    return out


def _marca(sp, resp):
    """✓ coincide con el cultivo (o con lo que el paper detectó de más), ✗ no coincide, ? no se puede saber."""
    if not resp:
        return ""
    if not sp:
        return "✓" if resp["negativa"] else ""
    if resp["negativa"]:
        return "✗"
    grupos = {_grupo_especie(x) for x in resp["cultivo"] + resp["solo_mngs"]}
    if _grupo_especie(sp) in grupos:
        return "✓"
    return "✗" if resp["completa"] else "?"


def _marca_html(m):
    if m == "✓":
        return ' <span class="tag ok">✓</span>'
    if m == "✗":
        return ' <span class="tag warn">✗</span>'
    if m == "?":
        return ' <span class="tag" title="ENA solo da el organismo principal del cultivo">?</span>'
    return ""


def _celda_respuesta(resp):
    if not resp:
        return '<td class="meta">—</td>'
    if resp["negativa"]:
        txt = '<span class="tag ok">cultivo negativo</span>'
    elif resp["completa"]:
        txt = "<i>" + ", ".join(esc(x) for x in resp["cultivo"]) + "</i>"
        if resp["fallo_mngs"]:
            txt += ('<div class="meta">su mNGS no vio: <i>' + ", ".join(esc(x) for x in resp["fallo_mngs"]) + "</i></div>")
        if resp["solo_mngs"]:
            txt += ('<div class="meta">además, solo su mNGS: <i>' + ", ".join(esc(x) for x in resp["solo_mngs"]) + "</i></div>")
        if resp["ena"] and resp["ena"] not in resp["cultivo"] + resp["solo_mngs"]:
            txt += f'<div class="meta">ENA: <i>{esc(resp["ena"])}</i></div>'
    else:
        txt = (f'<i>{esc(resp["ena"])}</i> <span class="tag enaonly" title="ENA da solo el organismo principal del '
               'cultivo; este paciente no está en la lista completa de Supplementary Data 2">solo ENA</span>')
    if resp["nota"]:
        txt += f'<div class="meta">{esc(resp["nota"])}</div>'
    return f"<td>{txt}</td>"


CAPAS = {1: ("Quitar lecturas humanas", "fracción humana por muestra"),
         2: ("Perfil taxonómico", "especies por muestra: Kraken2, mapeo, BLASTn, marcadores y comparación de métodos"),
         3: ("Especies pedidas", "cobertura por mapeo contra su referencia"),
         4: ("Resistoma", "genes de resistencia, especie portadora y antibiograma del paper"),
         5: ("Mutaciones puntuales", "resistencia por cambio de aminoácido (quinolonas…) en las especies presentes")}


def unfold(parts):
    """Sección sola dentro de una capa: sin el título propio (ya lo da la capa) y sin segundo desplegable."""
    if not parts:
        return parts
    m = re.match(r"<h2>(.*?)</h2>", parts[0], re.S)
    if not m:
        return parts
    return [parts[0][m.end():]] + [p.replace("<h2>", "<h3>").replace("</h2>", "</h3>") for p in parts[1:]]


def capa_details(n, partes, n_muestras=0):
    """Una capa entera como desplegable cerrado, con su número y nombre."""
    if not partes:
        return []
    nombre, desc = CAPAS[n]
    resumen = f"{desc}" + (f" · {n_muestras} muestras" if n_muestras else "")
    # dentro de la capa los apartados no repiten «Capa N · »
    partes = [re.sub(r"<summary>Capa \d · ", "<summary>", x) for x in partes]
    return ([f'<details class="capa" id="capa{n}"><summary><b>Capa {n} · {esc(nombre)}</b>'
             f'<span class="meta">{esc(resumen)}</span></summary>'] + partes + ["</details>"])


BARRA = ('<div class="barra"><button type="button" onclick="document.querySelectorAll(\'details.capa\')'
         '.forEach(function(d){d.open=true})">Abrir todas las capas</button>'
         '<button type="button" onclick="document.querySelectorAll(\'details\')'
         '.forEach(function(d){d.open=false})">Cerrar todo</button></div>')


def fold(parts, abierto=False):
    """Convierte una sección (lista de trozos HTML cuyo primer trozo empieza por <h2>) en un desplegable."""
    if not parts:
        return parts
    m = re.match(r"<h2>(.*?)</h2>", parts[0], re.S)
    if not m:
        return parts
    resto = [p.replace("<h2>", "<h3>").replace("</h2>", "</h3>") for p in parts[1:]]
    return ([f'<details class="seccion"{" open" if abierto else ""}><summary>{m.group(1)}</summary>', parts[0][m.end():]]
            + resto + ["</details>"])


def _discordantes(metodos, muestras, respuesta):
    """Sección plegada: muestras cuya especie mayoritaria (≥ 2 de los métodos coinciden) no está en la respuesta del
    artículo, y muestras sin mayoría. Usa los mismos datos que la tabla comparativa; no lee ningún fichero nuevo."""
    distintas, sin_may, total = [], [], 0
    for s in muestras:
        resp = respuesta.get(s)
        if not resp or not resp["completa"]:
            continue          # sin la lista completa del paper no se puede juzgar
        total += 1
        tops = {nombre: t.get(s, ("", 0.0)) for nombre, t, _ in metodos}
        por_grupo = {}
        for nombre, (sp, _fr) in tops.items():
            if sp:
                por_grupo.setdefault(_grupo_especie(sp), []).append(sp)
        mejor = max(por_grupo.values(), key=len, default=[])
        mayoritaria = mejor[0] if len(mejor) >= 2 else ""
        validas = {_grupo_especie(x) for x in resp["cultivo"] + resp["solo_mngs"]}
        if mayoritaria:
            if resp["negativa"] or _grupo_especie(mayoritaria) not in validas:
                distintas.append((s, tops, mayoritaria, resp, ""))
        elif not resp["negativa"]:
            n_inf = sum(1 for sp, _ in tops.values() if sp)
            motivo = ("ningún método informa especie" if n_inf == 0 else
                      f"solo {[n for n, (sp, _) in tops.items() if sp][0]} informa" if n_inf == 1 else
                      "los métodos dicen especies distintas")
            sin_may.append((s, tops, "", resp, motivo))

    def tabla(filas, extra):
        cab = ('<tr><th>Muestra</th>' + "".join(f'<th>{esc(m[0])}</th>' for m in metodos)
               + f'<th>{extra}</th><th>Respuesta del artículo</th></tr>')
        out_t = ['<table class="cmp">' + cab]
        for s, tops, may, resp, motivo in filas:
            cel = "".join(f'<td class="cm"><i>{esc(sp)}</i><div class="meta">{pct(fr)}</div></td>' if sp
                          else '<td class="meta">—</td>' for sp, fr in (tops[m[0]] for m in metodos))
            ult = f'<td><i>{esc(may)}</i></td>' if may else f'<td class="meta">{esc(motivo)}</td>'
            clase = ' class="multi"' if es_optimizado(s) else ''
            out_t.append(f'<tr{clase}><td>{etq_html(s)}</td>{cel}{ult}{_celda_respuesta(resp)}</tr>')
        out_t.append('</table>')
        return "".join(out_t)

    out = [f'<details class="seccion"><summary>Muestras donde la especie mayoritaria no coincide con el paper '
           f'({len(distintas)} distintas, {len(sin_may)} sin mayoría, de {total})</summary>',
           '<p class="meta">«Mayoritaria» = la especie en la que coinciden al menos 2 de los métodos (<i>Escherichia</i> y '
           '<i>Shigella</i> cuentan como una). Se compara con el cultivo del paper y lo que su mNGS detectó de más. '
           'Solo entran las muestras con la lista completa del paper. Los datos son los de la tabla de arriba.</p>']
    out.append('<h3>Mayoritaria distinta del paper</h3>' + (tabla(distintas, "Mayoritaria") if distintas
                                                          else '<p class="meta">Ninguna.</p>'))
    out.append('<h3>Sin mayoría</h3>' + (tabla(sin_may, "Motivo") if sin_may else '<p class="meta">Ninguna.</p>'))
    out.append('</details>')
    return out


def compare3_section(kraken_sum, kraken_profile, panel_sum, panel_profiles, blast_sum, blast_profiles, respuesta=None,
                     extra=None):
    """Kraken2, mapeo y BLASTn, muestra por muestra, con la respuesta del artículo en la última columna."""
    respuesta = respuesta or {}
    extra = extra or {}
    estados = extra.get("estados", {})     # {muestra: estado según ipaH}
    ties = extra.get("ties", {})           # {método: {muestra: [(especies, lecturas)]}}
    dens = extra.get("dens", {})           # {método: {muestra: lecturas del denominador}}
    rank = {}                              # {método: {muestra: [(especie, fracción)]}} (las 3 primeras se muestran)
    metodos = []  # (nombre, {muestra: (especie principal, fracción)}, {muestra: {especie: fracción}})
    kp, mp, bp = {}, {}, {}
    for r in kraken_profile:
        kp.setdefault(r["sample"], {})[r["species"]] = fnum(r["kraken_fraction"])
    for r in panel_profiles:
        mp.setdefault(r["sample"], {})[r["species"]] = fnum(r["fraction_reads"])
    for r in blast_profiles:
        bp.setdefault(r["sample"], {})[r["species"]] = fnum(r["fraction_reads"])
    for nombre, summ, prof in (("Kraken2", kraken_sum, kp), ("minimap2", panel_sum, mp), ("BLASTn", blast_sum, bp)):
        if summ:
            tops, rk = {}, {}
            for s_ in summ:
                sid = s_["sample"]
                lin = _lineas_top(prof.get(sid, {}), ties.get(nombre, {}).get(sid, []),
                                  dens.get(nombre, {}).get(sid, 0), estados.get(sid, ""))
                rk[sid] = lin
                tops[sid] = lin[0] if lin else ("", 0.0)
            rank[nombre] = rk
            metodos.append((nombre, tops, prof))
    n = len(metodos)
    muestras = []
    for _, tops, _ in metodos:
        for s in tops:
            if s not in muestras:
                muestras.append(s)
    hay_resp = any(s in respuesta for s in muestras)

    # Aciertos frente a la respuesta, solo en muestras donde la lista del cultivo es completa
    marcas = {nombre: {"✓": 0, "✗": 0} for nombre, _, _ in metodos}
    for s in muestras:
        r = respuesta.get(s)
        if r and r["completa"]:
            for nombre, tops, _ in metodos:
                if s in tops:
                    m = _marca(tops[s][0], r)
                    if m in ("✓", "✗"):
                        marcas[nombre][m] += 1
    hay_multi = any(es_optimizado(m_) for m_ in muestras)
    resumen = ""
    if any(sum(v.values()) for v in marcas.values()):
        resumen = ('<p class="meta"><b>Coincidencia con la respuesta del artículo</b> ('
                   'la especie principal de cada método frente a lo que el cultivo, o su mNGS, encontró en la muestra): '
                   + " · ".join(f'{esc(nombre)} {v["✓"]} de {v["✓"] + v["✗"]}' for nombre, v in marcas.items()
                                if v["✓"] + v["✗"]) + '.</p>')

    out = ['<h2>Comparación de métodos · Kraken2, mapeo y BLASTn</h2>',
           '<p class="meta">Tres formas independientes de mirar las mismas lecturas: k-meros (Kraken2), alineamiento '
           'contra un panel (minimap2) y BLASTn. Donde coinciden los tres, la identificación es más sólida; donde '
           'discrepan, conviene mirar la lista de especies de la muestra. <i>Escherichia</i> y <i>Shigella</i> cuentan '
           'como el mismo grupo y sus empates se leen según el estudio de <i>ipaH</i> de más arriba. Cada método muestra sus '
           f'{TOP_N} especies más abundantes (con el mínimo de {MIN_INFORMADA} lecturas) y cada una se compara con el paper. Los porcentajes no son '
           'estrictamente comparables entre métodos (cada uno tiene sus filtros); lo que se compara es qué especies salen.'
           + (' La última columna es la respuesta del artículo: el cultivo (MALDI-TOF) de cada paciente según '
              'los Supplementary Data 1 y 2 del paper, con lo que su mNGS no vio o detectó de más. '
              '<b>✓</b> = la especie principal del método está en esa respuesta; <b>✗</b> = no está'
              '; <b>?</b> = solo se conoce el organismo principal de ENA (etiqueta «solo ENA»: pacientes que no están en esa tabla).' if hay_resp else '') + '</p>',
           resumen,
           ('<p class="meta"><span class="leyenda-multi"></span>Fondo violeta: muestras con el método de extracción '
            'optimizado del paper (M+BB+NB).</p>' if hay_multi else ''),
           '<table class="cmp"><tr><th>Muestra</th>' + "".join(f'<th>{esc(m[0])}</th>' for m in metodos) + '<th>Acuerdo</th>'
           + ('<th>Respuesta del artículo</th>' if hay_resp else '') + '</tr>']
    for s in muestras:
        resp = respuesta.get(s)
        cells, tops_norm = [], {}
        for nombre, tops, _ in metodos:
            lin = rank[nombre].get(s, [])
            if lin:
                cuerpo = "".join(f'<div class="tl"><i>{esc(sp_)}</i><div class="meta">{pct(fr_)}{_marca_html(_marca(sp_, resp))}</div></div>'
                                 for sp_, fr_ in lin[:TOP_N])
                nota = _nota_empate(ties.get(nombre, {}).get(s, []), dens.get(nombre, {}).get(s, 0), estados.get(s, ""))
                cells.append(f'<td class="cm">{cuerpo}{nota}</td>')
                tops_norm[nombre] = _grupo_especie(lin[0][0])
            else:
                nota = _nota_empate(ties.get(nombre, {}).get(s, []), dens.get(nombre, {}).get(s, 0), estados.get(s, ""))
                cells.append(f'<td class="cm meta">—{_marca_html(_marca("", resp))}{nota}</td>')
        vals = set(tops_norm.values())
        if not tops_norm:
            tag, cls = "ninguno informa especie", ""
        elif len(vals) == 1 and len(tops_norm) == n:
            tag, cls = f"coinciden los {n}", "ok"
        elif len(vals) == 1:
            tag, cls = f"coinciden {len(tops_norm)} de {n}", "warn"
        else:
            tag, cls = "discrepan", "warn"
        multi = ' class="multi"' if es_optimizado(s) else ''
        out.append(f'<tr{multi}><td>{etq_html(s)}</td>{"".join(cells)}<td><span class="tag {cls}">{tag}</span></td>'
                   + (_celda_respuesta(resp) if hay_resp else '') + '</tr>')
    out.append('</table>')
    if hay_resp:
        out += _discordantes(metodos, muestras, respuesta)
    for s in muestras:
        resp = respuesta.get(s)
        sp_all = set()
        for _, _, prof in metodos:
            sp_all |= set(prof.get(s, {}))
        if resp:
            sp_all |= set(resp["cultivo"] + resp["solo_mngs"])
        if not sp_all:
            continue
        order = sorted(sp_all, key=lambda x: -max(prof.get(s, {}).get(x, 0) for _, _, prof in metodos))[:15]
        if resp:  # las especies de la respuesta se muestran siempre, aunque ningún método las vea
            order += [x for x in resp["cultivo"] + resp["solo_mngs"] if x not in order]
        d = [f'<details><summary>{esc(etq(s))} · especies por método</summary><table>'
             '<tr><th>Especie</th>' + "".join(f'<th class="n">{esc(m[0])}</th>' for m in metodos) + '<th>Acuerdo</th>'
             + ('<th>Artículo</th>' if resp else '') + '</tr>']
        for sp in order:
            vistos = [m[0] for m in metodos if sp in m[2].get(s, {})]
            if len(vistos) == n:
                tag, cls = f"los {n} la ven", "ok"
            elif len(vistos) == 1:
                tag, cls = f"solo {vistos[0]}", "warn"
            elif not vistos:
                tag, cls = "ningún método", "warn"
            else:
                tag, cls = " + ".join(vistos), "warn"
            cols = "".join(f'<td class="n">{pct(m[2][s][sp], 2) if sp in m[2].get(s, {}) else "—"}</td>' for m in metodos)
            art = ""
            if resp:
                if sp in resp["fallo_mngs"]:
                    art = '<span class="tag ok">cultivo</span> <span class="tag warn">su mNGS no la vio</span>'
                elif sp in resp["cultivo"]:
                    art = '<span class="tag ok">cultivo</span>' + ("" if resp["completa"] else ' <span class="meta">(ENA)</span>')
                elif sp in resp["solo_mngs"]:
                    art = '<span class="tag">solo su mNGS</span>'
            d.append(f'<tr><td><i>{esc(sp)}</i></td>{cols}<td><span class="tag {cls}">{esc(tag)}</span></td>'
                     + (f'<td>{art}</td>' if resp else '') + '</tr>')
        d.append('</table>')
        emp = [(nombre, ties.get(nombre, {}).get(s, []), dens.get(nombre, {}).get(s, 0)) for nombre, _, _ in metodos]
        emp = [(nm, t, dn) for nm, t, dn in emp if t and dn]
        if emp:
            d.append('<p class="meta">Empates: lecturas que no se pudieron asignar a una sola especie (varias con un '
                     'bitscore/alineamiento casi igual). Se muestran los 10 mayores por método.</p>'
                     '<table><tr><th>Método</th><th>Especies empatadas</th><th class="n">Lecturas</th><th class="n">%</th></tr>')
            for nm, t, dn in emp:
                for e, nlec in sorted(t, key=lambda x: -int(fnum(x[1])))[:10]:
                    d.append(f'<tr><td>{esc(nm)}</td><td><i>{esc(e)}</i></td><td class="n">{int(fnum(nlec))}</td>'
                             f'<td class="n">{pct(fnum(nlec) / dn, 1)}</td></tr>')
            d.append('</table>')
        d.append('</details>')
        out.append("".join(d))
    return out


def parse_kraken_report(path):
    """Informe de Kraken2 -> dict con totales y filas. None si no existe."""
    if not path.is_file():
        return None
    unclassified = root = 0
    species, above = [], []
    species_reads, species_domain = {}, {}
    stack = []  # (profundidad, rango, nombre) de los ancestros, por la sangría del informe
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            clade, direct, rank, name = int(parts[1]), int(parts[2]), parts[3].strip(), parts[5].strip()
            depth = (len(parts[5]) - len(parts[5].lstrip(" "))) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            stack.append((depth, rank, name))
            if rank == "U":
                unclassified = clade
            elif rank == "R" and parts[4].strip() == "1":
                root = clade
                if direct:
                    above.append((name, "raíz", direct))
            elif rank == "S":
                family = next((n for _, r, n in reversed(stack) if r == "F"), "")
                species.append((name, clade, family))
                species_reads[name] = clade
                # el dominio se reconoce por el nombre: en las bases nuevas Bacteria/Eukaryota no llevan el rango «D»
                species_domain[name] = next((n for _, r, n in reversed(stack)
                                             if n in ("Bacteria", "Archaea", "Eukaryota", "Viruses")), "")
            elif direct and not rank.startswith("S"):
                above.append((name, rank, direct))
    return {"total": unclassified + root, "classified": root, "unclassified": unclassified,
            "species_total": sum(c for _, c, _f in species),
            "family": {n: f for n, _c, f in species},
            "species_reads": species_reads, "species_domain": species_domain, "above": sorted(above, key=lambda x: -x[2])}


MAX_AMBIGUOUS_OK = 0.30     # más lecturas ambiguas que esto: el reparto entre especies del panel no es fiable
MIN_READS_FOR_PROFILE = 100  # por debajo no se dibuja barra: con tan pocas lecturas no hay composición interpretable
COLOR_MIN_FRACTION = 0.01   # solo las especies con >= 1 % de las lecturas llevan color en la barra
SIBLING_MAX_RATIO = 0.02    # misma familia que la dominante y < 2 % de sus lecturas -> «sin confirmar»

RANK_NAMES = {"G": "género", "F": "familia", "O": "orden", "C": "clase", "P": "filo", "D": "dominio",
              "K": "reino", "R": "raíz"}


def seg(color, fraction, title):
    return (color, fraction, title)


MIN_INFORMADA = 10   # el mínimo que aplican hoy los tres métodos en la comparativa
TOP_N = 3            # especies más abundantes que se muestran por método en la tabla «sin mínimo»


def _sp_completa(sp):
    """False para abreviaturas del paper sin especie («K. sp.», «A. sp.»): no se pueden buscar por nombre."""
    p = sp.split()
    return len(p) >= 2 and p[1] not in ("sp.", "spp.") and not p[0].endswith(".")   # «C. nuruki» tampoco


def _abrev(sp):
    p = sp.split()
    return f"{p[0][0]}. {' '.join(p[1:])}" if len(p) >= 2 else sp


def _lecturas_sp(sp, lect):
    """Lecturas de una especie en {especie: lecturas}; Escherichia y Shigella se suman (mismo grupo)."""
    g = _grupo_especie(sp)
    if g == "Escherichia/Shigella":
        return sum(n for k, n in lect.items() if _grupo_especie(k) == g)
    return lect.get(sp, 0)


def _ranking(lect, euc):
    """[(especie, lecturas, es_eucariota)] de más a menos lecturas (empates por nombre), sin ningún mínimo."""
    filas = [(k, n, False) for k, n in lect.items()] + [(k, n, True) for k, n in euc.items()]
    return sorted(filas, key=lambda x: (-x[1], x[0]))


def read_todas(d, sufijo):
    """{muestra: {especie: lecturas}} desde los ficheros «sin mínimo» (<muestra><sufijo>), si existen."""
    out = {}
    if d.is_dir():
        for p in sorted(d.glob(f"*{sufijo}")):
            out[p.name[:-len(sufijo)]] = {r["species"]: int(r["reads"]) for r in read_tsv(p)}
    return out


def sin_minimo_section(samples, tax_dir, respuesta, otros=None):
    """Tabla aparte, sin ningún mínimo de lecturas (como el paper): por muestra y método, las TOP_N especies más
    abundantes (de más a menos), cuáles están en la respuesta del artículo y dónde quedan las que faltan.
    Kraken2 sale de su informe completo; minimap2 y BLASTn de los ficheros «sin mínimo» si existen (otros)."""
    otros = otros or {}
    cult = [s for s in samples if respuesta.get(s) and respuesta[s]["completa"]]
    if not cult:
        return []
    kr, kr_euc = {}, {}
    for s in samples:
        rep_k = parse_kraken_report(tax_dir / f"{s}.kraken2.report.txt")
        if not rep_k:
            continue
        dom = rep_k["species_domain"]
        kr[s] = {n: c for n, c in rep_k["species_reads"].items() if dom.get(n) in ("Bacteria", "Archaea")}
        kr_euc[s] = {n: c for n, c in rep_k["species_reads"].items()
                     if dom.get(n) == "Eukaryota" and n != "Homo sapiens"}
    metodos = [("Kraken2", kr, kr_euc), ("minimap2", otros.get("minimap2", {}), {}), ("BLASTn", otros.get("BLASTn", {}), {})]

    tot = {m: {"n": 0, "r10": 0, "r1": 0, "ruido1": 0, "ruido10": 0} for m, _, _ in metodos}
    sin = '<td class="cm"><span class="r0" title="sin datos de este método">—</span></td>'
    filas = []
    for s in cult:
        r = respuesta[s]
        en_resp = list(r["cultivo"]) + [x for x in r["solo_mngs"] if x not in r["cultivo"]]
        grupos = {_grupo_especie(x) for x in en_resp}
        multi = " multi" if es_optimizado(s) else ""
        rank = {m: _ranking(d[s], e.get(s, {})) for m, d, e in metodos if s in d}

        for m, d, _e in metodos:   # recuento para el resumen (solo bacterias, como la comparativa)
            if s not in d:
                continue
            for sp in r["cultivo"]:
                if _sp_completa(sp):
                    n = _lecturas_sp(sp, d[s])
                    tot[m]["n"] += 1
                    tot[m]["r1"] += n >= 1
                    tot[m]["r10"] += n >= MIN_INFORMADA
            ruido = [n for k, n in d[s].items() if _grupo_especie(k) not in grupos]
            tot[m]["ruido1"] += len(ruido)
            tot[m]["ruido10"] += sum(1 for n in ruido if n >= MIN_INFORMADA)

        def celda(m, i):
            if m not in rank or i >= len(rank[m]):
                return sin
            sp, n, euc = rank[m][i]
            marca = ('<span class="tag ok">✓</span>' if _grupo_especie(sp) in grupos
                     else '<span class="tag warn">✗</span>')
            etiqueta = ' <span class="tag" title="eucariota (no es bacteria)">euc.</span>' if euc else ""
            return (f'<td class="cm"><i>{esc(sp)}</i>{etiqueta}<div class="meta">'
                    f'<span class="{"r1" if n < MIN_INFORMADA else "r2"}">{n}</span> {marca}</div></td>')

        n_fil = TOP_N + 1
        ra = _celda_respuesta(r).replace("<td", f'<td rowspan="{n_fil}"', 1)
        for i in range(TOP_N):
            ini = (f'<td class="rs" rowspan="{n_fil}"><b>{esc(etq(s).rsplit(" · ", 1)[0])}</b>'
                   f'<div class="meta">{esc(etq(s).rsplit(" · ", 1)[-1])}</div></td>') if i == 0 else ""
            filas.append(f'<tr class="{multi.strip()}">{ini}<td class="p">#{i + 1}</td>'
                         + "".join(celda(m, i) for m, _, _ in metodos) + (ra if i == 0 else "") + '</tr>')
        fuera = []
        for m, d, _e in metodos:
            if m not in rank:
                fuera.append('<td class="meta">—</td>')
                continue
            top_g = {_grupo_especie(k) for k, _n, _x in rank[m][:TOP_N]}
            partes = []
            for sp in en_resp:
                if not _sp_completa(sp) or _grupo_especie(sp) in top_g:
                    continue
                n = _lecturas_sp(sp, d[s])
                pos = next((j + 1 for j, (k, _n, _x) in enumerate(rank[m]) if _grupo_especie(k) == _grupo_especie(sp)), None)
                partes.append(f'<i>{esc(_abrev(sp))}</i> {n}' + (f' (#{pos})' if pos and n else ""))
            fuera.append(f'<td class="meta">{" · ".join(partes) or "—"}</td>')
        filas.append(f'<tr class="fuera{multi}"><td class="pf meta" title="especies de la respuesta del artículo que no han entrado en el top {TOP_N}">fuera del top {TOP_N}</td>'
                     + "".join(fuera) + '</tr>')

    resumen = [f'{m}: con mínimo de {MIN_INFORMADA} {t["r10"]} de {t["n"]} → sin mínimo {t["r1"]} de {t["n"]}'
               for m, t in tot.items() if t["n"]]
    ruido = [f'{m} {t["ruido1"]} ({t["ruido10"]} con ≥ {MIN_INFORMADA})' for m, t in tot.items() if t["n"]]
    pendientes = [m for m, d, _e in metodos if not d]
    return ['<h2>Sensibilidad · sin mínimo de lecturas</h2>',
            f'<p class="meta">Para cada muestra, las <b>{TOP_N} especies más abundantes de cada método</b>, de más a menos '
            'lecturas y <b>sin ningún mínimo</b>, como hace el paper. <span class="tag ok">✓</span> la especie está en la '
            'respuesta del artículo (cultivo MALDI-TOF, Supplementary Data 2, más lo que solo detectó su mNGS); '
            '<span class="tag warn">✗</span> no está. Debajo, las especies de esa respuesta que no han entrado en el top, '
            'con sus lecturas y su puesto entre paréntesis. '
            f'<span class="r2">≥ {MIN_INFORMADA}</span> ya se informaba así; <span class="r1">1–{MIN_INFORMADA - 1}</span> '
            'solo aparece al quitar el mínimo. <i>Escherichia</i> y <i>Shigella</i> se suman. En Kraken2 también salen los '
            'eucariotas distintos de <i>Homo sapiens</i> (levaduras, etc.), con la etiqueta <span class="tag">euc.</span>; '
            'los virus no se cuentan. Solo pacientes con la lista completa del cultivo.</p>',
            ('<p class="meta"><b>Especies del cultivo recuperadas:</b> ' + " · ".join(resumen) + '. '
             '<b>Especies de más (bacterias que no están en la respuesta, con ≥ 1 lectura):</b> ' + " · ".join(ruido) + '.</p>')
            if resumen else '',
            (f'<p class="meta">Sin datos todavía: {", ".join(pendientes)} (necesitan la salida sin mínimo; se muestran como —).</p>'
             if pendientes else ''),
            '<table class="sm"><tr><th>Muestra</th><th></th><th>Kraken2</th><th>minimap2</th><th>BLASTn</th>'
            '<th>Respuesta del artículo</th></tr>' + "".join(filas) + '</table>']


def layer2_section(summaries, profile, tax_dir):
    by_sample = {}
    for r in profile:
        by_sample.setdefault(r["sample"], []).append(r)
    reports = {s["sample"]: parse_kraken_report(tax_dir / f'{s["sample"]}.kraken2.report.txt') for s in summaries}

    # Colores: las 3 especies principales de cada muestra (y luego las más abundantes), máximo la paleta
    totals = {}
    for r in profile:
        if fnum(r["kraken_fraction"]) >= COLOR_MIN_FRACTION:
            totals[r["species"]] = totals.get(r["species"], 0.0) + fnum(r["kraken_fraction"])
    wanted = [sp for sp, _ in sorted(totals.items(), key=lambda kv: -kv[1])]
    color = {sp: PALETTE[i] for i, sp in enumerate(wanted[:len(PALETTE)])}

    out = ['<h2>Capa 2 · Perfil taxonómico (Kraken2)</h2>',
           '<p class="meta">Kraken2 sobre las lecturas que quedan tras quitar el humano. <b>Lecturas</b> = lecturas que '
           'entran en esta capa. <b>% del total</b> = lecturas de la especie principal sobre todas esas lecturas '
           '(las sin clasificar cuentan en el total). Cada barra suma el 100 % de las lecturas de la muestra.</p>']
    legend = [f'<span><b style="background:{c}"></b>{esc(sp)}</span>' for sp, c in color.items()]
    legend += [f'<span><b style="background:{OTHER_COLOR}"></b>otras especies</span>',
               f'<span><b style="background:{ABOVE_COLOR}"></b>asignadas a género o nivel superior (sin llegar a especie)</span>',
               f'<span><b style="background:{UNCLASSIFIED_COLOR};border:1px solid #c5ccd1"></b>sin clasificar</span>']
    out.append(f'<div class="legend">{"".join(legend)}</div>')

    out.append('<table><tr><th>Muestra</th><th>Tipo</th><th class="n">Lecturas</th><th class="n">Clasificadas</th>'
               '<th>Composición (100 %)</th><th>Especie principal</th><th class="n">% del total</th><th>Avisos</th></tr>')
    detail = []
    for s in summaries:
        name = s["sample"]
        rep = reports.get(name)
        total = fnum(s["reads_total"])
        rows = sorted(by_sample.get(name, []), key=lambda r: -fnum(r["kraken_fraction"]))
        classified = (rep["classified"] / rep["total"]) if rep and rep["total"] else fnum(s["classified_fraction"])
        species_total = (rep["species_total"] / rep["total"]) if rep and rep["total"] else None
        segs, colored = [], 0.0
        for r in rows:
            fr = fnum(r["kraken_fraction"])
            if r["species"] in color and fr >= COLOR_MIN_FRACTION:
                segs.append(seg(color[r["species"]], fr, f'{r["species"]}: {pct(fr)}'))
                colored += fr
        if species_total is not None:
            segs.append(seg(OTHER_COLOR, max(0.0, species_total - colored), f"otras especies (<1 % cada una): {pct(max(0.0, species_total - colored))}"))
            segs.append(seg(ABOVE_COLOR, max(0.0, classified - species_total),
                            f"sin resolver a especie: {pct(max(0.0, classified - species_total))}"))
        else:
            segs.append(seg(OTHER_COLOR, max(0.0, classified - colored), f"otras clasificadas: {pct(max(0.0, classified - colored))}"))
        unclassified = max(0.0, 1.0 - classified) if total > 0 else 0.0
        segs.append(seg(UNCLASSIFIED_COLOR, unclassified, f"sin clasificar: {pct(unclassified)}"))
        stack = "".join(f'<span style="width:{fr * 100:.2f}%;background:{c}" title="{esc(t)}"></span>'
                        for c, fr, t in segs if fr > 0)
        too_few = total < MIN_READS_FOR_PROFILE
        if too_few:
            stack_html = (f'<span class="meta">sin barra: solo {int(total)} lectura(s)'
                          '</span>')
        else:
            stack_html = f'<div class="stack">{stack}</div>'
        warns = []
        if too_few:
            warns.append("pocas lecturas")
        if s.get("bracken") == "fallo":
            warns.append("Bracken falló")
        if s.get("status") not in ("ok", "") and not (too_few and s["status"] == "sin_especies"):
            warns.append(s["status"])
        warn_html = " ".join(f'<span class="tag warn">{esc(w)}</span>' for w in warns)
        out.append(
            f'<tr><td>{esc(etq(name))}</td><td>{esc(s["sample_type"])}</td><td class="n">{esc(s["reads_total"])}</td>'
            f'<td class="n">{pct(classified)}</td><td>{stack_html}</td>'
            f'<td>{esc(s["top_species"] or "—")}</td>'
            f'<td class="n">{pct(s["top_fraction"]) if s["top_species"] else ""}</td><td>{warn_html}</td></tr>')

        # Composición completa de la muestra: todo suma el 100 % de las lecturas
        if not rows and not rep:
            continue
        tot = rep["total"] if rep else total
        d = [f'<details><summary>{esc(etq(name))} · composición completa</summary><table>'
             '<tr><th>Categoría</th><th class="n">Lecturas</th><th class="n">% del total</th>'
             '<th class="n">% de clasificadas</th><th>Marca / Bracken</th></tr>']
        acc = 0
        dom = rows[0] if rows else None
        dom_family = rep["family"].get(dom["species"], "") if rep and dom else ""
        dom_reads = int(fnum(dom["kraken_reads"])) if dom else 0
        for r in rows:
            n = int(fnum(r["kraken_reads"]))
            acc += n
            br = f'Bracken {pct(r["bracken_fraction_classified"])}' if r["bracken_fraction_classified"] else ""
            tag = ""
            if (dom is not None and r is not dom and dom_family and dom_reads
                    and rep["family"].get(r["species"]) == dom_family and n < SIBLING_MAX_RATIO * dom_reads):
                tag += '<span class="tag" style="background:#fff4d6;color:#7a5b00">baja abundancia, sin confirmar</span> ' 
            d.append(f'<tr><td>{esc(r["species"])}</td><td class="n">{n}</td><td class="n">{pct(n / tot, 2) if tot else ""}</td>'
                     f'<td class="n">{pct(n / rep["classified"], 1) if rep and rep["classified"] else ""}</td><td>{tag}{esc(br)}</td></tr>')
        if rep:
            below = rep["species_total"] - acc
            above_n = rep["classified"] - rep["species_total"]
            cl = rep["classified"] or 1
            d.append(f'<tr><td><i>Otras especies (menos de las lecturas mínimas por especie)</i></td><td class="n">{below}</td>'
                     f'<td class="n">{pct(below / tot, 2) if tot else ""}</td><td class="n">{pct(below / cl, 1)}</td><td></td></tr>')
            d.append(f'<tr><td><i>Asignadas a género o nivel superior, sin llegar a especie</i></td><td class="n">{above_n}</td>'
                     f'<td class="n">{pct(above_n / tot, 2) if tot else ""}</td><td class="n">{pct(above_n / cl, 1)}</td><td></td></tr>')
            for nm, rk, n in rep["above"][:6]:
                d.append(f'<tr><td class="meta">&nbsp;&nbsp;↳ {esc(nm)} ({RANK_NAMES.get(rk[0], rk)})</td><td class="n meta">{n}</td>'
                         f'<td class="n meta">{pct(n / tot, 2) if tot else ""}</td><td class="n meta">{pct(n / cl, 1)}</td><td></td></tr>')
            d.append(f'<tr><td><i>Sin clasificar</i></td><td class="n">{rep["unclassified"]}</td>'
                     f'<td class="n">{pct(rep["unclassified"] / tot, 2) if tot else ""}</td><td class="n"></td><td></td></tr>')
            d.append(f'<tr><th>Total</th><th class="n">{rep["total"]}</th><th class="n">100%</th><th></th><th></th></tr>')
        d.append('</table></details>')
        detail.append("".join(d))

    out.append('</table>')
    out.append(f'<details class="sub"><summary>Composición completa por muestra ({len(detail)} muestras)</summary>')
    out.append('<p class="meta">Haz clic en una muestra. Las filas suman el 100 % de las lecturas: especies, otras especies, '
               'lecturas sin resolver a especie (con las categorías más habituales) y sin clasificar.</p>')
    out += detail
    out.append('</details>')
    notes = ['La fracción de Kraken2 es la medida principal. Bracken reasigna lecturas a especies y con lecturas largas '
             'es solo orientativo.',
             'Con lecturas largas, una parte importante queda asignada a género o familia sin llegar a especie '
             '(por ejemplo <i>Escherichia</i> o Enterobacteriaceae); no son otras bacterias.',
             'La marca «baja abundancia, sin confirmar» señala especies de la misma familia que la dominante con menos '
             'del 2 % de sus lecturas. Pueden ser confusión de k-meros (sobre todo <i>Escherichia</i>, <i>Shigella</i>, '
             '<i>Salmonella</i>), flora real o cruce entre barcodes de la misma celda; con estos datos no se distingue. '
             'Se confirman mapeando contra la referencia de cada especie y con el blanco de la misma celda.']
    out.append('<div class="note">' + "<br>".join(notes) + '</div>')
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--title", default="AMR-MICROBIOMA-NEXTFLOW")
    ap.add_argument("--samplesheet", type=Path, default=None,
                    help="solo se muestran las muestras de este samplesheet (por defecto <results>/../samplesheet.tsv si existe)")
    ap.add_argument("--respuesta", type=Path, default=None,
                    help="TSV con la respuesta del artículo por muestra (por defecto anexos/respuesta_articulo.tsv del repositorio)")
    ap.add_argument("--ast", type=Path, default=None,
                    help="TSV del antibiograma VITEK 2 del paper por paciente (por defecto anexos/ast_vitek.tsv; "
                         "se genera con anexos/construir_ast_vitek.py)")
    ap.add_argument("--metadatos", type=Path, default=None,
                    help="metadatos_muestras.tsv del proyecto (por defecto <results>/../metadatos_muestras.tsv)")
    ap.add_argument("--ipah-min-reads", type=int, default=IPAH_MIN_GRUPO,
                    help="lecturas de Escherichia/Shigella a partir de las cuales un «ipaH no detectado» resuelve los "
                         f"empates E. coli/Shigella como E. coli (por defecto {IPAH_MIN_GRUPO})")
    a = ap.parse_args()

    base = a.results / "microbioma"
    l1 = read_dir(base / "host_depletion", "*.host_depletion.tsv")
    l2s = read_dir(base / "taxonomia", "*.profile_summary.tsv")
    l3 = read_dir(base / "especies_objetivo", "*.cobertura.tsv")
    l4 = read_dir(base / "resistoma", "*.resistoma.tsv")
    l5 = read_dir(base / "mutaciones", "*.mutaciones.tsv")
    l5_files = {f.name[: -len(".mutaciones.tsv")] for f in (base / "mutaciones").glob("*.mutaciones.tsv")} \
        if (base / "mutaciones").is_dir() else set()
    l4_files = {f.name[: -len(".resistoma.tsv")] for f in (base / "resistoma").glob("*.resistoma.tsv")} \
        if (base / "resistoma").is_dir() else set()
    mdir = base / "perfil_mapeo"
    m_sum = read_dir(mdir, "*.panel_summary.tsv")
    m_prof = read_dir(mdir, "*.panel_profile.tsv")
    m_amb = read_ambiguas(mdir)
    bdir = base / "perfil_blast"
    b_sum = read_dir(bdir, "*.blast_summary.tsv")
    b_prof = read_dir(bdir, "*.blast_profile.tsv")
    b_amb = read_ambiguas_blast(bdir)
    mk = read_dir(base / "marcadores", "*.marcadores.tsv")
    todas_sin_min = {"minimap2": read_todas(mdir, ".panel_todas.tsv"), "BLASTn": read_todas(bdir, ".blast_todas.tsv")}
    prof_file = base / "taxonomia" / "perfil_microbioma.tsv"
    l2p = read_tsv(prof_file) if prof_file.is_file() else []

    sheet = a.samplesheet or (a.results.parent / "samplesheet.tsv")
    if sheet.is_file():
        # Ficheros de ejecuciones anteriores (otro nombre de muestra, muestras ya quitadas) no se muestran.
        wanted = {r["sample"] for r in read_tsv(sheet)}
        l1 = [r for r in l1 if r["sample"] in wanted]
        l2s = [r for r in l2s if r["sample"] in wanted]
        l2p = [r for r in l2p if r["sample"] in wanted]
        l3 = [r for r in l3 if r["sample"] in wanted]
        l4 = [r for r in l4 if r["sample"] in wanted]
        l4_files &= wanted
        l5 = [r for r in l5 if r["sample"] in wanted]
        l5_files &= wanted
        m_sum = [r for r in m_sum if r["sample"] in wanted]
        m_prof = [r for r in m_prof if r["sample"] in wanted]
        m_amb = {k: v for k, v in m_amb.items() if k in wanted}
        mk = [r for r in mk if r["sample"] in wanted]
        b_sum = [r for r in b_sum if r["sample"] in wanted]
        b_prof = [r for r in b_prof if r["sample"] in wanted]
        b_amb = {k: v for k, v in b_amb.items() if k in wanted}

    capas = {1: [], 2: [], 3: [], 4: [], 5: []}
    if l1:
        capas[1] += unfold(layer1_section(l1))
    todas = []
    for rows in (b_sum, l2s, m_sum):
        for r in rows:
            if r["sample"] not in todas:
                todas.append(r["sample"])
    resp_tsv = a.respuesta or (Path(__file__).resolve().parent.parent / "anexos" / "respuesta_articulo.tsv")
    meta_tsv = a.metadatos or (a.results.parent / "metadatos_muestras.tsv")
    respuesta = cargar_respuesta(todas, resp_tsv, meta_tsv)
    if meta_tsv.is_file():
        for r in read_tsv(meta_tsv):
            if str(r.get("muestra_paciente", "")).isdigit() and r.get("metodo") and r.get("run"):
                METODOS[r["sample"]] = r["metodo"]
                ETIQUETAS[r["sample"]] = f'P{int(r["muestra_paciente"])} · {r["metodo"]} · {r["run"]}'

    if l2s:
        capas[2] += fold(layer2_section(l2s, l2p, base / "taxonomia"))
    if m_sum:
        capas[2] += fold(panel_section(m_sum, m_prof, m_amb))
    if b_sum:
        capas[2] += fold(blast_section(b_sum, b_prof, b_amb))
    # Estudio de ipaH: lecturas de Escherichia/Shigella por método y estado de cada muestra
    mk_por_muestra = {}
    for r in mk:
        mk_por_muestra.setdefault(r["sample"], {})[r["grupo"]] = r
    ties_m = {"minimap2": m_amb, "BLASTn": b_amb}
    ginfo, estados = {}, {}
    for sid, grupos in mk_por_muestra.items():
        ginfo[sid] = {}
        for nom in ("BLASTn", "minimap2"):
            ginfo[sid][nom] = lecturas_nucleo(todas_sin_min.get(nom, {}).get(sid, {}), ties_m[nom].get(sid, []))
        g = max((sum(v) for v in ginfo[sid].values()), default=0)
        estados[sid] = decision_ipah(grupos, g, a.ipah_min_reads)
    dens = {"minimap2": {r["sample"]: fnum(r["reads_total"]) for r in m_sum},
            "BLASTn": {r["sample"]: fnum(r["reads_queried"]) for r in b_sum}}
    extra = {"estados": estados, "ties": ties_m, "dens": dens}
    if mk:
        capas[2] += fold(marker_section(mk, ginfo, estados, a.ipah_min_reads))
    if b_sum and (l2s or m_sum):
        capas[2] += fold(compare3_section(l2s, l2p, m_sum, m_prof, b_sum, b_prof, respuesta, extra))
    elif l2s and m_sum:
        capas[2] += fold(compare_section(l2p, m_prof, l2s))
    if l2s and respuesta:
        capas[2] += fold(sin_minimo_section([r["sample"] for r in l2s], base / "taxonomia", respuesta, todas_sin_min))
    if l3:
        capas[3] += unfold(layer3_section(l3))
    ast_m5 = {}
    if l4_files or l5_files:
        ast_tsv = a.ast or (Path(__file__).resolve().parent.parent / "anexos" / "ast_vitek.tsv")
        ast_pac = cargar_ast(ast_tsv)
        ast_m = {}
        for sm in l4_files | l5_files:
            num = (respuesta.get(sm) or {}).get("num") or _num_muestra(sm)
            if num in ast_pac:
                ast_m[sm] = ast_pac[num]
        ast_m5 = ast_m
    if l4_files:
        capas[4] += unfold(layer4_section(l4, len(l4_files), ast_m, sorted(l4_files, key=lambda x: (_num_muestra(x) or 0, x))))
    if l5_files:
        capas[5] += unfold(layer5_section(l5, len(l5_files), ast_m5))
    nm = {1: len({r["sample"] for r in l1}), 2: len(todas) or len(l2s or m_sum or b_sum),
          3: len({r["sample"] for r in l3}), 4: len(l4_files), 5: len(l5_files)}
    body = [BARRA] if any(capas.values()) else []
    for k in (1, 2, 3, 4, 5):
        body += capa_details(k, capas[k], nm[k])
    if not body:
        raise SystemExit(f"No hay resultados de ninguna capa en {base}")
    n = len(l1 or l2s or m_sum or b_sum) or len(l4_files)
    doc = (f'<!doctype html><html lang="es"><head><meta charset="utf-8"><title>{esc(a.title)}</title>'
           f'<style>{CSS}</style></head><body><main><h1>{esc(a.title)}</h1>'
           f'<div class="meta">{n} muestras · generado {datetime.now():%Y-%m-%d %H:%M} · '
           f'capas con resultados: {", ".join(str(n) for n, has in ((1, l1), (2, l2s or m_sum or b_sum), (3, l3), (4, l4_files), (5, l5_files)) if has)}</div>'
           + "".join(body) + '</main></body></html>')
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(doc, encoding="utf-8")
    print(f"Informe: {a.out}")


if __name__ == "__main__":
    main()
