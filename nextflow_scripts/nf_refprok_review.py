#!/usr/bin/env python3
"""Fase 2 (segunda pasada): revisión de una muestra contra la base grande ref_prok_rep_genomes con minimap2.

Se usa solo en las muestras con muchas lecturas sin alinear al panel. Mapea las lecturas sin humano contra
los índices por volumen (uno por cada volumen de la base de BLAST, construidos con anexos/construir_refprok.py)
y decide, entre todos los volúmenes, a qué especie alinea mejor cada lectura.

Reglas (las mismas que el panel; valores iniciales, a calibrar):
  - cuenta un alineamiento si cubre >= --min-aligned-fraction de la lectura con identidad >= --min-identity
  - mejor alineamiento por especie = el de mayor AS (puntuación de minimap2) entre todos los volúmenes
  - si otra especie queda a >= --ambiguity-ratio de la puntuación de la mejor, la lectura es «ambigua»
    (no se asigna a ninguna especie; cuenta en el conjunto de especies que no se pudieron separar)
  - de cada especie se da el acceso principal (el que más lecturas claras recibe), su longitud y la fracción
    de él cubierta a 1x

Marcas (columna «marca», informativas; no filtran nada):
  fuera_del_panel   la especie no tiene lecturas en el perfil del panel de esa muestra
  ref_pequena       el acceso principal mide menos de --min-ref-len pb (contig suelto, plásmido o artefacto)
  solo_ambigua      la especie no tiene ninguna lectura clara

Salidas (directorio actual):
  <muestra>.refprok_resumen.tsv    una fila: lecturas, asignadas, ambiguas, sin alinear
  <muestra>.refprok_especies.tsv   una fila por especie con >= --min-reads lecturas (claras + ambiguas)
  <muestra>.refprok_ambiguas.tsv   conjuntos de especies que no se pudieron separar
"""
import argparse
import csv
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nf_target_mapping import has_reads, opener  # noqa: E402

SUMMARY_COLS = ["sample", "reads_total", "reads_aligned", "reads_assigned", "reads_ambiguous", "reads_unaligned",
                "pct_unaligned", "pct_unaligned_panel", "volumes", "status"]
SPECIES_COLS = ["sample", "species", "reads_clear", "reads_ambiguous_member", "main_accession", "ref_length",
                "breadth_1x", "mean_aln_length", "mean_identity", "taxid", "marca"]
AS_RE = re.compile(r"\bAS:i:(-?\d+)")


def count_reads(path):
    n = 0
    with opener(path)(path, "rt") as fh:
        for i, _ in enumerate(fh):
            n = i + 1
    return n // 4


def load_taxonomy(path):
    """acceso -> (taxid, especie). Archivo de 3 columnas con tabulador: acceso, taxid, especie."""
    tax = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                tax[f[0]] = (f[1], f[2])
    return tax


def lookup(tax, name):
    if name in tax:
        return tax[name]
    core = name.split("|")[1] if name.startswith(("ref|", "gb|", "emb|", "dbj|")) and name.count("|") >= 2 else name
    return tax.get(core, ("", "SIN_TAXONOMIA"))


def read_panel_species(path):
    """Especies con lecturas en el panel (columna species de <muestra>.panel_todas.tsv), en minúsculas."""
    out = set()
    if path and Path(path).is_file():
        with open(path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("species"):
                    out.add(row["species"].strip().lower())
    return out


def merged_length(intervals):
    total, end = 0, -1
    for s, e in sorted(intervals):
        if s > end:
            total += e - s
            end = e
        elif e > end:
            total += e - end
            end = e
    return total


def map_volume(index, reads, threads):
    cmd = ["minimap2", "-x", "map-ont", "-c", "-t", str(threads), str(index), str(reads)]
    print("+", " ".join(cmd), flush=True)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=sys.stderr, text=True)
    for line in proc.stdout:
        yield line
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 falló con código {proc.returncode} en {index}")


def collect(index_files, reads, threads, tax, min_frac, min_identity):
    """read -> {especie: (AS, acceso, tlen, ts, te, identidad, longitud alineada)} con el mejor AS por especie."""
    best = defaultdict(dict)
    for idx in index_files:
        for line in map_volume(idx, reads, threads):
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
            matches, block = int(f[9]), int(f[10])
            if qlen == 0 or block == 0 or (qe - qs) / qlen < min_frac or matches / block < min_identity:
                continue
            m = AS_RE.search(line)
            score = int(m.group(1)) if m else matches
            taxid, sp = lookup(tax, f[5])
            cur = best[f[0]].get(sp)
            if cur is None or score > cur[0]:
                best[f[0]][sp] = (score, f[5], int(f[6]), int(f[7]), int(f[8]), matches / block, block, taxid)
    return best


def decide(per_species, ratio):
    """-> ('asignada', especie, aln) | ('ambigua', conjunto de especies, None)."""
    ranked = sorted(per_species.items(), key=lambda kv: -kv[1][0])
    top_score = ranked[0][1][0]
    close = [sp for sp, a in ranked if a[0] >= ratio * top_score]
    if len(close) > 1:
        return "ambigua", tuple(sorted(close)), None
    return "asignada", ranked[0][0], ranked[0][1]


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--index-dir", required=True, help="carpeta con vol_NN.mmi y taxonomia.tsv (construir_refprok.py)")
    p.add_argument("--panel-todas", default=None, help="<muestra>.panel_todas.tsv: especies que ya ve el panel")
    p.add_argument("--panel-unaligned-pct", default="")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-aligned-fraction", type=float, default=0.7)
    p.add_argument("--min-identity", type=float, default=0.85)
    p.add_argument("--ambiguity-ratio", type=float, default=0.98)
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--min-ref-len", type=int, default=500000)
    a = p.parse_args()

    s = a.sample
    summ, spec, amb = Path(f"{s}.refprok_resumen.tsv"), Path(f"{s}.refprok_especies.tsv"), Path(f"{s}.refprok_ambiguas.tsv")
    index_dir = Path(a.index_dir)
    index_files = sorted(index_dir.glob("vol_*.mmi"))
    tax_path = index_dir / "taxonomia.tsv"
    if not index_files or not tax_path.is_file():
        raise SystemExit(f"Faltan los índices vol_*.mmi o taxonomia.tsv en {index_dir}: construye con anexos/construir_refprok.py")
    if not has_reads(a.reads):
        write_tsv(spec, SPECIES_COLS, [])
        write_tsv(amb, ["especies", "lecturas"], [])
        write_tsv(summ, SUMMARY_COLS, [[s, 0, 0, 0, 0, 0, "0.0", a.panel_unaligned_pct, len(index_files), "sin_lecturas"]])
        return

    tax = load_taxonomy(tax_path)
    best = collect(index_files, a.reads, a.threads, tax, a.min_aligned_fraction, a.min_identity)

    clear = defaultdict(list)          # especie -> [aln de cada lectura clara]
    member = defaultdict(list)         # especie -> [aln propia de cada lectura ambigua en la que participa]
    ambiguous = Counter()
    for per_sp in best.values():
        kind, res, aln = decide(per_sp, a.ambiguity_ratio)
        if kind == "asignada":
            clear[res].append(aln)
        else:
            ambiguous[res] += 1
            for sp in res:
                member[sp].append(per_sp[sp])

    total = count_reads(a.reads)
    n_clear = sum(len(v) for v in clear.values())
    n_amb = sum(ambiguous.values())
    n_unal = total - n_clear - n_amb
    panel_sp = read_panel_species(a.panel_todas)

    rows = []
    for sp in set(clear) | set(member):
        alns_c, alns_m = clear.get(sp, []), member.get(sp, [])
        if len(alns_c) + len(alns_m) < a.min_reads:
            continue
        votes = Counter(x[1] for x in (alns_c or alns_m))
        acc = votes.most_common(1)[0][0]
        on_acc = [x for x in alns_c + alns_m if x[1] == acc]
        tlen = on_acc[0][2]
        breadth = merged_length([(x[3], min(x[4], tlen)) for x in on_acc]) / tlen if tlen else 0.0
        every = alns_c + alns_m
        marks = []
        if panel_sp and sp.lower() not in panel_sp:
            marks.append("fuera_del_panel")
        if tlen < a.min_ref_len:
            marks.append("ref_pequena")
        if not alns_c:
            marks.append("solo_ambigua")
        rows.append([s, sp, len(alns_c), len(alns_m), acc, tlen, f"{breadth:.4f}",
                     f"{sum(x[6] for x in every) / len(every):.0f}", f"{sum(x[5] for x in every) / len(every):.4f}",
                     every[0][7], ",".join(marks)])
    rows.sort(key=lambda r: (-r[2], -r[3]))
    write_tsv(spec, SPECIES_COLS, rows)
    write_tsv(amb, ["especies", "lecturas"], [[" / ".join(k), v] for k, v in ambiguous.most_common()])
    write_tsv(summ, SUMMARY_COLS, [[s, total, n_clear + n_amb, n_clear, n_amb, n_unal,
                                    f"{100.0 * n_unal / total:.2f}" if total else "0.0", a.panel_unaligned_pct,
                                    len(index_files), "ok"]])


if __name__ == "__main__":
    main()
