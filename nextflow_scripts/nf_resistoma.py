#!/usr/bin/env python3
"""Capa 4 microbioma: resistoma por muestra (genes de resistencia en las lecturas sin humano).

Mapea las lecturas sin humano (minimap2 map-ont) contra los genes de AMRFinderPlus (AMR_CDS.fa) y
clasifica cada gen con el catálogo fam.tsv de la misma base (tipo AMR / VIRULENCE / STRESS y clase de
antibiótico). La presencia de un gen NO dice qué bacteria lo lleva: para eso, si se da un panel de
genomas, el ADN que rodea al gen en la misma lectura (flanco) se mapea contra el panel.

Filtros (lecturas largas de nanoporo, identidad típica ~92 %):
  identidad >= --min-identity y >= --min-aligned pb alineados contra el gen.
Una lectura puede traer varios genes (loci que no se solapan); si varios alelos empatan en un locus
(p. ej. blaTEM-1 / -135 / -176), se informa la familia y se marca alelo_ambiguo.

Categoría (columna categoria):
  adquirida   tipo AMR, salvo bombas de eflujo y blaEC (intrínsecos de E. coli)
  intrinseca  eflujo (acrF, emrD, mdtM...) y blaEC
  virulencia, estres

Atribución por flanco (columna especie_flanco, solo con --panel):
  especie del mejor hit del flanco (>= --min-flank pb) en el panel; «varias_especies» si el flanco
  mapea por igual a varias; «sin_hit» si no mapea a nada del panel (típico de plásmidos y transposones
  ausentes de las referencias); «sin_flanco» si a la lectura le sobra menos de --min-flank pb junto al gen.
  Solo se nombra una especie si la muestra la tiene: las lecturas sin humano (hasta --presence-reads) se
  mapean al panel y cuentan como presentes las especies con >= --presence-min-reads lecturas y
  >= --presence-min-frac de las lecturas con hit. Si el mejor hit del flanco cae en una especie ausente
  (p. ej. un plásmido o transposón que otro genoma del panel también lleva) la etiqueta es «flanco_movil»:
  la secuencia es compartida y no identifica al portador.

Salidas (directorio actual):
  <muestra>.resistoma_lecturas.tsv   un locus por fila (lectura, gen, identidad, flancos, especie del flanco)
  <muestra>.resistoma.tsv            un gen por fila (lecturas, profundidad sobre el gen, especies de los flancos)
  <muestra>.resistoma_especies.tsv   especies presentes en la muestra según el panel (con --panel)
"""
import argparse
import csv
import gzip
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

LECTURAS_COLS = ["sample", "read", "read_len", "gene", "gene_family", "alelo_ambiguo", "categoria", "clase",
                 "subclase", "identity", "aligned_bp", "gene_len", "gene_start", "gene_end", "flank_left",
                 "flank_right", "especie_flanco", "identity_flanco"]
GENES_COLS = ["sample", "gene", "gene_family", "alelo_ambiguo", "categoria", "clase", "subclase", "reads",
              "mean_identity", "mean_depth_gene", "especies_flanco", "status"]


def opener(path):
    return gzip.open if str(path).endswith(".gz") else open


def has_reads(path):
    with opener(path)(path, "rt") as fh:
        return bool(fh.readline().strip())


def load_catalog(path):
    """node_id -> (tipo, subtipo, clase, subclase, padre)."""
    nodes = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            nodes[r["#node_id"]] = (r["type"], r["subtype"], r["class"], r["subclass"], r["parent_node_id"])
    return nodes


def classify_gene(nodes, gene, family):
    """(categoria, clase, subclase) subiendo por el árbol del catálogo hasta un nodo con tipo."""
    for start in (gene, family):
        n, seen = start, set()
        while n and n in nodes and n not in seen:
            seen.add(n)
            typ, sub, cls, subcls, parent = nodes[n]
            if typ:
                if typ == "VIRULENCE":
                    return "virulencia", "", ""
                if typ == "STRESS":
                    return "estres", cls, subcls
                if cls == "EFFLUX" or family.startswith("blaEC") or gene.startswith("blaEC"):
                    return "intrinseca", cls, subcls
                return "adquirida", cls, subcls
            n = parent
    return "sin_clasificar", "", ""


def load_headers(fasta):
    """accession -> (gene, family) desde las cabeceras de AMR_CDS.fa."""
    meta = {}
    with open(fasta, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                p = line[1:].strip().split("|")
                if len(p) >= 6:
                    meta[line[1:].split()[0]] = (p[4], p[5])
    return meta


def run_paf(cmd):
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return proc


def read_paf(proc):
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 12:
            yield f
    err = proc.stderr.read()
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 falló: {err[-300:]}")


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def loci_of_read(hits, tie_ratio):
    """hits: (nmatch, blen, qs, qe, strand, tname, tlen, ts, te). Devuelve una lista de loci
    (mejor hit + hits empatados), sin solapar en la lectura."""
    hits = sorted(hits, key=lambda h: -h[0])
    loci = []
    for h in hits:
        placed = False
        for loc in loci:
            b = loc[0]
            ov = overlap(h[2], h[3], b[2], b[3])
            if ov >= 0.5 * min(h[3] - h[2], b[3] - b[2]):
                if h[0] >= tie_ratio * b[0]:
                    loc.append(h)
                placed = True
                break
        if not placed:
            loci.append([h])
    return loci


def species_present(reads, panel, threads, max_reads, min_reads, min_frac, min_identity, ratio):
    """Mapea las primeras max_reads lecturas al panel. Devuelve (presentes, filas): una lectura cuenta para
    todas las especies que empatan en su mejor hit; presente = >= min_reads lecturas y >= min_frac de las
    lecturas con hit."""
    fq = Path("presencia.fq")
    n = 0
    with opener(reads)(reads, "rt") as fh, open(fq, "w") as out:
        while n < max_reads:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                break
            out.write("".join(rec))
            n += 1
    best = defaultdict(dict)  # lectura -> especie -> nmatch
    proc = run_paf(["minimap2", "-x", "map-ont", "-c", "-N", "50", "-t", str(threads), str(panel), str(fq)])
    for f in read_paf(proc):
        nm, bl = int(f[9]), int(f[10])
        if bl == 0 or nm / bl < min_identity:
            continue
        sp = f[5].split("|", 1)[0].replace("_", " ")
        if nm > best[f[0]].get(sp, 0):
            best[f[0]][sp] = nm
    cuenta = Counter()
    for d in best.values():
        top = max(d.values())
        for sp, v in d.items():
            if v >= ratio * top:
                cuenta[sp] += 1
    fq.unlink()
    con_hit = len(best)
    minimo = max(min_reads, min_frac * con_hit)
    filas = [[sp, c, round(c / con_hit, 4) if con_hit else 0, int(c >= minimo)] for sp, c in cuenta.most_common()]
    return {sp for sp, c in cuenta.items() if c >= minimo}, filas, n, con_hit


def attribute_flanks(flanks, panel, threads, min_flank, min_identity, min_aligned, ratio, presentes=None):
    """flanks: nombre -> secuencia. Mapea contra el panel y devuelve nombre -> (especie, identidad)."""
    out = {}
    if not flanks:
        return out
    fa = Path("flancos.fa")
    with open(fa, "w") as fh:
        for n, s in flanks.items():
            fh.write(f">{n}\n{s}\n")
    proc = run_paf(["minimap2", "-x", "map-ont", "-c", "-N", "50", "-t", str(threads), str(panel), str(fa)])
    best = defaultdict(dict)  # flanco -> especie -> (nmatch, identidad)
    qlens = {n: len(s) for n, s in flanks.items()}
    for f in read_paf(proc):
        q, qs, qe = f[0], int(f[2]), int(f[3])
        nm, bl = int(f[9]), int(f[10])
        if bl == 0 or nm / bl < min_identity or (qe - qs) < min_aligned * qlens[q]:
            continue
        sp = f[5].split("|", 1)[0].replace("_", " ")
        if sp not in best[q] or nm > best[q][sp][0]:
            best[q][sp] = (nm, nm / bl)
    for q, d in best.items():
        top = max(v[0] for v in d.values())
        sp = sorted(s for s, v in d.items() if v[0] >= ratio * top)
        if presentes is not None:
            sp = [x for x in sp if x in presentes]
            if not sp:   # el mejor hit es de una especie que la muestra no tiene
                out[q] = ("flanco_movil", round(max(v[1] for v in d.values()), 3))
                continue
        ident = max(v[1] for s, v in d.items() if s in sp)
        out[q] = (sp[0] if len(sp) == 1 else "varias_especies", round(ident, 3))
    fa.unlink()
    return out


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--amr-fasta", required=True)
    p.add_argument("--catalog", required=True)
    p.add_argument("--panel", default="", help="FASTA o índice .mmi del panel de genomas (atribución por flanco)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-identity", type=float, default=0.85)
    p.add_argument("--min-aligned", type=int, default=200)
    p.add_argument("--tie-ratio", type=float, default=0.98)
    p.add_argument("--min-flank", type=int, default=500)
    p.add_argument("--flank-min-identity", type=float, default=0.85)
    p.add_argument("--flank-min-aligned", type=float, default=0.7)
    p.add_argument("--flank-ratio", type=float, default=0.98)
    p.add_argument("--presence-reads", type=int, default=100000, help="lecturas de la muestra que se mapean al panel")
    p.add_argument("--presence-min-reads", type=int, default=10, help="lecturas mínimas para dar una especie por presente")
    p.add_argument("--presence-min-frac", type=float, default=0.001, help="fracción mínima de las lecturas con hit")
    p.add_argument("--min-reads", type=int, default=2, help="lecturas para «detectado»; con menos, «traza»")
    a = p.parse_args()

    lect_path = f"{a.sample}.resistoma_lecturas.tsv"
    gen_path = f"{a.sample}.resistoma.tsv"
    if not has_reads(a.reads):
        write_tsv(lect_path, LECTURAS_COLS, [])
        write_tsv(gen_path, GENES_COLS, [])
        if a.panel:
            write_tsv(f"{a.sample}.resistoma_especies.tsv", ["especie", "lecturas", "fraccion_con_hit", "presente"], [])
        return

    nodes, meta = load_catalog(a.catalog), load_headers(a.amr_fasta)
    cmd = ["minimap2", "-x", "map-ont", "-c", "-N", "50", "-t", str(a.threads), a.amr_fasta, a.reads]
    by_read = defaultdict(list)
    for f in read_paf(run_paf(cmd)):
        qlen, qs, qe, strand = int(f[1]), int(f[2]), int(f[3]), f[4]
        nm, bl = int(f[9]), int(f[10])
        if bl < a.min_aligned or nm / bl < a.min_identity or (qe - qs) < a.min_aligned:
            continue
        by_read[f[0]].append((nm, bl, qs, qe, strand, f[5], int(f[6]), int(f[7]), int(f[8]), qlen))

    # lecturas con gen: se necesitan sus secuencias para extraer los flancos
    seqs = {}
    if a.panel and by_read:
        want, name, buf = set(by_read), None, []
        with opener(a.reads)(a.reads, "rt") as fh:
            for i, line in enumerate(fh):
                k = i % 4
                if k == 0:
                    name = line[1:].split()[0]
                elif k == 1 and name in want:
                    seqs[name] = line.strip()

    loci_rows, flanks = [], {}
    for rid, hits in by_read.items():
        for n, loc in enumerate(loci_of_read([h[:9] for h in hits], a.tie_ratio)):
            b = loc[0]
            nm, bl, qs, qe, strand, tname, tlen, ts, te = b
            qlen = hits[0][9]
            gene, fam = meta.get(tname.split()[0], (tname, ""))
            tied = sorted({meta.get(h[5].split()[0], (h[5], ""))[0] for h in loc})
            fams = {meta.get(h[5].split()[0], (h[5], ""))[1] for h in loc}
            ambiguo = int(len(tied) > 1)
            rep = gene if not ambiguo else (fams.pop() if len(fams) == 1 else gene)
            cat, cls, subcls = classify_gene(nodes, gene, fam)
            left, right = (qs, qlen - qe) if strand == "+" else (qlen - qe, qs)
            row = {"read": rid, "len": qlen, "gene": rep, "fam": fam, "amb": ambiguo, "cat": cat, "cls": cls,
                   "sub": subcls, "ident": round(nm / bl, 3), "aln": qe - qs, "glen": tlen, "gs": ts, "ge": te,
                   "fl": left, "fr": right, "sp": "", "spid": "", "key": [], "qs": qs, "qe": qe}
            if a.panel and rid in seqs:
                s = seqs[rid]
                for side, (x0, x1) in (("L", (0, qs)), ("R", (qe, qlen))):
                    if x1 - x0 >= a.min_flank:
                        key = f"{rid}:{n}:{side}"
                        flanks[key] = s[x0:x1]
                        row["key"].append(key)
            loci_rows.append(row)

    presentes = None
    if a.panel:
        presentes, filas, n_lect, n_hit = species_present(
            a.reads, a.panel, a.threads, a.presence_reads, a.presence_min_reads, a.presence_min_frac,
            a.flank_min_identity, a.flank_ratio)
        write_tsv(f"{a.sample}.resistoma_especies.tsv", ["especie", "lecturas", "fraccion_con_hit", "presente"], filas)
    attr = attribute_flanks(flanks, a.panel, a.threads, a.min_flank, a.flank_min_identity,
                            a.flank_min_aligned, a.flank_ratio, presentes) if a.panel else {}
    for r in loci_rows:
        res = [attr[k] for k in r["key"] if k in attr]
        if res:
            sps = {x[0] for x in res if x[0] not in ("varias_especies", "flanco_movil")}
            if len(sps) == 1:
                r["sp"] = sorted(sps)[0]
            elif not sps and all(x[0] == "flanco_movil" for x in res):
                r["sp"] = "flanco_movil"
            else:
                r["sp"] = "varias_especies"
            r["spid"] = max(x[1] for x in res)
        elif a.panel:
            r["sp"] = "sin_flanco" if not r["key"] else "sin_hit"
    write_tsv(lect_path, LECTURAS_COLS, [[a.sample, r["read"], r["len"], r["gene"], r["fam"], r["amb"], r["cat"],
                                           r["cls"], r["sub"], r["ident"], r["aln"], r["glen"], r["gs"], r["ge"],
                                           r["fl"], r["fr"], r["sp"], r["spid"]] for r in loci_rows])

    groups = defaultdict(list)
    for r in loci_rows:
        groups[(r["gene"], r["amb"])].append(r)
    out = []
    for (gene, amb), rs in groups.items():
        r0 = rs[0]
        depth = sum(r["aln"] for r in rs) / max(1, r0["glen"])
        sps = Counter(r["sp"] for r in rs if r["sp"])
        out.append([a.sample, gene, r0["fam"], amb, r0["cat"], r0["cls"], r0["sub"], len(rs),
                    round(sum(r["ident"] for r in rs) / len(rs), 3), round(depth, 2),
                    ";".join(f"{s}:{n}" for s, n in sps.most_common()),
                    "detectado" if len(rs) >= a.min_reads else "traza"])
    cat_order = {"adquirida": 0, "intrinseca": 1, "estres": 2, "virulencia": 3, "sin_clasificar": 4}
    out.sort(key=lambda r: (cat_order.get(r[4], 9), -r[7], r[1]))
    write_tsv(gen_path, GENES_COLS, out)


if __name__ == "__main__":
    main()
