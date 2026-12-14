#!/usr/bin/env python3
"""Capa 5 microbioma: mutaciones puntuales de resistencia (cambios de aminoácido) por muestra y especie.

Para cada especie que la muestra tiene (la lista sale de la capa 4: <muestra>.resistoma_especies.tsv) se
mapean las lecturas contra los genes de esa especie con mutaciones conocidas (genes.fa, de
anexos/construir_mutaciones.py) y se lee, en cada lectura, el codón de cada posición de resistencia.

Cada lectura cuenta una sola vez por locus y solo para la especie con el mejor hit: si dos especies empatan
(>= --tie-ratio del mejor) la lectura se descarta. Un codón se lee solo si sus tres bases están alineadas sin
inserciones ni deleciones en medio (el nanoporo falla sobre todo ahí).

Decisión por cambio (por ejemplo gyrA_S83L):
  detectada      >= --min-alt lecturas con ese aminoácido, que son >= --min-frac de las lecturas en la posición
                 y más que las que tienen el aminoácido de referencia
  no_detectada   hay >= --min-reads lecturas en la posición y no se cumple lo anterior
  no_evaluable   menos de --min-reads lecturas en la posición (poca profundidad) o numeración no comprobada
Con nanoporo entre un 20 y un 40 % de las lecturas muestran un cambio aleatorio en un codón: por eso se pide
mayoría del cambio conocido y no basta una lectura suelta. Es un cribado, no un genotipado.

Salida (directorio actual): <muestra>.mutaciones.tsv, una fila por cambio de las especies presentes.
"""
import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nf_resistoma import has_reads, loci_of_read, opener, read_paf, run_paf  # noqa: E402

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {x + y + z: _AA[i] for i, (x, y, z) in enumerate((x, y, z) for x in _B for y in _B for z in _B)}
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")
COLS = ["sample", "especie", "gene", "position", "mutation", "class", "subclass", "reads_position", "reads_ref",
        "reads_alt", "alt_fraction", "estado"]


def rc(s):
    return s.translate(_COMP)[::-1]


def blocks(cigar, rstart, qstart):
    """CIGAR -> bloques alineados (rpos, qpos, largo) de M/=/X."""
    out, r, q = [], rstart, qstart
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X":
            out.append((r, q, n))
            r += n
            q += n
        elif op in "DN":
            r += n
        elif op in "IS":
            q += n
    return out


def base_en(bl, rpos):
    """posición de la lectura alineada a la posición rpos del gen (None si cae en una deleción)."""
    for r, q, n in bl:
        if r <= rpos < r + n:
            return q + (rpos - r)
        if r > rpos:
            break
    return None


def leer_presentes(path):
    if not path or not Path(path).is_file():
        return set()
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["especie"] for r in csv.DictReader(fh, delimiter="\t") if r.get("presente") == "1"}


def write_tsv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--genes", required=True, help="genes.fa de anexos/construir_mutaciones.py")
    p.add_argument("--table", required=True, help="mutaciones.tsv de anexos/construir_mutaciones.py")
    p.add_argument("--species", default="", help="<muestra>.resistoma_especies.tsv de la capa 4")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-identity", type=float, default=0.85)
    p.add_argument("--tie-ratio", type=float, default=0.98)
    p.add_argument("--min-reads", type=int, default=5, help="lecturas en la posición para poder evaluarla")
    p.add_argument("--min-alt", type=int, default=3, help="lecturas con el cambio para darlo por detectado")
    p.add_argument("--min-frac", type=float, default=0.4, help="fracción de las lecturas de la posición con el cambio")
    a = p.parse_args()
    salida = f"{a.sample}.mutaciones.tsv"

    muts = []
    with open(a.table, newline="", encoding="utf-8") as fh:
        muts = list(csv.DictReader(fh, delimiter="\t"))
    presentes = leer_presentes(a.species)
    grupos = {m["grupo"]: m["especie"] for m in muts if m["especie"] in presentes}
    if not grupos or not has_reads(a.reads):
        write_tsv(salida, [])
        return

    por_gen = defaultdict(list)    # (grupo, accesión) -> cambios
    for m in muts:
        if m["grupo"] in grupos:
            por_gen[(m["grupo"], m["accession"])].append(m)

    # lecturas contra todos los genes de todas las especies a la vez: así cada lectura va a su especie
    proc = run_paf(["minimap2", "-x", "map-ont", "-c", "-N", "20", "-t", str(a.threads), a.genes, a.reads])
    por_lectura = defaultdict(list)
    for f in read_paf(proc):
        qlen, qs, qe, strand = int(f[1]), int(f[2]), int(f[3]), f[4]
        nm, bl = int(f[9]), int(f[10])
        if bl == 0 or nm / bl < a.min_identity:
            continue
        cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), None)
        if cg is None:
            continue
        por_lectura[f[0]].append((nm, bl, qs, qe, strand, f[5], int(f[6]), int(f[7]), int(f[8]), qlen, cg))

    asignadas = []   # (lectura, hit)
    for rid, hits in por_lectura.items():
        for loc in loci_of_read([h[:9] + h[9:] for h in hits], a.tie_ratio):
            grupos_loc = {h[5].split("|")[0] for h in loc}
            if len(grupos_loc) > 1:
                continue                      # empate entre especies: no se sabe de quién es
            asignadas.append((rid, loc[0]))
    secuencias, quiero = {}, {rid for rid, _ in asignadas}
    with opener(a.reads)(a.reads, "rt") as fh:
        nombre = None
        for i, line in enumerate(fh):
            k = i % 4
            if k == 0:
                nombre = line[1:].split()[0]
            elif k == 1 and nombre in quiero:
                secuencias[nombre] = line.strip()

    cuenta = defaultdict(Counter)   # (grupo, accesión, posición) -> aa observados
    for rid, h in asignadas:
        nm, bl, qs, qe, strand, tname, tlen, ts, te, qlen, cg = h
        grupo, acc = tname.split("|")[0], tname.split("|")[1]
        cambios = por_gen.get((grupo, acc))
        if not cambios:
            continue
        seq = secuencias[rid]
        q = seq if strand == "+" else rc(seq)
        q0 = qs if strand == "+" else qlen - qe
        bls = blocks(cg, ts, q0)
        for pos in {int(m["position"]) for m in cambios}:
            r0 = 3 * (pos - 1)
            idx = [base_en(bls, r0 + i) for i in range(3)]
            if None in idx or idx[1] != idx[0] + 1 or idx[2] != idx[1] + 1:
                continue                      # el codón cae en un hueco o tiene inserción en medio
            cuenta[(grupo, acc, pos)][CODON.get(q[idx[0]:idx[0] + 3], "X")] += 1

    filas = []
    for (grupo, acc), cambios in sorted(por_gen.items()):
        for m in cambios:
            c = cuenta.get((grupo, acc, int(m["position"])), Counter())
            n, ref, alt = sum(c.values()), c[m["ref_aa"]], c[m["alt_aa"]]
            if m["ref_coincide"] != "1" or n < a.min_reads:
                estado = "no_evaluable"
            elif alt >= a.min_alt and alt / n >= a.min_frac and alt > ref:
                estado = "detectada"
            else:
                estado = "no_detectada"
            filas.append([a.sample, grupos[grupo], m["gene"], m["position"], m["mutation"], m["class"].lower(),
                          m["subclass"].lower(), n, ref, alt, round(alt / n, 3) if n else 0, estado])
    write_tsv(salida, filas)


if __name__ == "__main__":
    main()
