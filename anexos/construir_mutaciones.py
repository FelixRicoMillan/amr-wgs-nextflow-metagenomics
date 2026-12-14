#!/usr/bin/env python3
"""Construye la base de mutaciones puntuales de la capa 5 (resistencia por cambio de aminoácido).

AMRFinderPlus da las mutaciones por PROTEÍNA (AMRProt-mutation.tsv: accesión de la proteína de referencia,
posición y cambio, p. ej. gyrA_S83L). Este script localiza cada una de esas proteínas en el genoma de
referencia de la especie (el del panel de genomas) y escribe:

  genes.fa         secuencia codificante (nt) de cada gen con mutaciones, un registro por gen y grupo
                   (>grupo|accesión|gen), en el sentido del gen
  mutaciones.tsv   una fila por cambio: grupo, especie, accesión, gen, posición, aa de referencia, aa mutado,
                   símbolo, clase, subclase, ref_coincide (1 si la numeración de la proteína de referencia vale en el genoma:
                   misma posición y entorno igual; 
                   AMRFinderPlus espera; con 0 el cambio no se evalúa) y genoma_aa (el aa que lleva el genoma del
                   panel; si ya es el mutado, ese genoma es una cepa resistente y no cambia nada: la lectura decide)

Solo se usan los cambios de un aminoácido por otro (gyrA_S83L). Las inserciones, deleciones, codones de
parada y mutaciones en promotores o ARN no se incluyen; el script dice cuántos se quedan fuera.

Para añadir una especie a la capa 5 basta una línea en GRUPOS (el grupo de AMRFinderPlus y el nombre de la
especie tal como está en el panel) y volver a ejecutar este script.

Uso:
  python3 anexos/construir_mutaciones.py --panel db/panel/panel.fa --amr db/amr --out db/mutaciones
"""
import argparse
import csv
import re
import sys
from pathlib import Path

# grupo de AMRFinderPlus (primera columna de AMRProt-mutation.tsv) -> especie (nombre del panel, con espacios)
GRUPOS = {
    "Escherichia": "Escherichia coli",
    "Klebsiella_pneumoniae": "Klebsiella pneumoniae",
    "Enterococcus_faecalis": "Enterococcus faecalis",
}

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {x + y + z: _AA[i] for i, (x, y, z) in enumerate((x, y, z) for x in _B for y in _B for z in _B)}
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(_COMP)[::-1]


def tr(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def leer_fasta(path):
    name, buf = None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def genoma_de(panel_fa, panel_tsv, especie):
    """Contigs de un genoma de la especie en el panel: el 'reference genome' si lo hay, si no el primero."""
    guion = especie.replace(" ", "_")
    acc = None
    if panel_tsv and Path(panel_tsv).is_file():
        with open(panel_tsv, newline="", encoding="utf-8") as fh:
            filas = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("especie") == especie]
        for r in filas:
            if r.get("categoria") == "reference genome":
                acc = r["ensamblado"]
                break
        if acc is None and filas:
            acc = filas[0]["ensamblado"]
    contigs = {}
    for name, seq in leer_fasta(panel_fa):
        sp, _, resto = name.partition("|")
        if sp != guion:
            continue
        a, _, contig = resto.partition("|")
        if acc is None:
            acc = a
        if a == acc:
            contigs[contig] = seq
    if not contigs:
        raise SystemExit(f"No encuentro {especie} en el panel {panel_fa}")
    return acc, contigs


class Traducciones:
    """Las seis fases de cada contig, calculadas una sola vez."""

    def __init__(self, contigs):
        self.t = []   # (contig, sentido, fase, secuencia nt en ese sentido, proteína)
        for c, s in contigs.items():
            for sentido, seq in (("+", s), ("-", rc(s))):
                for fase in range(3):
                    self.t.append((c, sentido, fase, seq, tr(seq[fase:])))

    def buscar(self, prot, ident_min=0.85):
        """CDS (nt) de la proteína de referencia en el genoma, o None."""
        n = len(prot)
        anclas = sorted({0, n // 4, n // 2, 3 * n // 4, max(0, n - 20)})
        mejor = None
        for contig, sentido, fase, seq, p in self.t:
            for off in anclas:
                a = prot[off:off + 20]
                k = p.find(a)
                while k != -1:
                    ini = fase + 3 * (k - off)
                    if ini >= 0 and ini + 3 * n <= len(seq):
                        cds = seq[ini:ini + 3 * n]
                        t = tr(cds)
                        ident = sum(x == y for x, y in zip(t, prot)) / n
                        if ident >= ident_min and (mejor is None or ident > mejor[0]):
                            mejor = (ident, cds, t)
                    k = p.find(a, k + 1)
            if mejor and mejor[0] > 0.99:
                break
        return mejor


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, type=Path, help="panel.fa (contigs «Especie|GCF|contig»)")
    ap.add_argument("--panel-tsv", type=Path, default=None, help="panel.tsv (por defecto, el que está junto al panel)")
    ap.add_argument("--amr", required=True, type=Path, help="carpeta de AMRFinderPlus con AMRProt.fa y AMRProt-mutation.tsv")
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    panel_tsv = a.panel_tsv or a.panel.with_name("panel.tsv")

    prot = {}
    for name, seq in leer_fasta(a.amr / "AMRProt.fa"):
        prot[name.split("|")[0]] = seq
    filas_mut = []
    with open(a.amr / "AMRProt-mutation.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["#taxgroup"] in GRUPOS:
                filas_mut.append(r)
    sust = re.compile(r"^(?P<gen>[^_]+(?:_[A-Za-z0-9]+)*?)_(?P<ref>[A-Z])(?P<pos>\d+)(?P<alt>[A-Z])$")

    a.out.mkdir(parents=True, exist_ok=True)
    genes, tabla, fuera = [], [], 0
    for grupo, especie in GRUPOS.items():
        acc_g, contigs = genoma_de(a.panel, panel_tsv, especie)
        print(f"{grupo}: genoma {acc_g} ({sum(map(len, contigs.values())):,} nt)")
        tra = Traducciones(contigs)
        por_acc = {}
        for r in filas_mut:
            if r["#taxgroup"] == grupo:
                por_acc.setdefault(r["accession_version"], []).append(r)
        for acc, filas in sorted(por_acc.items()):
            if acc not in prot:
                print(f"  {acc}: no está en AMRProt.fa")
                fuera += len(filas)
                continue
            hit = tra.buscar(prot[acc])
            gen = filas[0]["standard_mutation_symbol"].split("_")[0]
            if hit is None:
                print(f"  {gen} ({acc}): no se localiza en el genoma; {len(filas)} cambios sin evaluar")
                fuera += len(filas)
                continue
            ident, cds, trad = hit
            genes.append((f"{grupo}|{acc}|{gen}", cds))
            ok = bad = 0
            for r in filas:
                m = sust.match(r["standard_mutation_symbol"])
                if not m:
                    fuera += 1
                    continue
                pos = int(r["mutation_position"])   # posición en la proteína de referencia (el símbolo usa la estándar)
                # la numeración es la de la proteína de referencia: se comprueba que el genoma la comparte
                # alrededor de la posición (ventana de ±4 aa con ≥ 7 de 9 iguales). Si el genoma ya lleva el
                # cambio (cepas resistentes del panel) la posición sigue valiendo: las lecturas dicen qué hay.
                ref_p = prot[acc]
                a0, a1 = max(0, pos - 5), min(len(ref_p), pos + 4)
                igual = sum(x == y for x, y in zip(trad[a0:a1], ref_p[a0:a1]))
                coincide = int(pos <= len(trad) and ref_p[pos - 1] == m["ref"] and igual >= 0.77 * (a1 - a0))
                ok += coincide
                bad += 1 - coincide
                tabla.append([grupo, especie, acc, m["gen"], pos, m["ref"], m["alt"], r["standard_mutation_symbol"],
                              r["class"], r["subclass"], r["mutated_protein_name"], coincide,
                              trad[pos - 1] if pos <= len(trad) else ""])
            print(f"  {gen}: identidad {ident:.3f}; {ok} cambios con referencia coincidente"
                  + (f", {bad} con referencia distinta (no se evalúan)" if bad else ""))
    with open(a.out / "genes.fa", "w", encoding="utf-8") as fh:
        for h, s in genes:
            fh.write(f">{h}\n{s}\n")
    with open(a.out / "mutaciones.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["grupo", "especie", "accession", "gene", "position", "ref_aa", "alt_aa", "mutation", "class",
                    "subclass", "protein", "ref_coincide", "genoma_aa"])
        w.writerows(tabla)
    print(f"{a.out}/genes.fa: {len(genes)} genes; {a.out}/mutaciones.tsv: {len(tabla)} cambios "
          f"({fuera} cambios de otro tipo o sin localizar quedan fuera)")


if __name__ == "__main__":
    sys.exit(main())
