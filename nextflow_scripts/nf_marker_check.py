#!/usr/bin/env python3
"""Fase 2: busca genes marcadores de Shigella / E. coli enteroinvasiva (ipaH y genes del plásmido de invasión).

Evidencia independiente del parecido de genoma: E. coli y Shigella se confunden en el perfil, pero ipaH
no está en E. coli comensal ni en la mayoría de las uropatógenas. Las lecturas se mapean contra un
FASTA pequeño de marcadores (anexos/construir_marcadores.py); el nombre de cada secuencia es
grupo|gen|ensamblado|locus. Una lectura cuenta para un grupo si su mejor alineamiento con ese grupo tiene
identidad >= --min-identity y cubre >= --min-block bases (las lecturas largas casi nunca se alinean enteras:
el gen es solo un trozo). Cada lectura cuenta una sola vez por grupo, aunque case con varias copias.

Estado por grupo: detectado (>= --min-reads lecturas), trazas (1 a --min-reads - 1), no_detectado.
Un resultado «no_detectado» no descarta Shigella si la muestra tiene pocas lecturas de Escherichia.

Salida (directorio actual): <muestra>.marcadores.tsv, una fila por grupo (también los que dan 0).
"""
import argparse
import csv
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nf_panel_profile import count_reads  # noqa: E402
from nf_target_mapping import fasta_lengths, has_reads  # noqa: E402

COLS = ["sample", "grupo", "lecturas", "identidad_media", "genes", "estado", "reads_total"]


def group_of(contig):
    return contig.split("|", 1)[0]


def gene_of(contig):
    parts = contig.split("|")
    return parts[1] if len(parts) > 1 else parts[0]


def classify(paf_lines, marker_len, min_identity, min_block):
    """-> {grupo: [lecturas, suma de identidades, Counter de genes]} con la mejor alineación de cada lectura por grupo."""
    result = defaultdict(lambda: [0, 0.0, Counter()])
    current, best = None, {}

    def flush():
        for grp, (_, ident, gene) in best.items():
            result[grp][0] += 1
            result[grp][1] += ident
            result[grp][2][gene] += 1

    for line in paf_lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        if f[0] != current:
            flush()
            current, best = f[0], {}
        contig = f[5]
        matches, block = int(f[9]), int(f[10])
        if block == 0 or matches / block < min_identity:
            continue
        if block < min(min_block, 0.5 * marker_len.get(contig, min_block)):
            continue
        grp = group_of(contig)
        if grp not in best or matches > best[grp][0]:
            best[grp] = (matches, matches / block, gene_of(contig))
    flush()
    return result


def state(n, min_reads):
    if n >= min_reads:
        return "detectado"
    return "trazas" if n > 0 else "no_detectado"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--markers", required=True, help="FASTA de marcadores")
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--min-identity", type=float, default=0.85)
    p.add_argument("--min-block", type=int, default=500)
    p.add_argument("--min-reads", type=int, default=3)
    a = p.parse_args()

    lengths = fasta_lengths(a.markers)
    groups = sorted({group_of(c) for c in lengths}, key=lambda g: (g != "ipaH", g))
    out = Path(f"{a.sample}.marcadores.tsv")
    result, total = {}, 0
    if has_reads(a.reads):
        total = count_reads(a.reads)
        cmd = ["minimap2", "-x", "map-ont", "-c", "-t", str(a.threads), a.markers, a.reads]
        print("+", " ".join(cmd), flush=True)
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=sys.stderr, text=True)
        result = classify(proc.stdout, lengths, a.min_identity, a.min_block)
        if proc.wait() != 0:
            raise SystemExit(f"minimap2 falló con código {proc.returncode}")

    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        for g in groups:
            n, ident, genes = result.get(g, [0, 0.0, Counter()])
            w.writerow([a.sample, g, n, f"{ident / n:.4f}" if n else "",
                        ", ".join(f"{k}:{v}" for k, v in genes.most_common(4)), state(n, a.min_reads), total])


if __name__ == "__main__":
    main()
