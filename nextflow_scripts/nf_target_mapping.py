#!/usr/bin/env python3
"""Fase 3 microbioma: ¿hay suficiente de una especie pedida para poder comparar cepas?

Mapea las lecturas sin humano (minimap2 map-ont) contra la referencia de la especie y mide cuánto
del genoma queda cubierto. La decisión NO sale de Kraken2: sale de la cobertura.

Filtros por lectura (una sola alineación por lectura, la mejor):
  MAPQ >= --min-mapq, fracción de la lectura alineada >= --min-aligned-fraction,
  identidad (coincidencias / longitud del bloque) >= --min-identity.
La profundidad por posición se calcula con los intervalos alineados (no distingue inserciones
ni deleciones internas: es una estimación suficiente para decidir si merece la pena comparar).

Estado:
  comparable               >= --min-breadth del genoma con profundidad >= --min-depth
  detectada_no_comparable  detectada (>= --min-detect-breadth a 1x) pero sin llegar a lo anterior
  no_detectada             por debajo de --min-detect-breadth a 1x
  sin_lecturas             FASTQ vacío

Salidas (directorio actual):
  <muestra>.<especie>.cobertura.tsv       una fila con las métricas y el estado
  <muestra>.<especie>.mapped.fastq.gz     lecturas que pasan los filtros (para la comparación de cepas)
"""
import argparse
import csv
import gzip
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

try:
    import numpy as np
except ImportError:  # pragma: no cover - el entorno del proyecto trae numpy
    np = None

COLS = ["sample", "sample_type", "species", "reference", "ref_length", "reads_total", "reads_mapped",
        "fraction_reads", "bases_mapped", "mean_depth", "median_depth", "breadth_1x", "breadth_5x",
        "breadth_10x", "breadth_20x", "min_depth", "min_breadth", "status"]


def slug(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_") or "especie"


def opener(path):
    return gzip.open if str(path).endswith(".gz") else open


def fasta_lengths(path):
    lengths, name = {}, None
    with opener(path)(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name:
                lengths[name] += len(line.strip())
    return lengths


def has_reads(path):
    with opener(path)(path, "rt") as fh:
        return bool(fh.readline().strip())


def best_alignments(paf_lines, min_mapq, min_frac, min_identity):
    """Una alineación por lectura (la de más coincidencias) que pasa los filtros."""
    best = {}
    for line in paf_lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
        tname, ts, te = f[5], int(f[7]), int(f[8])
        matches, block, mapq = int(f[9]), int(f[10]), int(f[11])
        if mapq < min_mapq or qlen == 0 or block == 0:
            continue
        if (qe - qs) / qlen < min_frac or matches / block < min_identity:
            continue
        prev = best.get(f[0])
        if prev is None or matches > prev[3]:
            best[f[0]] = (tname, ts, te, matches)
    return best


def depth_profile(best, lengths):
    """Profundidad por posición y contig a partir de los intervalos alineados."""
    diff = {c: [0] * (n + 1) for c, n in lengths.items()}
    for tname, ts, te, _ in best.values():
        if tname in diff:
            diff[tname][ts] += 1
            diff[tname][min(te, lengths[tname])] -= 1
    out = []
    for c, n in lengths.items():
        d = diff[c]
        if np is not None:
            out.append(np.cumsum(np.array(d[:n], dtype=np.int64)))
        else:  # pragma: no cover
            acc, row = 0, []
            for v in d[:n]:
                acc += v
                row.append(acc)
            out.append(row)
    return out


def metrics(profiles, ref_len):
    if ref_len == 0:
        return 0.0, 0.0, {1: 0.0, 5: 0.0, 10: 0.0, 20: 0.0}
    if np is not None:
        allp = np.concatenate(profiles)
        mean, median = float(allp.mean()), float(np.median(allp))
        breadth = {k: float((allp >= k).sum()) / ref_len for k in (1, 5, 10, 20)}
    else:  # pragma: no cover
        allp = [v for p in profiles for v in p]
        srt = sorted(allp)
        mean, median = sum(allp) / ref_len, float(srt[len(srt) // 2])
        breadth = {k: sum(1 for v in allp if v >= k) / ref_len for k in (1, 5, 10, 20)}
    return mean, median, breadth


def write_row(path, row):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        w.writerow(row)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--sample-type", default="otro")
    p.add_argument("--species", required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--min-aligned-fraction", type=float, default=0.7)
    p.add_argument("--min-identity", type=float, default=0.90)
    p.add_argument("--min-depth", type=int, default=10)
    p.add_argument("--min-breadth", type=float, default=0.5)
    p.add_argument("--min-detect-breadth", type=float, default=0.01)
    a = p.parse_args()

    tag = f"{a.sample}.{slug(a.species)}"
    out_tsv, out_fq = Path(f"{tag}.cobertura.tsv"), Path(f"{tag}.mapped.fastq.gz")
    lengths = fasta_lengths(a.reference)
    ref_len = sum(lengths.values())
    if ref_len == 0:
        raise SystemExit(f"La referencia {a.reference} está vacía o no es un FASTA.")

    def row(status, total=0, mapped=0, bases=0, mean=0.0, median=0.0, br=None):
        br = br or {1: 0.0, 5: 0.0, 10: 0.0, 20: 0.0}
        return [a.sample, a.sample_type, a.species, Path(a.reference).name, ref_len, total, mapped,
                f"{mapped / total:.6f}" if total else "0", bases, f"{mean:.3f}", f"{median:.1f}",
                f"{br[1]:.4f}", f"{br[5]:.4f}", f"{br[10]:.4f}", f"{br[20]:.4f}",
                a.min_depth, a.min_breadth, status]

    if not has_reads(a.reads):
        with gzip.open(out_fq, "wt"):
            pass
        write_row(out_tsv, row("sin_lecturas"))
        return

    cmd = ["minimap2", "-x", "map-ont", "-c", "--secondary=no", "-t", str(a.threads),
           str(a.reference), str(a.reads)]
    print("+", " ".join(cmd), flush=True)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=sys.stderr, text=True)
    best = best_alignments(proc.stdout, a.min_mapq, a.min_aligned_fraction, a.min_identity)
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 falló con código {proc.returncode}")

    # Una pasada por el FASTQ: cuenta lecturas y guarda las que pasan los filtros.
    total = 0
    with opener(a.reads)(a.reads, "rt") as fin, gzip.open(out_fq, "wt") as fout:
        while True:
            head = fin.readline()
            if not head:
                break
            rest = [fin.readline() for _ in range(3)]
            total += 1
            if head[1:].split()[0] in best:
                fout.write(head + "".join(rest))

    profiles = depth_profile(best, lengths)
    mean, median, br = metrics(profiles, ref_len)
    bases = sum(te - ts for _, ts, te, _ in best.values())
    breadth_min = br[a.min_depth] if a.min_depth in br else metrics_at(profiles, ref_len, a.min_depth)
    if breadth_min >= a.min_breadth:
        status = "comparable"
    elif br[1] >= a.min_detect_breadth:
        status = "detectada_no_comparable"
    else:
        status = "no_detectada"
    write_row(out_tsv, row(status, total, len(best), bases, mean, median, br))


def metrics_at(profiles, ref_len, depth):
    allp = np.concatenate(profiles) if np is not None else [v for p in profiles for v in p]
    n = (allp >= depth).sum() if np is not None else sum(1 for v in allp if v >= depth)
    return float(n) / ref_len


if __name__ == "__main__":
    main()
