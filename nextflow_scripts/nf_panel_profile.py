#!/usr/bin/env python3
"""Fase 2 (método minimap2): perfil de las lecturas sin humano por mapeo contra un panel de genomas.

Cada lectura se asigna a la especie del panel donde alinea mejor. A diferencia de Kraken2, además de
contar lecturas mide cuánto del genoma de cada especie queda cubierto: una especie real cubre el
genoma repartido, una confusión con una especie hermana o con genes compartidos no.

Panel: un FASTA; la especie es lo que hay antes de la primera «|» del nombre del contig
(Escherichia_coli|NC_000913.3). Una especie puede tener varios genomas de referencia (cepas de
distintos grupos filogenéticos): el nombre es entonces Especie|ensamblado|contig. Para decidir a qué
especie va una lectura cuenta el mejor alineamiento entre todas las referencias de la especie; la
profundidad y la amplitud se miden sobre una sola referencia, la que más lecturas de la especie
recibe como mejor alineamiento. Solo ve lo que está en el panel.

Reglas por lectura (valores iniciales, a calibrar con muestras reales):
  - cuenta una alineación si alinea >= --min-aligned-fraction de la lectura con identidad >= --min-identity
  - si otra especie queda dentro de --ambiguity-ratio de las coincidencias de la mejor, la lectura es
    «ambigua» y no se asigna a ninguna; se cuenta aparte.

Estado por especie (se informan las que tienen >= --min-reads lecturas):
  comparable               >= --min-breadth del genoma con profundidad >= --min-depth
  detectada_no_comparable  cubre >= --min-detect-breadth del genoma a 1x, sin llegar a lo anterior
  evidencia_baja           lecturas concentradas en una región pequeña (típico de genes compartidos)

Salidas (directorio actual):
  <muestra>.panel_profile.tsv   una fila por especie
  <muestra>.panel_summary.tsv   una fila: lecturas, asignadas, ambiguas, sin alinear
  <muestra>.panel_todas.tsv     TODAS las especies con lecturas asignadas, sin mínimo (sample, species, reads)
  <muestra>.panel_ambiguas.tsv  parejas de especies que no se pudieron separar
"""
import argparse
import csv
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nf_target_mapping import fasta_lengths, has_reads, opener  # noqa: E402

try:
    import numpy as np
except ImportError:  # pragma: no cover
    np = None

PROFILE_COLS = ["sample", "sample_type", "species", "ref_length", "reads", "fraction_reads", "bases_mapped",
                "mean_depth", "breadth_1x", "breadth_5x", "breadth_10x", "mean_identity", "status", "reference"]
SUMMARY_COLS = ["sample", "sample_type", "reads_total", "reads_assigned", "reads_ambiguous", "reads_unaligned",
                "species_reported", "top_species", "top_fraction", "status"]


def species_of(contig):
    return contig.split("|", 1)[0].replace("_", " ")


def assembly_of(contig):
    """Ensamblado de un contig llamado Especie|ensamblado|contig; '' si el panel solo tiene un genoma por especie."""
    parts = contig.split("|")
    return parts[1] if len(parts) >= 3 else ""


def count_reads(path):
    n = 0
    with opener(path)(path, "rt") as fh:
        for i, _ in enumerate(fh):
            n = i + 1
    return n // 4


def resolve(alns, ratio):
    """alns: lista de (especie, contig, ts, te, matches, identidad).
    -> ('asignada', mejor aln, alns de esa especie) | ('ambigua', especies, None)."""
    best = {}
    for a in alns:
        if a[0] not in best or a[4] > best[a[0]][4]:
            best[a[0]] = a
    ranked = sorted(best.values(), key=lambda a: -a[4])
    if len(ranked) > 1 and ranked[1][4] >= ratio * ranked[0][4]:
        close = [a[0] for a in ranked if a[4] >= ratio * ranked[0][4]]
        return "ambigua", tuple(sorted(close)), None
    return "asignada", ranked[0], [a for a in alns if a[0] == ranked[0][0]]


def classify(paf_lines, contig_species, min_frac, min_identity, ratio):
    kept = defaultdict(list)          # especie -> [alineaciones de esa especie en cada lectura asignada]
    ident = defaultdict(float)
    assigned = Counter()
    ambiguous = Counter()
    n_amb = 0
    current, alns = None, []

    def flush():
        nonlocal n_amb
        if not alns:
            return
        kind, res, sp_alns = resolve(alns, ratio)
        if kind == "ambigua":
            ambiguous[res] += 1
            n_amb += 1
        else:
            sp = res[0]
            kept[sp].append(sp_alns)
            ident[sp] += res[5]
            assigned[sp] += 1

    for line in paf_lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        if f[0] != current:
            flush()
            current, alns = f[0], []
        qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
        matches, block = int(f[9]), int(f[10])
        if qlen == 0 or block == 0 or (qe - qs) / qlen < min_frac or matches / block < min_identity:
            continue
        sp = contig_species.get(f[5])
        if sp is None:
            continue
        alns.append((sp, f[5], int(f[7]), int(f[8]), matches, matches / block))
    flush()
    return kept, ident, assigned, ambiguous, n_amb


def reference_spans(read_alns, contig_assembly):
    """Referencia (ensamblado) de una especie y los intervalos alineados sobre ella.
    Referencia = la que más lecturas tiene como mejor alineamiento de la especie."""
    votes = Counter(contig_assembly[max(alns, key=lambda a: a[4])[1]] for alns in read_alns)
    chosen = votes.most_common(1)[0][0]
    spans = []
    for alns in read_alns:
        on_ref = [a for a in alns if contig_assembly[a[1]] == chosen]
        if on_ref:
            best = max(on_ref, key=lambda a: a[4])
            spans.append((best[1], best[2], best[3]))
    return chosen, spans


def species_metrics(spans, contig_lengths):
    """Profundidad y amplitud de una especie a partir de los intervalos alineados."""
    total = sum(contig_lengths.values())
    diffs = {c: np.zeros(n + 1, dtype=np.int32) for c, n in contig_lengths.items()}
    bases = 0
    for c, ts, te in spans:
        if c in diffs:
            diffs[c][ts] += 1
            diffs[c][min(te, contig_lengths[c])] -= 1
            bases += te - ts
    depth = np.concatenate([np.cumsum(d[:-1]) for d in diffs.values()])
    return {"bases": bases, "mean": float(depth.mean()), "b1": float((depth >= 1).sum()) / total,
            "b5": float((depth >= 5).sum()) / total, "b10": float((depth >= 10).sum()) / total,
            "bmin": depth}


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--sample-type", default="otro")
    p.add_argument("--reads", required=True)
    p.add_argument("--panel", required=True, help="FASTA del panel")
    p.add_argument("--index", default=None, help="índice .mmi del panel (acelera; si falta se usa el FASTA)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-aligned-fraction", type=float, default=0.7)
    p.add_argument("--min-identity", type=float, default=0.85)
    p.add_argument("--ambiguity-ratio", type=float, default=0.98)
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--min-depth", type=int, default=10)
    p.add_argument("--min-breadth", type=float, default=0.5)
    p.add_argument("--min-detect-breadth", type=float, default=0.02)
    a = p.parse_args()
    if np is None:
        raise SystemExit("Falta numpy en el entorno.")

    s = a.sample
    profile, summary, amb_path = Path(f"{s}.panel_profile.tsv"), Path(f"{s}.panel_summary.tsv"), Path(f"{s}.panel_ambiguas.tsv")
    todas_path = Path(f"{s}.panel_todas.tsv")
    if not has_reads(a.reads):
        write_tsv(todas_path, ["sample", "species", "reads"], [])
        write_tsv(profile, PROFILE_COLS, [])
        write_tsv(amb_path, ["especies", "lecturas"], [])
        write_tsv(summary, SUMMARY_COLS, [[s, a.sample_type, 0, 0, 0, 0, 0, "", 0.0, "sin_lecturas"]])
        return

    lengths = fasta_lengths(a.panel)
    contig_species = {c: species_of(c) for c in lengths}
    contig_assembly = {c: assembly_of(c) for c in lengths}
    by_ref = defaultdict(lambda: defaultdict(dict))     # especie -> ensamblado -> {contig: longitud}
    for c, n in lengths.items():
        by_ref[contig_species[c]][contig_assembly[c]][c] = n

    target = a.index if a.index and Path(a.index).is_file() else a.panel
    cmd = ["minimap2", "-x", "map-ont", "-c", "-t", str(a.threads), str(target), str(a.reads)]
    print("+", " ".join(cmd), flush=True)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=sys.stderr, text=True)
    kept, ident, assigned, ambiguous, n_amb = classify(
        proc.stdout, contig_species, a.min_aligned_fraction, a.min_identity, a.ambiguity_ratio)
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 falló con código {proc.returncode}")

    total = count_reads(a.reads)
    n_assigned = sum(assigned.values())
    # Sin mínimo de lecturas: todas las especies asignadas (el perfil de abajo sí aplica --min-reads)
    write_tsv(todas_path, ["sample", "species", "reads"], [[s, sp, n] for sp, n in assigned.most_common()])
    rows = []
    for sp, n in assigned.most_common():
        if n < a.min_reads:
            continue
        asm, spans = reference_spans(kept[sp], contig_assembly)
        ref_lengths = by_ref[sp][asm]
        ref_total = sum(ref_lengths.values())
        m = species_metrics(spans, ref_lengths)
        b_min = float((m["bmin"] >= a.min_depth).sum()) / ref_total
        if b_min >= a.min_breadth:
            status = "comparable"
        elif m["b1"] >= a.min_detect_breadth:
            status = "detectada_no_comparable"
        else:
            status = "evidencia_baja"
        rows.append([s, a.sample_type, sp, ref_total, n, f"{n / total:.6f}", m["bases"],
                     f"{m['mean']:.3f}", f"{m['b1']:.4f}", f"{m['b5']:.4f}", f"{m['b10']:.4f}",
                     f"{ident[sp] / n:.4f}", status, asm])
    write_tsv(profile, PROFILE_COLS, rows)
    write_tsv(amb_path, ["especies", "lecturas"],
              [[" / ".join(k), v] for k, v in ambiguous.most_common()])
    top = rows[0] if rows else None
    write_tsv(summary, SUMMARY_COLS, [[
        s, a.sample_type, total, n_assigned, n_amb, total - n_assigned - n_amb, len(rows),
        top[2] if top else "", top[5] if top else "0.0", "ok" if rows else "sin_especies"]])


if __name__ == "__main__":
    main()
