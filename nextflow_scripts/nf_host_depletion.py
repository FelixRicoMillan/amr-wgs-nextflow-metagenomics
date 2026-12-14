#!/usr/bin/env python3
"""Fase 1 microbioma: quita las lecturas humanas de un FASTQ ONT.

Mapea las lecturas contra una referencia humana con minimap2 (salida PAF) y descarta
las que quedan alineadas en una fracción mínima de su longitud. NO se guarda ninguna
lectura humana: solo se escribe el FASTQ sin humano y un resumen con los contajes.

Segunda criba opcional (--kraken-filter): sobre las lecturas que conservó minimap2 se ejecuta
Kraken2 y se descartan también las que clasifica como Homo sapiens (taxid 9606). Atrapa
lecturas humanas que alinean mal contra la referencia (variación, regiones ausentes en ella).

Salidas (en el directorio actual):
  <muestra>.nohuman.fastq.gz     lecturas conservadas
  <muestra>.host_depletion.tsv   resumen (lecturas y bases totales, humanas y conservadas)
"""
import argparse
import csv
import gzip
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))
from pipeline_config import CONFIG, project_path  # noqa: E402


def union_length(intervals):
    """Longitud cubierta por la unión de intervalos [inicio, fin) de la lectura."""
    total = 0
    cur_s = cur_e = None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s
    return total


def human_read_ids(paf_lines, min_aligned_fraction):
    """Identificadores de lectura cuya fracción alineada es >= min_aligned_fraction.

    minimap2 imprime juntas todas las líneas de una misma lectura, así que se procesa
    en streaming y solo se guarda el conjunto de IDs humanos.
    """
    human = set()
    current = None
    qlen = 0
    intervals = []

    def close():
        if current is not None and qlen > 0:
            if union_length(intervals) / qlen >= min_aligned_fraction:
                human.add(current)

    for line in paf_lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        qname, ql, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
        if qname != current:
            close()
            current, qlen, intervals = qname, ql, []
        intervals.append((qs, qe))
    close()
    return human


def open_text(path, mode):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


HUMAN_TAXID = "9606"


def kraken_human_ids(reads, threads, memory_mapping, confidence, taxid=HUMAN_TAXID):
    """IDs de lecturas que Kraken2 clasifica como Homo sapiens (se lee la salida por lectura en streaming)."""
    kmic = CONFIG.get("kraken2_microbioma")
    kcfg = kmic or CONFIG.get("kraken2") or {}
    if "database" not in kcfg:
        raise SystemExit("Falta kraken2.database (o kraken2_microbioma.database) en config/databases.yaml")
    db = project_path(kcfg["database"])
    # La salida por lectura va a stdout (por defecto). OJO: "--output -" la SILENCIA en Kraken2.
    cmd = ["kraken2", "--db", str(db), "--threads", str(threads)]
    if confidence:
        cmd += ["--confidence", str(confidence)]
    if memory_mapping:
        cmd.append("--memory-mapping")
    cmd.append(str(reads))
    print("+", " ".join(cmd), flush=True)
    ids = set()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        # C/U <tab> id <tab> taxid <tab> longitud <tab> k-meros
        if len(f) >= 3 and f[0] == "C" and f[2] == taxid:
            ids.add(f[1])
    if proc.wait() != 0:
        raise SystemExit(f"kraken2 falló con código {proc.returncode}")
    return ids


def write_fastq(src, dest, exclude):
    """Copia src a dest (gzip) sin las lecturas de `exclude`; devuelve (lecturas, bases, lecturas_excluidas, bases_excluidas)."""
    reads = bases = ex_reads = ex_bases = 0
    with open_text(src, "rt") as fin, gzip.open(dest, "wt") as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline()
            plus = fin.readline()
            qual = fin.readline()
            if not qual:
                raise SystemExit("FASTQ truncado o con un número de líneas no múltiplo de 4")
            length = len(seq.rstrip("\n"))
            rid = header[1:].split()[0] if header.startswith("@") else header.split()[0]
            reads += 1
            bases += length
            if rid in exclude:
                ex_reads += 1
                ex_bases += length
            else:
                fout.write(header + seq + plus + qual)
    return reads, bases, ex_reads, ex_bases


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-aligned-fraction", type=float, default=0.5,
                   help="fracción de la lectura alineada al humano a partir de la cual se descarta (0-1)")
    p.add_argument("--ref", default=None,
                   help="referencia humana (FASTA o índice .mmi); por defecto, la de config/databases.yaml")
    p.add_argument("--kraken-filter", action="store_true",
                   help="segunda criba: descarta también las lecturas que Kraken2 clasifica como Homo sapiens")
    p.add_argument("--kraken-confidence", type=float, default=0.0,
                   help="--confidence de Kraken2 en la segunda criba (0 = por defecto de Kraken2)")
    p.add_argument("--kraken-memory-mapping", action="store_true")
    a = p.parse_args()

    if not a.sample or "/" in a.sample or a.sample in (".", ".."):
        p.error("ID de muestra no válido")
    if a.threads < 1:
        p.error("--threads debe ser >= 1")
    if not 0 < a.min_aligned_fraction <= 1:
        p.error("--min-aligned-fraction debe estar en (0, 1]")
    if not 0 <= a.kraken_confidence <= 1:
        p.error("--kraken-confidence debe estar en [0, 1]")

    ref = a.ref
    ref_name = a.ref
    if ref is None:
        cfg = CONFIG.get("human_host") or {}
        candidates = [project_path(x) for x in (cfg.get("index"), cfg.get("fasta")) if x]
        if not candidates:
            raise SystemExit("Falta human_host.fasta (o human_host.index) en config/databases.yaml")
        ref_name = cfg.get("name") or str(candidates[0])
        # Primero el índice precalculado si existe; si no, el FASTA.
        ref = next((c for c in candidates if c.is_file()), candidates[0])
    ref = Path(ref)
    if not ref.is_file():
        raise SystemExit(f"No existe la referencia humana: {ref}. Descárgala y ajusta config/databases.yaml")

    cmd = ["minimap2", "-x", "map-ont", "--secondary=no", "-t", str(a.threads), str(ref), a.reads]
    print("+", " ".join(cmd), flush=True)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    human = human_read_ids(proc.stdout, a.min_aligned_fraction)
    if proc.wait() != 0:
        raise SystemExit(f"minimap2 falló con código {proc.returncode}")

    out_fq = Path(f"{a.sample}.nohuman.fastq.gz")
    tmp_fq = Path(f"{a.sample}.nohuman.fastq.gz.tmp")
    kraken_human = set()
    if a.kraken_filter:
        # Segunda criba: Kraken2 sobre lo que conservó minimap2 (si no queda nada, no hay nada que clasificar)
        mm2_fq = Path(f"{a.sample}.mm2kept.fastq.gz.tmp")
        n_kept, _, _, _ = write_fastq(a.reads, mm2_fq, human)
        try:
            if n_kept > 0:
                kraken_human = kraken_human_ids(mm2_fq, a.threads,
                                                a.kraken_memory_mapping, a.kraken_confidence)
        finally:
            mm2_fq.unlink(missing_ok=True)
    reads_total, bases_total, reads_human, bases_human = write_fastq(a.reads, tmp_fq, human | kraken_human)
    os.replace(tmp_fq, out_fq)
    reads_human_kraken = len(kraken_human)

    reads_kept = reads_total - reads_human
    bases_kept = bases_total - bases_human
    row = {
        "sample": a.sample,
        "reference": ref_name,
        "min_aligned_fraction": a.min_aligned_fraction,
        "reads_total": reads_total,
        "bases_total": bases_total,
        "reads_human": reads_human,
        "bases_human": bases_human,
        "human_read_fraction": round(reads_human / reads_total, 6) if reads_total else 0,
        "human_base_fraction": round(bases_human / bases_total, 6) if bases_total else 0,
        "reads_kept": reads_kept,
        "bases_kept": bases_kept,
        "kraken_filter": "si" if a.kraken_filter else "no",
        "reads_human_kraken": reads_human_kraken,
        # Una muestra sin lecturas útiles NO detiene el flujo: se anota y se sigue con las demás.
        "status": ("sin_lecturas" if reads_total == 0
                   else "sin_lecturas_tras_depleccion" if reads_kept == 0 else "ok"),
    }
    with open(f"{a.sample}.host_depletion.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=row.keys(), delimiter="\t")
        w.writeheader()
        w.writerow(row)
    print(f"{a.sample}: {reads_human}/{reads_total} lecturas humanas descartadas; "
          f"quedan {bases_kept} bases", flush=True)
    if row["status"] != "ok":
        print(f"AVISO {a.sample}: {row['status']}. El FASTQ de salida está vacío.", flush=True)


if __name__ == "__main__":
    main()
