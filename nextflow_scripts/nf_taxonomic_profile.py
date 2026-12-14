#!/usr/bin/env python3
"""Fase 2 microbioma: perfil taxonómico de las lecturas sin humano (Kraken2 + Bracken).

A diferencia del flujo de aislados NO hay puerta MALDI: aquí no se sabe qué especie esperar,
solo se describe lo que hay. Bracken es secundario (su modelo de k-meros está pensado para
lecturas cortas): si falla se avisa y se sigue con los contajes de Kraken2.

Salidas (directorio actual):
  <muestra>.kraken2.report.txt      informe de Kraken2 (si hubo lecturas)
  <muestra>.taxonomic_profile.tsv   una fila por especie con >= --min-reads lecturas
  <muestra>.profile_summary.tsv     una fila: lecturas, clasificadas, especie principal, estado
"""
import argparse
import csv
import gzip
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))
from pipeline_config import CONFIG, project_path  # noqa: E402

PROFILE_COLS = ["sample", "sample_type", "taxid", "species", "kraken_reads", "kraken_fraction",
                "bracken_reads", "bracken_fraction_classified"]
SUMMARY_COLS = ["sample", "sample_type", "reads_total", "reads_classified", "classified_fraction",
                "species_reported", "top_species", "top_fraction", "bracken", "status"]


def has_reads(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        return bool(fh.readline().strip())


def parse_kraken_report(lines):
    """Devuelve (lecturas_totales, lecturas_clasificadas, [(taxid, especie, lecturas_clado)])."""
    unclassified = 0
    root = 0
    species = []
    for line in lines:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6:
            continue
        clade, rank, taxid, name = int(parts[1]), parts[3].strip(), parts[4].strip(), parts[5].strip()
        if rank == "U":
            unclassified = clade
        elif rank == "R" and taxid == "1":
            root = clade
        elif rank == "S":
            species.append((taxid, name, clade))
    return unclassified + root, root, species


def parse_bracken(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[row["taxonomy_id"]] = (int(float(row["new_est_reads"])), float(row["fraction_total_reads"]))
    return out


def run(cmd):
    cmd = [str(c) for c in cmd]
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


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
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-reads", type=int, default=10,
                   help="mínimo de lecturas de Kraken2 para informar una especie")
    p.add_argument("--min-fraction", type=float, default=0.001,
                   help="fracción mínima de las lecturas totales para informar una especie (0.001 = 0,1 %%)")
    p.add_argument("--kraken-memory-mapping", action="store_true")
    a = p.parse_args()

    s = a.sample
    profile = Path(f"{s}.taxonomic_profile.tsv")
    summary = Path(f"{s}.profile_summary.tsv")

    if not has_reads(a.reads):
        print(f"AVISO: {s} no tiene lecturas tras quitar el humano; no se ejecuta Kraken2.", file=sys.stderr)
        write_tsv(profile, PROFILE_COLS, [])
        write_tsv(summary, SUMMARY_COLS, [[s, a.sample_type, 0, 0, 0.0, 0, "", 0.0, "omitido", "sin_lecturas"]])
        return

    # microbioma puede tener su propia base (kraken2_microbioma); si no, la compartida con el flujo de aislados.
    kmic = CONFIG.get("kraken2_microbioma")
    kcfg = kmic or CONFIG.get("kraken2") or {}
    if "database" not in kcfg:
        raise SystemExit("Falta kraken2.database (o kraken2_microbioma.database) en config/databases.yaml")
    db = project_path(kcfg["database"])
    report = Path(f"{s}.kraken2.report.txt")
    cmd = ["kraken2", "--db", db, "--threads", a.threads, "--report", report,
           "--output", "/dev/null"]
    if a.kraken_memory_mapping:
        cmd.append("--memory-mapping")
    run(cmd + [a.reads])

    with open(report, encoding="utf-8") as fh:
        total, classified, species = parse_kraken_report(fh)

    bracken = {}
    bracken_state = "omitido"
    bcfg = dict(CONFIG.get("bracken") or {})
    if kmic:
        bcfg.pop("database", None)   # con base propia de microbioma, Bracken usa esa misma base
    bcfg.update(CONFIG.get("bracken_microbioma") or {})
    if species:
        bout = Path(f"{s}.bracken.species.tsv")
        try:
            run(["bracken", "-d", project_path(bcfg.get("database") or kcfg["database"]),
                 "-i", report, "-o", bout, "-w", Path(f"{s}.bracken.report.txt"),
                 "-r", int(bcfg.get("read_length", 300)), "-l", "S", "-t", int(bcfg.get("threshold", 10))])
            bracken = parse_bracken(bout)
            bracken_state = "ok"
        except (subprocess.CalledProcessError, OSError, KeyError, ValueError) as exc:
            print(f"AVISO: Bracken falló en {s} ({exc}); se informa solo Kraken2.", file=sys.stderr)
            bracken_state = "fallo"

    threshold = max(a.min_reads, a.min_fraction * total)
    kept = sorted((x for x in species if x[2] >= threshold), key=lambda x: -x[2])
    rows = []
    for taxid, name, reads in kept:
        b_reads, b_frac = bracken.get(taxid, ("", ""))
        rows.append([s, a.sample_type, taxid, name, reads, f"{reads / total:.6f}" if total else "0",
                     b_reads, b_frac])
    write_tsv(profile, PROFILE_COLS, rows)

    top = kept[0] if kept else None
    write_tsv(summary, SUMMARY_COLS, [[
        s, a.sample_type, total, classified, f"{classified / total:.6f}" if total else "0",
        len(kept), top[1] if top else "", f"{top[2] / total:.6f}" if top and total else "0.0",
        bracken_state, "ok" if kept else "sin_especies"]])


if __name__ == "__main__":
    main()
