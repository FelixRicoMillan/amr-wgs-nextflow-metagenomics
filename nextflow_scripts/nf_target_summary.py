#!/usr/bin/env python3
"""Junta tablas TSV con las mismas columnas (cobertura por especie o perfil por mapeo) en una sola.

Uso: nf_target_summary.py [--out SALIDA.tsv] tabla1.tsv tabla2.tsv ...
Salida (directorio actual): cobertura_especies.tsv por defecto, ordenada por muestra y especie.
"""
import csv
import sys


def main():
    args = sys.argv[1:]
    out = "cobertura_especies.tsv"
    if args and args[0] == "--out":
        out, args = args[1], args[2:]
    paths = args
    if not paths:
        raise SystemExit("Uso: nf_target_summary.py [--out SALIDA.tsv] <tablas .tsv>")
    rows, cols = [], None
    for path in paths:
        with open(path, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            cols = cols or reader.fieldnames
            rows.extend(reader)
    rows.sort(key=lambda r: (r.get("sample", ""), r.get("species", "")))
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
