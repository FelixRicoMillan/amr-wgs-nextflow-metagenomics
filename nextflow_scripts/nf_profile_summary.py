#!/usr/bin/env python3
"""Fase 2 microbioma: junta los perfiles de todas las muestras.

Un blanco es una muestra más (sample_type 'blanco'): no se marca ni se filtra nada.
Salidas (directorio actual):
  perfil_microbioma.tsv   formato largo: una fila por muestra y especie
  perfil_matriz.tsv       especies x muestras (fracción de Kraken2)
"""
import argparse
import csv

LONG_COLS = ["sample", "sample_type", "taxid", "species", "kraken_reads", "kraken_fraction",
             "bracken_reads", "bracken_fraction_classified"]


def read_profiles(paths):
    rows = []
    for path in paths:
        with open(path, newline="", encoding="utf-8") as fh:
            rows.extend(csv.DictReader(fh, delimiter="\t"))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("profiles", nargs="+", help="ficheros *.taxonomic_profile.tsv")
    a = p.parse_args()

    rows = read_profiles(a.profiles)
    rows.sort(key=lambda r: (r["sample"], -int(r["kraken_reads"])))
    with open("perfil_microbioma.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=LONG_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    samples = sorted({r["sample"] for r in rows})
    species = {}
    cell = {}
    for r in rows:
        species[r["taxid"]] = r["species"]
        cell[(r["taxid"], r["sample"])] = r["kraken_fraction"]
    with open("perfil_matriz.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["taxid", "species"] + samples)
        for taxid in sorted(species, key=lambda t: species[t]):
            w.writerow([taxid, species[taxid]] + [cell.get((taxid, s), "0") for s in samples])


if __name__ == "__main__":
    main()
