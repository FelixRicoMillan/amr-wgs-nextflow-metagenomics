#!/usr/bin/env python3
"""Construye los índices de minimap2 de la base grande ref_prok_rep_genomes (uno por volumen de BLAST).

Se hace una sola vez. Para cada volumen:
  1. extrae su FASTA con blastdbcmd (temporal),
  2. crea vol_NN.mmi con el preset map-ont (el mismo que usa el mapeo),
  3. guarda la tabla acceso -> taxid -> especie (taxonomia.tsv) y borra el FASTA.

Si un vol_NN.mmi ya existe se salta, así que se puede relanzar tras una interrupción.
Necesita blastdbcmd y minimap2 en el PATH y la base con sus archivos de taxonomía (taxdb).

Espacio: unos 254 GB de índices (estimado: ~9,4 GB por volumen; medido en uno) más el FASTA temporal (~4 GB).
Memoria: el pico medido al indexar un volumen fue de ~27 GB.

Uso:
  python3 anexos/construir_refprok.py [--db db/blast/refprok/ref_prok_rep_genomes] [--out db/blast/ref_prok_indices_minimap2] [--threads 16]
"""
import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def volumes(db):
    db = Path(db)
    found = sorted(db.parent.glob(db.name + ".[0-9][0-9].nin"))
    if found:
        return [str(p.with_suffix("")) for p in found]
    if db.with_suffix(".nin").exists() or Path(str(db) + ".nin").exists():
        return [str(db)]
    raise SystemExit(f"No encuentro volúmenes de {db} (archivos .NN.nin).")


def run(cmd, **kw):
    print("+", " ".join(map(str, cmd)), flush=True)
    subprocess.run(cmd, check=True, **kw)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--db", default=str(ROOT / "db/blast/refprok/ref_prok_rep_genomes"))
    p.add_argument("--out", default=str(ROOT / "db/blast/ref_prok_indices_minimap2"))
    p.add_argument("--threads", type=int, default=16)
    a = p.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    vols = volumes(a.db)
    print(f"{len(vols)} volúmenes; índices en {out}")
    tax_parts = []
    for i, vol in enumerate(vols):
        tag = f"{i:02d}"
        mmi, fa, tax = out / f"vol_{tag}.mmi", out / f"vol_{tag}.fa", out / f"taxonomia_{tag}.tsv"
        if mmi.exists() and tax.exists():
            print(f"vol_{tag}: ya existe, se salta")
            tax_parts.append(tax)
            continue
        with open(fa, "w") as fh:
            run(["blastdbcmd", "-db", vol, "-entry", "all", "-outfmt", "%f"], stdout=fh)
        # tabuladores reales: blastdbcmd no interpreta «\t» escrito como texto
        with open(tax, "w") as fh:
            run(["blastdbcmd", "-db", vol, "-entry", "all", "-outfmt", "%a\t%T\t%S"], stdout=fh)
        tmp = out / f"vol_{tag}.mmi.parcial"
        run(["minimap2", "-x", "map-ont", "-t", str(a.threads), "-d", str(tmp), str(fa)])
        tmp.rename(mmi)
        fa.unlink()
        tax_parts.append(tax)
    final = out / "taxonomia.tsv"
    with open(final, "w") as fh:
        for part in tax_parts:
            fh.write(Path(part).read_text())
    print(f"Listo: {len(vols)} índices y {final}")


if __name__ == "__main__":
    sys.exit(main())
