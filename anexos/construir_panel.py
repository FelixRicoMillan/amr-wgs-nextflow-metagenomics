#!/usr/bin/env python3
"""Construye el panel de genomas para el perfil por mapeo (capa 2, método minimap2).

Lee config/panel_especies.tsv (columna «especie»), elige para cada una la mejor referencia de NCBI
RefSeq, bacterias y hongos (reference genome > representative genome; genoma completo) y escribe:
  db/panel/panel.fa    un FASTA; los contigs se llaman Genero_especie|accesion. Se excluyen los plásmidos
                       (se comparten entre especies y confunden el mapeo)
  db/panel/panel.tsv   qué ensamblado se usó para cada especie, y qué especies no tienen referencia
  db/panel/panel.mmi   índice de minimap2 (si minimap2 está instalado)

Necesita red hacia ftp.ncbi.nlm.nih.gov (se ejecuta en tu máquina). Uso:
  python anexos/construir_panel.py [--especies config/panel_especies.tsv] [--out db/panel]
"""
import argparse
import csv
import gzip
import io
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt"
FUNGI_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/fungi/assembly_summary.txt"  # levaduras del panel
RANK = {"reference genome": 0, "representative genome": 1}


def parse_summary(text):
    rows = []
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 20:
            continue
        rows.append({"accession": f[0], "category": f[4], "organism": f[7], "level": f[11], "date": f[14], "strain": f[8], "ftp": f[19]})
    return rows


def choose_assembly(rows, species, cepa=None):
    """Mejor ensamblado de la especie: reference > representative (genoma completo).
    Si la especie no tiene ninguno, el genoma completo más reciente de RefSeq (categoría «completo»); y si tampoco hay
    genoma completo, el genoma de referencia de NCBI aunque sea de scaffolds o contigs (levaduras).
    Con `cepa` (alternativas separadas por «|»): genoma completo de esa cepa, el primero de la lista que exista."""
    cands = [r for r in rows if (r["organism"].startswith(species + " ") or r["organism"] == species)
             and r["ftp"] not in ("", "na") and r["level"] in ("Complete Genome", "Chromosome")]
    if cepa:
        for alt in [a.strip().lower().replace(" ", "") for a in cepa.split("|") if a.strip()]:
            hit = [r for r in cands if alt in (r["organism"] + " " + r.get("strain", "")).lower().replace(" ", "")]
            if hit:
                return sorted(hit, key=lambda r: (RANK.get(r["category"], 2), r["date"], r["accession"]))[0]
        return None
    ranked = [r for r in cands if r["category"] in RANK]
    if ranked:
        return sorted(ranked, key=lambda r: (RANK[r["category"]], r["level"] != "Complete Genome", r["accession"]))[0]
    complete = [r for r in cands if r["level"] == "Complete Genome"]
    if not complete:
        # Sin genoma completo (habitual en levaduras): el genoma de referencia de NCBI aunque esté en scaffolds o contigs
        ref = [r for r in rows if (r["organism"].startswith(species + " ") or r["organism"] == species)
               and r["ftp"] not in ("", "na") and r["category"] == "reference genome"]
        if not ref:
            return None
        best = sorted(ref, key=lambda r: ({"Scaffold": 0, "Contig": 1}.get(r["level"], 2), r["accession"]))[0]
        return dict(best, category=f"referencia (nivel {best['level']})")
    best = sorted(complete, key=lambda r: (r["date"], r["accession"]), reverse=True)[0]
    return dict(best, category="completo (sin categoría de referencia)")


def rewrite_fasta(text, species, assembly=None):
    """Renombra los contigs a Genero_especie|ensamblado|contig (o Genero_especie|contig sin ensamblado)
    y descarta los plásmidos."""
    tag = species.replace(" ", "_")
    out, keep = [], False
    for line in text.splitlines():
        if line.startswith(">"):
            keep = "plasmid" not in line.lower()
            if keep:
                cid = line[1:].split()[0]
                out.append(f">{tag}|{assembly}|{cid}" if assembly else f">{tag}|{cid}")
        elif keep and line.strip():
            out.append(line.strip())
    return "\n".join(out) + "\n" if out else ""


def fetch(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as exc:  # noqa: BLE001
            if i == tries - 1:
                raise
            print(f"  reintento ({exc})", file=sys.stderr)
            time.sleep(3 * (i + 1))


def main():
    root = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--especies", type=Path, default=root / "config" / "panel_especies.tsv")
    ap.add_argument("--out", type=Path, default=root / "db" / "panel")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    rows = []
    for url, name, size in ((SUMMARY_URL, "assembly_summary.txt", "unos 150 MB"),
                            (FUNGI_URL, "assembly_summary_fungi.txt", "pocos MB")):
        cache = a.out / name
        if not cache.is_file():
            print(f"Descargando {url} ({size})...")
            cache.write_bytes(fetch(url))
        rows += parse_summary(cache.read_text(encoding="utf-8", errors="replace"))

    with open(a.especies, newline="", encoding="utf-8") as fh:
        wanted = [(r["especie"].strip(), (r.get("cepa") or "").strip())
                  for r in csv.DictReader(fh, delimiter="\t") if r.get("especie")]

    fasta, table, missing, seen = [], [], [], set()
    for sp, cepa in wanted:
        label = f"{sp} ({cepa})" if cepa else sp
        asm = choose_assembly(rows, sp, cepa or None)
        if asm is None:
            print(f"- {label}: sin referencia completa en RefSeq")
            missing.append((sp, cepa))
            continue
        if (sp, asm["accession"]) in seen:
            print(f"- {label}: {asm['accession']} ya está en el panel")
            continue
        seen.add((sp, asm["accession"]))
        base = asm["ftp"].rstrip("/")
        url = f"{base}/{base.rsplit('/', 1)[1]}_genomic.fna.gz"
        print(f"- {label}: {asm['accession']} ({asm['category']})")
        text = gzip.open(io.BytesIO(fetch(url)), "rt").read()
        seq = rewrite_fasta(text, sp, asm["accession"])
        if not seq:
            missing.append((sp, cepa))
            continue
        fasta.append(seq)
        table.append([sp, asm["accession"], asm["category"], asm["level"], url, seq.count(">"), cepa])

    (a.out / "panel.fa").write_text("".join(fasta), encoding="utf-8")
    with open(a.out / "panel.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["especie", "ensamblado", "categoria", "nivel", "url", "contigs", "cepa"])
        w.writerows(table)
        for sp, cepa in missing:
            w.writerow([sp, "SIN_REFERENCIA", "", "", "", 0, cepa])
    print(f"\nPanel: {len(table)} genomas en {a.out / 'panel.fa'}; sin referencia: {len(missing)}")

    if shutil.which("minimap2"):
        subprocess.run(["minimap2", "-x", "map-ont", "-d", str(a.out / "panel.mmi"), str(a.out / "panel.fa")], check=True)
        print(f"Índice: {a.out / 'panel.mmi'}")
    else:
        print("minimap2 no está en el PATH: activa el entorno y repite para crear el índice (opcional).")


if __name__ == "__main__":
    main()
