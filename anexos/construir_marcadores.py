#!/usr/bin/env python3
"""Construye el FASTA de genes marcadores de Shigella / E. coli enteroinvasiva (EIEC).

E. coli y Shigella son casi el mismo genoma, así que el parecido global no las separa. Lo que sí
las distingue son genes que E. coli no suele tener:
  ipaH               presente en todas las Shigella y EIEC (varias copias; el marcador clásico)
  ipaA ipaB ipaC ipaD virF   genes del plásmido de invasión

Se leen del GenBank (.gbff, con plásmidos) de la referencia de RefSeq de S. flexneri, S. sonnei,
S. dysenteriae y S. boydii, reutilizando la elección de ensamblado de construir_panel.py, y se escribe:
  db/marcadores/marcadores.fa    contigs llamados  grupo|gen|ensamblado|locus
  db/marcadores/marcadores.tsv   qué genes se extrajeron y de qué replicón (cromosoma / plásmido)

Necesita red hacia ftp.ncbi.nlm.nih.gov (se ejecuta en tu máquina). Uso:
  python anexos/construir_marcadores.py [--out db/marcadores] [--summary db/panel/assembly_summary.txt]
"""
import argparse
import csv
import gzip
import hashlib
import io
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from construir_panel import SUMMARY_URL, choose_assembly, fetch, parse_summary  # noqa: E402

SPECIES = ["Shigella flexneri", "Shigella sonnei", "Shigella dysenteriae", "Shigella boydii"]
TARGET = re.compile(r"\b(ipaH\w*(?:\.\d+)?|ipaA|ipaB|ipaC|ipaD|virF)\b", re.I)
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def group_of(token):
    """Nombre del grupo de un gen: todas las copias de ipaH son «ipaH»; ipaB -> «ipaB»; virf -> «virF»."""
    t = token.lower()
    if t.startswith("ipah"):
        return "ipaH"
    if t.startswith("ipa"):
        return "ipa" + t[3].upper()
    return "virF"


def parse_gbff(text):
    """Genera (definicion, secuencia, [(clave, ubicacion, {calificador: valor})]) por registro."""
    for rec in text.split("\n//"):
        if "LOCUS" not in rec:
            continue
        definition, feats, seq_parts = [], [], []
        section, cur, qual = "head", None, None
        for line in rec.splitlines():
            if line.startswith("FEATURES"):
                section = "features"
                continue
            if line.startswith("ORIGIN"):
                section = "origin"
                continue
            if section == "head":
                if line.startswith("DEFINITION"):
                    definition.append(line[10:].strip())
                elif definition and line.startswith("            "):
                    definition.append(line.strip())
                elif line[:1].strip():
                    pass
            elif section == "features":
                if line.startswith("     ") and line[5:6].strip():
                    key, _, loc = line[5:].strip().partition(" ")
                    cur = [key, loc.strip(), {}]
                    feats.append(cur)
                    qual = None
                elif cur is not None and line.startswith("                     "):
                    body = line.strip()
                    if body.startswith("/"):
                        k, _, v = body[1:].partition("=")
                        qual = k
                        cur[2][k] = v.strip('"')
                    elif qual:
                        cur[2][qual] += " " + body.strip('"')
                    else:
                        cur[1] += body
            elif section == "origin":
                seq_parts.append(re.sub(r"[^A-Za-z]", "", line))
        yield " ".join(definition), "".join(seq_parts).upper(), [tuple(f) for f in feats]


def cds_sequence(seq, location):
    """Secuencia de un CDS a partir de su ubicación; None si es parcial o no se entiende."""
    if "<" in location or ">" in location:
        return None
    parts = [(int(a), int(b)) for a, b in re.findall(r"(\d+)\.\.(\d+)", location)]
    if not parts or max(b for _, b in parts) > len(seq):
        return None
    s = "".join(seq[a - 1:b] for a, b in parts)
    return s.translate(COMP)[::-1] if location.startswith("complement(") else s


def extract_markers(gbff_text, species, assembly):
    """Marcadores de un GenBank: lista de dicts (nombre, secuencia y datos para la tabla)."""
    out = []
    for definition, seq, feats in parse_gbff(gbff_text):
        replicon = "plasmido" if "plasmid" in definition.lower() else "cromosoma"
        for key, loc, q in feats:
            if key != "CDS" or "pseudo" in q:
                continue
            by_gene = TARGET.search(q.get("gene", ""))
            m = by_gene or TARGET.search(q.get("product", ""))
            if not m:
                continue
            # Los genes del plásmido de invasión solo valen si salen de un plásmido: un «IpaD» en el cromosoma
            # (nombre sacado del texto del producto) es otro gen mal etiquetado, que E. coli también puede tener.
            if group_of(m.group(1)) != "ipaH" and replicon != "plasmido":
                continue
            s = cds_sequence(seq, loc)
            if not s:
                continue
            gene = m.group(1)
            locus = q.get("locus_tag", "") or f"{gene}_{len(out)}"
            out.append({"grupo": group_of(gene), "gen": gene, "especie": species, "ensamblado": assembly,
                        "locus": locus, "replicon": replicon, "longitud": len(s), "seq": s,
                        "nombre": f"{group_of(gene)}|{gene}|{assembly}|{locus}"})
    return out


def dedup(markers):
    """Quita secuencias idénticas (el mismo gen en varias especies) dejando la primera."""
    seen, out = set(), []
    for m in markers:
        h = hashlib.sha1(m["seq"].encode()).hexdigest()
        if h not in seen:
            seen.add(h)
            out.append(m)
    return out


def main():
    root = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=root / "db" / "marcadores")
    ap.add_argument("--summary", type=Path, default=root / "db" / "panel" / "assembly_summary.txt")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    if not a.summary.is_file():
        a.summary.parent.mkdir(parents=True, exist_ok=True)
        print(f"Descargando {SUMMARY_URL} (unos 150 MB)...")
        a.summary.write_bytes(fetch(SUMMARY_URL))
    rows = parse_summary(a.summary.read_text(encoding="utf-8", errors="replace"))

    found = []
    for sp in SPECIES:
        asm = choose_assembly(rows, sp)
        if asm is None:
            print(f"- {sp}: sin referencia completa en RefSeq")
            continue
        base = asm["ftp"].rstrip("/")
        url = f"{base}/{base.rsplit('/', 1)[1]}_genomic.gbff.gz"
        print(f"- {sp}: {asm['accession']}")
        text = gzip.open(io.BytesIO(fetch(url)), "rt").read()
        got = extract_markers(text, sp, asm["accession"])
        print("    " + (", ".join(sorted({m["gen"] for m in got})) or "ningún marcador"))
        found += got
    found = dedup(found)
    groups = {m["grupo"] for m in found}
    if "ipaH" not in groups:
        raise SystemExit("ERROR: no se encontró ipaH en ninguna referencia; no se escribe el FASTA.")

    (a.out / "marcadores.fa").write_text("".join(f">{m['nombre']}\n{m['seq']}\n" for m in found), encoding="utf-8")
    cols = ["grupo", "gen", "especie", "ensamblado", "locus", "replicon", "longitud"]
    with open(a.out / "marcadores.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows([[m[c] for c in cols] for m in found])
    print(f"\nMarcadores: {len(found)} secuencias ({', '.join(sorted(groups))}) en {a.out / 'marcadores.fa'}")
    if "ipaB" not in groups and "virF" not in groups:
        print("AVISO: no se encontraron genes del plásmido de invasión (la referencia puede haber perdido el plásmido).")


if __name__ == "__main__":
    main()
