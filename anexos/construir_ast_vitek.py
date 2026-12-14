#!/usr/bin/env python3
"""Convierte Supplementary Data 2 del paper (hoja de AST de VITEK 2) en anexos/ast_vitek.tsv.

En esa hoja, para cada patógeno cultivado, la columna «AST from VITEK 2» lista los antibióticos a los que
fue RESISTENTE (o intermedio, marcado «(Intermediate)»); «Susceptible» si no tiene ninguno y «Not tested»,
«No data» o «No result» si no hay antibiograma. El número de muestra solo aparece en la primera fila de cada
paciente (los patógenos siguientes de una muestra polimicrobiana quedan debajo, con la celda vacía).

Uso:  python3 anexos/construir_ast_vitek.py 41467_2025_66865_MOESM4_ESM.xlsx [-o anexos/ast_vitek.tsv]

Salida (TSV): muestra (nº de paciente), organismo, cfu, estado (resistente | sensible | sin_dato),
resistencias (separadas por « ; »; los intermedios acaban en «(intermedio)»).
Los nombres de antibiótico se unifican (erratas y variantes del paper: «Amoxicillin - Clavulanic acid»,
«Ciproflaxicin», «TPZ»...); lo que no se reconoce se deja tal cual, con la primera letra en mayúscula.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

CANON = [  # (patrón sobre el nombre en minúsculas y sin espacios ni signos, nombre final)
    (r"^trimethoprim[-/+]?sulfameth[ao]x[ao]?z?ole$|^trimethoprimsulfamethoxazole$", "Trimethoprim-sulfamethoxazole"),
    (r"^amoxicillin[-/+]?cl?avul?an(ic)?(acid)?$|^amoxicillin[-/+]?cavulanicacid$|^amoxicillin/clavulan$",
     "Amoxicillin/clavulanic acid"),
    (r"^ampicillin[-/+]?sulbact(a|u)m$", "Ampicillin-sulbactam"),
    (r"^piperacillin[-/+]?tazobactam$|^tpz$", "Piperacillin-tazobactam"),
    (r"^cef(uroxime|orixime)axetil$", "Cefuroxime axetil"),
    (r"^cipro(f)?lo?xacin$|^ciproflaxicin$", "Ciprofloxacin"),
    (r"^flucloxa?xillin$|^flucloxacillin$", "Flucloxacillin"),
]
SIN_DATO = {"not tested", "no data", "no result"}


def limpia(t):
    return re.sub(r"\s+", " ", t.replace("​", "").replace("\xa0", " ")).strip()


def normaliza(nombre):
    """-> (nombre unificado, intermedio?)"""
    n = limpia(nombre)
    inter = bool(re.search(r"\(\s*intermediate\s*\)", n, re.I))
    n = limpia(re.sub(r"\(\s*intermediate\s*\)", "", n, flags=re.I))
    clave = re.sub(r"[\s]+", "", n.lower())
    for pat, final in CANON:
        if re.match(pat, clave):
            return final, inter
    return (n[:1].upper() + n[1:]) if n else n, inter


def parsea(ast):
    """-> (estado, [antibióticos])"""
    txt = limpia(str(ast)) if ast is not None else ""
    if not txt:
        return "sin_dato", []
    bajo = txt.lower()
    if bajo in SIN_DATO:
        return "sin_dato", []
    if bajo.rstrip(". ") == "susceptible":
        return "sensible", []
    out = []
    for parte in re.split(r"[,\n;]+", txt):
        parte = limpia(parte)
        if not parte or parte.lower() in SIN_DATO or parte.lower() == "susceptible":
            continue
        nom, inter = normaliza(parte)
        out.append(nom + (" (intermedio)" if inter else ""))
    return ("resistente" if out else "sin_dato"), out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xlsx", type=Path)
    p.add_argument("-o", "--out", type=Path, default=Path("anexos/ast_vitek.tsv"))
    a = p.parse_args()
    try:
        import openpyxl
    except ImportError:
        sys.exit("Falta openpyxl: pip install openpyxl")
    ws = openpyxl.load_workbook(a.xlsx, read_only=True, data_only=True).active
    actual, filas = None, []
    for r in list(ws.iter_rows(values_only=True))[2:]:
        num, org, cfu, ast = r[1], r[3], r[4], r[5]
        if num is not None and str(num).strip().isdigit():
            actual = int(num)
        if actual is None or (org is None and ast is None):
            continue
        estado, res = parsea(ast)
        filas.append([actual, limpia(str(org or "")), limpia(str(cfu if cfu is not None else "")), estado, " ; ".join(res)])
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["muestra", "organismo", "cfu", "estado", "resistencias"])
        w.writerows(filas)
    print(f"{a.out}: {len(filas)} patógenos de {len({f[0] for f in filas})} pacientes")


if __name__ == "__main__":
    main()
