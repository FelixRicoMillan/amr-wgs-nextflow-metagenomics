#!/usr/bin/env python3
"""Compara la especie principal del perfil (Kraken2, minimap2 y BLASTn) con la especie del cultivo de ENA.

Uso:
    python3 anexos/comparar_con_cultivo.py --proyecto ~/amr-metagenomics-data/PRJEB83412

Lee <proyecto>/metadatos_muestras.tsv (lo escribe preparar_prjeb83412.py) y las tablas
*.profile_summary.tsv (Kraken2), *.panel_summary.tsv (minimap2) y *.blast_summary.tsv (BLASTn) de
results/microbioma/. Los tres métodos no ven el cultivo: solo esta comparación lo usa.
Además de cada método calcula un «consenso»: la especie en la que coinciden al menos dos (E. coli y
Shigella cuentan como el mismo grupo).
Escribe <proyecto>/comparacion_cultivo.tsv y un resumen por método de extracción.

Límite que conviene tener presente: ENA da UNA especie por muestra (Scientific_Name), y muchas
muestras del estudio son polimicrobianas. Una discrepancia en la especie principal no es
necesariamente un error del perfil; hay que mirar el resto de especies del informe.
"""
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

LIMITE_BASES = 1_000_000  # por debajo, pocas lecturas para fiarse del perfil


def lee_tsv(path: Path) -> list[dict]:
    with path.open(encoding='utf-8', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def tablas(carpeta: Path, patron: str) -> dict[str, dict]:
    out: dict[str, dict] = {}
    if carpeta.is_dir():
        for f in sorted(carpeta.glob(patron)):
            for r in lee_tsv(f):
                out[r['sample']] = r
    return out


def veredicto(cultivo: str, perfil: str) -> str:
    if not perfil:
        return 'sin_perfil'
    if perfil.lower() == cultivo.lower():
        return 'especie'
    g_c, g_p = cultivo.split()[0].lower(), perfil.split()[0].lower()
    if {g_c, g_p} <= {'escherichia', 'shigella'}:
        return 'Escherichia/Shigella'  # no se separan por lecturas; ver marcadores ipaH del informe
    if g_c == g_p:
        return 'solo_genero'
    return 'distinta'


def grupo(sp: str) -> str:
    g = sp.split()[0]
    return 'Escherichia/Shigella' if g in ('Escherichia', 'Shigella') else sp


def consenso_de(tops: dict[str, str]) -> str:
    """Especie en la que coinciden al menos dos métodos ('' si no hay). Devuelve el nombre tal como lo dio el primero."""
    veces: dict[str, list[str]] = {}
    for sp in tops.values():
        veces.setdefault(grupo(sp), []).append(sp)
    mejor = max(veces.values(), key=len, default=[])
    return mejor[0] if len(mejor) >= 2 else ''


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--proyecto', required=True, type=Path)
    args = ap.parse_args()
    proj = args.proyecto.expanduser()
    meta = lee_tsv(proj / 'metadatos_muestras.tsv')
    base = proj / 'results' / 'microbioma'
    kraken = tablas(base / 'taxonomia', '*.profile_summary.tsv')
    mapeo = tablas(base / 'perfil_mapeo', '*.panel_summary.tsv')
    blast = tablas(base / 'perfil_blast', '*.blast_summary.tsv')

    def busca(m: dict, tabla: dict) -> dict | None:
        """Fila de resultados de una muestra: por nombre exacto, por run (ERR...) o por Submitter_Id."""
        if m['sample'] in tabla:
            return tabla[m['sample']]
        for nombre, fila in tabla.items():
            if re.match(re.escape(m['run']) + r'(?![0-9])', nombre) or m['submitter'] in nombre:
                return fila
        return None

    filas, cuenta = [], defaultdict(lambda: defaultdict(int))
    for m in meta:
        s = m['sample']
        k_row, m_row, b_row = busca(m, kraken), busca(m, mapeo), busca(m, blast)
        if k_row is None and m_row is None and b_row is None:
            continue  # aún sin calcular
        pocas = int(m['bases'] or 0) < LIMITE_BASES
        fila = {'sample': s, 'metodo': m['metodo'], 'muestra_paciente': m['muestra_paciente'],
                'cultivo': m['especie_cultivo'], 'bases': m['bases'], 'pocas_lecturas': 'si' if pocas else ''}
        tops = {}
        for nombre, row in (('kraken', k_row), ('minimap2', m_row), ('blast', b_row)):
            sp = (row or {}).get('top_species', '')
            fila[f'{nombre}_top'] = sp
            fila[f'{nombre}_frac'] = (row or {}).get('top_fraction', '')
            fila[f'{nombre}_veredicto'] = veredicto(m['especie_cultivo'], sp) if (nombre == 'kraken' or row) else ''
            cuenta[(nombre, 'pocas' if pocas else 'suficientes')][fila[f'{nombre}_veredicto']] += 1
            if sp:
                tops[nombre] = sp
        consenso = consenso_de(tops)
        fila['consenso_top'] = consenso
        fila['consenso_veredicto'] = veredicto(m['especie_cultivo'], consenso) if consenso else 'sin_consenso'
        cuenta[('consenso', 'pocas' if pocas else 'suficientes')][fila['consenso_veredicto']] += 1
        filas.append(fila)

    if not filas:
        print('No hay resultados que coincidan con los metadatos. ¿Se han añadido las muestras y lanzado la capa 2?')
        return 1
    out = proj / 'comparacion_cultivo.tsv'
    with out.open('w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(filas)

    print(f'{len(filas)} muestras comparadas -> {out}\n')
    for (nombre, grupo_n), c in sorted(cuenta.items()):
        total = sum(c.values())
        if not total or all(k == '' for k in c):
            continue
        detalle = ', '.join(f'{k or "-"}: {v}' for k, v in sorted(c.items()))
        print(f'{nombre:9s} | {grupo_n:11s} | {total:3d} muestras | {detalle}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
