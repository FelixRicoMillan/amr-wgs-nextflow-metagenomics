#!/usr/bin/env python3
"""Descarga de ENA los FASTQ de PRJEB83412 que aún no tienes y escribe la tabla de metadatos.

Uso (desde la carpeta del repositorio, con el entorno activo):
    python3 anexos/preparar_prjeb83412.py --tabla ~/Descargas/PRJEB83412_SraRunTable.csv
    python3 anexos/preparar_prjeb83412.py --tabla ... --solo-listar        # no descarga nada
    python3 anexos/preparar_prjeb83412.py --tabla ... --metodo M-BB-NB    # solo el método optimizado del paper

Los FASTQ se guardan como <proyecto>/fastq/<RUN>_<Submitter_Id>.fastq.gz (por ejemplo
ERR14057463_07_HL-NB-07.fastq.gz), el mismo nombre que ya usan tus 8 muestras. Lo que ya está
descargado se salta. Después, en el menú: «3) Añadir muestras» -> T (todos) -> tipo «orina».

Escribe además <proyecto>/metadatos_muestras.tsv con el método de extracción, la muestra de
paciente y la especie del cultivo (columna Scientific_Name de ENA), que usa comparar_con_cultivo.py.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
import re
import sys
import time
import urllib.request
from pathlib import Path

ACCESSION = 'PRJEB83412'
DATA_ROOT = Path(os.environ.get(
    'MICROBIOMA_DATOS', '~/amr-metagenomics-data')).expanduser()
FILEREPORT = ('https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}'
              '&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes&format=tsv')
METODOS = ['HL-BB-NB', 'HL-LZ-NB', 'M-BB-NB', 'M-LZ-NB', 'HL-BT', 'M-BT', 'HL-NB', 'M-NB', 'MC5', 'HZ', 'NB']


def sample_id(run: str, submitter: str) -> str:
    """Mismo saneado que sample_id() de menu_microbioma.py."""
    return re.sub(r'[^A-Za-z0-9._-]+', '_', f'{run}_{submitter}').strip('._-')


def metodo_de(submitter: str) -> str:
    resto = re.sub(r'^\d+_', '', submitter)
    for m in METODOS:
        if resto.startswith(m):
            return m
    return 'otro'


def lee_tabla(path: Path) -> list[dict]:
    with path.open(encoding='utf-8', newline='') as fh:
        rows = []
        for r in csv.DictReader(fh):
            if not r.get('Run'):
                continue
            sub = r.get('Submitter_Id') or r.get('Sample Name') or r['Run']
            m = re.match(r'^(\d+)_', sub)
            p = re.search(r'[-_](\d+)$', re.sub(r'^\d+_', '', sub))
            rows.append({
                'sample': sample_id(r['Run'], sub), 'run': r['Run'], 'submitter': sub,
                'num_fila': m.group(1) if m else '', 'metodo': metodo_de(sub),
                'muestra_paciente': p.group(1) if p else '',
                'especie_cultivo': r.get('Scientific_Name', ''), 'bases': int(r.get('Bases') or 0),
            })
        return rows


def filereport() -> dict[str, dict]:
    url = FILEREPORT.format(acc=ACCESSION)
    with urllib.request.urlopen(url, timeout=60) as resp:
        text = resp.read().decode('utf-8')
    out = {}
    for r in csv.DictReader(text.splitlines(), delimiter='\t'):
        out[r['run_accession']] = r
    return out


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def url_calculada(run: str) -> str:
    """Ruta pública de ENA para un run de lecturas simples."""
    n = len(run)
    sub = '00' + run[-1] if n == 10 else '0' + run[-2:] if n == 11 else run[-3:]
    return f'ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/{sub}/{run}/{run}.fastq.gz'


def gzip_ok(path: Path) -> bool:
    try:
        with gzip.open(path, 'rb') as fh:
            while fh.read(1 << 20):
                pass
        return True
    except (OSError, EOFError):
        return False


def ya_descargado(fastq_dir: Path, run: str) -> bool:
    return any(fastq_dir.glob(f'{run}*.fastq*')) or any(fastq_dir.glob(f'{run}*.fq*'))


def descarga(url: str, destino: Path, md5_esperado: str, intentos: int = 4) -> bool:
    if not url.startswith(('http://', 'https://', 'ftp://')):
        url = 'https://' + url
    parcial = destino.with_name(destino.name + '.part')
    for n in range(1, intentos + 1):
        try:
            with urllib.request.urlopen(url, timeout=120) as resp, parcial.open('wb') as out:
                while chunk := resp.read(1 << 20):
                    out.write(chunk)
            if (md5(parcial) == md5_esperado) if md5_esperado else gzip_ok(parcial):
                parcial.rename(destino)
                return True
            print(f'  intento {n}/{intentos}: el fichero llegó incompleto o corrupto.')
        except Exception as exc:  # noqa: BLE001
            print(f'  intento {n}/{intentos}: {exc}')
        parcial.unlink(missing_ok=True)
        if n < intentos:
            time.sleep(10 * n)
    print('  no se pudo descargar; vuelve a lanzar el script más tarde.')
    return False


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--tabla', required=True, type=Path, help='SraRunTable.csv de ENA/SRA')
    ap.add_argument('--proyecto', type=Path, default=DATA_ROOT / ACCESSION)
    ap.add_argument('--metodo', choices=METODOS, help='solo los runs de este método de extracción')
    ap.add_argument('--solo-listar', action='store_true', help='no descarga, solo muestra qué faltaría')
    args = ap.parse_args()

    todas = lee_tabla(args.tabla.expanduser())
    filas = todas
    if args.metodo:
        filas = [f for f in filas if f['metodo'] == args.metodo]
    fastq_dir = args.proyecto / 'fastq'
    if not args.solo_listar:
        fastq_dir.mkdir(parents=True, exist_ok=True)

    faltan = [f for f in filas if not ya_descargado(fastq_dir, f['run'])]
    print(f'{len(filas)} runs en la tabla; {len(filas) - len(faltan)} ya están en {fastq_dir}; faltan {len(faltan)} '
          f'({sum(f["bases"] for f in faltan) / 1e6:.0f} Mb de lecturas).')

    if not args.solo_listar and faltan:
        try:
            info = filereport()
        except Exception as exc:  # noqa: BLE001
            print(f'AVISO: ENA no da la lista de ficheros ({exc}); se usan las rutas directas, sin md5 '
                  '(se comprueba que cada gzip esté completo).')
            info = {}
        hechos = 0
        for f in faltan:
            rep = info.get(f['run'])
            if info and not rep:
                print(f'{f["run"]}: ENA no lo lista; se salta.')
                continue
            urls = rep['fastq_ftp'].split(';') if rep else [url_calculada(f['run'])]
            md5s = rep['fastq_md5'].split(';') if rep else ['']
            if len(urls) != 1 or not urls[0]:
                print(f'{f["run"]}: ENA no da un único FASTQ (¿pareado?); se salta.')
                continue
            print(f'{f["run"]} -> {f["sample"]}.fastq.gz')
            if descarga(urls[0], fastq_dir / f'{f["sample"]}.fastq.gz', md5s[0]):
                hechos += 1
            time.sleep(2)
        print(f'Descargados {hechos} de {len(faltan)}.')

    args.proyecto.mkdir(parents=True, exist_ok=True)
    meta = args.proyecto / 'metadatos_muestras.tsv'
    campos = ['sample', 'run', 'submitter', 'metodo', 'muestra_paciente', 'especie_cultivo', 'bases']
    with meta.open('w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(todas)
    print(f'Metadatos: {meta}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
