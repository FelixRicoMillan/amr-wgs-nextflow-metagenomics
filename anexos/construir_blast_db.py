#!/usr/bin/env python3
"""Prepara la base de datos de BLASTn para el tercer método del perfil (capa 2).

Uso (desde la carpeta del repositorio, con el entorno microbioma activo):
    python3 anexos/construir_blast_db.py                  # base = panel (rápida, la de minimap2)
    python3 anexos/construir_blast_db.py --base refprok   # colección de genomas procariotas de NCBI (grande)

--base panel    Convierte db/panel/panel.fa (el mismo panel que usa minimap2) en una base de BLAST.
                Tarda segundos. Los dos métodos comparten genomas, así que no es independiente.
--base refprok  Descarga con update_blastdb.pl la base ref_prok_rep_genomes de NCBI (la misma colección
                que usó el paper en su segundo paso) y la base de taxonomía. Hace falta internet y
                bastante disco: el script enseña el tamaño y pide confirmación (salvo --si).

Las bases quedan en db/blast/<base>/. Necesita BLAST+ (makeblastdb, update_blastdb.pl):
    mamba install -n microbioma -c bioconda blast
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parent.parent


def panel_fasta() -> Path:
    """Misma ruta que usa el menú; si pipeline_config no está disponible, la ruta por defecto."""
    try:
        sys.path.insert(0, str(PROJECT / 'bin'))
        from pipeline_config import CONFIG, project_path
        return project_path((CONFIG.get('panel') or {}).get('fasta', 'db/panel/panel.fa'))
    except Exception:  # noqa: BLE001 - se usa la ruta por defecto
        return PROJECT / 'db' / 'panel' / 'panel.fa'


def base_lista(prefijo: Path) -> bool:
    """¿Existe ya una base de BLAST válida con ese prefijo?"""
    if not shutil.which('blastdbcmd'):
        return False
    res = subprocess.run(['blastdbcmd', '-db', str(prefijo), '-info'],
                         capture_output=True, text=True, check=False)
    return res.returncode == 0


def falta(herramienta: str) -> bool:
    if shutil.which(herramienta):
        return False
    print(f'ERROR: no encuentro {herramienta}. Instala BLAST+ en el entorno activo:')
    print('  mamba install -n microbioma -c bioconda blast')
    return True


def construir_panel(salida: Path, forzar: bool) -> int:
    fasta = panel_fasta()
    if not fasta.is_file():
        print(f'ERROR: falta el panel de genomas {fasta}. Constrúyelo antes (anexos/construir_panel.py).')
        return 1
    if falta('makeblastdb'):
        return 1
    prefijo = salida / 'panel'
    if base_lista(prefijo) and not forzar:
        if prefijo.with_suffix('.fa.stamp').exists() and \
                prefijo.with_suffix('.fa.stamp').stat().st_mtime >= fasta.stat().st_mtime:
            print(f'La base ya está al día: {prefijo}. Usa --forzar para rehacerla.')
            return 0
        print('El panel ha cambiado desde la última vez: se reconstruye la base.')
    salida.mkdir(parents=True, exist_ok=True)
    cmd = ['makeblastdb', '-in', str(fasta), '-dbtype', 'nucl', '-out', str(prefijo),
           '-title', 'panel_uropatogenos']
    print('Ejecutando:', ' '.join(cmd))
    rc = subprocess.run(cmd, check=False).returncode
    if rc != 0:
        print('ERROR: makeblastdb falló (revisa los mensajes de arriba).')
        return rc
    prefijo.with_suffix('.fa.stamp').write_text(str(fasta) + '\n', encoding='utf-8')
    print(f'Base lista: {prefijo}')
    return 0


def construir_refprok(salida: Path, forzar: bool, si: bool) -> int:
    if falta('update_blastdb.pl') or falta('blastdbcmd'):
        return 1
    prefijo = salida / 'ref_prok_rep_genomes'
    if base_lista(prefijo) and not forzar:
        print(f'La base ya está descargada: {prefijo}. Usa --forzar para actualizarla.')
        return 0
    salida.mkdir(parents=True, exist_ok=True)
    print('Tamaño de las bases disponibles en NCBI (ref_prok_rep_genomes y taxdb):')
    subprocess.run(['update_blastdb.pl', '--showall', 'pretty'], cwd=salida, check=False)
    libre = shutil.disk_usage(salida).free / 1e9
    print(f'\nEspacio libre en {salida}: {libre:.0f} GB (la descarga se descomprime: cuenta con más del tamaño que se indica).')
    if not si:
        if input('¿Descargar ahora? [s/N]: ').strip().lower() not in ('s', 'si', 'sí', 'y', 'yes'):
            print('Cancelado.')
            return 1
    for nombre in ('ref_prok_rep_genomes', 'taxdb'):
        # Sin --passive: en las versiones recientes de update_blastdb.pl esa opción admite un valor opcional
        # y puede «comerse» el nombre de la base que va detrás; además el modo pasivo ya es el predeterminado.
        cmd = ['update_blastdb.pl', '--decompress', nombre]
        print('\nEjecutando:', ' '.join(cmd))
        rc = subprocess.run(cmd, cwd=salida, check=False).returncode
        if rc != 0:
            print(f'ERROR: falló la descarga de {nombre}. Vuelve a lanzar el script: reanuda lo ya bajado.')
            return rc
    if not base_lista(prefijo):
        print('ERROR: la base descargada no se puede abrir; revisa los mensajes de arriba.')
        return 1
    print(f'\nBase lista: {prefijo} (taxdb en la misma carpeta)')
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--base', choices=['panel', 'refprok'], default='panel')
    ap.add_argument('--salida', type=Path, help='carpeta de destino (por defecto db/blast/<base>)')
    ap.add_argument('--forzar', action='store_true', help='rehacer o actualizar aunque ya exista')
    ap.add_argument('--si', action='store_true', help='no pedir confirmación antes de descargar refprok')
    a = ap.parse_args()
    salida = (a.salida or PROJECT / 'db' / 'blast' / a.base).expanduser()
    return construir_panel(salida, a.forzar) if a.base == 'panel' else construir_refprok(salida, a.forzar, a.si)


if __name__ == '__main__':
    sys.exit(main())
