#!/usr/bin/env python3
"""Menú de AMR-MICROBIOMA-NEXTFLOW (shotgun ONT). Mismo estilo que el menú de aislados.

Cada proyecto es una carpeta dentro de MICROBIOMA_DATOS (por defecto la carpeta de datos de
metagenómica) con esta estructura, que crea el propio menú:
    <proyecto>/fastq/            lecturas (las descargas o copias tú)
    <proyecto>/samplesheet.tsv   muestras y tipo de muestra
    <proyecto>/results/          salidas de cada capa
    <proyecto>/work/             caché de Nextflow (permite añadir capas sin repetir las anteriores)
    <proyecto>/logs/             un log de Nextflow por ejecución
    <proyecto>/reports/          informes HTML (se genera uno tras cada ejecución correcta)
    <proyecto>/run_info.json     capas ejecutadas, sesión de Nextflow, fechas

Las capas son acumulativas: «hasta N» ejecuta las capas 1..N. Añadir una capa a un proyecto ya
calculado reutiliza lo anterior (-resume) y solo ejecuta lo nuevo. Para añadir una capa nueva
al pipeline basta con registrarla en LAYERS y en workflows/microbioma.nf.

Las preguntas con [por defecto] se contestan solas si pasan MICROBIOMA_MENU_TIMEOUT segundos
(300 por defecto; 0 = sin límite). Elegir FASTQ o proyecto siempre espera tu respuesta.
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import webbrowser
from datetime import datetime
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
DATA_ROOT = Path(os.environ.get(
    'MICROBIOMA_DATOS', '~/amr-metagenomics-data')).expanduser()
PROFILE = os.environ.get('MICROBIOMA_PROFILE', 'trabajo')
if PROFILE not in ('trabajo', 'completo'):
    raise SystemExit(f"MICROBIOMA_PROFILE debe ser 'trabajo' o 'completo' (recibido: {PROFILE!r})")
FASTQ_SUFFIXES = ('.fastq.gz', '.fq.gz', '.fastq', '.fq')
SAMPLE_TYPES = ['orina', 'esputo', 'blanco', 'control_positivo', 'otro']
try:
    TIMEOUT = max(0, int(os.environ.get('MICROBIOMA_MENU_TIMEOUT', '300')))
except ValueError:
    TIMEOUT = 300

# Capas disponibles: número -> (nombre, qué produce, carpeta de salida dentro de results/microbioma/)
LAYERS = {
    1: ('Quitar lecturas humanas', 'fracción humana por muestra', 'host_depletion'),
    2: ('Perfil taxonómico', 'especies por muestra', 'taxonomia'),
    3: ('Especies pedidas', 'cobertura por mapeo y estado comparable / no comparable', 'especies_objetivo'),
    4: ('Resistoma', 'genes de resistencia por muestra y especie que los lleva', 'resistoma'),
    5: ('Mutaciones puntuales', 'resistencia por cambio de aminoácido (gyrA, parC...) en E. coli, K. pneumoniae y E. faecalis', 'mutaciones'),
}


# ---------------------------------------------------------------------------
# Preguntas con valor por defecto y tiempo de espera
# ---------------------------------------------------------------------------

def _fmt_timeout() -> str:
    return f'{TIMEOUT // 60} min' if TIMEOUT % 60 == 0 else f'{TIMEOUT} s'


def _auto_note() -> str:
    return f' (sin respuesta en {_fmt_timeout()} se lanza)' if TIMEOUT else ''


def timed_input(prompt: str, timeout: int | None) -> str:
    if not timeout or not hasattr(signal, 'SIGALRM'):
        return input(prompt)

    def _expired(signum, frame):
        raise TimeoutError

    previous = signal.signal(signal.SIGALRM, _expired)
    signal.alarm(timeout)
    try:
        return input(prompt)
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


def ask_text(prompt: str, default: str = '', timed: bool = True) -> str:
    try:
        answer = timed_input(prompt, TIMEOUT if timed else None).strip()
    except TimeoutError:
        print(f'\n[sin respuesta en {_fmt_timeout()}: se usa «{default or "automático"}»]')
        return default
    return answer or default


def ask_choice(title: str, options: list[str], default: int | None = 1, timed: bool = True) -> int:
    print(title)
    for i, text in enumerate(options, 1):
        print(f'  {i}) {text}' + ('   [por defecto]' if i == default else ''))
    prompt = f'Opción [{default}]: ' if default else 'Opción: '
    while True:
        try:
            raw = timed_input(prompt, TIMEOUT if (timed and default) else None).strip()
        except TimeoutError:
            print(f'\n[sin respuesta en {_fmt_timeout()}: se elige {default}) {options[default - 1]}]')
            return default
        if not raw and default:
            return default
        if raw.isdigit() and 1 <= int(raw) <= len(options):
            return int(raw)
        print(f'Respuesta no válida: escribe un número entre 1 y {len(options)}.')


def ask_yes_no(question: str, default_yes: bool = True, timed: bool = True) -> bool:
    return ask_choice(question, ['Sí', 'No'], default=1 if default_yes else 2, timed=timed) == 1


def ask_layers(minimum: int = 1, default: int | None = None) -> int:
    """Elige hasta qué capa ejecutar (las capas son acumulativas)."""
    options = []
    for n in sorted(LAYERS):
        name, produces, _ = LAYERS[n]
        options.append(f'Hasta la capa {n}: {name} ({produces})')
    valid = [n for n in sorted(LAYERS) if n >= minimum]
    if not valid:
        return 0
    # Por defecto la capa 2 (qué hay en la muestra); la 3 pide especies y se elige a propósito.
    default = default if default in valid else (2 if 2 in valid else valid[-1])
    while True:
        n = ask_choice('Capas a ejecutar (se ejecutan todas las anteriores):', options, default=default)
        if n >= minimum:
            return n
        print(f'Este proyecto ya tiene hasta la capa {minimum - 1}: elige una capa posterior.')


# ---------------------------------------------------------------------------
# Proyectos: carpeta, run_info.json y samplesheet
# ---------------------------------------------------------------------------

def read_info(proj: Path) -> dict:
    path = proj / 'run_info.json'
    try:
        return json.loads(path.read_text(encoding='utf-8')) if path.is_file() else {}
    except (OSError, ValueError):
        return {}


def write_info(proj: Path, **updates) -> None:
    info = read_info(proj)
    info.update({k: v for k, v in updates.items() if v is not None})
    try:
        (proj / 'run_info.json').write_text(json.dumps(info, indent=2, ensure_ascii=False), encoding='utf-8')
    except OSError as exc:
        print(f'AVISO: no se pudo guardar run_info.json ({exc}).')


def read_sheet(proj: Path) -> list[dict]:
    with (proj / 'samplesheet.tsv').open(encoding='utf-8', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def write_sheet(proj: Path, rows: list[tuple[str, str, str]]) -> None:
    sheet = proj / 'samplesheet.tsv'
    if sheet.is_file():
        shutil.copy2(sheet, proj / f'samplesheet.{datetime.now():%Y%m%d_%H%M%S}.bak.tsv')
    with sheet.open('w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(('sample', 'fastq', 'sample_type'))
        w.writerows(rows)


def projects_with_sheet() -> list[Path]:
    if not DATA_ROOT.is_dir():
        return []
    return sorted((d for d in DATA_ROOT.iterdir() if (d / 'samplesheet.tsv').is_file()),
                  key=lambda d: d.name)


def choose_existing_project(title: str) -> Path | None:
    projs = projects_with_sheet()
    if not projs:
        print(f'No hay proyectos con samplesheet en {DATA_ROOT}. Crea uno con «Nuevo proyecto».')
        return None
    print(f'\n=== {title} ===')
    labels = []
    for d in projs:
        info = read_info(d)
        labels.append(f"{d.name}  ({len(read_sheet(d))} muestras, hasta la capa {info.get('hasta', '?')})")
    n = ask_choice('Proyecto:', labels + ['Volver'], default=None, timed=False)
    return None if n == len(projs) + 1 else projs[n - 1]


def choose_or_create_project_folder() -> Path | None:
    DATA_ROOT.mkdir(parents=True, exist_ok=True)
    existing = sorted((d for d in DATA_ROOT.iterdir() if d.is_dir()), key=lambda d: d.name)
    labels = [d.name for d in existing] + ['Proyecto nuevo (escribir nombre)', 'Volver']
    n = ask_choice(f'Carpeta del proyecto (dentro de {DATA_ROOT}):', labels, default=None, timed=False)
    if n == len(labels):
        return None
    if n == len(labels) - 1:
        name = re.sub(r'[^A-Za-z0-9._-]+', '_', input('Nombre del proyecto: ').strip()).strip('._-')
        if not name:
            print('Nombre no válido.')
            return None
        return DATA_ROOT / name
    return existing[n - 1]


# ---------------------------------------------------------------------------
# Selección de FASTQ
# ---------------------------------------------------------------------------

def is_fastq(path: Path) -> bool:
    return path.name.lower().endswith(FASTQ_SUFFIXES)


def sample_id(path: Path) -> str:
    name = path.name
    for ext in FASTQ_SUFFIXES:
        if name.lower().endswith(ext):
            name = name[:-len(ext)]
            break
    return re.sub(r'[^A-Za-z0-9._-]+', '_', name).strip('._-')


def choose_fastqs(folder: Path, exclude_ids: set[str] | None = None,
                  exclude_paths: set[str] | None = None) -> list[Path]:
    if not folder.is_dir():
        print(f'No existe {folder}. Copia o descarga ahí los FASTQ y vuelve a intentarlo.')
        return []
    found = sorted((p.resolve() for p in folder.rglob('*') if p.is_file() and is_fastq(p)), key=str)
    if exclude_ids or exclude_paths:
        # Se excluye por identificador y también por fichero: un proyecto lanzado a mano puede
        # tener nombres de muestra distintos a los del menú para el mismo FASTQ.
        found = [p for p in found
                 if sample_id(p) not in (exclude_ids or set())
                 and str(p) not in (exclude_paths or set())]
    print(f'\nFASTQ en {folder}:')
    if not found:
        print('  (ninguno disponible)')
        return []
    for i, p in enumerate(found, 1):
        print(f'{i}) {p.relative_to(folder.resolve())}  ({p.stat().st_size / 1e6:.1f} MB)')
    print('Números separados por comas (ej.: 1,2,3) | T) todos | 0) volver')
    choice = input('Selección: ').strip().lower()
    if choice in ('0', ''):
        return []
    if choice == 't':
        return found
    try:
        nums = [int(x.strip()) for x in choice.split(',')]
    except ValueError:
        print('Selección no válida.')
        return []
    if len(set(nums)) != len(nums) or any(n < 1 or n > len(found) for n in nums):
        print('Selección no válida.')
        return []
    return [found[n - 1] for n in nums]


def assign_types(paths: list[Path]) -> list[tuple[str, str, str]] | None:
    """Tipo de muestra: uno para todas y excepciones (blancos, controles)."""
    print()
    k = ask_choice('Tipo de muestra (para todas; luego puedes marcar excepciones):', SAMPLE_TYPES, default=1)
    types = [SAMPLE_TYPES[k - 1]] * len(paths)
    ids = [sample_id(p) for p in paths]
    if len(set(ids)) != len(ids) or not all(ids):
        print('ERROR: hay identificadores repetidos o vacíos; usa FASTQ con nombres de muestra únicos.')
        return None
    if len(paths) > 1:
        for i, sid in enumerate(ids, 1):
            print(f'  {i}) {sid}')
        raw = ask_text('¿Alguna es blanco o control? Números separados por comas [ninguna]: ', '', timed=False)
        for tok in [t.strip() for t in raw.split(',') if t.strip()]:
            if not tok.isdigit() or not 1 <= int(tok) <= len(paths):
                print(f'Número no válido: {tok}')
                return None
            j = int(tok) - 1
            kk = ask_choice(f'Tipo de {ids[j]}:', SAMPLE_TYPES, default=3, timed=False)
            types[j] = SAMPLE_TYPES[kk - 1]
    return [(sid, str(p), t) for sid, p, t in zip(ids, paths, types)]


# ---------------------------------------------------------------------------
# Lanzamiento
# ---------------------------------------------------------------------------

def nextflow_available() -> bool:
    if not shutil.which('nextflow'):
        print('ERROR: Nextflow no está disponible en el entorno activo (conda activate microbioma).')
        return False
    return True


METHODS = [('kraken', 'Solo Kraken2 (rápido, descubre cualquier especie de su base)'),
           ('minimap2', 'Solo minimap2 contra un panel de genomas (mide cobertura; solo ve el panel)'),
           ('ambos', 'Los dos (se comparan en el informe)'),
           ('tres', 'Los tres: Kraken2 + minimap2 + BLASTn (se comparan en el informe)')]


def markers_path() -> Path:
    """FASTA de marcadores de Shigella/EIEC (ipaH...), capa 2. Opcional."""
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    cfg = CONFIG.get('marcadores') or {}
    return project_path(cfg.get('fasta', 'db/marcadores/marcadores.fa'))


def panel_paths() -> tuple[Path, Path]:
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    cfg = CONFIG.get('panel') or {}
    return project_path(cfg.get('fasta', 'db/panel/panel.fa')), project_path(cfg.get('index', 'db/panel/panel.mmi'))


def blast_db_prefix() -> Path:
    """Prefijo de la base de BLAST del método BLASTn (CONFIG['blast']['database']; por defecto la del panel)."""
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    cfg = CONFIG.get('blast') or {}
    return project_path(cfg.get('database', 'db/blast/panel/panel'))


def refprok_config() -> tuple[Path, Path, float]:
    """Segunda pasada con la base grande: (base de BLAST, carpeta de índices, umbral en % de lecturas sin alinear; 0 = desactivada)."""
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    cfg = CONFIG.get('refprok') or {}
    return (project_path(cfg.get('database', 'db/blast/refprok/ref_prok_rep_genomes')),
            project_path(cfg.get('index_dir', 'db/blast/ref_prok_indices_minimap2')),
            float(cfg.get('umbral_pct', 25)))


def refprok_lista() -> bool:
    """True si están los índices de todos los volúmenes de la base grande y su tabla de taxonomía."""
    db, idx, _ = refprok_config()
    n_vol = len(list(db.parent.glob(db.name + '.[0-9][0-9].nin')))
    return n_vol > 0 and (idx / 'taxonomia.tsv').is_file() and len(list(idx.glob('vol_*.mmi'))) == n_vol


def refprok_activa(hasta: int, metodo: str) -> bool:
    return hasta >= 2 and metodo in ('minimap2', 'ambos', 'tres') and refprok_config()[2] > 0 and refprok_lista()


def mut_paths() -> tuple[Path, Path]:
    """Capa 5: genes.fa y mutaciones.tsv de anexos/construir_mutaciones.py (CONFIG['mutaciones'])."""
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    cfg = CONFIG.get('mutaciones') or {}
    return (project_path(cfg.get('genes', 'db/mutaciones/genes.fa')),
            project_path(cfg.get('table', 'db/mutaciones/mutaciones.tsv')))


def amr_paths() -> tuple[Path, Path]:
    """Capa 4: AMR_CDS.fa y fam.tsv de AMRFinderPlus (CONFIG['amr'])."""
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    cfg = CONFIG.get('amr') or {}
    return (project_path(cfg.get('fasta', 'db/amr/AMR_CDS.fa')),
            project_path(cfg.get('catalog', 'db/amr/fam.tsv')))


def blast_db_lista(prefix: Path) -> bool:
    return any(prefix.with_name(prefix.name + ext).is_file() for ext in ('.nin', '.nal'))


def ask_method(proj: Path) -> str:
    """Método del perfil (capa 2). Por defecto los tres (Kraken2 + minimap2 + BLASTn)."""
    values = [m for m, _ in METHODS]
    default = values.index('tres') + 1
    k = ask_choice('Método del perfil taxonómico:', [d for _, d in METHODS], default=default)
    return values[k - 1]


def read_targets(proj: Path) -> list[tuple[str, str]]:
    f = proj / 'targets.tsv'
    if not f.is_file():
        return []
    with f.open(encoding='utf-8', newline='') as fh:
        return [(r['especie'], r['referencia']) for r in csv.DictReader(fh, delimiter='\t')
                if r.get('especie') and r.get('referencia')]


def ensure_targets(proj: Path) -> bool:
    """Capa 3: especies pedidas y su referencia (FASTA). Se guardan en <proyecto>/targets.tsv."""
    existing = read_targets(proj)
    if existing:
        print('\nEspecies pedidas en este proyecto:')
        for sp, ref in existing:
            print(f'  - {sp}  ->  {ref}')
        if ask_yes_no('¿Usar estas especies?', default_yes=True):
            return True
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    known = CONFIG.get('target_references') or {}
    rows: list[tuple[str, str]] = []
    print('\nEspecies pedidas (deja el nombre vacío para terminar).')
    while True:
        sp = ask_text('Especie (nombre científico, p. ej. Escherichia coli): ', '', timed=False)
        if not sp:
            break
        default = str(project_path(known[sp])) if sp in known else ''
        hint = f' [{default}]' if default else ''
        path = None
        while path is None:
            ref = ask_text(f'FASTA de referencia de {sp}{hint} (vacío = cambiar de especie): ', default, timed=False)
            if not ref:
                break
            cand = Path(ref).expanduser()
            if cand.is_file():
                path = cand
            else:
                print(f'  No existe el fichero: {ref}')
        if path is None:
            continue
        rows.append((sp, str(path.resolve())))
    if not rows:
        print('Sin especies no se puede ejecutar la capa 3.')
        return False
    with (proj / 'targets.tsv').open('w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(('especie', 'referencia'))
        w.writerows(rows)
    return True


def preflight(hasta: int, metodo: str = 'kraken', kraken_humano: bool = False) -> bool:
    """Comprueba lo que necesitan las capas elegidas antes de lanzar nada."""
    ok = True
    sys.path.insert(0, str(PROJECT / 'bin'))
    from pipeline_config import CONFIG, project_path
    human = CONFIG.get('human_host') or {}
    ref = project_path(human['index']) if human.get('index') and project_path(human['index']).is_file() \
        else project_path(human.get('fasta', 'db/human/chm13v2.0.fa'))
    if not ref.is_file():
        print(f'ERROR (capa 1): falta la referencia humana: {ref}')
        ok = False
    if (hasta >= 2 and metodo in ('kraken', 'ambos', 'tres')) or kraken_humano:
        db = project_path((CONFIG.get('kraken2') or {}).get('database', 'db/kraken2/standard8'))
        if not (db / 'taxo.k2d').is_file():
            capa = 'capa 1, filtro humano con Kraken2' if kraken_humano else 'capa 2, Kraken2'
            print(f'ERROR ({capa}): la base no está lista (falta {db / "taxo.k2d"}).')
            ok = False
    if hasta >= 2 and metodo in ('minimap2', 'ambos', 'tres'):
        fasta, _ = panel_paths()
        lista = PROJECT / 'config' / 'panel_especies.tsv'
        tabla = fasta.parent / 'panel.tsv'
        if fasta.is_file() and lista.is_file() and tabla.is_file():
            def _especies(path):
                with path.open(encoding='utf-8', newline='') as fh:
                    return {(r['especie'].strip(), (r.get('cepa') or '').strip())
                            for r in csv.DictReader(fh, delimiter='\t') if r.get('especie')}
            quitar, nuevas = _especies(tabla) - _especies(lista), _especies(lista) - _especies(tabla)
            if quitar or nuevas:
                print('La lista de especies del panel (config/panel_especies.tsv) no coincide con el panel construido.')
                if nuevas:
                    print('  Nuevas: ' + ', '.join(sorted(f'{e} {c}'.strip() for e, c in nuevas)))
                if quitar:
                    print('  Quitadas: ' + ', '.join(sorted(f'{e} {c}'.strip() for e, c in quitar)))
                if ask_yes_no('¿Reconstruir el panel con la lista actual?', default_yes=True, timed=False):
                    fasta.unlink()
        if not fasta.is_file():
            print(f'Falta el panel de genomas de la capa 2 (minimap2): {fasta}')
            print('  Se descarga de NCBI RefSeq (los genomas de config/panel_especies.tsv).')
            print('  Hace falta internet y tarda unos minutos.')
            if ask_yes_no('¿Construirlo ahora?', default_yes=True, timed=False):
                rc = subprocess.run([sys.executable, str(PROJECT / 'anexos' / 'construir_panel.py')],
                                    cwd=PROJECT, check=False).returncode
                if rc != 0 or not fasta.is_file():
                    print('ERROR: no se pudo construir el panel (revisa los mensajes de arriba).')
                    ok = False
            else:
                ok = False
    if hasta >= 2 and metodo in ('minimap2', 'ambos', 'tres') and refprok_config()[2] > 0 and not refprok_lista():
        # Segunda pasada opcional: sin los índices el análisis sigue solo con el panel
        db, idx, umbral = refprok_config()
        print(f'\nSegunda pasada con la base grande (muestras con más de {umbral:g} % de lecturas sin alinear al panel): '
              f'faltan los índices en {idx}.')
        print('  Se construyen una vez: unos 20 min y ~254 GB de disco (pico de ~27 GB de RAM).')
        if not db.parent.is_dir() or not list(db.parent.glob(db.name + '.[0-9][0-9].nin')):
            print(f'  No encuentro la base {db}; se sigue solo con el panel.')
        elif not (shutil.which('blastdbcmd') and shutil.which('minimap2')):
            print('  Faltan blastdbcmd o minimap2 en el entorno activo; se sigue solo con el panel.')
        elif ask_yes_no('¿Construir ahora los índices de la base grande?', default_yes=True, timed=False):
            rc = subprocess.run([sys.executable, str(PROJECT / 'anexos' / 'construir_refprok.py')],
                                cwd=PROJECT, check=False).returncode
            if rc != 0 or not refprok_lista():
                print('AVISO: no se pudieron construir; se sigue solo con el panel.')
        else:
            print('  Se sigue solo con el panel.')
    if hasta >= 2 and metodo == 'tres':
        if not shutil.which('blastn'):
            print('ERROR (capa 2, BLASTn): blastn no está disponible en el entorno activo.')
            print('  Instálalo con: mamba install -n microbioma -c bioconda blast')
            ok = False
        else:
            prefix = blast_db_prefix()
            if prefix.resolve() == (PROJECT / 'db' / 'blast' / 'panel' / 'panel').resolve() and panel_paths()[0].is_file():
                # Base del panel: se (re)construye en segundos y no hace nada si ya está al día.
                rc = subprocess.run([sys.executable, str(PROJECT / 'anexos' / 'construir_blast_db.py')],
                                    cwd=PROJECT, check=False).returncode
                if rc != 0 or not blast_db_lista(prefix):
                    print('ERROR (capa 2, BLASTn): no se pudo preparar la base de BLAST del panel.')
                    ok = False
            elif not blast_db_lista(prefix):
                print(f'ERROR (capa 2, BLASTn): falta la base de BLAST {prefix}.')
                print('  Constrúyela con: python3 anexos/construir_blast_db.py [--base panel|refprok]')
                ok = False
    if hasta >= 2:
        mk = markers_path()
        if not mk.is_file():
            print(f'Falta el FASTA de marcadores de Shigella/EIEC (ipaH y plásmido de invasión): {mk}')
            print('  Sirve para decidir si lo que sale como E. coli/Shigella puede ser Shigella. Es opcional.')
            print('  Se extrae de los genomas de referencia de NCBI RefSeq (hace falta internet, unos minutos).')
            if ask_yes_no('¿Construirlo ahora?', default_yes=True, timed=False):
                rc = subprocess.run([sys.executable, str(PROJECT / 'anexos' / 'construir_marcadores.py')],
                                    cwd=PROJECT, check=False).returncode
                if rc != 0 or not mk.is_file():
                    print('AVISO: no se pudo construir; el análisis sigue sin la comprobación de marcadores.')
            else:
                print('Se sigue sin la comprobación de marcadores.')
    if hasta >= 4:
        fasta, catalog = amr_paths()
        for f, what in ((fasta, 'AMR_CDS.fa'), (catalog, 'fam.tsv')):
            if not f.is_file():
                print(f'ERROR (capa 4, resistoma): falta {what} de AMRFinderPlus: {f}')
                print('  Enlázala una vez:  ln -s /ruta/clonal-wgs-nextflow-aislado/db/amrfinderplus/2026-08-07.1 db/amr')
                ok = False
    if hasta >= 5:
        genes, tabla = mut_paths()
        if not (genes.is_file() and tabla.is_file()):
            print(f'Falta la base de mutaciones de la capa 5: {genes}')
            print('  Construirla:  python3 anexos/construir_mutaciones.py --panel db/panel/panel.fa --amr db/amr --out db/mutaciones')
            ok = False
        if not panel_paths()[0].is_file():
            print('ERROR (capa 5): necesita el panel de genomas (db/panel/panel.fa).')
            ok = False
    return ok


def build_cmd(proj: Path, hasta: int, metodo: str = 'kraken', kraken_humano: bool = False) -> list[str]:
    cmd = ['nextflow', 'run', 'main.nf', '-profile', PROFILE, '-resume',
           '-w', str(proj / 'work'),
           '--samplesheet', str(proj / 'samplesheet.tsv'),
           '--outdir', str(proj / 'results'),
           '--hasta', str(hasta),
           '--human_kraken_filter', 'true' if kraken_humano else 'false']
    if hasta >= 2:
        cmd += ['--perfil_metodo', metodo]
        if metodo in ('minimap2', 'ambos', 'tres'):
            fasta, index = panel_paths()
            cmd += ['--panel', str(fasta)]
            if index.is_file():
                cmd += ['--panel_index', str(index)]
            if refprok_activa(hasta, metodo):
                cmd += ['--refprok_umbral_pct', f'{refprok_config()[2]:g}', '--refprok_index_dir', str(refprok_config()[1])]
        if metodo == 'tres':
            cmd += ['--blast_db', str(blast_db_prefix())]
    if hasta >= 2 and markers_path().is_file():
        cmd += ['--marcadores', str(markers_path())]
    if hasta >= 3:
        cmd += ['--targets', str(proj / 'targets.tsv')]
    if hasta >= 5:
        genes, tabla = mut_paths()
        cmd += ['--mut_genes', str(genes), '--mut_table', str(tabla)]
    if hasta >= 4:
        fasta, catalog = amr_paths()
        cmd += ['--amr_fasta', str(fasta), '--amr_catalog', str(catalog)]
        if not (hasta >= 2 and metodo in ('minimap2', 'ambos', 'tres')):
            # la capa 4 usa el panel solo para decir qué especie lleva cada gen (por el flanco de la lectura)
            pfasta, pindex = panel_paths()
            if pfasta.is_file():
                cmd += ['--panel', str(pfasta)]
                if pindex.is_file():
                    cmd += ['--panel_index', str(pindex)]
    return cmd


def launch(proj: Path, hasta: int, metodo: str = 'kraken', kraken_humano: bool = False) -> int:
    (proj / 'logs').mkdir(parents=True, exist_ok=True)
    log = proj / 'logs' / f'nextflow_{datetime.now():%Y%m%d_%H%M%S}.log'
    cmd = build_cmd(proj, hasta, metodo, kraken_humano)
    cmd = [cmd[0], '-log', str(log), *cmd[1:]]
    if PROFILE == 'trabajo':
        prio = ['nice', '-n', '19']
        if shutil.which('ionice'):
            prio += ['ionice', '-c3']
        cmd = [*prio, *cmd]
    print(f'\nIniciando Nextflow. Resultados: {proj / "results"}\n')
    try:
        rc = subprocess.run(cmd, cwd=PROJECT, check=False).returncode
    except OSError as exc:
        print(f'ERROR al iniciar Nextflow: {exc}')
        return 1
    stamp = f'{datetime.now():%Y-%m-%d %H:%M:%S}'
    info = read_info(proj)
    history = info.get('ejecuciones', [])
    history.append({'fecha': stamp, 'hasta': hasta, 'metodo': metodo if hasta >= 2 else '', 'kraken_humano': kraken_humano, 'estado': 'ok' if rc == 0 else f'error {rc}'})
    write_info(proj, ejecuciones=history, **({'kraken_humano': kraken_humano} if rc == 0 else {}), **({'hasta': hasta, 'metodo': metodo} if rc == 0 and hasta >= 2 else {'hasta': hasta} if rc == 0 else {}))
    print(f'Nextflow terminó {"sin errores" if rc == 0 else f"con error ({rc}). Revisa {log}"}.')
    if rc == 0:
        make_report(proj, open_it=False)
    return rc


def make_report(proj: Path, open_it: bool = True) -> Path | None:
    """Genera reports/informe_<fecha>.html con las tablas ya calculadas (no ejecuta análisis)."""
    script = PROJECT / 'nextflow_scripts' / 'nf_report.py'
    out = proj / 'reports' / f'informe_{datetime.now():%Y%m%d_%H%M%S}.html'
    res = subprocess.run([sys.executable, str(script), '--results', str(proj / 'results'),
                          '--out', str(out), '--samplesheet', str(proj / 'samplesheet.tsv'),
                          '--title', f'AMR-MICROBIOMA-NEXTFLOW · {proj.name}'],
                         capture_output=True, text=True, check=False)
    if res.returncode:
        print((res.stderr or res.stdout).strip() or 'No se pudo generar el informe.')
        return None
    print(f'Informe HTML: {out}')
    if open_it:
        try:
            webbrowser.open(out.as_uri())
        except Exception as exc:  # noqa: BLE001 - abrir el navegador es opcional
            print(f'No se pudo abrir el navegador ({exc}); abre el fichero a mano.')
    return out


def open_report() -> None:
    proj = choose_existing_project('INFORME HTML')
    if proj is None:
        return
    print('Generando el informe con los resultados existentes (no se ejecuta ningún análisis)...')
    make_report(proj, open_it=True)


def confirm_and_launch(proj: Path, hasta: int, n_samples: int) -> None:
    metodo = ask_method(proj) if hasta >= 2 else 'kraken'
    # Segunda criba de humano con Kraken2: por defecto la misma elección que la última vez (cambiarla repite la capa 1)
    previo = bool(read_info(proj).get('kraken_humano', False))
    kraken_humano = ask_yes_no('¿Quitar también las lecturas que Kraken2 clasifique como humanas (2.ª criba, más lenta)?', default_yes=previo)
    print('\n--- RESUMEN ---')
    print(f'Proyecto: {proj.name} | Muestras: {n_samples} | Capas: 1..{hasta} | Perfil: {PROFILE}')
    for n in range(1, hasta + 1):
        extra = f' [{metodo}]' if n == 2 else ' [+ filtro Kraken2]' if n == 1 and kraken_humano else ''
        print(f'  capa {n}: {LAYERS[n][0]}{extra}')
    if hasta >= 3 and not ensure_targets(proj):
        return
    if hasta >= 2 and metodo in ('minimap2', 'ambos', 'tres') and refprok_config()[2] > 0:
        print(f'  segunda pasada: base grande para las muestras con más de {refprok_config()[2]:g} % sin alinear al panel '
              + ('(automática)' if refprok_lista() else '(faltan los índices; se ofrecerá construirlos)'))
    if not ask_yes_no('¿Lanzar ahora?' + _auto_note(), default_yes=True):
        print('Cancelado.')
        return
    if not nextflow_available() or not preflight(hasta, metodo, kraken_humano):
        return
    launch(proj, hasta, metodo, kraken_humano)


# ---------------------------------------------------------------------------
# Opciones del menú
# ---------------------------------------------------------------------------

def new_project() -> None:
    proj = choose_or_create_project_folder()
    if proj is None:
        return
    fastq_dir = proj / 'fastq'
    if proj.is_dir() and (proj / 'samplesheet.tsv').is_file():
        print('Este proyecto ya tiene samplesheet: usa «Añadir muestras» o «Añadir capas».')
        return
    fastq_dir.mkdir(parents=True, exist_ok=True)
    paths = choose_fastqs(fastq_dir)
    if not paths:
        print(f'Deja los FASTQ en {fastq_dir} y vuelve a intentarlo.')
        return
    rows = assign_types(paths)
    if rows is None:
        return
    hasta = ask_layers()
    write_sheet(proj, rows)
    write_info(proj, created=f'{datetime.now():%Y-%m-%d %H:%M:%S}', n_samples=len(rows))
    confirm_and_launch(proj, hasta, len(rows))


def add_layers() -> None:
    proj = choose_existing_project('AÑADIR CAPAS A UN PROYECTO')
    if proj is None:
        return
    done = int(read_info(proj).get('hasta', 0) or 0)
    if done >= 2:
        k = ask_choice('¿Qué quieres hacer?', [
            'Añadir una capa nueva',
            'Repetir el perfil (capa 2) con otro método: Kraken2, minimap2, los dos o los tres (con BLASTn)'], default=1, timed=False)
        if k == 2:
            confirm_and_launch(proj, max(done, 2), len(read_sheet(proj)))
            return
    hasta = ask_layers(minimum=done + 1) if done < max(LAYERS) else 0
    if not hasta:
        print(f'El proyecto ya tiene todas las capas disponibles (hasta la {max(LAYERS)}).')
        if not ask_yes_no('¿Relanzar igualmente (usa la caché, solo repite lo que cambió)?', default_yes=False):
            return
        hasta = max(LAYERS)
    confirm_and_launch(proj, hasta, len(read_sheet(proj)))


def add_samples() -> None:
    proj = choose_existing_project('AÑADIR MUESTRAS A UN PROYECTO')
    if proj is None:
        return
    current = read_sheet(proj)
    paths = choose_fastqs(proj / 'fastq', exclude_ids={r['sample'] for r in current},
                          exclude_paths={str(Path(r['fastq']).resolve()) for r in current})
    if not paths:
        return
    new_rows = assign_types(paths)
    if new_rows is None:
        return
    hasta = int(read_info(proj).get('hasta', 0) or 0) or ask_layers()
    write_sheet(proj, [(r['sample'], r['fastq'], r['sample_type']) for r in current] + new_rows)
    write_info(proj, n_samples=len(current) + len(new_rows))
    print(f'Añadidas {len(new_rows)} muestras. Las capas ya calculadas de las anteriores no se repiten.')
    confirm_and_launch(proj, hasta, len(current) + len(new_rows))


def show_table(path: Path, max_rows: int = 40) -> None:
    with path.open(encoding='utf-8', newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    if not rows:
        return
    widths = [min(max(len(r[i]) for r in rows if i < len(r)), 38) for i in range(len(rows[0]))]
    for r in rows[:max_rows + 1]:
        print('  ' + '  '.join(c[:38].ljust(widths[i]) for i, c in enumerate(r) if i < len(widths)))
    if len(rows) > max_rows + 1:
        print(f'  ... ({len(rows) - 1 - max_rows} filas más en {path})')


def _pct(value: str) -> str:
    try:
        return f'{float(value) * 100:.1f}%'
    except ValueError:
        return value


def _short_status(*values: str) -> str:
    """Estado compacto: vacío si todo está ok, para no ensanchar la tabla."""
    bad = [v for v in values if v and v not in ('ok',)]
    return ','.join(bad)


# Vista compacta por capa: (encabezado, función(fila_dict) -> texto)
COMPACT = {
    1: ('*.host_depletion.tsv', [
        ('muestra', lambda r: r['sample']),
        ('lecturas', lambda r: r['reads_total']),
        ('humano', lambda r: _pct(r['human_read_fraction'])),
        ('quedan', lambda r: r['reads_kept']),
        ('aviso', lambda r: _short_status(r['status'])),
    ]),
    2: ('*.profile_summary.tsv', [
        ('muestra', lambda r: r['sample']),
        ('lecturas', lambda r: r['reads_total']),
        ('clasif.', lambda r: _pct(r['classified_fraction'])),
        ('especie principal', lambda r: r['top_species'] or '-'),
        ('%', lambda r: _pct(r['top_fraction']) if r['top_species'] else ''),
        ('aviso', lambda r: _short_status(r['bracken'] if r['bracken'] != 'omitido' else '', r['status'])),
    ]),
    4: ('*.resistoma.tsv', [
        ('muestra', lambda r: r['sample']),
        ('gen', lambda r: r['gene'] + ('*' if r['alelo_ambiguo'] == '1' else '')),
        ('clase', lambda r: r['clase'].lower()),
        ('lecturas', lambda r: r['reads']),
        ('prof.gen', lambda r: r['mean_depth_gene']),
        ('especie (flanco)', lambda r: r['especies_flanco'] or '-'),
        ('estado', lambda r: r['status']),
    ]),
    5: ('*.mutaciones.tsv', [
        ('muestra', lambda r: r['sample']),
        ('especie', lambda r: r['especie']),
        ('mutación', lambda r: r['mutation']),
        ('clase', lambda r: r['class']),
        ('lecturas', lambda r: r['reads_position']),
        ('con cambio', lambda r: r['reads_alt']),
        ('fracción', lambda r: r['alt_fraction']),
    ]),
    3: ('*.cobertura.tsv', [
        ('muestra', lambda r: r['sample']),
        ('especie', lambda r: r['species']),
        ('lecturas', lambda r: r['reads_mapped']),
        ('prof.media', lambda r: r['mean_depth']),
        ('genoma>=10x', lambda r: _pct(r['breadth_10x'])),
        ('estado', lambda r: r['status']),
    ]),
}


def print_compact(rows: list[list[str]]) -> None:
    width = shutil.get_terminal_size((100, 24)).columns
    widths = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]
    for r in rows:
        line = '  ' + '  '.join(c.ljust(w) for c, w in zip(r, widths))
        print(line.rstrip()[:width])


def view_results() -> None:
    proj = choose_existing_project('VER RESULTADOS')
    if proj is None:
        return
    base = proj / 'results' / 'microbioma'
    info = read_info(proj)
    print(f'\nProyecto {proj.name}: capas hasta la {info.get("hasta", "?")}; resultados en {base}')
    shown = False
    for n in sorted(LAYERS):
        name, _, folder = LAYERS[n]
        pattern, columns = COMPACT[n]
        files = sorted((base / folder).glob(pattern)) if (base / folder).is_dir() else []
        if not files:
            continue
        shown = True
        records = []
        for f in files:
            with f.open(encoding='utf-8', newline='') as fh:
                records.extend(csv.DictReader(fh, delimiter='\t'))
        if n == 4:  # solo resistencia adquirida; el resto (virulencia, eflujo intrínseco...) queda en las tablas
            records = [r for r in records if r.get('categoria') == 'adquirida']
            print(f'\n[capa {n}] {name}  ({len(records)} genes de resistencia adquirida; * = alelo ambiguo)')
        elif n == 5:  # solo las detectadas; las demás (no detectada / no evaluable) quedan en las tablas
            records = [r for r in records if r.get('estado') == 'detectada']
            print(f'\n[capa {n}] {name}  ({len(records)} mutaciones detectadas)')
        else:
            print(f'\n[capa {n}] {name}  ({len(records)} muestras)')
        print_compact([[h for h, _ in columns]] + [[fn(r) for _, fn in columns] for r in records])
        print(f'  Tablas completas: {base / folder}')
    mapdir = base / 'perfil_mapeo'
    files = sorted(mapdir.glob('*.panel_summary.tsv')) if mapdir.is_dir() else []
    if files:
        shown = True
        records = []
        for f in files:
            with f.open(encoding='utf-8', newline='') as fh:
                records.extend(csv.DictReader(fh, delimiter='\t'))
        print(f'\n[capa 2, minimap2] Perfil por mapeo  ({len(records)} muestras)')
        cols = [('muestra', lambda r: r['sample']), ('lecturas', lambda r: r['reads_total']),
                ('asignadas', lambda r: r['reads_assigned']), ('ambiguas', lambda r: r['reads_ambiguous']),
                ('sin alinear', lambda r: r['reads_unaligned']),
                ('especie principal', lambda r: r['top_species'] or '-'),
                ('%', lambda r: _pct(r['top_fraction']) if r['top_species'] else ''),
                ('aviso', lambda r: _short_status(r['status']))]
        print_compact([[h for h, _ in cols]] + [[fn(r) for _, fn in cols] for r in records])
        print(f'  Tablas completas: {mapdir}')
    bdir = base / 'perfil_blast'
    files = sorted(bdir.glob('*.blast_summary.tsv')) if bdir.is_dir() else []
    if files:
        shown = True
        records = []
        for f in files:
            with f.open(encoding='utf-8', newline='') as fh:
                records.extend(csv.DictReader(fh, delimiter='\t'))
        print(f'\n[capa 2, BLASTn] Perfil por BLASTn  ({len(records)} muestras)')
        cols = [('muestra', lambda r: r['sample']), ('lecturas', lambda r: r['reads_total']),
                ('enviadas', lambda r: r['reads_queried']), ('asignadas', lambda r: r['reads_assigned']),
                ('ambiguas', lambda r: r['reads_ambiguous']), ('sin hit', lambda r: r['reads_nohit']),
                ('especie principal', lambda r: r['top_species'] or '-'),
                ('%', lambda r: _pct(r['top_fraction']) if r['top_species'] else ''),
                ('aviso', lambda r: _short_status(r['status']))]
        print_compact([[h for h, _ in cols]] + [[fn(r) for _, fn in cols] for r in records])
        print(f'  Tablas completas: {bdir}')
    if not shown:
        print('Todavía no hay resultados de ninguna capa.')
        print(f'  Se buscó en: {base}')


def main() -> None:
    while True:
        print('\n======================================')
        print(' AMR-MICROBIOMA-NEXTFLOW')
        print('======================================')
        print(f'Datos: {DATA_ROOT}')
        if TIMEOUT:
            print(f'Si una pregunta con [por defecto] no se contesta en {_fmt_timeout()}, se usa ese valor.')
        choice = ask_choice('Menú principal:', [
            'Nuevo proyecto',
            'Añadir capas a un proyecto (reutiliza lo ya calculado)',
            'Añadir muestras a un proyecto',
            'Ver resultados de un proyecto',
            'Informe HTML de un proyecto (generar y abrir)',
            'Salir',
        ], default=None, timed=False)
        if choice == 1:
            new_project()
        elif choice == 2:
            add_layers()
        elif choice == 3:
            add_samples()
        elif choice == 4:
            view_results()
        elif choice == 5:
            open_report()
        else:
            return


if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print('\nCancelado por el usuario.')
        sys.exit(130)
    except EOFError:
        print('\nEntrada cerrada: cancelado.')
        sys.exit(1)
