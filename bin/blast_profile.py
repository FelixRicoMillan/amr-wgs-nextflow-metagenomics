#!/usr/bin/env python3
"""Perfil taxonómico por BLASTn (tercer método de la capa 2).

Reproduce los filtros del paper (mNGS en ITU complicadas, Nat. Commun. 2026):
  blastn -word_size 28 -evalue 1e-6 -max_target_seqs 150; un hit vale si identidad >= 80 %,
  cobertura de la lectura >= 65 % y longitud alineada >= 200 nt.

Cada lectura se asigna a la especie de su mejor hit. Si hay hits de OTRA especie con un bitscore
>= ambiguity_ratio * el mejor, la lectura es ambigua y no se reparte (igual que en el perfil por mapeo).
La especie sale del título del hit (primeras dos palabras tras el accession), así que sirve igual con
el panel de genomas que con ref_prok_rep_genomes. BLAST no ve el cultivo: no usa ningún dato clínico.

Salidas (en el directorio actual):
  <sample>.blast_summary.tsv   una fila por muestra
  <sample>.blast_profile.tsv   una fila por especie
  <sample>.blast_ambiguas.tsv  lecturas ambiguas por conjunto de especies
"""
from __future__ import annotations

import argparse
import csv
import gzip
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

OUTFMT = 'qseqid sseqid pident length qlen qstart qend bitscore stitle'
ACCESSION = re.compile(r'^(?:[A-Z]{1,2}_?\d{5,}(?:\.\d+)?|[A-Z]{4}\d{8,}(?:\.\d+)?)$')
NO_ESPECIE = {'uncultured', 'unidentified', 'bacterium', 'sp.', 'sp', 'Candidatus'}


def abre(path: str):
    return gzip.open(path, 'rt', encoding='utf-8', errors='replace') if path.endswith('.gz') \
        else open(path, encoding='utf-8', errors='replace')


def fastq_a_fasta(fastq: str, fasta: Path, max_reads: int) -> tuple[int, int]:
    """Escribe las primeras max_reads lecturas como FASTA (0 = todas). Devuelve (totales, enviadas)."""
    total = enviadas = 0
    with abre(fastq) as fin, fasta.open('w') as fout:
        while True:
            head = fin.readline()
            if not head:
                break
            seq = fin.readline().strip()
            fin.readline()
            fin.readline()
            total += 1
            if max_reads and enviadas >= max_reads:
                continue  # sigue contando para informar del total
            if seq:
                fout.write(f'>{head[1:].split()[0]}\n{seq}\n')
                enviadas += 1
    return total, enviadas


def especie_de_titulo(stitle: str, sseqid: str = '') -> str:
    """'Escherichia coli strain K-12 chromosome' -> 'Escherichia coli'. Vacío si no se reconoce."""
    t = (stitle or '').strip()
    if not t or t == 'N/A':
        t = sseqid
    if '|' in t:  # cabeceras del panel: Escherichia_coli|GCF_000005845.2|NC_000913.3
        t = t.split('|')[0]
    palabras = t.split()
    if palabras and ACCESSION.match(palabras[0]):
        palabras = palabras[1:]
    if palabras and '_' in palabras[0] and not ACCESSION.match(palabras[0]):  # Escherichia_coli
        palabras = palabras[0].split('_')
    palabras = [p.strip('[]()') for p in palabras]
    if len(palabras) < 2 or not palabras[0][:1].isupper() or palabras[0] in NO_ESPECIE:
        return ''
    if palabras[1] in NO_ESPECIE or not palabras[1][:1].islower():
        return ''
    return f'{palabras[0]} {palabras[1]}'


def asigna(hits: list[tuple[str, float]], ratio: float) -> tuple[str, str]:
    """hits = [(especie, bitscore)] de una lectura. Devuelve (estado, especie o 'a|b')."""
    mejor = max(b for _, b in hits)
    cerca = sorted({sp for sp, b in hits if b >= ratio * mejor})
    return ('asignada', cerca[0]) if len(cerca) == 1 else ('ambigua', '|'.join(cerca))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--reads', required=True, help='FASTQ(.gz) sin lecturas humanas')
    ap.add_argument('--db', required=True, help='prefijo de la base de BLAST')
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--max-reads', type=int, default=20000, help='lecturas a enviar a BLAST (0 = todas)')
    ap.add_argument('--min-identity', type=float, default=0.80)
    ap.add_argument('--min-coverage', type=float, default=0.65)
    ap.add_argument('--min-length', type=int, default=200)
    ap.add_argument('--word-size', type=int, default=28)
    ap.add_argument('--evalue', default='1e-6')
    ap.add_argument('--max-target-seqs', type=int, default=150)
    ap.add_argument('--ambiguity-ratio', type=float, default=0.98)
    ap.add_argument('--min-reads', type=int, default=10, help='lecturas mínimas para informar una especie')
    ap.add_argument('--blast-out', help='usar esta salida de blastn (formato 6) en vez de ejecutarlo; para pruebas')
    a = ap.parse_args()

    sid = a.sample
    fasta, crudo = Path(f'{sid}.blast_query.fa'), Path(f'{sid}.blast_raw.tsv')
    total, enviadas = fastq_a_fasta(a.reads, fasta, a.max_reads)
    estado = 'ok'

    if enviadas == 0:
        estado = 'sin_lecturas'
        crudo.write_text('')
    elif a.blast_out:
        shutil.copyfile(a.blast_out, crudo)
    else:
        if not shutil.which('blastn'):
            print('ERROR: blastn no está en el PATH (mamba install -n microbioma -c bioconda blast).', file=sys.stderr)
            return 2
        cmd = ['blastn', '-query', str(fasta), '-db', a.db, '-task', 'megablast',
               '-word_size', str(a.word_size), '-evalue', a.evalue, '-max_target_seqs', str(a.max_target_seqs),
               '-num_threads', str(a.threads), '-outfmt', '6 ' + OUTFMT, '-out', str(crudo)]
        print(' '.join(cmd), file=sys.stderr)
        rc = subprocess.run(cmd, check=False).returncode
        if rc != 0:
            print(f'ERROR: blastn terminó con código {rc}.', file=sys.stderr)
            return rc

    # Hits válidos por lectura: (especie, bitscore, identidad, cobertura)
    por_lectura: dict[str, list[tuple[str, float, float, float]]] = defaultdict(list)
    sin_especie = 0
    with crudo.open(encoding='utf-8') as fh:
        for linea in fh:
            c = linea.rstrip('\n').split('\t', 8)
            if len(c) < 9:
                continue
            qid, sseqid, pident, length, qlen, qs, qe, bits, stitle = c
            ident, largo, qlen = float(pident) / 100, int(length), int(qlen)
            cob = (abs(int(qe) - int(qs)) + 1) / qlen if qlen else 0.0
            if ident < a.min_identity or cob < a.min_coverage or largo < a.min_length:
                continue
            sp = especie_de_titulo(stitle, sseqid)
            if not sp:
                sin_especie += 1
                continue
            por_lectura[qid].append((sp, float(bits), ident, cob))

    asignadas: Counter = Counter()
    ident_suma: dict[str, float] = defaultdict(float)
    cob_suma: dict[str, float] = defaultdict(float)
    ambiguas: Counter = Counter()
    for hits in por_lectura.values():
        est, sp = asigna([(h[0], h[1]) for h in hits], a.ambiguity_ratio)
        if est == 'ambigua':
            ambiguas[sp] += 1
            continue
        asignadas[sp] += 1
        mejor = max((h for h in hits if h[0] == sp), key=lambda h: h[1])
        ident_suma[sp] += mejor[2]
        cob_suma[sp] += mejor[3]

    n_asig, n_amb = sum(asignadas.values()), sum(ambiguas.values())
    sin_hit = enviadas - n_asig - n_amb
    informadas = [(sp, n) for sp, n in asignadas.most_common() if n >= a.min_reads]
    if estado == 'ok' and not informadas:
        estado = 'sin_especies'
    top_sp, top_n = (informadas[0] if informadas else ('', 0))

    with open(f'{sid}.blast_summary.tsv', 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'reads_total', 'reads_queried', 'reads_assigned', 'reads_ambiguous',
                    'reads_nohit', 'top_species', 'top_fraction', 'database', 'status'])
        w.writerow([sid, total, enviadas, n_asig, n_amb, sin_hit, top_sp,
                    f'{top_n / enviadas:.6f}' if enviadas and top_sp else '', Path(a.db).name, estado])
    # Sin mínimo de lecturas: todas las especies asignadas (el perfil de abajo sí aplica --min-reads)
    with open(f'{sid}.blast_todas.tsv', 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'species', 'reads'])
        for sp, n in asignadas.most_common():
            w.writerow([sid, sp, n])
    with open(f'{sid}.blast_profile.tsv', 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'species', 'reads', 'fraction_reads', 'mean_identity', 'mean_coverage'])
        for sp, n in informadas:
            w.writerow([sid, sp, n, f'{n / enviadas:.6f}', f'{ident_suma[sp] / n:.4f}', f'{cob_suma[sp] / n:.4f}'])
    with open(f'{sid}.blast_ambiguas.tsv', 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['especies', 'lecturas'])
        for sp, n in ambiguas.most_common():
            w.writerow([sp.replace('|', ' / '), n])

    fasta.unlink(missing_ok=True)
    crudo.unlink(missing_ok=True)
    if sin_especie:
        print(f'AVISO: {sin_especie} hits sin especie reconocible en el título (cabecera inesperada).', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
