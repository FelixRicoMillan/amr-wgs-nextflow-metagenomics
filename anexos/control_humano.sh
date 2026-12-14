#!/usr/bin/env bash
# Control positivo de la fase 1: mezcla lecturas humanas simuladas (cromosoma 21 de T2T) con un FASTQ
# bacteriano y comprueba cuántas detecta nf_host_depletion.py. Requiere seqkit, badread y minimap2.
# Uso: anexos/control_humano.sh FASTQ_BACTERIANO DIRECTORIO_SALIDA
set -euo pipefail
bact=$1; out=$2
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$out"; cd "$out"
seqkit grep -p chr21 "$root/db/human/chm13v2.0.fa" > chr21.fa
badread simulate --reference chr21.fa --quantity 0.2x --length 5000,3000 --identity 90,98,5 \
  --junk_reads 0 --random_reads 0 --chimeras 0 2>/dev/null | gzip > humano_sim.fastq.gz
cat humano_sim.fastq.gz "$bact" > mezcla.fastq.gz
python "$root/nextflow_scripts/nf_host_depletion.py" --sample control_mezcla --reads mezcla.fastq.gz --threads 8
column -t -s$'\t' control_mezcla.host_depletion.tsv
