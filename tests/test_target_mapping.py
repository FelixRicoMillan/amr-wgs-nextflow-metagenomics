"""Pruebas de la fase 3 con minimap2 real y datos simulados (genomas aleatorios + lecturas con errores)."""
import csv
import gzip
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "nextflow_scripts" / "nf_target_mapping.py"

pytestmark = pytest.mark.usefixtures("minimap2_available")

BASES = "ACGT"


def rand_genome(rng, sizes):
    return {f"contig{i}": "".join(rng.choice(BASES) for _ in range(n)) for i, n in enumerate(sizes, 1)}


def mutate(rng, seq, rate=0.04):
    out = []
    for b in seq:
        r = rng.random()
        if r < rate * 0.6:
            out.append(rng.choice(BASES))
        elif r < rate * 0.8:
            continue
        elif r < rate:
            out.append(b + rng.choice(BASES))
        else:
            out.append(b)
    return "".join(out)


def write_fasta(path, genome):
    path.write_text("".join(f">{k}\n{v}\n" for k, v in genome.items()))


def sim_reads(rng, genome, depth, tag):
    total = sum(len(s) for s in genome.values())
    n = int(depth * total / 2500)
    names = list(genome)
    reads = []
    for i in range(n):
        c = rng.choice(names)
        seq = genome[c]
        ln = rng.randint(1500, 3500)
        start = rng.randint(0, max(0, len(seq) - ln))
        s = mutate(rng, seq[start:start + ln])
        reads.append((f"{tag}{i}", s))
    return reads


def write_fastq(path, reads):
    with gzip.open(path, "wt") as fh:
        for name, s in reads:
            fh.write(f"@{name}\n{s}\n+\n{'I' * len(s)}\n")


def run(tmp, reads, ref, **extra):
    cmd = [sys.executable, str(SCRIPT), "--sample", "s1", "--sample-type", "orina", "--species", "Especie X",
           "--reads", str(reads), "--reference", str(ref), "--threads", "2"]
    for k, v in extra.items():
        cmd += [f"--{k.replace('_', '-')}", str(v)]
    res = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    with open(tmp / "s1.Especie_X.cobertura.tsv", newline="") as fh:
        return next(csv.DictReader(fh, delimiter="\t"))


def setup(tmp, target_depth, decoy_reads=300):
    rng = random.Random(7)
    ref = rand_genome(rng, [120_000, 40_000])
    other = rand_genome(rng, [100_000])
    write_fasta(tmp / "ref.fa", ref)
    reads = sim_reads(rng, ref, target_depth, "t") + sim_reads(rng, other, decoy_reads * 2500 / 100_000, "d")
    rng.shuffle(reads)
    write_fastq(tmp / "reads.fastq.gz", reads)
    return tmp / "reads.fastq.gz", tmp / "ref.fa"


def test_alta_cobertura_es_comparable(tmp_path):
    reads, ref = setup(tmp_path, 25)
    r = run(tmp_path, reads, ref)
    assert r["status"] == "comparable"
    assert float(r["breadth_10x"]) > 0.9
    assert 15 < float(r["mean_depth"]) < 30
    # las lecturas del genoma ajeno no deben mapear
    with gzip.open(tmp_path / "s1.Especie_X.mapped.fastq.gz", "rt") as fh:
        names = [l[1:].strip() for i, l in enumerate(fh) if i % 4 == 0]
    assert names and not any(n.startswith("d") for n in names)


def test_baja_cobertura_detectada_no_comparable(tmp_path):
    reads, ref = setup(tmp_path, 3)
    r = run(tmp_path, reads, ref)
    assert r["status"] == "detectada_no_comparable"
    assert float(r["breadth_1x"]) > 0.5 and float(r["breadth_10x"]) < 0.5


def test_sin_la_especie_no_detectada(tmp_path):
    reads, ref = setup(tmp_path, 0.001)
    r = run(tmp_path, reads, ref)
    assert r["status"] == "no_detectada"


def test_fastq_vacio(tmp_path):
    rng = random.Random(1)
    write_fasta(tmp_path / "ref.fa", rand_genome(rng, [5000]))
    with gzip.open(tmp_path / "reads.fastq.gz", "wt"):
        pass
    r = run(tmp_path, tmp_path / "reads.fastq.gz", tmp_path / "ref.fa")
    assert r["status"] == "sin_lecturas"
