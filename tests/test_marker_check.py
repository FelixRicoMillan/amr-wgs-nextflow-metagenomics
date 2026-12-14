"""Mapeo de marcadores: lecturas con ipaH (dentro de una lectura más larga que el gen) frente a lecturas sin él."""
import csv
import random
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_target_mapping import mutate, rand_genome, write_fastq  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "nextflow_scripts" / "nf_marker_check.py"
pytestmark = pytest.mark.usefixtures("minimap2_available")


def setup(tmp, n_ipah, rng_seed=5):
    rng = random.Random(rng_seed)
    g = lambda n: rand_genome(rng, [n])["contig1"]  # noqa: E731
    ipah, ipab = g(1800), g(1100)
    (tmp / "marcadores.fa").write_text(f">ipaH|ipaH7.8|GCF_X|L1\n{ipah}\n>ipaH|ipaH9.8|GCF_X|L2\n{mutate(rng, ipah, 0.08)}\n"
                                       f">ipaB|ipaB|GCF_X|L3\n{ipab}\n")
    reads = []
    for i in range(n_ipah):   # lectura de ~5 kb con el gen dentro: el gen es una parte de la lectura
        reads.append((f"i{i}", mutate(rng, g(1500) + ipah + g(1500))))
    for i in range(40):       # lecturas sin marcador
        reads.append((f"o{i}", mutate(rng, g(4000))))
    write_fastq(tmp / "reads.fastq.gz", reads)


def run(tmp):
    res = subprocess.run([sys.executable, str(SCRIPT), "--sample", "s1", "--reads", "reads.fastq.gz",
                          "--markers", "marcadores.fa", "--threads", "2"], cwd=tmp, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    return {r["grupo"]: r for r in csv.DictReader(open(tmp / "s1.marcadores.tsv"), delimiter="\t")}


def test_detecta_ipah_una_vez_por_lectura(tmp_path):
    setup(tmp_path, n_ipah=12)
    r = run(tmp_path)
    assert r["ipaH"]["estado"] == "detectado"
    assert int(r["ipaH"]["lecturas"]) == 12      # no se cuenta doble aunque case con las dos copias
    assert float(r["ipaH"]["identidad_media"]) > 0.85
    assert r["ipaB"]["estado"] == "no_detectado" and r["ipaB"]["lecturas"] == "0"
    assert r["ipaH"]["reads_total"] == "52"
    assert list(r)[0] == "ipaH"                  # ipaH siempre primero


def test_sin_ipah_no_detecta(tmp_path):
    setup(tmp_path, n_ipah=0)
    r = run(tmp_path)
    assert r["ipaH"]["estado"] == "no_detectado"


def test_trazas_con_pocas_lecturas(tmp_path):
    setup(tmp_path, n_ipah=2)
    assert run(tmp_path)["ipaH"]["estado"] == "trazas"
