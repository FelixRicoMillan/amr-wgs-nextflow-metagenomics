"""Perfil por mapeo contra un panel: genomas aleatorios, una especie hermana lejana y otra casi idéntica."""
import csv
import gzip
import random
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_target_mapping import mutate, rand_genome, sim_reads, write_fastq  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "nextflow_scripts" / "nf_panel_profile.py"
pytestmark = pytest.mark.usefixtures("minimap2_available")


def build(tmp):
    rng = random.Random(11)
    a = rand_genome(rng, [100_000])["contig1"]
    b = rand_genome(rng, [100_000])["contig1"]
    b_far = mutate(rng, b, 0.10)        # hermana lejana (~90 % de identidad)
    b_near = mutate(rng, b, 0.004)      # casi idéntica: no se puede separar
    c = rand_genome(rng, [100_000])     # fuera del panel
    panel = {"Especie_A|a1": a, "Especie_B|b1": b, "Especie_Blejana|f1": b_far, "Especie_Bcasi|n1": b_near}
    (tmp / "panel.fa").write_text("".join(f">{k}\n{v}\n" for k, v in panel.items()))
    reads = (sim_reads(rng, {"x": a}, 15, "A") + sim_reads(rng, {"x": b}, 15, "B")
             + sim_reads(rng, c, 3, "C"))
    rng.shuffle(reads)
    write_fastq(tmp / "reads.fastq.gz", reads)


def run(tmp):
    res = subprocess.run([sys.executable, str(SCRIPT), "--sample", "s1", "--sample-type", "orina",
                          "--reads", "reads.fastq.gz", "--panel", "panel.fa", "--threads", "2",
                          "--min-reads", "10"], cwd=tmp, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    rd = lambda f: list(csv.DictReader(open(tmp / f), delimiter="\t"))  # noqa: E731
    return rd("s1.panel_profile.tsv"), rd("s1.panel_summary.tsv")[0], rd("s1.panel_ambiguas.tsv")


def test_asigna_a_la_especie_y_separa_ambiguas(tmp_path):
    build(tmp_path)
    prof, summ, amb = run(tmp_path)
    species = {r["species"]: r for r in prof}
    # A es clara y comparable
    assert species["Especie A"]["status"] == "comparable"
    assert float(species["Especie A"]["breadth_10x"]) > 0.9
    # B es casi idéntica a Bcasi: sus lecturas son ambiguas y no se reparten al azar
    assert int(summ["reads_ambiguous"]) > 100
    assert any("Especie B" in r["especies"] and "Especie Bcasi" in r["especies"] for r in amb)
    # la hermana lejana no recibe lecturas de B
    assert "Especie Blejana" not in species
    # lo que no está en el panel queda sin alinear
    assert int(summ["reads_unaligned"]) > 50
    total = int(summ["reads_total"])
    assert int(summ["reads_assigned"]) + int(summ["reads_ambiguous"]) + int(summ["reads_unaligned"]) == total


def test_fastq_vacio(tmp_path):
    build(tmp_path)
    with gzip.open(tmp_path / "reads.fastq.gz", "wt"):
        pass
    prof, summ, amb = run(tmp_path)
    assert prof == [] and summ["status"] == "sin_lecturas"



def test_varias_referencias_por_especie(tmp_path):
    """Una cepa cercana a la referencia B de E. coli: con A y Shigella empata, con B se asigna a E. coli."""
    rng = random.Random(5)
    g = rand_genome(rng, [100_000])["contig1"]
    ec_a, ec_b, shig = (mutate(rng, g, 0.03) for _ in range(3))
    cepa = mutate(rng, ec_b, 0.005)
    write_fastq(tmp_path / "reads.fastq.gz", sim_reads(rng, {"x": cepa}, 15, "R"))

    def panel(refs):
        (tmp_path / "panel.fa").write_text("".join(f">{k}\n{v}\n" for k, v in refs.items()))

    # solo la referencia A de E. coli (lejana a la cepa) y Shigella: empate
    panel({"Escherichia_coli|GCF_A|c1": ec_a, "Shigella_sonnei|GCF_S|c1": shig})
    prof, summ, _ = run(tmp_path)
    assert int(summ["reads_ambiguous"]) > 0.5 * int(summ["reads_total"])

    # con la referencia B (cercana) la lectura se asigna a E. coli y la profundidad se mide sobre B
    panel({"Escherichia_coli|GCF_A|c1": ec_a, "Escherichia_coli|GCF_B|c1": ec_b, "Shigella_sonnei|GCF_S|c1": shig})
    prof, summ, _ = run(tmp_path)
    species = {r["species"]: r for r in prof}
    assert int(summ["reads_ambiguous"]) < 0.1 * int(summ["reads_total"])
    e = species["Escherichia coli"]
    assert e["reference"] == "GCF_B"
    assert int(e["ref_length"]) == len(ec_b)          # una sola referencia, no la suma de las dos
    assert float(e["breadth_10x"]) > 0.8
    assert "Shigella sonnei" not in species
