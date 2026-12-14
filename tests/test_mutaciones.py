"""Capa 5 (mutaciones puntuales): lectura de codones, decisión por cambio e informe (sin minimap2)."""
import csv
import gzip
import importlib.util
import io
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HELPER = ROOT / "nextflow_scripts" / "nf_mutaciones.py"
REPORT = ROOT / "nextflow_scripts" / "nf_report.py"
sys.path.insert(0, str(ROOT / "nextflow_scripts"))
spec = importlib.util.spec_from_file_location("nf_mutaciones", HELPER)
mut = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mut)

# gen de 30 codones sin repetir la posición 10 (GAT = D) ni la 20 (TCT = S)
CODONES = ["ATG", "GCT", "GAA", "AAA", "CTG", "GTT", "ACC", "CCG", "AAC", "GAT", "TAT", "CAT", "GGT", "CGT", "ATC",
           "TTC", "TGG", "CAG", "AGC", "TCT", "GCG", "GAC", "TTA", "AAG", "ATT", "CGC", "GTG", "ACA", "GGC", "TAA"]
GEN = "".join(CODONES)


def test_codon_y_bloques():
    assert mut.CODON["GAT"] == "D" and mut.CODON["TCT"] == "S" and mut.CODON["TAA"] == "*"
    assert mut.rc("ACGT") == "ACGT" and mut.rc("AAC") == "GTT"
    assert mut.blocks("3M2D4M1I2M", 10, 0) == [(10, 0, 3), (15, 3, 4), (19, 8, 2)]
    bl = mut.blocks("3M2D4M", 10, 0)
    assert mut.base_en(bl, 11) == 1 and mut.base_en(bl, 13) is None and mut.base_en(bl, 15) == 3


class FakeProc:
    def __init__(self, lines):
        self.stdout = io.StringIO("".join(lines))
        self.stderr = io.StringIO("")

    def wait(self):
        return 0


def _escenario(tmp_path, monkeypatch, lecturas, ref_coincide="1"):
    """lecturas: lista de secuencias (el gen entero, en sentido directo)."""
    fq = tmp_path / "m.fastq.gz"
    with gzip.open(fq, "wt") as fh:
        for i, s in enumerate(lecturas):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
    tabla = tmp_path / "mutaciones.tsv"
    tabla.write_text("grupo\tespecie\taccession\tgene\tposition\tref_aa\talt_aa\tmutation\tclass\tsubclass\tprotein\t"
                     "ref_coincide\tgenoma_aa\n"
                     f"Escherichia\tEscherichia coli\tWP_1\tgyrA\t10\tD\tN\tgyrA_D10N\tQUINOLONE\tQUINOLONE\tx\t{ref_coincide}\tD\n"
                     f"Escherichia\tEscherichia coli\tWP_1\tgyrA\t20\tS\tL\tgyrA_S20L\tQUINOLONE\tQUINOLONE\tx\t{ref_coincide}\tS\n",
                     encoding="utf-8")
    esp = tmp_path / "m.resistoma_especies.tsv"
    esp.write_text("especie\tlecturas\tfraccion_con_hit\tpresente\nEscherichia coli\t50\t0.5\t1\n", encoding="utf-8")
    paf = [f"r{i}\t{len(GEN)}\t0\t{len(GEN)}\t+\tEscherichia|WP_1|gyrA\t{len(GEN)}\t0\t{len(GEN)}\t{len(GEN)}\t{len(GEN)}\t60\tcg:Z:{len(GEN)}M\n"
           for i in range(len(lecturas))]
    monkeypatch.setattr(mut, "run_paf", lambda cmd: FakeProc(paf))
    monkeypatch.setattr(mut, "has_reads", lambda p: True)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["nf_mutaciones.py", "--sample", "m", "--reads", str(fq), "--genes", "x.fa",
                                      "--table", str(tabla), "--species", str(esp)])
    mut.main()
    with open(tmp_path / "m.mutaciones.tsv", newline="", encoding="utf-8") as fh:
        return {r["mutation"]: r for r in csv.DictReader(fh, delimiter="\t")}


def _con(gen, pos, codon):
    return gen[:3 * (pos - 1)] + codon + gen[3 * pos:]


def test_detecta_mutacion_con_varias_lecturas(tmp_path, monkeypatch):
    lecturas = [_con(GEN, 20, "TTG")] * 7 + [GEN] * 2          # S20L en 7 de 9; D10 intacto en las 9
    r = _escenario(tmp_path, monkeypatch, lecturas)
    assert r["gyrA_S20L"]["estado"] == "detectada" and r["gyrA_S20L"]["reads_alt"] == "7"
    assert r["gyrA_D10N"]["estado"] == "no_detectada" and r["gyrA_D10N"]["reads_ref"] == "9"


def test_ruido_aleatorio_no_se_llama(tmp_path, monkeypatch):
    # 2 de 10 lecturas con el cambio: por debajo de 3 lecturas y del 40 %
    lecturas = [_con(GEN, 20, "TTG")] * 2 + [GEN] * 8
    assert _escenario(tmp_path, monkeypatch, lecturas)["gyrA_S20L"]["estado"] == "no_detectada"


def test_poca_profundidad_no_evaluable(tmp_path, monkeypatch):
    r = _escenario(tmp_path, monkeypatch, [_con(GEN, 20, "TTG")] * 3)
    assert r["gyrA_S20L"]["estado"] == "no_evaluable"


def test_numeracion_no_comprobada_no_evaluable(tmp_path, monkeypatch):
    r = _escenario(tmp_path, monkeypatch, [_con(GEN, 20, "TTG")] * 9, ref_coincide="0")
    assert r["gyrA_S20L"]["estado"] == "no_evaluable"


def test_especie_ausente_no_se_mira(tmp_path, monkeypatch):
    fq = tmp_path / "m.fastq.gz"
    with gzip.open(fq, "wt") as fh:
        fh.write("@r0\nACGT\n+\nIIII\n")
    (tmp_path / "t.tsv").write_text("grupo\tespecie\n", encoding="utf-8")
    (tmp_path / "e.tsv").write_text("especie\tlecturas\tfraccion_con_hit\tpresente\nEscherichia coli\t5\t0.1\t0\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["x", "--sample", "n", "--reads", str(fq), "--genes", "x.fa",
                                      "--table", "t.tsv", "--species", "e.tsv"])
    mut.main()
    assert (tmp_path / "n.mutaciones.tsv").read_text().count("\n") == 1   # solo la cabecera


def test_informe_capa5(tmp_path):
    results = tmp_path / "results"
    d = results / "microbioma" / "mutaciones"
    d.mkdir(parents=True)
    cab = "\t".join(mut.COLS)
    filas = ["P\tEscherichia coli\tgyrA\t83\tgyrA_S83L\tquinolone\tquinolone\t14\t0\t12\t0.857\tdetectada",
             "P\tEscherichia coli\tparC\t80\tparC_S80I\tquinolone\tquinolone\t3\t0\t0\t0\tno_evaluable"]
    (d / "P.mutaciones.tsv").write_text(cab + "\n" + "\n".join(filas) + "\n", encoding="utf-8")
    out = tmp_path / "informe.html"
    rc = subprocess.run([sys.executable, str(REPORT), "--results", str(results), "--out", str(out)],
                        capture_output=True, text=True)
    assert rc.returncode == 0, rc.stderr
    html = out.read_text(encoding="utf-8")
    assert "Capa 5" in html and "gyrA_S83L" in html and "1 de 2" in html
