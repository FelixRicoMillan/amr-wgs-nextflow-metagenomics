"""Resumen de la fase 3 e informe HTML con la capa 3 (sin minimap2)."""
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SUMMARY = ROOT / "nextflow_scripts" / "nf_target_summary.py"
REPORT = ROOT / "nextflow_scripts" / "nf_report.py"
COLS = ["sample", "sample_type", "species", "reference", "ref_length", "reads_total", "reads_mapped",
        "fraction_reads", "bases_mapped", "mean_depth", "median_depth", "breadth_1x", "breadth_5x",
        "breadth_10x", "breadth_20x", "min_depth", "min_breadth", "status"]


def cov(path, sample, species, status, b10):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        w.writerow([sample, "orina", species, "ref.fa", 5000000, 1000, 500, "0.5", 9000000, "12.5", "12",
                    "0.97", "0.9", b10, "0.3", 10, 0.5, status])


def test_summary_junta_y_ordena(tmp_path):
    cov(tmp_path / "b.cobertura.tsv", "s2", "Escherichia coli", "comparable", "0.8")
    cov(tmp_path / "a.cobertura.tsv", "s1", "Escherichia coli", "detectada_no_comparable", "0.2")
    res = subprocess.run([sys.executable, str(SUMMARY), "b.cobertura.tsv", "a.cobertura.tsv"],
                         cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    rows = list(csv.DictReader(open(tmp_path / "cobertura_especies.tsv"), delimiter="\t"))
    assert [r["sample"] for r in rows] == ["s1", "s2"]


def test_informe_incluye_capa3_y_filtra_por_samplesheet(tmp_path):
    d = tmp_path / "proj"
    tax = d / "results" / "microbioma" / "especies_objetivo"
    tax.mkdir(parents=True)
    cov(tax / "s1.Escherichia_coli.cobertura.tsv", "s1", "Escherichia coli", "comparable", "0.8")
    cov(tax / "viejo.Escherichia_coli.cobertura.tsv", "viejo", "Escherichia coli", "comparable", "0.8")
    (d / "samplesheet.tsv").write_text("sample\tfastq\tsample_type\ns1\tx\torina\n")
    out = d / "reports" / "i.html"
    res = subprocess.run([sys.executable, str(REPORT), "--results", str(d / "results"), "--out", str(out)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    html = out.read_text()
    assert "Capa 3" in html and "comparable" in html
    assert "viejo" not in html
    assert "capas con resultados: 3" in html


def test_informe_con_perfil_por_mapeo_y_comparacion(tmp_path):
    d = tmp_path / "proj"
    base = d / "results" / "microbioma"
    (base / "perfil_mapeo").mkdir(parents=True)
    (base / "taxonomia").mkdir(parents=True)
    (d / "samplesheet.tsv").write_text("sample\tfastq\tsample_type\ns1\tx\torina\n")
    pm = base / "perfil_mapeo"
    (pm / "s1.panel_summary.tsv").write_text(
        "sample\tsample_type\treads_total\treads_assigned\treads_ambiguous\treads_unaligned\tspecies_reported\t"
        "top_species\ttop_fraction\tstatus\ns1\torina\t1000\t600\t200\t200\t2\tEscherichia coli\t0.55\tok\n")
    (pm / "s1.panel_profile.tsv").write_text(
        "sample\tsample_type\tspecies\tref_length\treads\tfraction_reads\tbases_mapped\tmean_depth\tbreadth_1x\t"
        "breadth_5x\tbreadth_10x\tmean_identity\tstatus\n"
        "s1\torina\tEscherichia coli\t5000000\t550\t0.55\t9000000\t12.0\t0.97\t0.9\t0.7\t0.95\tcomparable\n"
        "s1\torina\tProteus mirabilis\t4000000\t50\t0.05\t500000\t0.1\t0.1\t0\t0\t0.93\tdetectada_no_comparable\n")
    (pm / "s1.panel_ambiguas.tsv").write_text("especies\tlecturas\nEscherichia coli / Shigella flexneri\t200\n")
    (base / "taxonomia" / "s1.profile_summary.tsv").write_text(
        "sample\tsample_type\treads_total\treads_classified\tclassified_fraction\tspecies_reported\ttop_species\t"
        "top_fraction\tbracken\tstatus\ns1\torina\t1000\t800\t0.8\t2\tEscherichia coli\t0.5\tok\tok\n")
    (base / "taxonomia" / "perfil_microbioma.tsv").write_text(
        "sample\tsample_type\ttaxid\tspecies\tkraken_reads\tkraken_fraction\tbracken_reads\tbracken_fraction_classified\n"
        "s1\torina\t562\tEscherichia coli\t500\t0.5\t\t\n"
        "s1\torina\t999\tKlebsiella oxytoca\t30\t0.03\t\t\n")
    out = d / "reports" / "i.html"
    res = subprocess.run([sys.executable, str(REPORT), "--results", str(d / "results"), "--out", str(out)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    html = out.read_text()
    assert "Perfil por mapeo" in html and "Comparación de métodos" in html
    assert "Escherichia coli / Shigella flexneri" in html
    assert "solo Kraken2" in html and "solo mapeo" in html and "coinciden" in html


def test_informe_marcadores_shigella(tmp_path):
    d = tmp_path / "proj"
    mk = d / "results" / "microbioma" / "marcadores"
    mk.mkdir(parents=True)
    cols = ["sample", "grupo", "lecturas", "identidad_media", "genes", "estado", "reads_total"]
    with open(mk / "s1.marcadores.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerow(["s1", "ipaH", 9, "0.9100", "ipaH7.8:9", "detectado", 40000])
        w.writerow(["s1", "ipaB", 2, "0.9000", "ipaB:2", "trazas", 40000])
    with open(mk / "s2.marcadores.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerow(["s2", "ipaH", 0, "", "", "no_detectado", 30000])
    with open(mk / "s3.marcadores.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerow(["s3", "ipaH", 0, "", "", "no_detectado", 30000])
        w.writerow(["s3", "ipaD", 21, "0.9000", "ipaD:21", "detectado", 30000])
    (d / "samplesheet.tsv").write_text("sample\tfastq\tsample_type\ns1\tx\torina\ns2\tx\torina\ns3\tx\torina\n")
    out = d / "reports" / "i.html"
    res = subprocess.run([sys.executable, str(REPORT), "--results", str(d / "results"), "--out", str(out)],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    html = out.read_text()
    assert "posible <i>Shigella</i>/EIEC: confirmar" in html
    assert "ipaB (2)" in html
    assert "sin <i>Escherichia</i>/<i>Shigella</i>" in html   # s2: sin lecturas de Escherichia/Shigella, ipaH no se interpreta
    assert "genes del plásmido sin <i>ipaH</i>: revisar" in html
