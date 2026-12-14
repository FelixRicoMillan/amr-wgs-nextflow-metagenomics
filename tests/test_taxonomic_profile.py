"""Pruebas de la fase 2 con kraken2 y bracken simulados (no necesitan las bases ni los binarios)."""
import csv
import gzip
import os
import stat
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROFILE = ROOT / "nextflow_scripts" / "nf_taxonomic_profile.py"
SUMMARY = ROOT / "nextflow_scripts" / "nf_profile_summary.py"

REPORT = "\n".join([
    " 10.00\t100\t100\tU\t0\tunclassified",
    " 90.00\t900\t0\tR\t1\troot",
    " 80.00\t800\t0\tD\t2\t  Bacteria",
    " 50.00\t500\t500\tS\t562\t    Escherichia coli",
    " 20.00\t200\t200\tS\t573\t    Klebsiella pneumoniae",
    "  0.20\t2\t2\tS\t1280\t    Staphylococcus aureus",
]) + "\n"

BRACKEN = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
           "Escherichia coli\t562\tS\t500\t50\t550\t0.6111\n")


def fake_bin(tmp, bracken_ok=True):
    bindir = tmp / "bin"
    bindir.mkdir()
    (tmp / "report.txt").write_text(REPORT)
    (tmp / "bracken.tsv").write_text(BRACKEN)
    kr = bindir / "kraken2"
    kr.write_text(f"""#!/usr/bin/env python3
import sys, shutil
a = sys.argv
shutil.copy("{tmp}/report.txt", a[a.index("--report") + 1])
""")
    br = bindir / "bracken"
    br.write_text(f"""#!/usr/bin/env python3
import sys, shutil
a = sys.argv
{'' if bracken_ok else 'sys.exit(1)'}
shutil.copy("{tmp}/bracken.tsv", a[a.index("-o") + 1])
""")
    for f in (kr, br):
        f.chmod(f.stat().st_mode | stat.S_IEXEC)
    return bindir


def run(script, args, tmp, bindir=None):
    env = dict(os.environ)
    if bindir:
        env["PATH"] = f"{bindir}{os.pathsep}{env['PATH']}"
    return subprocess.run([sys.executable, str(script)] + args, cwd=tmp, env=env,
                          capture_output=True, text=True)


def fastq(path, n):
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            fh.write(f"@r{i}\nACGT\n+\nIIII\n")


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_profile_counts_and_filters(tmp_path):
    fastq(tmp_path / "r.fastq.gz", 5)
    res = run(PROFILE, ["--sample", "s1", "--sample-type", "orina", "--reads", "r.fastq.gz",
                        "--min-reads", "10"], tmp_path, fake_bin(tmp_path))
    assert res.returncode == 0, res.stderr
    rows = table(tmp_path / "s1.taxonomic_profile.tsv")
    assert [r["species"] for r in rows] == ["Escherichia coli", "Klebsiella pneumoniae"]  # S. aureus (2) < 10
    assert rows[0]["kraken_reads"] == "500" and float(rows[0]["kraken_fraction"]) == 0.5
    assert rows[0]["bracken_reads"] == "550" and rows[1]["bracken_reads"] == ""
    s = table(tmp_path / "s1.profile_summary.tsv")[0]
    assert s["reads_total"] == "1000" and s["reads_classified"] == "900"
    assert s["top_species"] == "Escherichia coli" and s["bracken"] == "ok" and s["status"] == "ok"


def test_bracken_failure_is_not_fatal(tmp_path):
    fastq(tmp_path / "r.fastq.gz", 5)
    res = run(PROFILE, ["--sample", "s1", "--reads", "r.fastq.gz"], tmp_path, fake_bin(tmp_path, bracken_ok=False))
    assert res.returncode == 0
    assert table(tmp_path / "s1.profile_summary.tsv")[0]["bracken"] == "fallo"
    assert table(tmp_path / "s1.taxonomic_profile.tsv")[0]["bracken_reads"] == ""


def test_empty_fastq_does_not_call_kraken(tmp_path):
    with gzip.open(tmp_path / "r.fastq.gz", "wt"):
        pass
    res = run(PROFILE, ["--sample", "s1", "--reads", "r.fastq.gz"], tmp_path)  # sin kraken2 falso
    assert res.returncode == 0, res.stderr
    assert table(tmp_path / "s1.profile_summary.tsv")[0]["status"] == "sin_lecturas"
    assert table(tmp_path / "s1.taxonomic_profile.tsv") == []


def write_profile(path, sample, stype, species):
    cols = ["sample", "sample_type", "taxid", "species", "kraken_reads", "kraken_fraction",
            "bracken_reads", "bracken_fraction_classified"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for taxid, name, reads, frac in species:
            w.writerow([sample, stype, taxid, name, reads, frac, "", ""])


def test_blank_is_just_another_sample(tmp_path):
    write_profile(tmp_path / "a.tsv", "orina1", "orina",
                  [("562", "Escherichia coli", 500, 0.5), ("999", "Cutibacterium acnes", 12, 0.0012)])
    write_profile(tmp_path / "b.tsv", "blanco1", "blanco", [("999", "Cutibacterium acnes", 30, 0.03)])
    res = run(SUMMARY, ["a.tsv", "b.tsv"], tmp_path)
    assert res.returncode == 0, res.stderr
    rows = table(tmp_path / "perfil_microbioma.tsv")
    assert {(r["sample"], r["species"]) for r in rows} == {
        ("orina1", "Escherichia coli"), ("orina1", "Cutibacterium acnes"), ("blanco1", "Cutibacterium acnes")}
    assert "marca" not in rows[0]
    m = table(tmp_path / "perfil_matriz.tsv")
    assert {r["species"] for r in m} == {"Escherichia coli", "Cutibacterium acnes"}


def test_min_fraction_filters_relative_to_total(tmp_path):
    fastq(tmp_path / "r.fastq.gz", 5)
    res = run(PROFILE, ["--sample", "s1", "--reads", "r.fastq.gz", "--min-reads", "1",
                        "--min-fraction", "0.3"], tmp_path, fake_bin(tmp_path))
    assert res.returncode == 0, res.stderr
    assert [r["species"] for r in table(tmp_path / "s1.taxonomic_profile.tsv")] == ["Escherichia coli"]  # 500/1000 >= 0.3; K. pneumoniae 0.2 no
