"""Capa 4 (resistoma): clasificación de genes, loci por lectura e informe (sin minimap2)."""
import csv
import importlib.util
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPORT = ROOT / "nextflow_scripts" / "nf_report.py"
spec = importlib.util.spec_from_file_location("nf_resistoma", ROOT / "nextflow_scripts" / "nf_resistoma.py")
res = importlib.util.module_from_spec(spec)
spec.loader.exec_module(res)

NODES = {
    "AMR": ("AMR", "AMR", "", "", "ALL"),
    "blaTEM": ("", "", "", "", "AMR"),
    "tet(A)": ("AMR", "AMR", "TETRACYCLINE", "TETRACYCLINE", "AMR"),
    "acrF": ("AMR", "AMR", "EFFLUX", "EFFLUX", "AMR"),
    "blaEC-5": ("AMR", "AMR", "BETA-LACTAM", "BETA-LACTAM", "AMR"),
    "iss": ("VIRULENCE", "VIRULENCE", "", "", ""),
    "fieF": ("STRESS", "METAL", "", "", ""),
}


def test_categorias():
    assert res.classify_gene(NODES, "tet(A)", "tet(A)") == ("adquirida", "TETRACYCLINE", "TETRACYCLINE")
    assert res.classify_gene(NODES, "acrF", "acrF")[0] == "intrinseca"
    assert res.classify_gene(NODES, "blaEC-5", "blaEC")[0] == "intrinseca"
    assert res.classify_gene(NODES, "iss", "iss")[0] == "virulencia"
    assert res.classify_gene(NODES, "fieF", "fieF")[0] == "estres"
    assert res.classify_gene(NODES, "blaTEM-1", "blaTEM")[0] == "adquirida"   # sube al padre AMR
    assert res.classify_gene(NODES, "raro", "raro")[0] == "sin_clasificar"


def test_loci_empates_y_dos_genes():
    # (nmatch, blen, qs, qe, strand, tname, tlen, ts, te)
    h1 = (800, 860, 100, 960, "+", "TEM-1", 861, 0, 861)
    h2 = (790, 860, 100, 960, "+", "TEM-135", 861, 0, 861)       # empata (>= 98 % del mejor)
    h3 = (700, 780, 2000, 2780, "+", "sul2", 819, 0, 780)        # otro gen, otra zona de la lectura
    loci = res.loci_of_read([h1, h2, h3], 0.98)
    assert len(loci) == 2
    assert sorted(len(l) for l in loci) == [1, 2]


def test_informe_capa4(tmp_path):
    d = tmp_path / "proj"
    base = d / "results" / "microbioma" / "resistoma"
    base.mkdir(parents=True)
    (d / "samplesheet.tsv").write_text("sample\tfastq\tsample_type\ns1\tx\torina\ns2\tx\torina\n")
    cols = res.GENES_COLS
    with open(base / "s1.resistoma.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerow(["s1", "tet(A)", "tet(A)", 0, "adquirida", "TETRACYCLINE", "TETRACYCLINE", 12, 0.91, 7.8,
                    "Escherichia coli:3;sin_flanco:7;sin_hit:2;flanco_movil:1", "detectado"])
        w.writerow(["s1", "blaTEM", "blaTEM", 1, "adquirida", "BETA-LACTAM", "BETA-LACTAM", 1, 0.9, 0.6, "sin_flanco:1", "traza"])
        w.writerow(["s1", "acrF", "acrF", 0, "intrinseca", "EFFLUX", "EFFLUX", 40, 0.9, 5, "", "detectado"])
        w.writerow(["s1", "iss", "iss", 0, "virulencia", "", "", 20, 0.9, 5, "", "detectado"])
    with open(base / "s2.resistoma.tsv", "w", newline="") as fh:   # sin genes
        csv.writer(fh, delimiter="\t", lineterminator="\n").writerow(cols)
    (base / "viejo.resistoma.tsv").write_text("\t".join(cols) + "\n")
    out = d / "reports" / "i.html"
    r = subprocess.run([sys.executable, str(REPORT), "--results", str(d / "results"), "--out", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    html = out.read_text()
    assert "Capa 4" in html and "tet(A)" in html and "blaTEM" in html
    assert "<td><i>acrF</i></td>" not in html and "<td><i>iss</i></td>" not in html   # intrínseca y virulencia no se muestran
    assert "2 muestras analizadas · 1 con algún gen" in html
    assert "<sup>*</sup>" in html                                  # alelo ambiguo
    assert "elemento móvil, no identifica especie 1" in html
    assert "flanco corto 7" in html and "<i>Escherichia coli</i> 3" in html
    assert "capas con resultados: 4" in html


def _paf(q, qlen, qs, qe, sp, nm, bl):
    return [q, str(qlen), str(qs), str(qe), "+", f"{sp}|ctg", "1000000", "0", str(bl), str(nm), str(bl), "60"]


def test_flanco_en_especie_ausente_es_movil(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(res, "run_paf", lambda cmd: None)
    hits = [_paf("f1", 1000, 0, 1000, "Proteus_penneri", 900, 1000),     # solo en una especie ausente
            _paf("f2", 1000, 0, 1000, "Escherichia_coli", 900, 1000),    # en una presente
            _paf("f3", 1000, 0, 1000, "Escherichia_coli", 900, 1000),    # empate presente + ausente
            _paf("f3", 1000, 0, 1000, "Proteus_penneri", 900, 1000)]
    monkeypatch.setattr(res, "read_paf", lambda proc: iter(hits))
    fl = {k: "A" * 1000 for k in ("f1", "f2", "f3")}
    con = res.attribute_flanks(fl, "panel.fa", 1, 500, 0.85, 0.7, 0.98, presentes={"Escherichia coli"})
    assert con["f1"][0] == "flanco_movil"
    assert con["f2"][0] == "Escherichia coli"
    assert con["f3"][0] == "Escherichia coli"        # el empate se resuelve a la especie que la muestra tiene
    sin = res.attribute_flanks(fl, "panel.fa", 1, 500, 0.85, 0.7, 0.98, presentes=None)
    assert sin["f1"][0] == "Proteus penneri" and sin["f3"][0] == "varias_especies"


def test_especies_presentes(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    fq = tmp_path / "r.fastq"
    fq.write_text("".join(f"@r{i}\nACGT\n+\nIIII\n" for i in range(30)))
    monkeypatch.setattr(res, "run_paf", lambda cmd: None)
    hits = [_paf(f"r{i}", 4000, 0, 4000, "Escherichia_coli", 3600, 4000) for i in range(25)]
    hits += [_paf(f"r{i}", 4000, 0, 4000, "Proteus_penneri", 3600, 4000) for i in range(25, 28)]   # 3 lecturas < 10
    monkeypatch.setattr(res, "read_paf", lambda proc: iter(hits))
    pres, filas, n, n_hit = res.species_present(str(fq), "panel.fa", 1, 100, 10, 0.001, 0.85, 0.98)
    assert pres == {"Escherichia coli"} and n == 30 and n_hit == 28


def test_ast_vitek_normaliza():
    spec2 = importlib.util.spec_from_file_location("ast_v", ROOT / "anexos" / "construir_ast_vitek.py")
    ast_v = importlib.util.module_from_spec(spec2)
    spec2.loader.exec_module(ast_v)
    assert ast_v.parsea("Ampicillin, Amoxicillin - Clavulanic acid,Ciproflaxicin (Intermediate)") == \
        ("resistente", ["Ampicillin", "Amoxicillin/clavulanic acid", "Ciprofloxacin (intermedio)"])
    assert ast_v.parsea("Trimethoprim-Sulfamethaxole, TPZ") == \
        ("resistente", ["Trimethoprim-sulfamethoxazole", "Piperacillin-tazobactam"])
    assert ast_v.parsea("Trimethoprim/sulfamethoxazole (Intermediate), Trimethoprim -Sulfamethoxazole, "
                        "Trimethoprim + Sulfamethoxazole, trimethoprim-sulfamethoxazole")[1] == \
        ["Trimethoprim-sulfamethoxazole (intermedio)", "Trimethoprim-sulfamethoxazole",
         "Trimethoprim-sulfamethoxazole", "Trimethoprim-sulfamethoxazole"]
    assert ast_v.parsea("Susceptible")[0] == "sensible"
    assert ast_v.parsea("Not tested")[0] == "sin_dato" and ast_v.parsea(None)[0] == "sin_dato"


def test_informe_con_vitek(tmp_path):
    d = tmp_path / "proj"
    base = d / "results" / "microbioma" / "resistoma"
    base.mkdir(parents=True)
    cols = res.GENES_COLS
    for nombre, genes in (("s1", [["s1", "tet(A)", "tet(A)", 0, "adquirida", "TETRACYCLINE", "TETRACYCLINE", 5, 0.9, 3.0,
                                   "sin_flanco:5", "detectado"]]), ("s2", [])):
        with open(base / f"{nombre}.resistoma.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(cols)
            w.writerows(genes)
    ast = d / "ast.tsv"
    ast.write_text("muestra\torganismo\tcfu\testado\tresistencias\n"
                   "1\tEscherichia coli\t1000\tresistente\tAmpicillin ; Cefuroxime\n"
                   "2\tProteus mirabilis\t1000\tresistente\tCiprofloxacin\n"
                   "2\tGram positive microflora\t1000\tsin_dato\t\n")
    out = d / "i.html"
    r = subprocess.run([sys.executable, str(REPORT), "--results", str(d / "results"), "--ast", str(ast), "--out", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    html = out.read_text()
    assert "Resistencias en el Vitek (paper)" in html
    assert "<i>Escherichia coli</i>: Ampicillin, Cefuroxime" in html
    assert "Resistencia en el Vitek sin gen adquirido detectado" in html     # s2: resistencia sin gen
    assert "<i>Proteus mirabilis</i>: Ciprofloxacin" in html and "sin antibiograma" in html
    # sin fichero de antibiograma no aparece la columna
    r = subprocess.run([sys.executable, str(REPORT), "--results", str(d / "results"), "--ast", str(d / "no.tsv"),
                        "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0 and "Vitek" not in out.read_text()
