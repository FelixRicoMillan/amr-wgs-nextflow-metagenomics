"""Prueba de nf_host_depletion.py con un minimap2 simulado (no necesita el binario real).

El minimap2 falso imprime un PAF fijo, de modo que se comprueba la lógica de decisión
(fracción alineada, alineamientos partidos, lecturas sin hit) y los contajes, no el mapeo.
Ejecutar:  python -m pytest tests/test_host_depletion.py
"""
import csv
import gzip
import os
import stat
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "nextflow_scripts" / "nf_host_depletion.py"

# (id, longitud) de las lecturas del FASTQ de prueba
READS = [("r1", 1000), ("r2", 1000), ("r3", 1000), ("r4", 1000), ("r5", 2000)]

# r1: 100 % humana -> se descarta
# r2: 30 % alineada -> se conserva
# r3: dos tramos que se solapan (0-300 y 250-600): unión 600 = 60 % -> se descarta
# r4: sin ningún alineamiento -> se conserva
# r5: dos alineamientos de 400 pb cada uno separados (0-400 y 1000-1400): 800/2000 = 40 % -> se conserva
PAF = "\n".join([
    "r1\t1000\t0\t1000\t+\tchr1\t9999\t100\t1100\t900\t1000\t60",
    "r2\t1000\t0\t300\t+\tchr2\t9999\t100\t400\t250\t300\t60",
    "r3\t1000\t0\t300\t+\tchr3\t9999\t100\t400\t250\t300\t60",
    "r3\t1000\t250\t600\t-\tchr3\t9999\t900\t1250\t300\t350\t20",
    "r5\t2000\t0\t400\t+\tchr4\t9999\t100\t500\t350\t400\t60",
    "r5\t2000\t1000\t1400\t+\tchr4\t9999\t900\t1300\t350\t400\t60",
]) + "\n"


def make_env(tmp):
    paf = tmp / "fake.paf"
    paf.write_text(PAF)
    bindir = tmp / "bin"
    bindir.mkdir()
    fake = bindir / "minimap2"
    fake.write_text(f"#!/usr/bin/env python3\nimport sys\nsys.stdout.write(open({str(paf)!r}).read())\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    env = dict(os.environ)
    env["PATH"] = f"{bindir}{os.pathsep}{env['PATH']}"
    return env


def write_fastq(path):
    with gzip.open(path, "wt") as f:
        for rid, n in READS:
            f.write(f"@{rid} runid=abc ch=1\n{'A' * n}\n+\n{'I' * n}\n")


def run(tmp, extra=(), kraken_human=None):
    """kraken_human: IDs que el Kraken2 falso clasifica como 9606 (None = no se instala Kraken2 falso)."""
    fq = tmp / "in.fastq.gz"
    write_fastq(fq)
    ref = tmp / "ref.fa"
    ref.write_text(">chr1\nACGT\n")
    env = make_env(tmp)
    if kraken_human is not None:
        make_fake_kraken(tmp, kraken_human)
    cmd = [sys.executable, "-I", str(SCRIPT), "--sample", "S1", "--reads", str(fq), "--threads", "1",
           "--ref", str(ref), *extra]
    return subprocess.run(cmd, cwd=tmp, env=env, capture_output=True, text=True)


def make_fake_kraken(tmp, human_ids):
    """kraken2 falso: lee el FASTQ de entrada (último argumento) y emite el formato --output por lectura."""
    fake = tmp / "bin" / "kraken2"
    fake.write_text(
        "#!/usr/bin/env python3\n"
        "import gzip, sys\n"
        f"human = {sorted(human_ids)!r}\n"
        "a = sys.argv[1:]\n"
        "if '--output' in a and a[a.index('--output') + 1] == '-':\n"
        "    sys.exit(0)   # como el Kraken2 real: '--output -' silencia la salida por lectura\n"
        "with gzip.open(sys.argv[-1], 'rt') as f:\n"
        "    for line in f:\n"
        "        if line.startswith('@'):\n"
        "            rid = line[1:].split()[0]\n"
        "            if rid in human:\n"
        "                print('C', rid, '9606', '1000', '9606:900', sep='\\t')\n"
        "            elif rid == 'r2':\n"
        "                print('C', rid, '562', '1000', '562:900', sep='\\t')\n"
        "            else:\n"
        "                print('U', rid, '0', '1000', '0:900', sep='\\t')\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    # la base se resuelve desde config/databases.yaml: el falso la ignora


def test_descarta_humanas_y_cuenta(tmp_path):
    r = run(tmp_path)
    assert r.returncode == 0, r.stderr
    with gzip.open(tmp_path / "S1.nohuman.fastq.gz", "rt") as f:
        kept = [line[1:].split()[0] for line in f if line.startswith("@")]
    assert kept == ["r2", "r4", "r5"]
    row = next(csv.DictReader(open(tmp_path / "S1.host_depletion.tsv"), delimiter="\t"))
    assert row["reads_total"] == "5" and row["reads_human"] == "2" and row["reads_kept"] == "3"
    assert row["bases_total"] == "6000" and row["bases_human"] == "2000" and row["bases_kept"] == "4000"
    assert float(row["human_read_fraction"]) == 0.4


def test_umbral_mas_estricto_conserva_r3(tmp_path):
    r = run(tmp_path, ["--min-aligned-fraction", "0.7"])
    assert r.returncode == 0, r.stderr
    with gzip.open(tmp_path / "S1.nohuman.fastq.gz", "rt") as f:
        kept = [line[1:].split()[0] for line in f if line.startswith("@")]
    assert kept == ["r2", "r3", "r4", "r5"]


def test_no_guarda_lecturas_humanas(tmp_path):
    run(tmp_path)
    with gzip.open(tmp_path / "S1.nohuman.fastq.gz", "rt") as f:
        text = f.read()
    assert "@r1 " not in text and "@r3 " not in text


def test_falla_si_falta_la_referencia(tmp_path):
    fq = tmp_path / "in.fastq.gz"
    write_fastq(fq)
    cmd = [sys.executable, "-I", str(SCRIPT), "--sample", "S1", "--reads", str(fq),
           "--ref", str(tmp_path / "no_existe.fa")]
    r = subprocess.run(cmd, cwd=tmp_path, env=make_env(tmp_path), capture_output=True, text=True)
    assert r.returncode != 0 and "referencia humana" in (r.stderr + r.stdout)


def test_muestra_toda_humana_no_aborta(tmp_path):
    """Una muestra sin lecturas útiles debe anotarse, no tumbar el flujo."""
    global PAF
    original = PAF
    try:
        PAF = "\n".join(f"{rid}\t{n}\t0\t{n}\t+\tchr1\t9999\t0\t{n}\t{n}\t{n}\t60" for rid, n in READS) + "\n"
        r = run(tmp_path)
    finally:
        PAF = original
    assert r.returncode == 0, r.stderr
    row = next(csv.DictReader(open(tmp_path / "S1.host_depletion.tsv"), delimiter="\t"))
    assert row["status"] == "sin_lecturas_tras_depleccion" and row["reads_kept"] == "0"


def test_estado_ok(tmp_path):
    run(tmp_path)
    row = next(csv.DictReader(open(tmp_path / "S1.host_depletion.tsv"), delimiter="\t"))
    assert row["status"] == "ok"


def kept_ids(tmp):
    with gzip.open(tmp / "S1.nohuman.fastq.gz", "rt") as f:
        return [line[1:].split()[0] for line in f if line.startswith("@")]


def test_sin_filtro_kraken_no_invoca_kraken2(tmp_path):
    """Con el filtro desactivado Kraken2 ni se llama: aunque el falso marcara r4, se conserva."""
    r = run(tmp_path, kraken_human={"r4"})
    assert r.returncode == 0, r.stderr
    assert kept_ids(tmp_path) == ["r2", "r4", "r5"]
    row = next(csv.DictReader(open(tmp_path / "S1.host_depletion.tsv"), delimiter="\t"))
    assert row["kraken_filter"] == "no" and row["reads_human_kraken"] == "0"


def test_filtro_kraken_quita_las_humanas_que_minimap2_dejo(tmp_path):
    r = run(tmp_path, ["--kraken-filter"], kraken_human={"r4"})
    assert r.returncode == 0, r.stderr
    assert kept_ids(tmp_path) == ["r2", "r5"]          # r4 fuera; r2 (E. coli, taxid 562) se queda
    row = next(csv.DictReader(open(tmp_path / "S1.host_depletion.tsv"), delimiter="\t"))
    assert row["kraken_filter"] == "si" and row["reads_human_kraken"] == "1"
    assert row["reads_human"] == "3" and row["reads_kept"] == "2"      # 2 de minimap2 + 1 de Kraken2
    assert row["bases_human"] == "3000" and row["bases_kept"] == "3000"
    assert float(row["human_read_fraction"]) == 0.6


def test_filtro_kraken_no_cuenta_dos_veces_lo_que_minimap2_ya_quito(tmp_path):
    """Kraken2 solo ve lo que conservó minimap2: r1 (ya humana) no entra en su recuento."""
    r = run(tmp_path, ["--kraken-filter"], kraken_human={"r1", "r4"})
    assert r.returncode == 0, r.stderr
    row = next(csv.DictReader(open(tmp_path / "S1.host_depletion.tsv"), delimiter="\t"))
    assert row["reads_human_kraken"] == "1" and row["reads_human"] == "3"


def test_filtro_kraken_pasa_parametros(tmp_path):
    r = run(tmp_path, ["--kraken-filter", "--kraken-confidence", "0.2", "--kraken-memory-mapping"],
            kraken_human=set())
    assert r.returncode == 0, r.stderr
    assert "--confidence 0.2" in r.stdout and "--memory-mapping" in r.stdout
    assert "--output" not in r.stdout   # "--output -" silenciaría la salida por lectura


def test_filtro_kraken_no_deja_temporales(tmp_path):
    run(tmp_path, ["--kraken-filter"], kraken_human={"r4"})
    assert not list(tmp_path.glob("*.tmp"))


def test_filtro_kraken_falla_si_kraken2_falla(tmp_path):
    fq = tmp_path / "in.fastq.gz"
    write_fastq(fq)
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGT\n")
    env = make_env(tmp_path)
    bad = tmp_path / "bin" / "kraken2"
    bad.write_text("#!/usr/bin/env python3\nimport sys\nsys.exit(3)\n")
    bad.chmod(bad.stat().st_mode | stat.S_IEXEC)
    cmd = [sys.executable, "-I", str(SCRIPT), "--sample", "S1", "--reads", str(fq), "--ref", str(ref),
           "--kraken-filter"]
    r = subprocess.run(cmd, cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode != 0 and "kraken2 falló" in (r.stderr + r.stdout)
    assert not (tmp_path / "S1.nohuman.fastq.gz").exists()
