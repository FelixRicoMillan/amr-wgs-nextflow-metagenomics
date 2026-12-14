"""Segunda pasada contra la base grande: reglas de asignación, ambigüedad, marcas y filtros (minimap2 simulado)."""
import csv
import os
import stat
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "nextflow_scripts" / "nf_refprok_review.py"

FAKE_MINIMAP2 = r'''#!/usr/bin/env python3
import sys
idx = [a for a in sys.argv if a.endswith(".mmi")][0]
def paf(q, t, tlen, ts, te, score, qe=1000, m=900, b=1000):
    print("\t".join(map(str, [q, 1000, 0, qe, "+", t, tlen, ts, te, m, b, 60])) + f"\ttp:A:P\tAS:i:{score}")
if idx.endswith("vol_00.mmi"):
    for i in (1, 2, 3):
        paf(f"r{i}", "NC_1.1", 4600000, i * 1000, i * 1000 + 1000, 1500)
    paf("r4", "NC_1.1", 4600000, 50000, 51000, 1500)
    paf("r5", "NZ_3.1", 5000000, 100, 1100, 1400)
    paf("r6", "NZ_4.1", 106000, 0, 1000, 1300)
    paf("r7", "NZ_4.1", 106000, 1000, 2000, 1300)
    paf("r8", "NC_1.1", 4600000, 9000, 9300, 500, qe=300, m=290, b=300)
else:
    paf("r4", "NC_2.1", 4300000, 70000, 71000, 1495)
    paf("r2", "NC_2.1", 4300000, 5000, 6000, 1200)
'''


def run(tmp_path):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    fake = bindir / "minimap2"
    fake.write_text(FAKE_MINIMAP2)
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    idx = tmp_path / "idx"
    idx.mkdir()
    (idx / "vol_00.mmi").touch()
    (idx / "vol_01.mmi").touch()
    (idx / "taxonomia.tsv").write_text(
        "NC_1.1\t562\tEscherichia coli\nNC_2.1\t622\tShigella dysenteriae\n"
        "NZ_3.1\t546\tCitrobacter freundii\nNZ_4.1\t99\tActinoallomurus sp\n")
    (tmp_path / "reads.fastq").write_text("".join(f"@r{i}\n{'A' * 1000}\n+\n{'I' * 1000}\n" for i in range(1, 13)))
    (tmp_path / "panel_todas.tsv").write_text("sample\tspecies\treads\nS1\tEscherichia coli\t3\nS1\tCitrobacter freundii\t1\n")
    env = dict(os.environ, PATH=f"{bindir}{os.pathsep}{os.environ['PATH']}")
    subprocess.run([sys.executable, str(SCRIPT), "--sample", "S1", "--reads", str(tmp_path / "reads.fastq"),
                    "--index-dir", str(idx), "--panel-todas", str(tmp_path / "panel_todas.tsv"),
                    "--panel-unaligned-pct", "41.2", "--min-reads", "1", "--threads", "1"],
                   cwd=tmp_path, env=env, check=True, capture_output=True)

    def table(name):
        with open(tmp_path / name, newline="", encoding="utf-8") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    return table


def test_asignacion_ambiguedad_y_marcas(tmp_path):
    table = run(tmp_path)
    resumen = table("S1.refprok_resumen.tsv")[0]
    # r1-r3 y r5-r7 claras, r4 ambigua (E. coli / Shigella), r8 no alcanza la fracción alineada, r9-r12 sin alinear
    assert (resumen["reads_total"], resumen["reads_assigned"], resumen["reads_ambiguous"], resumen["reads_unaligned"]) == ("12", "6", "1", "5")
    assert resumen["pct_unaligned_panel"] == "41.2"
    sp = {r["species"]: r for r in table("S1.refprok_especies.tsv")}
    assert sp["Escherichia coli"]["reads_clear"] == "3" and sp["Escherichia coli"]["reads_ambiguous_member"] == "1"
    assert sp["Escherichia coli"]["marca"] == ""
    assert sp["Actinoallomurus sp"]["marca"] == "fuera_del_panel,ref_pequena"
    assert sp["Shigella dysenteriae"]["marca"] == "fuera_del_panel,solo_ambigua"
    assert table("S1.refprok_ambiguas.tsv")[0]["especies"] == "Escherichia coli / Shigella dysenteriae"
