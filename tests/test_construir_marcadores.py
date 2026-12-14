"""Extracción de marcadores (ipaH, plásmido de invasión) de un GenBank sintético (sin red)."""
import importlib.util
import random
from pathlib import Path

spec = importlib.util.spec_from_file_location("construir_marcadores",
                                              Path(__file__).resolve().parent.parent / "anexos" / "construir_marcadores.py")
cm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cm)

COMP = str.maketrans("ACGT", "TGCA")


def gbff_record(locus, definition, seq, feats):
    """feats: [(clave, ubicacion, [(calificador, valor)])]"""
    lines = [f"LOCUS       {locus}  {len(seq)} bp    DNA     circular BCT", f"DEFINITION  {definition}.", "FEATURES             Location/Qualifiers"]
    for key, loc, quals in feats:
        lines.append(f"     {key:<16}{loc}")
        for k, v in quals:
            lines.append(f'                     /{k}="{v}"' if v is not None else f"                     /{k}")
    lines.append("ORIGIN")
    for i in range(0, len(seq), 60):
        chunk = seq[i:i + 60].lower()
        lines.append(f"{i + 1:>9} " + " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10)))
    lines.append("//")
    return "\n".join(lines) + "\n"


def test_extrae_ipah_y_genes_del_plasmido():
    rng = random.Random(3)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))  # noqa: E731
    ipah, ipab, vir, otro = rnd(900), rnd(1100), rnd(800), rnd(700)
    chrom = rnd(200) + ipah.translate(COMP)[::-1] + rnd(200) + otro + rnd(100)
    a = 200
    chrom_feats = [("CDS", f"complement({a + 1}..{a + 900})", [("gene", "ipaH7.8"), ("locus_tag", "SF_0001")]),
                   ("CDS", f"{a + 1101}..{a + 1800}", [("gene", "gyrA"), ("locus_tag", "SF_0002")])]
    plas = rnd(100) + ipab + rnd(50) + vir + rnd(100)
    plas_feats = [("CDS", "101..1200", [("gene", "ipaB"), ("locus_tag", "P_0001")]),
                  ("CDS", "1251..2050", [("product", "virulence regulon transcriptional activator VirF"), ("locus_tag", "P_0002")]),
                  ("CDS", "<5..60", [("gene", "ipaD")]),                      # parcial: se ignora
                  ("CDS", "101..300", [("gene", "ipaC"), ("pseudo", None)])]  # pseudogén: se ignora
    chrom_feats.append(("CDS", "1000..1300", [("product", "type III secretion tip protein IpaD"), ("locus_tag", "SF_0003")]))
    text = (gbff_record("NC_1", "Shigella flexneri chromosome, complete genome", chrom, chrom_feats)
            + gbff_record("NC_2", "Shigella flexneri plasmid pINV, complete sequence", plas, plas_feats))
    got = {m["gen"]: m for m in cm.extract_markers(text, "Shigella flexneri", "GCF_X")}
    assert set(got) == {"ipaH7.8", "ipaB", "VirF"}
    assert got["ipaH7.8"]["seq"] == ipah                       # reverso-complementado bien
    assert got["ipaH7.8"]["grupo"] == "ipaH" and got["ipaH7.8"]["replicon"] == "cromosoma"
    assert got["ipaB"]["seq"] == ipab and got["ipaB"]["replicon"] == "plasmido"
    assert got["VirF"]["grupo"] == "virF"
    assert got["ipaH7.8"]["nombre"] == "ipaH|ipaH7.8|GCF_X|SF_0001"


def test_dedup_quita_secuencias_identicas():
    m = lambda n, s: {"nombre": n, "seq": s}  # noqa: E731
    assert [x["nombre"] for x in cm.dedup([m("a", "ACGT"), m("b", "ACGT"), m("c", "TTTT")])] == ["a", "c"]
