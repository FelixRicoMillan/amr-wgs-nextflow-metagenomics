"""Selección de referencias y reescritura del FASTA del panel (sin red)."""
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("construir_panel",
                                              Path(__file__).resolve().parent.parent / "anexos" / "construir_panel.py")
cp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cp)

HEADER = "#assembly_accession\tbioproject\tbiosample\twgs_master\trefseq_category\ttaxid\tspecies_taxid\torganism_name\t" \
         "infraspecific_name\tisolate\tversion_status\tassembly_level\trelease_type\tgenome_rep\tseq_rel_date\t" \
         "asm_name\tsubmitter\tgbrs_paired_asm\tpaired_asm_comp\tftp_path\n"


def line(acc, cat, org, level, ftp):
    f = [acc, "", "", "", cat, "", "", org, "", "", "latest", level, "", "Full", "", "", "", "", "", ftp]
    return "\t".join(f) + "\n"


def test_elige_reference_y_completo():
    text = "# x\n" + HEADER + (
        line("GCF_1", "na", "Escherichia coli str. A", "Complete Genome", "https://x/1") +
        line("GCF_2", "representative genome", "Escherichia coli str. B", "Complete Genome", "https://x/2") +
        line("GCF_3", "reference genome", "Escherichia coli str. K-12", "Complete Genome", "https://x/3") +
        line("GCF_4", "reference genome", "Escherichia coli O157", "Contig", "https://x/4") +
        line("GCF_5", "reference genome", "Escherichia albertii", "Complete Genome", "https://x/5"))
    rows = cp.parse_summary(text)
    assert cp.choose_assembly(rows, "Escherichia coli")["accession"] == "GCF_3"
    assert cp.choose_assembly(rows, "Escherichia albertii")["accession"] == "GCF_5"
    assert cp.choose_assembly(rows, "Klebsiella pneumoniae") is None


def test_renombra_contigs_y_quita_plasmidos():
    fa = ">NC_1 Escherichia coli chromosome\nACGT\nACGT\n>NC_2 Escherichia coli plasmid pX\nTTTT\n"
    out = cp.rewrite_fasta(fa, "Escherichia coli")
    assert out == ">Escherichia_coli|NC_1\nACGT\nACGT\n"


def test_sin_referencia_usa_el_completo_mas_reciente():
    def ln(acc, cat, org, level, date):
        f = [acc, "", "", "", cat, "", "", org, "", "", "latest", level, "", "Full", date, "", "", "", "", "https://x/" + acc]
        return "\t".join(f) + "\n"
    text = "# x\n" + HEADER + (
        ln("GCF_1", "na", "Enterococcus faecalis V583", "Complete Genome", "2019/01/01") +
        ln("GCF_2", "na", "Enterococcus faecalis OG1RF", "Complete Genome", "2023/05/05") +
        ln("GCF_3", "na", "Enterococcus faecalis X", "Contig", "2024/01/01"))
    asm = cp.choose_assembly(cp.parse_summary(text), "Enterococcus faecalis")
    assert asm["accession"] == "GCF_2" and asm["category"].startswith("completo")


def test_nombre_con_ensamblado_y_cepa():
    fa = ">NC_1 Escherichia coli chromosome\nACGT\n>NC_2 Escherichia coli plasmid pX\nTTTT\n"
    assert cp.rewrite_fasta(fa, "Escherichia coli", "GCF_9") == ">Escherichia_coli|GCF_9|NC_1\nACGT\n"

    def ln(acc, cat, org, strain, level, date="2020/01/01"):
        f = [acc, "", "", "", cat, "", "", org, strain, "", "latest", level, "", "Full", date, "", "", "", "", "https://x/" + acc]
        return "\t".join(f) + "\n"
    text = "# x\n" + HEADER + (
        ln("GCF_K", "reference genome", "Escherichia coli str. K-12 substr. MG1655", "strain=K-12", "Complete Genome") +
        ln("GCF_C", "na", "Escherichia coli CFT073", "strain=CFT073", "Complete Genome") +
        ln("GCF_D", "na", "Escherichia coli CFT073", "strain=CFT073", "Contig") +
        ln("GCF_E", "na", "Escherichia coli EC958", "strain=EC958", "Complete Genome"))
    rows = cp.parse_summary(text)
    assert cp.choose_assembly(rows, "Escherichia coli")["accession"] == "GCF_K"
    assert cp.choose_assembly(rows, "Escherichia coli", "CFT073")["accession"] == "GCF_C"
    assert cp.choose_assembly(rows, "Escherichia coli", "NCTC13441|EC958")["accession"] == "GCF_E"
    assert cp.choose_assembly(rows, "Escherichia coli", "UTI89") is None
