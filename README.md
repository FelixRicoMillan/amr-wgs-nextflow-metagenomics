# AMR-WGS-NEXTFLOW-METAGENOMICS

**Oxford Nanopore shotgun metagenomics for bacterial identification, resistome characterization and antimicrobial resistance mutation screening in clinical samples.**

## Overview

A personal bioinformatics project for the analysis of Oxford Nanopore Technologies (ONT) shotgun metagenomic sequencing data obtained directly from clinical specimens, without requiring prior bacterial isolation for the computational analysis.

The pipeline integrates complementary taxonomic classification methods, genome coverage analysis, antimicrobial resistance (AMR) gene detection and screening for resistance-associated mutations. It is implemented in Nextflow DSL2 and organized into five cumulative analytical layers.

Methodological development and preliminary evaluation use sequencing data from two public BioProjects: [PRJEB83412](https://www.ebi.ac.uk/ena/browser/view/PRJEB83412) and [PRJNA751627](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA751627). The first includes urine metagenomic data; the second is annotated as human metagenome in the supplied run metadata. The pipeline is designed for clinical shotgun metagenomics, with an initial focus on urine samples and future extension to sputum and other clinical specimens.

**Status:** under development and methodological evaluation. Research use only; not clinically validated.

## Workflow

```mermaid
flowchart TD
    A[ONT FASTQ] --> B[1. Host depletion]
    B --> C[2. Taxonomic profiling]
    C --> D[3. Targeted genome mapping]
    D --> E[4. Resistome profiling]
    E --> F[5. Resistance-associated mutations]
    B -.-> G[HTML report]
    C -.-> G
    D -.-> G
    E -.-> G
    F -.-> G
```

The diagram represents the cumulative execution layers, not a strict dependency of every downstream analysis on every preceding output.

| Layer | Analysis | Main outputs |
| --- | --- | --- |
| 1 | Host depletion | Human read/base fractions and retained reads |
| 2 | Taxonomic profiling | Species profiles, ambiguous assignments and method comparison |
| 3 | Targeted genome mapping | Mean depth and genome coverage breadth |
| 4 | Resistome profiling | AMR gene evidence and potential host attribution |
| 5 | Resistance-associated mutations | Amino acid changes, read support and evaluability |

### 1. Host depletion

Human read filtering by minimap2 against a human reference genome (T2T-CHM13), with an optional additional Kraken2-based filtering step. Read and base counts are recorded before and after depletion. Host depletion does not guarantee complete removal of human DNA.

### 2. Taxonomic profiling

Three complementary approaches are available:

- **Kraken2:** k-mer-based taxonomic classification, with optional Bracken estimates. Bracken results are exploratory for long reads.
- **minimap2:** read alignment against a configurable reference genome panel, with explicit handling of ambiguous species assignments and genome coverage evidence.
- **BLASTn:** sequence similarity-based classification with alignment identity and coverage filters.

Additional analyses include optional RefProk review of unresolved reads and screening of *ipaH* and invasion plasmid markers to investigate *Escherichia coli/Shigella* ambiguity. Absence of marker evidence is not definitive exclusion.

### 3. Targeted genome mapping

Reads are aligned against selected species references to estimate mean sequencing depth and coverage breadth at 1x, 5x, 10x and 20x. The initial mapping criteria include MAPQ >= 20, aligned read fraction >= 70% and identity >= 90%. The initial comparability criterion is at least 50% genome breadth at 10x depth. These configurable criteria are exploratory, not validated clinical thresholds. Strain comparison itself is outside the current implementation.

### 4. Resistome profiling

Long reads are aligned with minimap2 against nucleotide sequences from the AMRFinderPlus database (`AMR_CDS.fa`), with annotations from `fam.tsv`. This is a custom read-based analysis using AMRFinderPlus reference data, not execution of the AMRFinderPlus prediction program.

Features include:

- Detection of candidate acquired resistance determinants and separate annotation of intrinsic resistance, virulence and stress-associated genes.
- Handling of overlapping hits and ambiguous alleles.
- Read support, alignment identity and estimated gene depth.
- Potential taxonomic attribution using sequences flanking AMR loci on the same long read, where supported by the reference panel and sample composition.

Script defaults include 85% alignment identity, 200 aligned bases, two supporting observations for detection (one is reported as a trace), and a minimum flank length of 500 bases. Partial gene matches do not establish gene integrity or function. Flank attribution is putative, particularly for mobile genetic elements.

### 5. Resistance-associated mutations

Species-specific screening of known amino acid substitutions using read alignments and codon-level evidence. The current reference set covers *E. coli*, *Klebsiella pneumoniae* and *Enterococcus faecalis*.

The script defaults require five reads at a position for evaluation, at least three reads supporting the alternative amino acid, an alternative fraction of at least 0.4, and more alternative than reference observations. Ambiguous interspecies alignments are excluded. Results distinguish detected, not detected and not evaluable positions. This is exploratory mutation screening, not definitive genotyping.

## Requirements

- Linux, Nextflow DSL2 and a compatible Java runtime.
- Python 3.11, PyYAML, minimap2 and pytest (provided in `environment.yml`).
- Kraken2, Bracken and BLAST+ for the corresponding profiling options (install separately; the current environment file does not include them).
- Reference databases appropriate to the selected layers.

```bash
conda env create -f environment.yml
conda activate microbioma-wgs
```

Install Nextflow and the additional tools separately and verify that the required executables are available on `PATH`.

## Reference databases

Database paths are configured in `config/databases.yaml`. Large databases and sequencing data are not intended for version control.

| Reference | Expected location or configuration |
| --- | --- |
| Human reference | `db/human/` |
| Kraken2 / Bracken | `db/kraken2/` |
| Genome panel | `db/panel/panel.fa`, optional `panel.mmi` |
| BLAST databases | `db/blast/` |
| Molecular markers | `db/marcadores/marcadores.fa` |
| AMRFinderPlus reference data | `db/amr/AMR_CDS.fa`, `db/amr/fam.tsv` |
| Mutation reference set | `db/mutaciones/genes.fa`, `db/mutaciones/mutaciones.tsv` |

Helper scripts in `anexos/` support reference preparation. For example:

```bash
python anexos/construir_panel.py
python anexos/construir_marcadores.py
python anexos/construir_blast_db.py
python anexos/construir_mutaciones.py --panel db/panel/panel.fa --amr db/amr --out db/mutaciones
```

The last command requires the panel and AMRFinderPlus reference data to be available first. Database acquisition, exact versions and reproducible setup instructions are still being documented.

## Usage

### Interactive menu

```bash
export MICROBIOMA_DATOS="$HOME/amr-metagenomics-data"
python menu_microbioma.py
```

The menu supports project creation, sample addition, method selection, cumulative layer execution, Nextflow resume and HTML report generation. Internal menu labels and report text are currently in Spanish.

### Command line

Prepare a tab-separated samplesheet with the columns `sample`, `fastq` and `sample_type`. Supported sample types include `orina`, `esputo`, `blanco`, `control_positivo` and `otro`.

```tsv
sample	fastq	sample_type
urine_01	/absolute/path/urine_01.fastq.gz	orina
```

After configuring the human reference, run the first layer:

```bash
nextflow run main.nf --samplesheet samples.tsv --outdir results --hasta 1
```

Layers are cumulative (`--hasta N`). Taxonomic method options are `kraken`, `minimap2`, `ambos` and `tres`. Later layers require additional configured references; layer 3 uses a `targets.tsv` file with `especie` and `referencia` columns. The interactive menu is recommended for configuring these analyses in the current development version.

### HTML reports

Generate a standalone report from existing results without rerunning the analyses:

```bash
python nextflow_scripts/nf_report.py --results results --out report.html --samplesheet samples.tsv
```

The report includes available analytical layers, taxonomic composition, method concordance, genome coverage, AMR evidence and mutation screening. Optional reference culture and VITEK 2 susceptibility data can be included for the study dataset.

## Repository structure

```text
main.nf                 Nextflow entry point
nextflow.config         Workflow parameters and profiles
workflows/              Workflow orchestration
modules/local/          Nextflow analytical modules
nextflow_scripts/       Python analysis and reporting scripts
bin/                    Configuration and profiling utilities
config/                 Database configuration and species panel
anexos/                 Reference preparation and evaluation utilities
tests/                  Automated tests
docs/                   Documentation
environment.yml         Base Conda environment
menu_microbioma.py      Interactive project management
```

## Public datasets and methodological evaluation

Two independent public BioProjects provide sequencing data for pipeline development and preliminary evaluation. The supplied SRA run tables contain the following metadata:

| BioProject | Available runs | Platform | Instrument | Assay type | Library source |
| --- | ---: | --- | --- | --- | --- |
| [PRJEB83412](https://www.ebi.ac.uk/ena/browser/view/PRJEB83412) | 62 | Oxford Nanopore | MinION | WGS | METAGENOMIC |
| [PRJNA751627](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA751627) | 76 | Oxford Nanopore | MinION | WGS | METAGENOMIC |
| **Total** | **138** | | | | |

All 138 run identifiers are distinct and the supplied metadata indicate public access. These counts describe available runs, not the number of FASTQ files processed, unique patients or successfully completed analyses. The exact processed subset and layers completed for each run remain to be documented. The second run table does not establish a specific specimen type.

### Dataset traceability

The proposed repository layout for the original run metadata is:

```text
datasets/
├── PRJEB83412/
│   └── PRJEB83412_SraRunTable.csv
└── PRJNA751627/
    └── PRJNA751627_SraRunTable.csv
```

These tables should be retained as provenance records, with a separate manifest of the runs actually analysed and their execution status. Raw FASTQ files and large reference databases should remain outside Git. Review metadata redistribution terms before publication.

### Evaluation framework

The evaluation framework includes taxonomic method concordance, comparison with published culture and metagenomic findings, exploration of read-count thresholds, and comparison of molecular resistance evidence with published phenotypic susceptibility results where available.

No quantitative performance claims are made here. Diagnostic sensitivity, specificity, detection limits and genotype–phenotype agreement require further systematic evaluation.

## Tests

```bash
python -m pytest tests/ -q
```

Automated tests cover individual analytical components. Unit tests are not a substitute for end-to-end workflow verification or clinical validation.

## Limitations

- Taxonomic resolution depends on reference database composition, sequencing depth and sequence similarity between organisms.
- Read fractions are not direct estimates of viable bacterial load or evidence of infection.
- Low-abundance findings may reflect contamination, barcode cross-talk or classification ambiguity.
- AMR gene detection and resistance-associated substitutions do not establish phenotypic resistance; non-detection does not establish susceptibility.
- Gene classification, taxonomic attribution and mutation thresholds require further calibration.
- The current implementation does not perform metagenome assembly or strain-level clonality analysis.

## Author

Félix Rico Millán — Biologist, MSc in Bioinformatics and Biostatistics.

Personal bioinformatics project, independent of the isolate-focused `clonal-wgs-nextflow` workflow.

## License

License selection pending.
