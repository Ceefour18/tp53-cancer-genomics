# TP53 Cancer Genomics Pipeline

![Python](https://img.shields.io/badge/Python-3.13-blue)
![Biopython](https://img.shields.io/badge/Biopython-1.87-green)
![Status](https://img.shields.io/badge/Status-Complete-brightgreen)

---

## Overview

A complete bioinformatics pipeline for analysing the **TP53 tumour 
suppressor gene** and its cancer-associated mutations.

TP53 is mutated in over **50% of all human cancers** making it the 
most frequently mutated gene in cancer. This pipeline downloads the 
reference sequence, processes real clinical variant data from ClinVar,
analyses mutation impacts at the protein level, and annotates mutations
to functional domains of the p53 protein.

---

## Biological Background

The TP53 gene encodes the **p53 protein** — known as the 
*"guardian of the genome"*. p53 monitors DNA damage and decides 
whether a cell should:

- Repair damaged DNA
- Stop dividing temporarily
- Undergo programmed cell death (apoptosis)

When TP53 is mutated the p53 protein loses its ability to bind 
damaged DNA and cancer cells divide uncontrolled.

---

## Pipeline Overview

```
Raw Data → Quality Control → Variant Processing → Mutation Analysis
    → Protein Translation → BLAST Analysis → Functional Annotation
```

---

## Project Structure

```
TP53/
│
├── data/
│   ├── raw/
│   │   ├── tp53_reference.fasta        # Downloaded from NCBI
│   │   ├── clinvar_tp53_variants.txt   # Downloaded from ClinVar
│   │   └── blast_results.xml          # BLAST search results
│   │
│   └── processed/
│       └── cleaned_variants.csv        # Cleaned ClinVar data
│
├── results/
│   ├── figures/                        # All generated plots
│   │   ├── nucleotide_frequency.png
│   │   ├── nucleotide_changes.png
│   │   ├── transition_transversion.png
│   │   ├── mutation_hotspots.png
│   │   ├── aa_changes_per_mutation.png
│   │   ├── protein_length_comparison.png
│   │   ├── blast_identity.png
│   │   ├── blast_evalue.png
│   │   ├── mutation_severity_scores.png
│   │   ├── mutations_on_domain_map.png
│   │   └── domain_distribution.png
│   │
│   └── tables/                         # All generated tables
│       ├── mutation_analysis.csv
│       ├── mutation_summary.csv
│       ├── protein_mutation_analysis.csv
│       ├── blast_summary.csv
│       └── domain_impact_table.csv
│
├── scripts/
│   ├── 01_fetch_tp53_sequence.py       # Fetch reference sequence
│   ├── 02_sequence_qc.py               # Quality control
│   ├── 03_variant_processing.py        # Process ClinVar variants
│   ├── 04_mutation_analysis.py         # Analyse mutations
│   ├── 05_translation_protein.py       # Protein translation
│   ├── 06_blast_analysis.py            # BLAST sequence search
│   └── 07_functional_annotation.py     # Domain annotation
│
├── logs/                               # Pipeline run logs
├── tp53_env/                           # Virtual environment
├── requirements.txt                    # Python dependencies
├── run_pipeline.sh                     # Workflow automation
└── README.md                           # This file
```

---

## Requirements

- Python 3.13
- Internet connection (for NCBI data retrieval and BLAST)
- ClinVar data file (see Data Setup below)

### Python packages

```
biopython
pandas
numpy
matplotlib
seaborn
jupyter
```

---

## Installation

**1. Clone the repository:**
```bash
git clone https://github.com/yourusername/tp53-cancer-genomics.git
cd tp53-cancer-genomics
```

**2. Create and activate virtual environment:**
```bash
python3 -m venv tp53_env
source tp53_env/bin/activate
```

**3. Install dependencies:**
```bash
pip install -r requirements.txt
```

---

## Data Setup

### TP53 Reference Sequence
Downloaded automatically by Script 01 from NCBI.
Accession: **NM_000546.6**

### ClinVar Variant Data
Download manually from ClinVar:

1. Go to https://www.ncbi.nlm.nih.gov/clinvar
2. Search using these settings:

```
Gene             : TP53
Genomic Location : 17:7661779-7687538
Assembly         : GRCh38
```

3. Click **Download** → select **TXT format**
4. Save as:
```
data/raw/clinvar_tp53_variants.txt
```

---

## Running the Pipeline

### Option 1 — Full automated pipeline
```bash
bash run_pipeline.sh
```

The automation script will:
- Activate the virtual environment
- Check all required packages
- Create all necessary directories
- Run all 7 scripts in order
- Ask before running BLAST (takes 15-30 minutes)
- Save a timestamped log file

### Option 2 — Run scripts individually
```bash
# Activate environment first
source tp53_env/bin/activate

# Run each script
python scripts/01_fetch_tp53_sequence.py
python scripts/02_sequence_qc.py
python scripts/03_variant_processing.py
python scripts/04_mutation_analysis.py
python scripts/05_translation_protein.py
python scripts/06_blast_analysis.py
python scripts/07_functional_annotation.py
```

---

## Pipeline Scripts

### Script 01 — Fetch TP53 Sequence
Downloads the human TP53 mRNA reference sequence (NM_000546.6)
from NCBI using the Entrez API and saves it as a FASTA file.

**Output:** `data/raw/tp53_reference.fasta`

---

### Script 02 — Sequence Quality Control
Validates the downloaded sequence by checking length, nucleotide
composition and GC content. Generates a nucleotide frequency plot.

**Output:** `results/figures/nucleotide_frequency.png`

---

### Script 03 — Variant Processing
Loads and cleans 2,319 TP53 cancer variants from ClinVar.
Analyses variant types, molecular consequences, germline
classifications and oncogenicity.

```
Total variants     : 2,319
Variant types      : 7
Unique conditions  : 420
Pathogenic         : 335
Oncogenic          : 107
```

**Output:** `data/processed/cleaned_variants.csv`

---

### Script 04 — Mutation Analysis
Parses nucleotide changes from variant names, classifies each
mutation as transition or transversion and identifies hotspot
positions.

**Output:**
- `results/figures/nucleotide_changes.png`
- `results/figures/transition_transversion.png`
- `results/figures/mutation_hotspots.png`

---

### Script 05 — Protein Translation
Translates the TP53 mRNA to the p53 protein (393 amino acids)
and models the impact of 5 real cancer hotspot mutations.

```
R175H → Arginine  → Histidine   (structural collapse)
R248W → Arginine  → Tryptophan  (DNA contact loss)
R273H → Arginine  → Histidine   (backbone grip loss)
G245S → Glycine   → Serine      (binding loop collapse)
Y220C → Tyrosine  → Cysteine    (structural destabilisation)
```

**Output:**
- `results/tables/protein_mutation_analysis.csv`
- `results/figures/aa_changes_per_mutation.png`
- `results/figures/protein_length_comparison.png`

---

### Script 06 — BLAST Analysis
Submits the full TP53 sequence (2,512 bp) to NCBI BLAST and
analyses sequence similarity across the database.

```
Total hits       : 20
Identical        : 18
Average identity : 99.46%
Best E-value     : 0.0
```

**Output:**
- `results/tables/blast_summary.csv`
- `results/figures/blast_identity.png`
- `results/figures/blast_evalue.png`

---

### Script 07 — Functional Annotation
Maps mutations to TP53 protein domains and scores biological
severity. All 5 mutations fall in the DNA-Binding Domain
with severity scores of 8/10.

```
Domain                : DNA-Binding Domain
Average severity score: 7.4 / 10
```

**Output:**
- `results/tables/domain_impact_table.csv`
- `results/figures/mutation_severity_scores.png`
- `results/figures/mutations_on_domain_map.png`
- `results/figures/domain_distribution.png`

---

## Key Findings

```
1. TP53 mRNA is 2,512 bp encoding a 393 amino acid protein

2. Of 2,319 ClinVar variants:
   - 1,849 are single nucleotide variants
   - 335 are classified as Pathogenic
   - 107 are classified as Oncogenic

3. All 5 modelled hotspot mutations fall in the
   DNA-Binding Domain (aa 102-292)

4. All working mutations scored 8/10 severity —
   confirmed high cancer relevance

5. BLAST confirmed 100% identity to official
   NM_000546.6 reference — pipeline data is valid
```

---

## TP53 Functional Domains

| Domain | Position | Role |
|--------|----------|------|
| Transactivation (TAD) | aa 1-67 | Activates target genes |
| Proline-Rich (PRD) | aa 68-98 | Regulates apoptosis |
| DNA-Binding (DBD) | aa 102-292 | Binds damaged DNA |
| Tetramerization (TET) | aa 323-356 | Forms p53 tetramer |
| Regulatory (REG) | aa 364-393 | Controls stability |

---

## Author

**Akinsola Clement**
TP53 Cancer Genomics Pipeline
Bioinformatics Project

---

## Acknowledgements

- **NCBI** — Reference sequence and BLAST service
- **ClinVar** — Clinical variant database
- **Biopython** — Biological sequence analysis tools
- **IARC TP53 Database** — Mutation reference data

---

## License

This project is open source and available for educational
and research purposes.