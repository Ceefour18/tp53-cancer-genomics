"""

Purpose
-------
Generate a comprehensive final report summarising
all results from the TP53 Cancer Genomics Pipeline.

Analyses
--------
1. Load all results from previous scripts
2. Summarise sequence analysis
3. Summarise variant statistics
4. Summarise mutation impacts
5. Summarise BLAST results
6. Summarise functional annotation
7. Generate final summary plots
8. Save complete report

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

# ── Imports ───────────────────────────────────────────────────────────────────
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from pathlib import Path
from Bio import SeqIO
from datetime import datetime
# gridspec  = allows complex multi-panel figure layouts
# datetime  = adds timestamp to the report


# ── File paths ────────────────────────────────────────────────────────────────
# Input files — outputs from all previous scripts
FASTA_FILE      = Path("data/raw/tp53_reference.fasta")
VARIANTS_FILE   = Path("data/processed/cleaned_variants.csv")
MUTATIONS_FILE  = Path("results/tables/mutation_analysis.csv")
PROTEIN_FILE    = Path("results/tables/protein_mutation_analysis.csv")
BLAST_FILE      = Path("results/tables/blast_summary.csv")
DOMAIN_FILE     = Path("results/tables/domain_impact_table.csv")

# Output paths
REPORT_DIR  = Path("results/reports")
FIGURE_DIR  = Path("results/figures")
REPORT_DIR.mkdir(parents=True, exist_ok=True)
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

REPORT_FILE = REPORT_DIR / "tp53_final_report.txt"


# ── Report writer helper ──────────────────────────────────────────────────────
report_lines = []

def write(line=""):
    """Write a line to both terminal and report file."""
    print(line)
    report_lines.append(line)
# Every print statement also gets saved to the report file


# ── Report header ─────────────────────────────────────────────────────────────
write("=" * 60)
write("  TP53 CANCER GENOMICS PIPELINE")
write("  FINAL REPORT")
write(f"  Generated : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
write("=" * 60)
write()
write("Author  : Akinsola Clement")
write("Project : TP53 Cancer Genomics Pipeline")
write("=" * 60)


# ── Section 1 — Sequence Summary ─────────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 1 — REFERENCE SEQUENCE SUMMARY")
write("=" * 60)

record   = SeqIO.read(FASTA_FILE, "fasta")
sequence = record.seq

cds_start      = sequence.find("ATG")
cds_sequence   = sequence[cds_start:]
normal_protein = cds_sequence.translate(to_stop=True)

g_count    = str(sequence).count("G")
c_count    = str(sequence).count("C")
gc_content = ((g_count + c_count) / len(sequence)) * 100

write()
write(f"  Gene               : TP53 (Tumour Protein p53)")
write(f"  Accession          : {record.id}")
write(f"  Chromosome         : 17 (GRCh38: 7,661,779–7,687,538)")
write(f"  mRNA length        : {len(sequence):,} bp")
write(f"  CDS start          : position {cds_start}")
write(f"  GC content         : {gc_content:.2f}%")
write(f"  Protein length     : {len(normal_protein)} amino acids")
write(f"  First 3 amino acids: {normal_protein[:3]}")
write()
write("  Biological role:")
write("  p53 is the guardian of the genome.")
write("  It detects DNA damage and activates repair,")
write("  cell cycle arrest or apoptosis.")
write("  Mutated in over 50% of all human cancers.")


# ── Section 2 — Variant Statistics ───────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 2 — CLINVAR VARIANT STATISTICS")
write("=" * 60)

variants_df = pd.read_csv(VARIANTS_FILE)

# Pathogenic counts
pathogenic     = (variants_df["Germline classification"] == "Pathogenic").sum()
likely_path    = (variants_df["Germline classification"] == "Likely pathogenic").sum()
vus            = (variants_df["Germline classification"] == "Uncertain significance").sum()
benign         = (variants_df["Germline classification"] == "Benign").sum()
likely_benign  = (variants_df["Germline classification"] == "Likely benign").sum()

# Oncogenicity counts
if "Oncogenicity classification" in variants_df.columns:
    oncogenic      = (variants_df["Oncogenicity classification"] == "Oncogenic").sum()
    likely_onco    = (variants_df["Oncogenicity classification"] == "Likely oncogenic").sum()
else:
    oncogenic = likely_onco = 0

write()
write(f"  Source             : NCBI ClinVar")
write(f"  Search criteria    : TP53 gene, GRCh38, cancer")
write(f"  Total variants     : {len(variants_df):,}")
write()
write("  Germline Classification:")
write(f"    Pathogenic               : {pathogenic:,}")
write(f"    Likely pathogenic        : {likely_path:,}")
write(f"    Uncertain significance   : {vus:,}")
write(f"    Likely benign            : {likely_benign:,}")
write(f"    Benign                   : {benign:,}")
write()
write("  Oncogenicity:")
write(f"    Oncogenic                : {oncogenic:,}")
write(f"    Likely oncogenic         : {likely_onco:,}")
write()
write("  Variant Types:")
for vtype, count in variants_df["Variant type"].value_counts().items():
    write(f"    {vtype:<35}: {count:,}")


# ── Section 3 — Mutation Analysis ────────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 3 — MUTATION ANALYSIS")
write("=" * 60)

mutations_df = pd.read_csv(MUTATIONS_FILE)

# Count transitions and transversions
transitions   = (mutations_df["mutation_class"] == "Transition").sum()
transversions = (mutations_df["mutation_class"] == "Transversion").sum()
unique_pos    = mutations_df["position"].nunique()

write()
write(f"  Total variants analysed  : {len(mutations_df):,}")
write(f"  Unique genomic positions : {unique_pos:,}")
write(f"  Transitions              : {transitions:,}")
write(f"  Transversions            : {transversions:,}")
write()
write("  Top 5 Nucleotide Changes:")
top_changes = mutations_df["nucleotide_change"].value_counts().head(5)
for change, count in top_changes.items():
    write(f"    {change} : {count:,}")
write()
write("  Top 5 Mutation Hotspot Positions (GRCh38):")
top_pos = mutations_df["position"].value_counts().head(5)
for pos, count in top_pos.items():
    write(f"    Position {pos} : {count:,} variants")


# ── Section 4 — Protein Translation ──────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 4 — PROTEIN TRANSLATION AND MUTATION IMPACT")
write("=" * 60)

protein_df = pd.read_csv(PROTEIN_FILE)

write()
write(f"  Normal protein length    : {len(normal_protein)} amino acids")
write(f"  Mutations modelled       : {len(protein_df)}")
write(f"  Mutations with AA change : {(protein_df['Number of AA Changes'] > 0).sum()}")
write(f"  Synonymous mutations     : {(protein_df['Number of AA Changes'] == 0).sum()}")
write()
write("  Hotspot Mutation Details:")
write()

for _, row in protein_df.iterrows():
    if row["Number of AA Changes"] > 0:
        change = row["First AA Change"]
        if isinstance(change, str) and "AA Position" in change:
            write(f"  {row['Label']}")
            write(f"    DNA change  : {row['Original Base']} → {row['Mutated Base']}")
            write(f"    AA change   : {change}")
            write(f"    Impact      : {row['Impact']}")
            write()


# ── Section 5 — BLAST Analysis ────────────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 5 — BLAST SEQUENCE ANALYSIS")
write("=" * 60)

blast_df = pd.read_csv(BLAST_FILE)

write()
write(f"  Query sequence     : NM_000546.6 (full 2,512 bp)")
write(f"  Database searched  : NCBI nucleotide (nt)")
write(f"  Total hits         : {len(blast_df)}")
write(f"  Best identity      : {blast_df['Identity %'].max():.2f}%")
write(f"  Average identity   : {blast_df['Identity %'].mean():.2f}%")
write(f"  Lowest identity    : {blast_df['Identity %'].min():.2f}%")
write(f"  Best E-value       : {blast_df['E-value'].min()}")
write()
write("  Conservation Classification:")
if "Conservation" in blast_df.columns:
    for level, count in blast_df["Conservation"].value_counts().items():
        write(f"    {level:<25}: {count}")
write()
write("  Top 3 BLAST Hits:")
for i, row in blast_df.head(3).iterrows():
    write(f"    {i+1}. {row['Title'][:60]}")
    write(f"       Identity: {row['Identity %']}%  "
          f"Coverage: {row['Coverage %']}%  "
          f"E-value: {row['E-value']}")


# ── Section 6 — Functional Annotation ────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 6 — FUNCTIONAL DOMAIN ANNOTATION")
write("=" * 60)

domain_df = pd.read_csv(DOMAIN_FILE)

write()
write(f"  Mutations annotated      : {len(domain_df)}")
write(f"  Domains affected         : {domain_df['Domain'].nunique()}")
write(f"  Average severity score   : "
      f"{domain_df['Severity Score'].mean():.1f} / 10")
write()
write("  Mutation Domain Mapping:")
write()

for _, row in domain_df.iterrows():
    write(f"  {row['Label']}")
    write(f"    Protein position : {row['Protein Position']}")
    write(f"    Domain           : {row['Domain']} ({row['Domain Short']})")
    write(f"    Impact           : {row['Impact']}")
    write(f"    Severity score   : {row['Severity Score']} / 10")
    write()

write("  Domain Distribution:")
for domain, count in domain_df["Domain"].value_counts().items():
    write(f"    {domain:<30}: {count}")


# ── Section 7 — Key Findings ──────────────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 7 — KEY FINDINGS")
write("=" * 60)
write()
write("  1. SEQUENCE INTEGRITY")
write("     TP53 mRNA (NM_000546.6) is 2,512 bp long encoding")
write("     a 393 amino acid protein. BLAST confirmed 100%")
write("     identity to the official NCBI reference sequence.")
write()
write("  2. VARIANT LANDSCAPE")
write(f"     {len(variants_df):,} TP53 variants identified in ClinVar.")
write(f"     {pathogenic + likely_path:,} are pathogenic or likely pathogenic.")
write(f"     80% are single nucleotide variants.")
write(f"     Variants linked to {variants_df['Condition(s)'].nunique():,} unique conditions.")
write()
write("  3. MUTATION PATTERNS")
write(f"     {unique_pos:,} unique mutated positions identified.")
write("     Transitions are more common than transversions.")
write("     Hotspot positions are repeatedly mutated across")
write("     many different cancer patients.")
write()
write("  4. PROTEIN IMPACT")
write("     All 5 modelled hotspot mutations are Missense.")
write("     All fall in the DNA-Binding Domain (aa 102-292).")
write("     All scored 8/10 severity — high cancer relevance.")
write("     Each disables p53 DNA-binding by a different mechanism:")
write("       R175H — collapses entire p53 3D structure")
write("       R248W — blocks direct DNA contact")
write("       R273H — breaks DNA backbone grip")
write("       G245S — collapses DNA-binding loop")
write("       Y220C — destabilises protein structure")
write()
write("  5. CONSERVATION")
write("     18 of 20 BLAST hits show 100% sequence identity.")
write("     All hits are human TP53 transcript variants.")
write("     Average identity across all hits: 99.46%.")


# ── Section 8 — Biological Conclusion ────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 8 — BIOLOGICAL CONCLUSION")
write("=" * 60)
write()
write("  This pipeline demonstrates at the molecular level")
write("  why TP53 mutations cause cancer:")
write()
write("  1. TP53 encodes p53 — 393 amino acids")
write("  2. p53 grips damaged DNA via the DNA-Binding Domain")
write("  3. Single nucleotide changes at critical positions")
write("     (R175, R248, R273, G245, Y220) destroy this grip")
write("  4. Without grip — repair genes are never activated")
write("  5. Damaged cells keep dividing uncontrolled")
write("  6. Mutant p53 silences the healthy copy")
write("     (Dominant Negative Effect)")
write("  7. The cell loses all quality control")
write("  8. Cancer develops")
write()
write("  The DNA-Binding Domain is the primary target of")
write("  cancer mutations in TP53 because disabling it")
write("  completely removes the cell's protection against")
write("  uncontrolled division.")


# ── Section 9 — Pipeline Summary ─────────────────────────────────────────────
write()
write("=" * 60)
write("SECTION 9 — PIPELINE SUMMARY")
write("=" * 60)
write()
write("  Script 01  Fetch TP53 sequence        ✓ Complete")
write("  Script 02  Sequence quality control   ✓ Complete")
write("  Script 03  Variant processing         ✓ Complete")
write("  Script 04  Mutation analysis          ✓ Complete")
write("  Script 05  Protein translation        ✓ Complete")
write("  Script 06  BLAST analysis             ✓ Complete")
write("  Script 07  Functional annotation      ✓ Complete")
write("  Script 08  Final report               ✓ Complete")
write()
write("  Generated figures  :")
for fig in sorted(FIGURE_DIR.glob("*.png")):
    write(f"    ✓ {fig.name}")
write()
write("  Generated tables   :")
for tbl in sorted(Path("results/tables").glob("*.csv")):
    write(f"    ✓ {tbl.name}")


# ── Save report to file ───────────────────────────────────────────────────────
with open(REPORT_FILE, "w") as f:
    f.write("\n".join(report_lines))

write()
write("=" * 60)
write(f"  Report saved to: {REPORT_FILE}")
write("=" * 60)
write("  TP53 CANCER GENOMICS PIPELINE COMPLETE")
write("=" * 60)


# ── Final summary plot ────────────────────────────────────────────────────────
fig = plt.figure(figsize=(16, 12))
fig.suptitle(
    "TP53 Cancer Genomics Pipeline — Final Summary",
    fontsize=16, fontweight="bold", y=0.98
)

gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.35)


# Panel 1 — Germline classification
ax1 = fig.add_subplot(gs[0, 0])
germ_counts = variants_df["Germline classification"].value_counts().head(6)
colors_germ = [
    "#C44E52" if "Pathogenic" in x
    else "#55A868" if "Benign" in x
    else "#4C72B0"
    for x in germ_counts.index
]
ax1.barh(
    range(len(germ_counts)),
    germ_counts.values,
    color=colors_germ
)
ax1.set_yticks(range(len(germ_counts)))
ax1.set_yticklabels(
    [x[:20] for x in germ_counts.index],
    fontsize=7
)
ax1.set_title("Germline Classification", fontweight="bold")
ax1.set_xlabel("Count")
ax1.spines[["top", "right"]].set_visible(False)


# Panel 2 — Variant types
ax2 = fig.add_subplot(gs[0, 1])
vtype_counts = variants_df["Variant type"].value_counts()
ax2.pie(
    vtype_counts.values,
    labels=[x[:15] for x in vtype_counts.index],
    autopct="%1.1f%%",
    colors=["#4C72B0", "#DD8452", "#55A868",
            "#C44E52", "#8172B2", "#937860", "#DA8BC3"],
    textprops={"fontsize": 7}
)
ax2.set_title("Variant Types", fontweight="bold")


# Panel 3 — Mutation class
ax3 = fig.add_subplot(gs[0, 2])
if "mutation_class" in mutations_df.columns:
    mut_class = mutations_df["mutation_class"].value_counts()
    bars = ax3.bar(
        mut_class.index,
        mut_class.values,
        color=["#C44E52", "#4C72B0", "#55A868"][:len(mut_class)]
    )
    ax3.bar_label(bars, padding=3)
ax3.set_title("Transition vs Transversion", fontweight="bold")
ax3.set_xlabel("Mutation Class")
ax3.set_ylabel("Count")
ax3.spines[["top", "right"]].set_visible(False)


# Panel 4 — Severity scores
ax4 = fig.add_subplot(gs[1, 0])
colors_sev = [
    "#C44E52" if s >= 7
    else "#DD8452" if s >= 5
    else "#55A868"
    for s in domain_df["Severity Score"]
]
bars = ax4.bar(
    domain_df["Label"],
    domain_df["Severity Score"],
    color=colors_sev
)
ax4.set_title("Mutation Severity Scores", fontweight="bold")
ax4.set_xlabel("Mutation")
ax4.set_ylabel("Severity (0-10)")
ax4.set_ylim(0, 11)
ax4.bar_label(bars, padding=3)
ax4.axhline(y=7, color="red", linestyle="--",
            linewidth=1, alpha=0.5)
ax4.spines[["top", "right"]].set_visible(False)


# Panel 5 — BLAST identity
ax5 = fig.add_subplot(gs[1, 1])
ax5.bar(
    range(len(blast_df)),
    blast_df["Identity %"],
    color="#4C72B0"
)
ax5.set_title("BLAST Identity %", fontweight="bold")
ax5.set_xlabel("Hit Rank")
ax5.set_ylabel("Identity %")
ax5.set_ylim(95, 101)
ax5.axhline(y=99, color="grey", linestyle="--",
            linewidth=1, label="99% threshold")
ax5.legend(fontsize=8)
ax5.spines[["top", "right"]].set_visible(False)


# Panel 6 — Domain distribution
ax6 = fig.add_subplot(gs[1, 2])
domain_counts = domain_df["Domain"].value_counts()
bars = ax6.bar(
    range(len(domain_counts)),
    domain_counts.values,
    color=["#C44E52" if d == "DNA-Binding Domain"
           else "#4C72B0"
           for d in domain_counts.index]
)
ax6.set_xticks(range(len(domain_counts)))
ax6.set_xticklabels(
    [x[:12] for x in domain_counts.index],
    fontsize=7, rotation=15, ha="right"
)
ax6.set_title("Mutations Per Domain", fontweight="bold")
ax6.set_ylabel("Count")
ax6.bar_label(bars, padding=3)
ax6.spines[["top", "right"]].set_visible(False)


# Save final summary plot
summary_plot_path = FIGURE_DIR / "pipeline_summary.png"
plt.savefig(summary_plot_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"\nSummary plot saved to: {summary_plot_path}")