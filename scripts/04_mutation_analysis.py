"""
Purpose
-------
Analyze TP53 mutations directly from ClinVar data
and identify potential biological impacts.

Analyses
--------
1. Extract real mutations from ClinVar data
2. Parse nucleotide changes from variant names
3. Classify mutation types
4. Identify transition vs transversion
5. Generate mutation frequency plots

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

# ── Imports ───────────────────────────────────────────────────────────────────
import re
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
# re       = regular expressions; extracts patterns from text like "G>C"
# pandas   = handles tabular data
# plt      = creates plots and charts
# Path     = manages file locations cleanly


# ── File paths ────────────────────────────────────────────────────────────────
INPUT_FILE = Path("data/processed/cleaned_variants.csv")
FIGURE_DIR = Path("results/figures")
TABLE_DIR  = Path("results/tables")

FIGURE_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)


# ── Load cleaned variants ─────────────────────────────────────────────────────
print("Loading processed TP53 variants...")
df = pd.read_csv(INPUT_FILE)
print(f"Dataset loaded — {df.shape[0]:,} rows × {df.shape[1]} columns")
print("-" * 50)

print("\nAvailable Columns:")
print(df.columns.tolist())
# Confirms the cleaned data from script 03 loaded correctly


# ── Parse nucleotide changes from variant names ───────────────────────────────
# Your ClinVar Name column looks like:
# "NC_000017.11:g.7667874G>C"
# We extract: position=7667874, ref=G, alt=C

def parse_variant(name):
    """
    Extract genomic position, reference base,
    and alternate base from HGVS variant name.

    Example:
        Input  → NC_000017.11:g.7667874G>C
        Output → position=7667874, ref=G, alt=C
    """
    match = re.search(r"g\.(\d+)([A-Z]+)>([A-Z]+)", str(name))
    if match:
        return {
            "position" : int(match.group(1)),  # genomic coordinate
            "ref_base" : match.group(2),        # original base
            "alt_base" : match.group(3),        # mutated base
        }
    return {"position": None, "ref_base": None, "alt_base": None}
# group(1) = position numbers
# group(2) = reference base (what the normal sequence has)
# group(3) = alternate base (what the mutated sequence has)


print("\nParsing variant names...")
parsed = df["Name"].apply(parse_variant)
# Applies the parse function to every row in the Name column

df["position"] = parsed.apply(lambda x: x["position"])
df["ref_base"]  = parsed.apply(lambda x: x["ref_base"])
df["alt_base"]  = parsed.apply(lambda x: x["alt_base"])

parsed_count = df["position"].notna().sum()
print(f"Successfully parsed: {parsed_count:,} / {len(df):,} variants")
print("-" * 50)


# ── Classify mutation type ────────────────────────────────────────────────────
def classify_mutation(ref, alt):
    """
    Classify the nucleotide change as:

    Transition   → purine to purine or pyrimidine to pyrimidine
                   A↔G or C↔T
                   More common, sometimes tolerated by the cell

    Transversion → purine to pyrimidine or vice versa
                   A/G↔C/T
                   Less common, usually more damaging
    """
    if pd.isna(ref) or pd.isna(alt):
        return "Unknown"

    transitions   = {("A","G"),("G","A"),("C","T"),("T","C")}
    transversions = {("A","C"),("C","A"),("A","T"),("T","A"),
                     ("G","C"),("C","G"),("G","T"),("T","G")}

    pair = (ref, alt)

    if pair in transitions:
        return "Transition"
    elif pair in transversions:
        return "Transversion"
    else:
        return "Other"

df["mutation_class"] = df.apply(
    lambda row: classify_mutation(row["ref_base"], row["alt_base"]),
    axis=1
)
# axis=1 tells pandas to apply the function row by row


# ── Nucleotide change labels ──────────────────────────────────────────────────
df["nucleotide_change"] = df["ref_base"] + ">" + df["alt_base"]
# Creates readable labels e.g. "G>C", "C>T"


# ── Print distributions ───────────────────────────────────────────────────────
print("\nTop 10 Nucleotide Changes:")
print(df["nucleotide_change"].value_counts().head(10))
# Shows which base changes are most common in your TP53 dataset

print("\nMutation Class Distribution:")
print(df["mutation_class"].value_counts())
# Transitions are usually more common than transversions

print("\nGermline Classification Distribution:")
print(df["Germline classification"].value_counts())
# Pathogenic, Likely pathogenic, Benign, VUS etc.

print("\nTop 10 Most Mutated Genomic Positions (Hotspots):")
print(df["position"].value_counts().head(10).to_string())
# Same position mutated in many patients = functionally important hotspot


# ── Save enriched dataset ─────────────────────────────────────────────────────
table_path = TABLE_DIR / "mutation_analysis.csv"
df.to_csv(table_path, index=False)
print(f"\nEnriched dataset saved to: {table_path}")
# Saves the full dataset with parsed columns added


# ── Plot 1: Top 10 nucleotide changes ────────────────────────────────────────
top_changes = df["nucleotide_change"].value_counts().head(10)

fig, ax = plt.subplots(figsize=(10, 5))
bars = ax.bar(
    top_changes.index,
    top_changes.values,
    color="#4C72B0"
)
ax.set_title("Top 10 TP53 Nucleotide Changes", fontsize=14, fontweight="bold")
ax.set_xlabel("Nucleotide Change", fontsize=12)
ax.set_ylabel("Count", fontsize=12)
ax.bar_label(bars, padding=3)
ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()

plot1_path = FIGURE_DIR / "nucleotide_changes.png"
plt.savefig(plot1_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Plot 1 saved to: {plot1_path}")


# ── Plot 2: Transition vs Transversion ───────────────────────────────────────
mut_class_counts = df["mutation_class"].value_counts()

fig, ax = plt.subplots(figsize=(7, 5))
bars = ax.bar(
    mut_class_counts.index,
    mut_class_counts.values,
    color=["#C44E52", "#55A868", "#4C72B0"][:len(mut_class_counts)]
)
ax.set_title("Transition vs Transversion", fontsize=14, fontweight="bold")
ax.set_xlabel("Mutation Class", fontsize=12)
ax.set_ylabel("Count", fontsize=12)
ax.bar_label(bars, padding=3)
ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()

plot2_path = FIGURE_DIR / "transition_transversion.png"
plt.savefig(plot2_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Plot 2 saved to: {plot2_path}")


# ── Plot 3: Mutation hotspot positions ───────────────────────────────────────
top_positions = df["position"].value_counts().head(20)

fig, ax = plt.subplots(figsize=(12, 5))
ax.bar(
    top_positions.index.astype(str),
    top_positions.values,
    color="#DD8452"
)
ax.set_title(
    "Top 20 TP53 Mutation Hotspot Positions",
    fontsize=14, fontweight="bold"
)
ax.set_xlabel("Genomic Position (GRCh38)", fontsize=12)
ax.set_ylabel("Mutation Count", fontsize=12)
ax.spines[["top", "right"]].set_visible(False)
plt.xticks(rotation=45, ha="right")
plt.tight_layout()

plot3_path = FIGURE_DIR / "mutation_hotspots.png"
plt.savefig(plot3_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Plot 3 saved to: {plot3_path}")


# ── Final summary ─────────────────────────────────────────────────────────────
print("\n" + "=" * 50)
print("MUTATION ANALYSIS SUMMARY")
print("=" * 50)
print(f"  Total variants analysed  : {len(df):,}")
print(f"  Successfully parsed      : {parsed_count:,}")
print(f"  Transitions              : {(df['mutation_class'] == 'Transition').sum():,}")
print(f"  Transversions            : {(df['mutation_class'] == 'Transversion').sum():,}")
print(f"  Unique positions         : {df['position'].nunique():,}")
print(f"  Most mutated position    : {df['position'].value_counts().idxmax()}")
print("=" * 50)
print("MUTATION ANALYSIS COMPLETE")