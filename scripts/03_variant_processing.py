"""
Purpose
-------
Load and process TP53 cancer-associated variants from ClinVar data.

Analyses
--------
1. Load TP53 variant dataset
2. Inspect dataset structure
3. Clean missing values
4. Standardize column names
5. Filter TP53-specific variants
6. Categorize mutation types
7. Clinical significance distribution
8. Genomic location overview
9. Save cleaned dataset

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

# ── Imports ───────────────────────────────────────────────────────────────────
import pandas as pd
from pathlib import Path
# pandas handles tabular data; Path manages file locations cleanly


# ── File paths ────────────────────────────────────────────────────────────────
INPUT_FILE  = Path("data/raw/clinvar_tp53_variants.txt")   # tab-separated .txt
OUTPUT_DIR  = Path("data/processed")
OUTPUT_FILE = OUTPUT_DIR / "cleaned_variants.csv"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)



# ── Load dataset ──────────────────────────────────────────────────────────────
print("Loading TP53 ClinVar dataset...")

df = pd.read_csv(INPUT_FILE, sep="\t")

print(f"Dataset loaded — {df.shape[0]:,} rows × {df.shape[1]} columns")
print("-" * 50)


# ── Inspect dataset ───────────────────────────────────────────────────────────
print("\nColumn Names:")
print(df.columns.tolist())
# Shows all available columns

print("\nFirst 3 Rows:")
print(df.head(3))
# Preview the first 3 rows to confirm data loaded correctly

print("\nMissing Values Per Column:")
missing = df.isnull().sum()
print(missing[missing > 0])
# prints columns that actually have missing values — cleaner output


# ── Clean missing values ──────────────────────────────────────────────────────
before = len(df)
df = df.dropna(how="all")
after  = len(df)
print(f"\nRemoved {before - after} fully empty rows.")
# how="all" only removes a row if EVERY cell in that row is empty


# ── Filter TP53 variants ──────────────────────────────────────────────────────
tp53_df = df[df["Gene(s)"].str.contains("TP53", na=False)].copy()
print(f"\nTP53 variants found: {tp53_df.shape[0]:,}")
# Keeps only rows where the Gene(s) column mentions TP53
# na=False safely skips empty cells instead of crashing
# .copy() prevents pandas warnings when modifying the filtered data


# ── Variant type distribution ─────────────────────────────────────────────────
print("\n" + "=" * 50)
print("VARIANT TYPE DISTRIBUTION")
print("=" * 50)
print(tp53_df["Variant type"].value_counts())
# Shows counts of each variant type e.g. single nucleotide variant, deletion etc.


# ── Molecular consequence ─────────────────────────────────────────────────────
print("\n" + "=" * 50)
print("MOLECULAR CONSEQUENCE")
print("=" * 50)
print(tp53_df["Molecular consequence"].value_counts())
# Shows the biological effect e.g. missense, nonsense, synonymous


# ── Germline classification ───────────────────────────────────────────────────
print("\n" + "=" * 50)
print("GERMLINE CLASSIFICATION")
print("=" * 50)
print(tp53_df["Germline classification"].value_counts())
# Germline = inherited mutations passed from parent to child
# Categories: Pathogenic, Likely pathogenic, Benign, Likely benign, VUS


# ── Oncogenicity classification ───────────────────────────────────────────────
print("\n" + "=" * 50)
print("ONCOGENICITY CLASSIFICATION")
print("=" * 50)
print(tp53_df["Oncogenicity classification"].value_counts())
# Oncogenicity = how likely the variant causes cancer
# Categories: Oncogenic, Likely oncogenic, Benign etc.


# ── Genomic location overview ─────────────────────────────────────────────────
print("\n" + "=" * 50)
print("GENOMIC LOCATION SAMPLE (GRCh38)")
print("=" * 50)
print(
    tp53_df[["Name", "GRCh38Chromosome", "GRCh38Location"]]
    .head(10)
    .to_string(index=False)
)
# Shows the exact chromosome 17 position of each variant


# ── Protein change overview ───────────────────────────────────────────────────
print("\n" + "=" * 50)
print("TOP 10 PROTEIN CHANGES")
print("=" * 50)
protein_changes = (
    tp53_df["Protein change"]
    .dropna()
    .value_counts()
    .head(10)
)
print(protein_changes)
# Shows the most frequently mutated amino acid positions



# ── Summary statistics ────────────────────────────────────────────────────────
print("\n" + "=" * 50)
print("DATASET SUMMARY")
print("=" * 50)
print(f"  Total TP53 variants      : {tp53_df.shape[0]:,}")
print(f"  Unique variant types     : {tp53_df['Variant type'].nunique()}")
print(f"  Unique conditions        : {tp53_df['Condition(s)'].nunique():,}")
print(f"  Variants with protein    ")
print(f"  change info              : {tp53_df['Protein change'].notna().sum():,}")
print(f"  Variants with dbSNP ID   : {tp53_df['dbSNP ID'].notna().sum():,}")
print("=" * 50)


# ── Save cleaned dataset ──────────────────────────────────────────────────────
tp53_df.to_csv(OUTPUT_FILE, index=False)
print(f"\nCleaned dataset saved to : {OUTPUT_FILE}")
print(f"Final shape              : {tp53_df.shape[0]:,} rows × {tp53_df.shape[1]} columns")
print("\n" + "=" * 50)
print("VARIANT PROCESSING COMPLETE")
print("=" * 50)
