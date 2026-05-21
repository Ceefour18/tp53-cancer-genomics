"""
Purpose
-------
Run BLAST analysis on full TP53 sequence to identify
sequence similarity and conservation across species.

Analyses
--------
1. Load TP53 FASTA sequence
2. Submit full sequence BLAST search to NCBI
3. Parse BLAST results
4. Extract identity, coverage and E-value
5. Save BLAST summary
6. Visualise identity scores

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

# ── Imports ───────────────────────────────────────────────────────────────────
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
# NCBIWWW  = submits BLAST search to NCBI servers over the internet
# NCBIXML  = parses the XML results NCBI sends back
# numpy    = used for log scale transformation on E-values


# ── File paths ────────────────────────────────────────────────────────────────
INPUT_FILE = Path("data/raw/tp53_reference.fasta")
TABLE_DIR  = Path("results/tables")
FIGURE_DIR = Path("results/figures")
XML_OUTPUT = Path("data/raw/blast_results.xml")

TABLE_DIR.mkdir(parents=True, exist_ok=True)
FIGURE_DIR.mkdir(parents=True, exist_ok=True)


# ── Load TP53 sequence ────────────────────────────────────────────────────────
print("Loading TP53 sequence...")
record   = SeqIO.read(INPUT_FILE, "fasta")
sequence = record.seq

print(f"Sequence ID     : {record.id}")
print(f"Sequence length : {len(sequence):,} bp")
print("-" * 50)


# ── Run BLAST search ──────────────────────────────────────────────────────────
# IMPORTANT: Full sequence BLAST can take 15–30 minutes
# depending on NCBI server load
# Do NOT close the terminal while it is running

print("\nSubmitting FULL SEQUENCE BLAST search to NCBI...")
print("=" * 50)
print("WARNING: This may take 15–30 minutes")
print("Do NOT close the terminal")
print("Do NOT interrupt the script")
print("=" * 50)

# Full sequence — no truncation
query_sequence = sequence                              # full 2,512 bp
print(f"\nQuery length : {len(query_sequence):,} bp (full sequence)")

result_handle = NCBIWWW.qblast(
    program      = "blastn",    # DNA vs DNA comparison
    database     = "nt",        # NCBI nucleotide database
    sequence     = query_sequence,
    hitlist_size = 20,          # return top 20 hits
    expect       = 0.001,       # only return hits with E-value < 0.001
)
# blastn  = compares your DNA against all known DNA sequences in NCBI
# nt      = the full NCBI nucleotide database (billions of sequences)
# E-value = probability the match is random
#           lower E-value = more significant match
#           E-value < 0.001 = very unlikely to be a random match

print("\nBLAST search completed successfully.")


# ── Save XML results ──────────────────────────────────────────────────────────
print("\nSaving raw BLAST results...")
with open(XML_OUTPUT, "w") as out_handle:
    out_handle.write(result_handle.read())
result_handle.close()
print(f"Raw BLAST XML saved to: {XML_OUTPUT}")
# Saving the XML means you can re-parse results
# without re-running the BLAST search next time


# ── Parse BLAST results ───────────────────────────────────────────────────────
print("\nParsing BLAST results...")
with open(XML_OUTPUT) as result_handle:
    blast_record = NCBIXML.read(result_handle)

total_hits = len(blast_record.alignments)
print(f"Total alignments found : {total_hits}")
print("-" * 50)


# ── Extract alignments ────────────────────────────────────────────────────────
results = []

for alignment in blast_record.alignments[:20]:       # top 20 hits
    for hsp in alignment.hsps[:1]:                   # best HSP per alignment
        # HSP = High Scoring Pair
        # the best matching region between your query and database sequence

        identity_percent = (hsp.identities / hsp.align_length) * 100
        # Identity % = percentage of bases that match exactly
        # 100% = perfect match
        # 90%  = 9 out of every 10 bases are identical

        coverage_percent = (hsp.align_length / len(query_sequence)) * 100
        # Coverage % = how much of your query sequence is covered by the match

        # Truncate long NCBI titles for cleaner display
        title = (
            alignment.title[:80]
            if len(alignment.title) > 80
            else alignment.title
        )

        results.append({
            "Title"            : title,
            "Alignment Length" : hsp.align_length,
            "Identity %"       : round(identity_percent, 2),
            "Coverage %"       : round(coverage_percent, 2),
            "E-value"          : hsp.expect,
            "Bit Score"        : hsp.bits,
            "Gaps"             : hsp.gaps,
        })
# Bit Score = overall quality score of the alignment
# higher bit score = better match
# Gaps = number of insertions or deletions in the alignment


# ── Results table ─────────────────────────────────────────────────────────────
results_df = pd.DataFrame(results)

# Sort by identity percentage — best matches first
results_df = results_df.sort_values(
    "Identity %", ascending=False
).reset_index(drop=True)

print("\nTop 10 BLAST Hits:")
print(results_df[[
    "Title", "Identity %", "Coverage %", "E-value", "Bit Score"
]].head(10).to_string(index=False))


# ── Save results table ────────────────────────────────────────────────────────
table_path = TABLE_DIR / "blast_summary.csv"
results_df.to_csv(table_path, index=False)
print(f"\nBLAST summary saved to: {table_path}")


# ── Classify conservation level ───────────────────────────────────────────────
def classify_conservation(identity):
    """
    Classify sequence conservation based on identity percentage.

    >= 99% = Identical
    >= 90% = Highly conserved
    >= 70% = Moderately conserved
    >= 50% = Weakly conserved
    <  50% = Low conservation
    """
    if identity >= 99:
        return "Identical"
    elif identity >= 90:
        return "Highly conserved"
    elif identity >= 70:
        return "Moderately conserved"
    elif identity >= 50:
        return "Weakly conserved"
    else:
        return "Low conservation"

results_df["Conservation"] = results_df["Identity %"].apply(
    classify_conservation
)
# Classification applied AFTER seeing real data — no assumptions

print("\nConservation Classification:")
print(results_df["Conservation"].value_counts().to_string())


# ── Plot 1: Identity percentage per hit ───────────────────────────────────────
fig, ax = plt.subplots(figsize=(12, 5))
colors = [
    "#C44E52" if x >= 99
    else "#4C72B0" if x >= 90
    else "#55A868" if x >= 70
    else "#DD8452"
    for x in results_df["Identity %"]
]
bars = ax.bar(
    range(len(results_df)),
    results_df["Identity %"],
    color=colors
)
ax.set_title("BLAST Identity Percentage — TP53 Full Sequence",
             fontsize=14, fontweight="bold")
ax.set_xlabel("BLAST Hit Rank", fontsize=12)
ax.set_ylabel("Identity %", fontsize=12)
ax.set_ylim(0, 110)
ax.bar_label(bars, fmt="%.1f%%", padding=2, fontsize=7)
ax.spines[["top", "right"]].set_visible(False)
ax.axhline(y=90, color="grey", linestyle="--",
           linewidth=1, label="90% threshold")
ax.legend()
plt.tight_layout()

plot1_path = FIGURE_DIR / "blast_identity.png"
plt.savefig(plot1_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"\nPlot 1 saved to: {plot1_path}")


# ── Plot 2: E-value distribution ──────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(12, 5))

# Replace exact zeros with very small number for log scale
evalues = results_df["E-value"].replace(0, 1e-200)

ax.bar(
    range(len(results_df)),
    [-np.log10(e) for e in evalues],
    color="#4C72B0"
)
ax.set_title("BLAST E-value Distribution (−log10 scale)",
             fontsize=14, fontweight="bold")
ax.set_xlabel("BLAST Hit Rank", fontsize=12)
ax.set_ylabel("−log10(E-value)  [higher = more significant]", fontsize=12)
ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()
# Log scale used because E-values span enormous ranges
# Higher bar = smaller E-value = more significant match

plot2_path = FIGURE_DIR / "blast_evalue.png"
plt.savefig(plot2_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Plot 2 saved to: {plot2_path}")


# ── Results summary — no assumed interpretation ───────────────────────────────
print("\n" + "=" * 50)
print("BLAST RESULTS SUMMARY")
print("=" * 50)

top_hit = results_df.iloc[0]
print(f"\nTop sequence match  : {top_hit['Title']}")
print(f"Identity            : {top_hit['Identity %']}%")
print(f"Coverage            : {top_hit['Coverage %']}%")
print(f"E-value             : {top_hit['E-value']}")
print(f"Bit score           : {top_hit['Bit Score']}")
print(f"Conservation level  : {top_hit['Conservation']}")

print(f"\nFull conservation breakdown:")
print(results_df["Conservation"].value_counts().to_string())

print(f"\nIdentity % range:")
print(f"  Highest : {results_df['Identity %'].max()}%")
print(f"  Lowest  : {results_df['Identity %'].min()}%")
print(f"  Average : {results_df['Identity %'].mean():.2f}%")


# ── Final summary ─────────────────────────────────────────────────────────────
print("\n" + "=" * 50)
print("BLAST ANALYSIS SUMMARY")
print("=" * 50)
print(f"  Query length       : {len(query_sequence):,} bp (full sequence)")
print(f"  Total hits found   : {total_hits}")
print(f"  Best E-value       : {results_df['E-value'].min()}")
print(f"  Best identity      : {results_df['Identity %'].max()}%")
print(f"  Average identity   : {results_df['Identity %'].mean():.2f}%")
print("=" * 50)
print("BLAST ANALYSIS COMPLETE")