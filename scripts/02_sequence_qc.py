"""
Purpose
-------
Perform quality control analysis on the TP53 reference sequence.

Analyses
--------
1. Sequence length
2. Valid nucleotide check
3. GC content calculation
4. Nucleotide frequency count
5. Visualization

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

# ── Imports ───────────────────────────────────────────────────────────────────
from Bio import SeqIO
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt


# ── File paths ────────────────────────────────────────────────────────────────
INPUT_FILE = Path("data/raw/tp53_reference.fasta")
OUTPUT_DIR = Path("results/figures")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ── Load FASTA sequence ───────────────────────────────────────────────────────
record   = SeqIO.read(INPUT_FILE, "fasta")
sequence = str(record.seq).upper()

print("TP53 sequence loaded successfully.")
print("-" * 50)
print(f"Sequence ID    : {record.id}")
print(f"Sequence length: {len(sequence):,} bp")


# ── Validate nucleotides ──────────────────────────────────────────────────────
VALID_BASES  = {"A", "T", "G", "C"}
invalid_bases = set(sequence) - VALID_BASES

if invalid_bases:
    print(f"\n⚠ WARNING: Invalid nucleotides detected: {invalid_bases}")
else:
    print("\n✓ Validation passed — only valid DNA nucleotides detected.")


# ── GC content ────────────────────────────────────────────────────────────────
g_count    = sequence.count("G")
c_count    = sequence.count("C")
gc_content = ((g_count + c_count) / len(sequence)) * 100

print(f"\nGC Content: {gc_content:.2f}%")


# ── Nucleotide frequencies ────────────────────────────────────────────────────
nucleotide_counts = Counter(sequence)

print("\nNucleotide Frequencies:")
for base in sorted(VALID_BASES):
    print(f"  {base}: {nucleotide_counts[base]:,}")


# ── Visualization ─────────────────────────────────────────────────────────────
bases  = sorted(VALID_BASES)
counts = [nucleotide_counts[b] for b in bases]

fig, ax = plt.subplots(figsize=(8, 5))
bars = ax.bar(bases, counts, color=["#4C72B0", "#DD8452", "#55A868", "#C44E52"])

ax.set_title("TP53 Nucleotide Frequency", fontsize=14, fontweight="bold")
ax.set_xlabel("Nucleotide", fontsize=12)
ax.set_ylabel("Count", fontsize=12)
ax.bar_label(bars, fmt="{:,.0f}", padding=3)
ax.spines[["top", "right"]].set_visible(False)

plt.tight_layout()
plot_path = OUTPUT_DIR / "nucleotide_frequency.png"
plt.savefig(plot_path, dpi=300, bbox_inches="tight")
plt.close()

print(f"\nPlot saved to: {plot_path}")


# ── QC Summary ────────────────────────────────────────────────────────────────
print("\n" + "=" * 50)
print("QC SUMMARY")
print("=" * 50)
print(f"  Sequence length : {len(sequence):,} bp")
print(f"  GC content      : {gc_content:.2f}%")
print(f"  Invalid bases   : {len(invalid_bases)}")
print("=" * 50)
print("QC ANALYSIS COMPLETE")