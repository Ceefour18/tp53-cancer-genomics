"""
Purpose
-------
Retrieve the human TP53 gene sequence from NCBI
and save it locally as a FASTA file.

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

from Bio import Entrez, SeqIO
from pathlib import Path

Entrez.email = "your_email@example.com"   # Required by NCBI

ACCESSION  = "NM_000546"                  # Human TP53 mRNA reference sequence
OUTPUT_DIR = Path("data/raw")
OUTPUT_FILE = OUTPUT_DIR / "tp53_reference.fasta"


# ── Setup ─────────────────────────────────────────────────────────────────────
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ── Fetch sequence from NCBI ──────────────────────────────────────────────────
print("Connecting to NCBI...")

with Entrez.efetch(
    db="nucleotide",
    id=ACCESSION,
    rettype="fasta",
    retmode="text",
) as handle:
    record = SeqIO.read(handle, "fasta")


# ── Save FASTA file ───────────────────────────────────────────────────────────
SeqIO.write(record, OUTPUT_FILE, "fasta")


# ── Summary ───────────────────────────────────────────────────────────────────
print("\nSequence successfully retrieved!")
print("-" * 50)
print(f"Gene ID        : {record.id}")
print(f"Description    : {record.description}")
print(f"Sequence length: {len(record.seq):,} bp")
print(f"\nFirst 100 bases:\n{record.seq[:100]}")
print(f"\nSaved to: {OUTPUT_FILE}")
print("-" * 50)
print("DONE")
