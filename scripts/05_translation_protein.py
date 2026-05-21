"""
Purpose
-------
Translate TP53 DNA sequence into protein
and analyze amino acid changes caused by mutations.

Analyses
---------
1. Load TP53 DNA sequence
2. Translate DNA to protein
3. Introduce example mutations
4. Compare normal vs mutant proteins
5. Detect amino acid changes
6. Classify mutation impact
7. Visualise results

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

# ── Imports ───────────────────────────────────────────────────────────────────
from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


# ── File paths ────────────────────────────────────────────────────────────────
INPUT_FILE = Path("data/raw/tp53_reference.fasta")
OUTPUT_DIR = Path("results/tables")
FIGURE_DIR = Path("results/figures")

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = OUTPUT_DIR / "protein_mutation_analysis.csv"


# ── Load TP53 DNA sequence ────────────────────────────────────────────────────
print("Loading TP53 DNA sequence...")
record       = SeqIO.read(INPUT_FILE, "fasta")
dna_sequence = record.seq

print(f"Sequence ID  : {record.id}")
print(f"DNA length   : {len(dna_sequence):,} bp")
print("-" * 50)


# ── Translate normal protein ──────────────────────────────────────────────────
# Find ATG start codon — everything before it is the 5' UTR (non-coding)
cds_start      = dna_sequence.find("ATG")
cds_sequence   = dna_sequence[cds_start:]
normal_protein = cds_sequence.translate(to_stop=True)
# to_stop=True stops at the first stop codon giving a clean protein sequence

print(f"CDS start position : {cds_start}")
print(f"Protein length     : {len(normal_protein)} amino acids")
print(f"\nFirst 60 amino acids:")
print(normal_protein[:60])
print("-" * 50)
# Normal TP53 protein should be 393 amino acids


# ── Automatically calculate correct DNA positions ─────────────────────────────
def get_dna_position(aa_number, cds_start, offset=0):
    """
    Calculate the correct DNA position for any amino acid number.

    Formula:
        DNA position = cds_start + (aa_number x 3) - 3 + offset

    offset = 0  targets the first  nucleotide of the codon
    offset = 1  targets the middle nucleotide of the codon
    offset = 2  targets the last   nucleotide of the codon

    Example for R175 (needs middle base changed):
        142 + (175 x 3) - 3 + 1 = 665
    """
    return cds_start + (aa_number * 3) - 3 + offset


# ── Define mutations with corrected positions ─────────────────────────────────
#
# Each mutation needs the correct codon position (offset):


mutation_examples = [
    {
        "label"    : "R175H",    # most common TP53 cancer mutation
        "position" : get_dna_position(175, cds_start, offset=1),  # middle base
        "new_base" : "A"
    },
    {
        "label"    : "R248W",    # second most common TP53 mutation
        "position" : get_dna_position(248, cds_start, offset=0),  # first base
        "new_base" : "T"
    },
    {
        "label"    : "R273H",    # frequent in colorectal cancer
        "position" : get_dna_position(273, cds_start, offset=1),  # middle base
        "new_base" : "A"
    },
    {
        "label"    : "G245S",    # DNA-binding domain hotspot
        "position" : get_dna_position(245, cds_start, offset=0),  # first base
        "new_base" : "A"
    },
    {
        "label"    : "Y220C",    # common TP53 mutation — breast cancer
        "position" : get_dna_position(220, cds_start, offset=1),  # first base
        "new_base" : "G"
    },
]

print("Mutation positions calculated from CDS start:")
for m in mutation_examples:
    print(f"  {m['label']} → DNA position {m['position']}")
print("-" * 50)

# Convert sequence to mutable list so we can introduce mutations
dna_list = list(str(dna_sequence))
results  = []


# ── Mutation analysis loop ────────────────────────────────────────────────────
print("\nAnalysing mutations...\n")

for mutation in mutation_examples:
    mutation_position = mutation["position"]
    new_base          = mutation["new_base"]
    label             = mutation["label"]

    # Copy original sequence so each mutation is independent
    mutated_sequence = dna_list.copy()

    # Store the original base before replacing it
    original_base = mutated_sequence[mutation_position]

    # Introduce the mutation at the specified position
    mutated_sequence[mutation_position] = new_base

    # Rebuild full DNA string and translate from CDS start
    mutated_seq_obj = Seq("".join(mutated_sequence))
    cds_mutated     = mutated_seq_obj[cds_start:]
    mutant_protein  = cds_mutated.translate(to_stop=True)
    # Translating from the same CDS start keeps positions consistent


    # ── Detect amino acid changes ─────────────────────────────────────────────
    aa_changes = []
    min_length = min(len(normal_protein), len(mutant_protein))

    for i in range(min_length):
        if normal_protein[i] != mutant_protein[i]:
            aa_changes.append({
                "AA Position" : i + 1,
                "Normal AA"   : normal_protein[i],
                "Mutant AA"   : mutant_protein[i],
            })

    # ── Classify mutation impact ──────────────────────────────────────────────
    num_changes = len(aa_changes)

    if original_base == new_base:
        impact = "No change — position may need adjustment"
    elif num_changes == 0:
        impact = "Synonymous — no protein change"
    elif len(mutant_protein) < len(normal_protein):
        impact = "Nonsense — premature stop codon"
    elif num_changes <= 2:
        impact = "Missense — single amino acid change"
    else:
        impact = "Multiple AA changes — severe disruption"


    results.append({
        "Label"               : label,
        "DNA Position"        : mutation_position + 1,
        "Original Base"       : original_base,
        "Mutated Base"        : new_base,
        "Normal Protein Len"  : len(normal_protein),
        "Mutant Protein Len"  : len(mutant_protein),
        "Number of AA Changes": num_changes,
        "First AA Change"     : aa_changes[0] if aa_changes else "None",
        "Impact"              : impact,
    })


# ── Results table ─────────────────────────────────────────────────────────────
results_df = pd.DataFrame(results)

print("Protein Mutation Analysis:")
print(results_df[[
    "Label", "DNA Position", "Original Base",
    "Mutated Base", "Number of AA Changes", "Impact"
]].to_string(index=False))


# ── Save results ──────────────────────────────────────────────────────────────
results_df.to_csv(OUTPUT_FILE, index=False)
print(f"\nResults saved to: {OUTPUT_FILE}")


# ── Biological interpretation ─────────────────────────────────────────────────
print("\n" + "=" * 50)
print("BIOLOGICAL INTERPRETATION")
print("=" * 50)

for _, row in results_df.iterrows():
    print(f"\nMutation       : {row['Label']}")
    print(f"DNA change     : Position {row['DNA Position']} "
          f"{row['Original Base']} → {row['Mutated Base']}")
    print(f"AA changes     : {row['Number of AA Changes']}")
    print(f"Impact         : {row['Impact']}")
    if row["Number of AA Changes"] > 0:
        print(f"First change   : {row['First AA Change']}")


# ── Plot 1: Number of AA changes per mutation ─────────────────────────────────
fig, ax = plt.subplots(figsize=(9, 5))
bars = ax.bar(
    results_df["Label"],
    results_df["Number of AA Changes"],
    color=["#C44E52" if n > 0 else "#55A868"
           for n in results_df["Number of AA Changes"]]
)
ax.set_title("Amino Acid Changes Per TP53 Mutation",
             fontsize=14, fontweight="bold")
ax.set_xlabel("Mutation", fontsize=12)
ax.set_ylabel("Number of AA Changes", fontsize=12)
ax.bar_label(bars, padding=3)
ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()

plot1_path = FIGURE_DIR / "aa_changes_per_mutation.png"
plt.savefig(plot1_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"\nPlot 1 saved to: {plot1_path}")


# ── Plot 2: Normal vs mutant protein length ───────────────────────────────────
x     = range(len(results_df))
width = 0.35

fig, ax = plt.subplots(figsize=(10, 5))
ax.bar(
    [i - width/2 for i in x],
    results_df["Normal Protein Len"],
    width, label="Normal", color="#4C72B0"
)
ax.bar(
    [i + width/2 for i in x],
    results_df["Mutant Protein Len"],
    width, label="Mutant", color="#C44E52"
)
ax.set_title("Normal vs Mutant TP53 Protein Length",
             fontsize=14, fontweight="bold")
ax.set_xlabel("Mutation", fontsize=12)
ax.set_ylabel("Protein Length (aa)", fontsize=12)
ax.set_xticks(list(x))
ax.set_xticklabels(results_df["Label"])
ax.legend()
ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()

plot2_path = FIGURE_DIR / "protein_length_comparison.png"
plt.savefig(plot2_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Plot 2 saved to: {plot2_path}")


# ── Final summary ─────────────────────────────────────────────────────────────
print("\n" + "=" * 50)
print("PROTEIN TRANSLATION SUMMARY")
print("=" * 50)
print(f"  Normal protein length    : {len(normal_protein)} amino acids")
print(f"  Mutations analysed       : {len(results_df)}")
print(f"  Mutations with AA change : "
      f"{(results_df['Number of AA Changes'] > 0).sum()}")
print(f"  Synonymous mutations     : "
      f"{(results_df['Number of AA Changes'] == 0).sum()}")
print("=" * 50)
print("PROTEIN TRANSLATION ANALYSIS COMPLETE")