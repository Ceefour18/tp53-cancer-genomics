"""
Purpose
-------
Perform functional annotation of TP53 mutations
and interpret their biological significance in cancer.

Analyses
--------
1. Load mutation analysis results
2. Map mutations to TP53 functional domains
3. Identify potentially damaging mutations
4. Score mutation severity
5. Interpret biological relevance
6. Generate domain impact summaries and plots

Author  : Akinsola Clement
Project : TP53 Cancer Genomics Pipeline
"""

# ── Imports ───────────────────────────────────────────────────────────────────
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
# pandas     = handles tabular data
# matplotlib = creates plots and charts
# mpatches   = creates coloured legend boxes for domain map


# ── File paths ────────────────────────────────────────────────────────────────
INPUT_FILE = Path("results/tables/protein_mutation_analysis.csv")
TABLE_DIR  = Path("results/tables")
FIGURE_DIR = Path("results/figures")

TABLE_DIR.mkdir(parents=True, exist_ok=True)
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = TABLE_DIR / "domain_impact_table.csv"


# ── Load protein mutation data ────────────────────────────────────────────────
print("Loading protein mutation analysis...")
df = pd.read_csv(INPUT_FILE)
print(f"Dataset loaded — {df.shape[0]} rows × {df.shape[1]} columns")
print("-" * 50)
print("\nMutations loaded:")
print(df[["Label", "DNA Position", "Impact"]].to_string(index=False))


# ── Define TP53 functional domains ───────────────────────────────────────────
# All 5 known domains of the p53 protein with their amino acid ranges
# Reference: UniProt P04637 / IARC TP53 Database

tp53_domains = [
    {
        "Domain" : "Transactivation Domain",
        "Short"  : "TAD",
        "Start"  : 1,
        "End"    : 67,
        "Color"  : "#4C72B0",
        "Role"   : "Activates target gene expression"
    },
    {
        "Domain" : "Proline-Rich Domain",
        "Short"  : "PRD",
        "Start"  : 68,
        "End"    : 98,
        "Color"  : "#DD8452",
        "Role"   : "Regulates apoptosis"
    },
    {
        "Domain" : "DNA-Binding Domain",
        "Short"  : "DBD",
        "Start"  : 102,
        "End"    : 292,
        "Color"  : "#C44E52",
        "Role"   : "Binds DNA — most mutations occur here"
    },
    {
        "Domain" : "Tetramerization Domain",
        "Short"  : "TET",
        "Start"  : 323,
        "End"    : 356,
        "Color"  : "#55A868",
        "Role"   : "Allows 4 p53 proteins to work together"
    },
    {
        "Domain" : "Regulatory Domain",
        "Short"  : "REG",
        "Start"  : 364,
        "End"    : 393,
        "Color"  : "#8172B2",
        "Role"   : "Controls p53 stability and activity"
    },
]

domain_df = pd.DataFrame(tp53_domains)

print("\n" + "=" * 50)
print("TP53 FUNCTIONAL DOMAINS")
print("=" * 50)
for _, d in domain_df.iterrows():
    print(f"\n  {d['Short']} — {d['Domain']}")
    print(f"  Position : aa {d['Start']} – {d['End']}")
    print(f"  Role     : {d['Role']}")


# ── Correct protein position from DNA position ────────────────────────────────
CDS_START = 142
# CDS starts at position 142 in NM_000546.6
# confirmed from Script 05 output

def dna_to_protein_position(dna_pos):
    """
    Convert DNA position to amino acid position.

    Formula:
        aa position = (dna_position - cds_start) / 3 + 1

    Example:
        DNA position 666 → (666 - 142) / 3 + 1 = 175.67 ≈ 175
    """
    return int((dna_pos - CDS_START) / 3) + 1
# Original script used dna_position // 3 which ignored CDS start
# and produced wrong protein positions


# ── Map mutations to domains ──────────────────────────────────────────────────
def get_domain(aa_position):
    """Return the domain name for a given amino acid position."""
    for _, domain in domain_df.iterrows():
        if domain["Start"] <= aa_position <= domain["End"]:
            return domain["Domain"]
    return "Outside Major Domains"

def get_domain_short(aa_position):
    """Return the short domain label for a given amino acid position."""
    for _, domain in domain_df.iterrows():
        if domain["Start"] <= aa_position <= domain["End"]:
            return domain["Short"]
    return "N/A"


# ── Severity scoring ──────────────────────────────────────────────────────────
def score_severity(impact, domain, aa_changes):
    """
    Score mutation severity from 0 to 10 based on:
    - What domain it falls in
    - What type of impact it has
    - How many amino acids are affected

    Higher score = more dangerous biologically
    """
    score = 0

    # Domain score — DBD mutations are most dangerous
    domain_scores = {
        "DNA-Binding Domain"      : 5,
        "Tetramerization Domain"  : 4,
        "Transactivation Domain"  : 3,
        "Proline-Rich Domain"     : 2,
        "Regulatory Domain"       : 2,
        "Outside Major Domains"   : 1,
    }
    score += domain_scores.get(domain, 0)

    # Impact score
    if "Nonsense" in str(impact):
        score += 4
    elif "Multiple" in str(impact):
        score += 3
    elif "Missense" in str(impact):
        score += 2
    elif "Synonymous" in str(impact):
        score += 0

    # AA changes score
    score += min(aa_changes, 1)

    return min(score, 10)
# Scoring mirrors how clinical labs prioritise
# which mutations to investigate further


# ── Build domain results table ────────────────────────────────────────────────
domain_results = []

for _, row in df.iterrows():
    dna_pos      = row["DNA Position"]
    aa_pos       = dna_to_protein_position(dna_pos)
    domain       = get_domain(aa_pos)
    domain_short = get_domain_short(aa_pos)
    aa_changes   = row["Number of AA Changes"]
    impact       = row["Impact"]
    severity     = score_severity(impact, domain, aa_changes)

    domain_results.append({
        "Label"            : row["Label"],
        "DNA Position"     : dna_pos,
        "Protein Position" : aa_pos,
        "Domain"           : domain,
        "Domain Short"     : domain_short,
        "Impact"           : impact,
        "AA Changes"       : aa_changes,
        "Severity Score"   : severity,
    })

domain_results_df = pd.DataFrame(domain_results)

print("\n" + "=" * 50)
print("MUTATION DOMAIN MAPPING")
print("=" * 50)
print(domain_results_df[[
    "Label", "Protein Position", "Domain",
    "Impact", "Severity Score"
]].to_string(index=False))


# ── Save domain results ───────────────────────────────────────────────────────
domain_results_df.to_csv(OUTPUT_FILE, index=False)
print(f"\nDomain annotation table saved to: {OUTPUT_FILE}")


# ── Biological interpretation per mutation ────────────────────────────────────
# Interpretation is domain-specific only
# Cancer biology summary will be based on actual results

print("\n" + "=" * 50)
print("BIOLOGICAL INTERPRETATION")
print("=" * 50)

for _, row in domain_results_df.iterrows():
    print(f"\nMutation         : {row['Label']}")
    print(f"Protein position : {row['Protein Position']}")
    print(f"Domain           : {row['Domain']} ({row['Domain Short']})")
    print(f"Impact           : {row['Impact']}")
    print(f"Severity score   : {row['Severity Score']} / 10")

    if row["Domain"] == "DNA-Binding Domain":
        print("Interpretation   : Disrupts direct DNA contact.")
        print("                   p53 cannot bind damaged DNA.")
        print("                   Repair genes never activated.")

    elif row["Domain"] == "Tetramerization Domain":
        print("Interpretation   : Disrupts p53 tetramer formation.")
        print("                   p53 works as a team of 4.")
        print("                   Broken tetramer disables all 4 copies.")

    elif row["Domain"] == "Transactivation Domain":
        print("Interpretation   : Disrupts target gene activation.")
        print("                   p53 cannot switch on repair genes.")

    elif row["Domain"] == "Proline-Rich Domain":
        print("Interpretation   : May affect apoptosis signalling.")
        print("                   Damaged cells may escape cell death.")

    elif row["Domain"] == "Regulatory Domain":
        print("Interpretation   : Affects p53 protein stability.")
        print("                   p53 may be degraded too quickly.")

    else:
        print("Interpretation   : Outside known functional domains.")
        print("                   Biological impact needs investigation.")


# ── Plot 1: Severity score per mutation ───────────────────────────────────────
fig, ax = plt.subplots(figsize=(9, 5))
colors = [
    "#C44E52" if s >= 7
    else "#DD8452" if s >= 5
    else "#55A868"
    for s in domain_results_df["Severity Score"]
]
bars = ax.bar(
    domain_results_df["Label"],
    domain_results_df["Severity Score"],
    color=colors
)
ax.set_title("TP53 Mutation Severity Score",
             fontsize=14, fontweight="bold")
ax.set_xlabel("Mutation", fontsize=12)
ax.set_ylabel("Severity Score (0–10)", fontsize=12)
ax.set_ylim(0, 11)
ax.bar_label(bars, padding=3)
ax.axhline(y=7, color="red", linestyle="--",
           linewidth=1, label="High severity threshold")
ax.spines[["top", "right"]].set_visible(False)
ax.legend()
plt.tight_layout()

plot1_path = FIGURE_DIR / "mutation_severity_scores.png"
plt.savefig(plot1_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"\nPlot 1 saved to: {plot1_path}")


# ── Plot 2: TP53 domain map with mutation positions ───────────────────────────
fig, ax = plt.subplots(figsize=(14, 4))

# Draw full protein backbone
ax.barh(0, 393, color="#EEEEEE", height=0.4,
        edgecolor="grey", linewidth=0.5)

# Draw each domain
for _, d in domain_df.iterrows():
    width = d["End"] - d["Start"]
    ax.barh(
        0, width,
        left=d["Start"],
        height=0.4,
        color=d["Color"],
        edgecolor="white",
        linewidth=1.5
    )
    ax.text(
        d["Start"] + width / 2, 0,
        d["Short"],
        ha="center", va="center",
        fontsize=9, fontweight="bold",
        color="white"
    )

# Plot mutation positions as arrows
for _, row in domain_results_df.iterrows():
    aa_pos = row["Protein Position"]
    ax.annotate(
        row["Label"],
        xy=(aa_pos, 0.2),
        xytext=(aa_pos, 0.6),
        fontsize=8,
        ha="center",
        color="#C44E52",
        fontweight="bold",
        arrowprops=dict(
            arrowstyle="->",
            color="#C44E52",
            lw=1.5
        )
    )

# Legend
legend_patches = [
    mpatches.Patch(
        color=d["Color"],
        label=f"{d['Short']}: {d['Domain']}"
    )
    for _, d in domain_df.iterrows()
]
ax.legend(
    handles=legend_patches,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.25),
    ncol=3,
    fontsize=8
)

ax.set_xlim(0, 393)
ax.set_ylim(-0.5, 1.0)
ax.set_xlabel("Amino Acid Position", fontsize=11)
ax.set_yticks([])
ax.set_title("TP53 Mutations Mapped to Protein Domains",
             fontsize=13, fontweight="bold")
ax.spines[["top", "right", "left"]].set_visible(False)
plt.tight_layout()

plot2_path = FIGURE_DIR / "mutations_on_domain_map.png"
plt.savefig(plot2_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Plot 2 saved to: {plot2_path}")


# ── Plot 3: Domain distribution ───────────────────────────────────────────────
domain_counts = domain_results_df["Domain"].value_counts()

fig, ax = plt.subplots(figsize=(10, 5))
bars = ax.bar(
    domain_counts.index,
    domain_counts.values,
    color=["#C44E52" if d == "DNA-Binding Domain"
           else "#4C72B0"
           for d in domain_counts.index]
)
ax.set_title("TP53 Mutation Count Per Functional Domain",
             fontsize=14, fontweight="bold")
ax.set_xlabel("Domain", fontsize=12)
ax.set_ylabel("Number of Mutations", fontsize=12)
ax.bar_label(bars, padding=3)
ax.spines[["top", "right"]].set_visible(False)
plt.xticks(rotation=20, ha="right")
plt.tight_layout()

plot3_path = FIGURE_DIR / "domain_distribution.png"
plt.savefig(plot3_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Plot 3 saved to: {plot3_path}")


# ── Results summary — no assumed interpretation ───────────────────────────────
print("\n" + "=" * 50)
print("RESULTS SUMMARY")
print("=" * 50)
print(f"\n  Total mutations annotated  : {len(domain_results_df)}")
print(f"  Average severity score     : "
      f"{domain_results_df['Severity Score'].mean():.1f} / 10")
print(f"  Highest severity mutation  : "
      f"{domain_results_df.loc[domain_results_df['Severity Score'].idxmax(), 'Label']}"
      f" (score: {domain_results_df['Severity Score'].max()})")
print(f"\nDomain breakdown:")
print(domain_results_df["Domain"].value_counts().to_string())
print(f"\nSeverity breakdown:")
print(domain_results_df["Severity Score"].value_counts().sort_index(
    ascending=False).to_string())


print("\n" + "-" * 50)
print("Run complete — share output for")
print("biological interpretation of results.")


# ── Final summary ─────────────────────────────────────────────────────────────
print("\n" + "=" * 50)
print("FUNCTIONAL ANNOTATION SUMMARY")
print("=" * 50)
print(f"  Mutations annotated  : {len(domain_results_df)}")
print(f"  Domains covered      : {domain_results_df['Domain'].nunique()}")
print(f"  Plots generated      : 3")
print(f"  Table saved to       : {OUTPUT_FILE}")
print("=" * 50)
print("FUNCTIONAL ANNOTATION COMPLETE")