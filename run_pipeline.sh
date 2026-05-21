#!/bin/bash

# ==========================================
# TP53 Cancer Genomics Pipeline
# Workflow Automation Script
#
# Author  : Akinsola Clement
# Project : TP53 Cancer Genomics Pipeline
# ==========================================

# ── Colours for terminal output ───────────────────────────────────────────────
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'   # No colour — resets text colour after each echo
# These make the terminal output easier to read at a glance


# ── Timestamp function ────────────────────────────────────────────────────────
timestamp() {
    date +"%Y-%m-%d %H:%M:%S"
}
# Prints the current date and time before each step
# Helps you track how long each script takes


# ── Error handling function ───────────────────────────────────────────────────
check_error() {
    if [ $? -ne 0 ]; then
        echo ""
        echo -e "${RED}=========================================="
        echo "ERROR: $1 failed"
        echo "Pipeline stopped at this step"
        echo -e "==========================================${NC}"
        echo ""
        echo "Check the error message above and fix"
        echo "before re-running the pipeline."
        exit 1
    else
        echo -e "${GREEN}✓ $1 completed successfully${NC}"
    fi
}
# $? = exit code of the last command
# 0  = success
# anything else = failure
# If any script fails the whole pipeline stops
# so you do not waste time running later scripts
# on broken data


# ── Pipeline header ───────────────────────────────────────────────────────────
echo ""
echo -e "${BLUE}=========================================="
echo "  TP53 CANCER GENOMICS PIPELINE"
echo "  Started : $(timestamp)"
echo -e "==========================================${NC}"
echo ""


# ── Check we are in the right directory ──────────────────────────────────────
if [ ! -f "requirements.txt" ]; then
    echo -e "${RED}ERROR: requirements.txt not found${NC}"
    echo "Please run this script from the TP53 root directory:"
    echo "  cd /mnt/c/Users/HP/Desktop/Bio_exercise/TP53"
    echo "  bash run_pipeline.sh"
    exit 1
fi
echo -e "${GREEN}✓ Running from correct directory: $(pwd)${NC}"
# Prevents the script from running from the wrong folder
# which would cause all file paths to break


# ── Activate virtual environment ──────────────────────────────────────────────
echo ""
echo -e "${YELLOW}── Activating virtual environment ──${NC}"
source tp53_env/bin/activate
check_error "Virtual environment activation"
echo "  Python : $(python --version)"
echo "  Env    : $(which python)"
# Confirms which Python is being used
# Should show tp53_env path not system Python


# ── Check required packages ───────────────────────────────────────────────────
echo ""
echo -e "${YELLOW}── Checking required packages ──${NC}"

PACKAGES=("biopython" "pandas" "numpy" "matplotlib" "seaborn")

for pkg in "${PACKAGES[@]}"; do
    python -c "import $pkg" 2>/dev/null
    if [ $? -ne 0 ]; then
        echo -e "${RED}Missing package: $pkg${NC}"
        echo "Installing $pkg..."
        pip install $pkg
    else
        echo -e "${GREEN}✓ $pkg installed${NC}"
    fi
done
# Loops through required packages and checks each one
# Automatically installs any that are missing
# Prevents cryptic import errors mid-pipeline


# ── Create required directories ───────────────────────────────────────────────
echo ""
echo -e "${YELLOW}── Creating project directories ──${NC}"

DIRS=(
    "data/raw"
    "data/processed"
    "results/figures"
    "results/tables"
    "results/reports"
    "logs"
)

for dir in "${DIRS[@]}"; do
    mkdir -p "$dir"
    echo -e "${GREEN}✓ $dir${NC}"
done
# mkdir -p creates the folder and any missing parent folders
# Safe to re-run — will not overwrite existing folders


# ── Log file setup ────────────────────────────────────────────────────────────
LOG_FILE="logs/pipeline_$(date +%Y%m%d_%H%M%S).log"
echo ""
echo "Pipeline log will be saved to: $LOG_FILE"
# Each run creates a new timestamped log file
# So you can compare outputs across different runs


# ── Check ClinVar data exists before starting ─────────────────────────────────
echo ""
echo -e "${YELLOW}── Checking input data ──${NC}"

if [ ! -f "data/raw/tp53_reference.fasta" ]; then
    echo -e "${YELLOW}Note: tp53_reference.fasta not found${NC}"
    echo "Script 01 will download it automatically."
else
    echo -e "${GREEN}✓ tp53_reference.fasta found${NC}"
fi

if [ ! -f "data/raw/clinvar_tp53_variants.txt" ]; then
    echo -e "${RED}WARNING: clinvar_tp53_variants.txt not found${NC}"
    echo "Script 03 requires this file."
    echo "Download it from ClinVar before running script 03."
    echo "Continuing pipeline — script 03 will fail without it."
else
    echo -e "${GREEN}✓ clinvar_tp53_variants.txt found${NC}"
fi


# ── Script runner function ────────────────────────────────────────────────────
run_script() {
    SCRIPT=$1
    DESCRIPTION=$2

    echo ""
    echo -e "${YELLOW}──────────────────────────────────────────${NC}"
    echo -e "${BLUE}  Running : $DESCRIPTION${NC}"
    echo    "  Script  : $SCRIPT"
    echo    "  Time    : $(timestamp)"
    echo -e "${YELLOW}──────────────────────────────────────────${NC}"

    # Run script and log output
    python "$SCRIPT" 2>&1 | tee -a "$LOG_FILE"
    check_error "$DESCRIPTION"

    echo "  Finished : $(timestamp)"
}
# tee -a writes output to both terminal AND log file simultaneously
# 2>&1 captures both normal output and error messages


# ── Run pipeline scripts ──────────────────────────────────────────────────────
echo ""
echo -e "${BLUE}=========================================="
echo "  STARTING PIPELINE EXECUTION"
echo -e "==========================================${NC}"

# Track start time
START_TIME=$(date +%s)

# Step 1
run_script \
    "scripts/01_fetch_tp53_sequence.py" \
    "Step 1 — Fetch TP53 Sequence"

# Step 2
run_script \
    "scripts/02_sequence_qc.py" \
    "Step 2 — Sequence Quality Control"

# Step 3 — only run if ClinVar file exists
if [ -f "data/raw/clinvar_tp53_variants.txt" ]; then
    run_script \
        "scripts/03_variant_processing.py" \
        "Step 3 — Variant Processing"
else
    echo ""
    echo -e "${RED}Skipping Step 3 — ClinVar file not found${NC}"
    echo "Place clinvar_tp53_variants.txt in data/raw/"
    echo "and re-run to include variant processing."
fi

# Step 4
run_script \
    "scripts/04_mutation_analysis.py" \
    "Step 4 — Mutation Analysis"

# Step 5
run_script \
    "scripts/05_translation_protein.py" \
    "Step 5 — Protein Translation"

# Step 6 — BLAST warning
echo ""
echo -e "${YELLOW}=========================================="
echo "  WARNING — BLAST Analysis"
echo "  This step requires internet connection"
echo "  and may take 15–30 minutes"
echo -e "==========================================${NC}"
echo ""
read -p "Run BLAST analysis? (y/n): " run_blast

if [ "$run_blast" = "y" ] || [ "$run_blast" = "Y" ]; then
    run_script \
        "scripts/06_blast_analysis.py" \
        "Step 6 — BLAST Analysis"
else
    echo -e "${YELLOW}Skipping Step 6 — BLAST Analysis${NC}"
    echo "Run manually later with:"
    echo "  python scripts/06_blast_analysis.py"
fi
# BLAST is optional because it takes 15-30 minutes
# User can choose to skip and run manually later

# Step 7
run_script \
    "scripts/07_functional_annotation.py" \
    "Step 7 — Functional Annotation"


run_script \
    "scripts/08_final_report.py" \
    "Step 8 — Final Report"

# ── Calculate total runtime ───────────────────────────────────────────────────
END_TIME=$(date +%s)
RUNTIME=$((END_TIME - START_TIME))
MINUTES=$((RUNTIME / 60))
SECONDS=$((RUNTIME % 60))


# ── Final summary ─────────────────────────────────────────────────────────────
echo ""
echo -e "${GREEN}=========================================="
echo "  PIPELINE EXECUTION COMPLETE"
echo "  Finished : $(timestamp)"
echo "  Runtime  : ${MINUTES}m ${SECONDS}s"
echo -e "==========================================${NC}"
echo ""
echo "Generated outputs:"
echo ""
echo "  Figures  :"
ls results/figures/*.png 2>/dev/null | while read f; do
    echo "    ✓ $f"
done

echo ""
echo "  Tables   :"
ls results/tables/*.csv 2>/dev/null | while read f; do
    echo "    ✓ $f"
done

echo ""
echo "  Log file : $LOG_FILE"
echo ""
echo -e "${BLUE}All results saved in results/${NC}"
echo ""