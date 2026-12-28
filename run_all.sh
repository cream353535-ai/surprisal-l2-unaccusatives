#!/usr/bin/env bash
# Reproduce everything from the repository root.
# Step 1 recomputes the target-sentence measures from the model checkpoints and can be skipped:
# the CSV files in data/ are sufficient for all statistical analyses.
set -e
mkdir -p results figures
# python scripts/compute_surprisal.py
Rscript scripts/analyze_surprisal.R
Rscript scripts/revision_analyses.R             > results/revision_analyses.txt
Rscript scripts/revision_surprisal_analyses.R   > results/revision_surprisal_analyses.txt
Rscript scripts/revision_sensitivity_analyses.R > results/revision_sensitivity_analyses.txt
python scripts/make_figures.py
python scripts/make_paper_figures.py
