#!/usr/bin/env bash
set -euo pipefail

PY_SCRIPT="generate_beamer_slides.py"
TEX_FILE="double_diff_xsec_pt_mass.tex"

echo "[1/3] Generating LaTeX Beamer source using python3..."
python3 "${PY_SCRIPT}"

echo "[2/3] Compiling ${TEX_FILE} with pdflatex (pass 1)..."
pdflatex -interaction=nonstopmode "${TEX_FILE}"

echo "[3/3] Compiling ${TEX_FILE} with pdflatex (pass 2 for TOC/references)..."
pdflatex -interaction=nonstopmode "${TEX_FILE}"

echo "[DONE] Slides compiled successfully: ${TEX_FILE%.tex}.pdf"
