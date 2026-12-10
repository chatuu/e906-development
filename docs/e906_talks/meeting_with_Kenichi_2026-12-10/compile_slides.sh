#!/bin/bash

# Define the target tex file matching the python script
TEX_FILE="Dropping_Road_Dependancy_and_pT_Mass_XSec.tex"

echo "=========================================="
echo "1. Generating LaTeX Source Code..."
echo "=========================================="
python3 generate_slides.py

if [ ! -f "$TEX_FILE" ]; then
    echo "Error: Python script failed to generate $TEX_FILE"
    exit 1
fi

echo -e "\n=========================================="
echo "2. Compiling PDF (Pass 1)..."
echo "=========================================="
pdflatex -interaction=batchmode $TEX_FILE

echo -e "\n=========================================="
echo "3. Compiling PDF (Pass 2 for Navigation/ToC)..."
echo "=========================================="
pdflatex -interaction=batchmode $TEX_FILE

echo -e "\n=========================================="
echo "4. Cleaning up Auxiliary Files..."
echo "=========================================="
rm -f *.aux *.log *.nav *.out *.snm *.toc

echo -e "\n[SUCCESS] Slides successfully compiled to Dropping_Road_Dependancy_and_pT_Mass_XSec.pdf"
