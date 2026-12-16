#!/usr/bin/env bash
# Run from the repository root with a folder containing the original sorted BAMs.
set -euo pipefail
bams=${1:?Usage: bash optional/mapping/from_bam.sh BAM_DIRECTORY}
mkdir -p build/remap
g++ -std=c++17 -O3 optional/mapping/scan.cpp -lz -o build/remap/scan
for lib in XZ7647_6 XZ7648_1 XZ7648_6 XZ7664_1 XZ7664_6 XZ7665_1 XZ7665_6; do
    build/remap/scan "$bams/${lib}_sorted.bam" "build/remap/$lib"
done
MPLBACKEND=Agg python optional/mapping/pile.py
diff -u data/mapping/S5.tsv build/remap/S5.tsv
