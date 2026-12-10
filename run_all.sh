#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p figures tables logs work
export TMPDIR="$PWD/work"
export FCDB_DATA_DIR="${FCDB_DATA_DIR:-data}"
r="${RSCRIPT:-Rscript}"
"$r" --vanilla scripts/00_reproduce_baseline.R >logs/00_baseline.log 2>&1
"$r" --vanilla scripts/01_polish_Fig4_S2.R >logs/01_figures.log 2>&1
"$r" --vanilla scripts/02_inspect_h5ad.R >logs/02_organoid_metadata.log 2>&1
"$r" --vanilla scripts/03_organoid_FigS3.R >logs/03_organoid_figure.log 2>&1
