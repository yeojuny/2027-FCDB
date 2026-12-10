#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
root="$PWD"
data="${FCDB_DATA_DIR:-data}"
[[ "$data" = /* ]] || data="$root/$data"
out="$root/s3_cellchat_output"
mkdir -p "$out"/{figures,tables,logs,work}
cd "$out"
mkdir -p scripts
cp "$root/scripts/01_polish_Fig4_S2.R" scripts/
export FCDB_DATA_DIR="$data" TMPDIR="$out/work"
"${RSCRIPT:-Rscript}" --vanilla "$root/scripts/04_FigS3_CellChat.R" >logs/analysis.log 2>&1
