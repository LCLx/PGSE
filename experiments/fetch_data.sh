#!/bin/sh
# 下载实验用的公开数据到 data/（不入库）
set -eu
cd "$(dirname "$0")/.."
mkdir -p data
get() { [ -s "data/$1" ] || { curl -fsSL -o "data/$1.part" "$2" && mv "data/$1.part" "data/$1"; }; }
base=https://paccanarolab.org/static_content/clusterone
geo=https://ftp.ncbi.nlm.nih.gov/geo
get networks.zip "$base/cl1_datasets.zip"
get gold.zip "$base/cl1_gold_standard.zip"
get GSE3431.txt.gz "$geo/series/GSE3nnn/GSE3431/matrix/GSE3431_series_matrix.txt.gz"
get GPL90.annot.gz "$geo/platforms/GPLnnn/GPL90/annot/GPL90.annot.gz"
unzip -qo data/networks.zip -d data/networks
unzip -qo data/gold.zip -d data/gold
