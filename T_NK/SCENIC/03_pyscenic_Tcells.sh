#!/usr/bin/env bash
# T-cell SCENIC analysis


SCLC_ROOT="${SCLC_PROJECT_DIR:-.}"
SCLC_ROOT="$(cd -- "$SCLC_ROOT" && pwd)"

cd "${SCLC_ROOT}/data_out/tnk/cd4_scenic_v2/"

ln -sf ../cd4_scenic/allTFs_hg38.txt .
ln -sf ../cd4_scenic/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather .
ln -sf ../cd4_scenic/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl .

pyscenic grn --num_workers 10 \
  --sparse \
  --method grnboost2 \
  --output cd4_grn.csv \
  cd4_sclc.loom \
  allTFs_hg38.txt

pyscenic ctx --num_workers 10 \
  --output cd4_regulons.csv \
  --expression_mtx_fname cd4_sclc.loom \
  --all_modules \
  --mask_dropouts \
  --mode "dask_multiprocessing" \
  --min_genes 10 \
  --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  cd4_grn.csv \
  hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

pyscenic aucell --num_workers 8 \
  --output cd4_SCENIC.loom \
  cd4_sclc.loom \
  cd4_regulons.csv

cd "${SCLC_ROOT}/data_out/tnk/cd8_scenic_v2/"

ln -sf ../cd4_scenic/allTFs_hg38.txt .
ln -sf ../cd4_scenic/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather .
ln -sf ../cd4_scenic/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl .

pyscenic grn --num_workers 10 \
  --sparse \
  --method grnboost2 \
  --output cd8_grn.csv \
  cd8_sclc.loom \
  allTFs_hg38.txt

pyscenic ctx --num_workers 10 \
  --output cd8_regulons.csv \
  --expression_mtx_fname cd8_sclc.loom \
  --all_modules \
  --mask_dropouts \
  --mode "dask_multiprocessing" \
  --min_genes 10 \
  --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  cd8_grn.csv \
  hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

pyscenic aucell --num_workers 8 \
  --output cd8_SCENIC.loom \
  cd8_sclc.loom \
  cd8_regulons.csv
