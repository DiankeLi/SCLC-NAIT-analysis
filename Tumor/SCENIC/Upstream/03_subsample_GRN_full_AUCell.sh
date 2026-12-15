#!/usr/bin/env bash
# Subsampled network inference and full-cell AUCell


SCLC_ROOT="${SCLC_PROJECT_DIR:-.}"
SCLC_ROOT="$(cd -- "$SCLC_ROOT" && pwd)"

cd "${SCLC_ROOT}/data_out/tumor_new/scenic_tumor_sub"

pyscenic grn --num_workers 16 \
--sparse \
--method grnboost2 \
--output grn.csv \
tumor_sub_sclc.loom \
"${SCLC_ROOT}/data_out/monomacro/scenic/allTFs_hg38.txt"

pyscenic ctx --num_workers 30 \
--output regulons.csv \
--expression_mtx_fname tumor_sub_sclc.loom \
--all_modules \
--mask_dropouts \
--mode "dask_multiprocessing" \
--min_genes 10 \
--annotations_fname "${SCLC_ROOT}/data_out/monomacro/scenic/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl" \
grn.csv \
"${SCLC_ROOT}/data_out/monomacro/scenic/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"

pyscenic aucell --num_workers 30 \
--output "${SCLC_ROOT}/data_out/tumor_new/scenic_tumor/tumor_full_SCENIC.loom" \
"${SCLC_ROOT}/data_out/tumor_new/scenic_tumor/tumor_sclc.loom" \
regulons.csv
