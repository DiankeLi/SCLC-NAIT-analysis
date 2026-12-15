#!/usr/bin/env bash
# Myeloid SCENIC analysis


SCLC_ROOT="${SCLC_PROJECT_DIR:-.}"
SCLC_ROOT="$(cd -- "$SCLC_ROOT" && pwd)"

cd "${SCLC_ROOT}/data_out/monomacro/scenic_mono"

pyscenic grn --num_workers 10 \
--sparse \
--method grnboost2 \
--output grn.csv \
mono_sclc.loom \
"${SCLC_ROOT}/data_out/monomacro/scenic/allTFs_hg38.txt"

pyscenic ctx --num_workers 10 \
--output regulons.csv \
--expression_mtx_fname mono_sclc.loom \
--all_modules \
--mask_dropouts \
--mode "dask_multiprocessing" \
--min_genes 10 \
--annotations_fname "${SCLC_ROOT}/data_out/monomacro/scenic/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl" \
grn.csv \
"${SCLC_ROOT}/data_out/monomacro/scenic/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"

pyscenic aucell --num_workers 6 \
--output mono_SCENIC.loom \
mono_sclc.loom \
regulons.csv

cd "${SCLC_ROOT}/data_out/monomacro/scenic_dc"

pyscenic grn --num_workers 10 \
--sparse \
--method grnboost2 \
--output grn.csv \
dc_sclc.loom \
"${SCLC_ROOT}/data_out/monomacro/scenic/allTFs_hg38.txt"

pyscenic ctx --num_workers 10 \
--output regulons.csv \
--expression_mtx_fname dc_sclc.loom \
--all_modules \
--mask_dropouts \
--mode "dask_multiprocessing" \
--min_genes 10 \
--annotations_fname "${SCLC_ROOT}/data_out/monomacro/scenic/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl" \
grn.csv \
"${SCLC_ROOT}/data_out/monomacro/scenic/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"

pyscenic aucell --num_workers 6 \
--output dc_SCENIC.loom \
dc_sclc.loom \
regulons.csv

cd "${SCLC_ROOT}/data_out/monomacro/scenic_mac"

pyscenic grn --num_workers 10 \
--sparse \
--method grnboost2 \
--output grn.csv \
mac_sclc.loom \
"${SCLC_ROOT}/data_out/monomacro/scenic/allTFs_hg38.txt"

pyscenic ctx --num_workers 10 \
--output regulons.csv \
--expression_mtx_fname mac_sclc.loom \
--all_modules \
--mask_dropouts \
--mode "dask_multiprocessing" \
--min_genes 10 \
--annotations_fname "${SCLC_ROOT}/data_out/monomacro/scenic/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl" \
grn.csv \
"${SCLC_ROOT}/data_out/monomacro/scenic/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"

pyscenic aucell --num_workers 6 \
--output mac_SCENIC.loom \
mac_sclc.loom \
regulons.csv
