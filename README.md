# SCLC-NAIT-analysis

## Overview

This repository contains the core analysis scripts for the study “The cellular and spatial architecture of immunochemotherapy resistance in small-cell lung cancer.”

The study examines tumor, immune, and stromal features associated with response and resistance to neoadjuvant immunochemotherapy (NAIT) using single-cell RNA sequencing and spatial transcriptomic data.

## Analysis scope

- Single-cell data preprocessing, integration, and cell-type annotation.
- Characterization of malignant, immune, and stromal cell states and response-associated transcriptional programs.
- Cell–cell communication and spatial organization of the tumor microenvironment.
- Analysis of external transcriptomic cohorts.

## Code organization

Scripts are organized by analysis module. [FIGURE_INDEX.csv](FIGURE_INDEX.csv) maps individual scripts to the corresponding manuscript figures and methods.

The analyses use R, Python and Bash. Input and output paths are specified in the individual scripts.

## Data availability

- [Processed SCLC single-cell data](https://zenodo.org/records/24916288)
- [Published spatial transcriptomic data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318663)
