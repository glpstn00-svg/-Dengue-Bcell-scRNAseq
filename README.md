# Dengue-Bcell-scRNAseq

This repository contains the analysis code for the thesis entitled
**"High-Resolution Characterization of B Cell Subtypes in Dengue-Infected Patients Using Single-Cell RNA Sequencing"**.

The code characterizes B cells and antibody-secreting cells (ASCs) from peripheral blood of dengue patients with different clinical outcomes, asymptomatic dengue (AD), dengue fever (DF) and dengue haemorrhagic fever (DHF), using single-cell gene expression (scRNA-seq) and B cell receptor (BCR) repertoire sequencing.

## Repository structure

```
R/
  Bcell_ASC_dengue_analysis.R       Steps 1–4: gene-expression analysis (Seurat)
python/
  BCR_repertoire_analysis.py        Steps 5–9: BCR repertoire analysis (Dandelion, Scirpy)
environment/
  sessionInfo.txt                   R package versions
  requirements.txt                  Python package versions
```

## Analysis steps

| Step | Script | Description |
|------|--------|-------------|
| 1 | R | Data preprocessing and quality control: QC filtering, normalization, highly variable genes (IG V/D/J genes excluded), cell-cycle regression, Harmony integration, clustering |
| 2 | R | B cell and ASC characterization and annotation, including memory B cell reclustering |
| 3 | R | Differential gene expression: population markers, AD vs SD within each population, pairwise ASC cluster comparisons |
| 4 | R | Cell-type composition analysis (AD vs SD) |
| 5 | Python | BCR repertoire processing: re-annotation, allele correction, germline reconstruction, isotype calls, chain-pairing QC |
| 6 | Python | Clonal expansion: clonotype definition and clone size |
| 7 | Python | Isotype usage across clinical groups |
| 8 | Python | Integration of BCR repertoire and transcriptional profiles |
| 9 | Python | Statistical analysis and data visualization |

Run the R script first. Its annotated object is exported as `.h5ad` and used as input to the Python script.

## Software

**R** (see `environment/sessionInfo.txt` for exact versions)
- Seurat v5, SeuratObject, harmony, Nebulosa, SeuratDisk
- dplyr, tidyr, ggplot2, ggrepel, ggpubr, patchwork

**Python** (see `environment/requirements.txt` for exact versions)
- dandelion v0.5.5
- scirpy v0.22.3
- scanpy, mudata, pandas, numpy, scipy, statsmodels, scikit-posthocs, matplotlib, seaborn

External tools used by Dandelion: IgBLAST, Change-O, TIgGER, BLAST+ (blastn), with the IMGT reference database.

## Input data

The scripts expect:
- A Seurat object of extracted B cells and ASCs, with donor metadata (`Sample_ID`, `severity`)
- Cell Ranger V(D)J output per sample (`filtered_contig_annotations.csv`, `filtered_contig.fasta`)

Data are not included in this repository. See **Data availability** below.

## Usage

```r
# R (from the project directory)
source("R/Bcell_ASC_dengue_analysis.R")
```

```bash
# Python
python python/BCR_repertoire_analysis.py
```

Input and output paths are set at the top of each script.

## Data availability

<!-- Update once data are deposited -->
Processed data: GEO accession GSEXXXXXX.
Raw sequencing data: available under controlled access / on reasonable request, subject to ethical approval.

## Citation

If you use this code, please cite:

> [Your Name]. *High-Resolution Characterization of B Cell Subtypes in Dengue-Infected Patients Using Single-Cell RNA Sequencing*. [Degree] thesis, [University], [Year].
> Code: https://doi.org/10.5281/zenodo.XXXXXXX

## Contact

[Your Name] – [email]

## License

This project is licensed under the MIT License. See `LICENSE` for details.
