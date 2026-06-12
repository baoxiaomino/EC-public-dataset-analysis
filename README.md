# EC-public-dataset-analysis

This repository contains code and documentation for the analysis of public transcriptomic and single-cell RNA-seq datasets related to endothelial cells, shear stress, ADCY4, cAMP signaling, vascular inflammation, and atherosclerosis.

## Repository contents

This repository includes the following files:

* `Code for public data.R`
  R script used for public dataset analysis, including GEO RNA-seq dataset processing notes, PRJNA646233 scRNA-seq analysis, endothelial cell annotation, ADCY4 expression analysis, and cAMP signaling pathway ssGSEA analysis.

* `VENN.xlsx`
  Excel file containing the gene lists used for the intersection analysis shown in Figure 1C.

## Public datasets

The public RNA-seq datasets were obtained from the NCBI Gene Expression Omnibus:

* GSE160611: HAECs exposed to disturbed flow or unidirectional flow
* GSE83476: HCAECs exposed to disturbed flow or unidirectional flow
* GSE147036: HUVECs exposed to unidirectional flow or static conditions
* GSE92506: HUVECs exposed to disturbed flow or unidirectional flow

The public scRNA-seq dataset was obtained from the NCBI BioProject/SRA database:

* PRJNA646233

PRJNA646233 contains single-cell RNA-seq data from mouse carotid luminal digestion cells after partial carotid ligation, including RCA and LCA samples at 2 days and 2 weeks.

## DEG screening and intersection analysis

Differentially expressed genes from public GEO datasets were screened using GEO2R:

https://www.ncbi.nlm.nih.gov/geo/geo2r/

For the Figure 1C intersection analysis, genes were selected according to both statistical significance and biological direction in response to shear stress. The gene sets included:

1. Downregulated genes in HAECs under disturbed flow versus unidirectional flow for 24 h from GSE160611.
2. Downregulated genes in HCAECs under disturbed flow versus unidirectional flow for 24 h from GSE83476.
3. Upregulated genes in HUVECs under unidirectional flow versus static conditions for 72 h from GSE147036.
4. Downregulated endothelial genes in the LCA versus RCA at 2 weeks from PRJNA646233.
5. Genes annotated in the KEGG cAMP signaling pathway.

The Venn intersection was generated using the online Venn diagram tool:

https://www.bic.ac.cn/EVenn/

The gene lists used for the Venn analysis are provided in `VENN.xlsx`.

## scRNA-seq analysis

For PRJNA646233, downstream Seurat analysis was performed using processed 10x Genomics-compatible feature-barcode matrices. The raw FASTQ files are publicly available from NCBI BioProject/SRA.

FASTQ files can be downloaded and converted using the NCBI SRA Toolkit:

https://github.com/ncbi/sra-tools/wiki/HowTo:-fasterq-dump

FASTQ-to-count-matrix processing can be performed using the standard Cell Ranger count workflow:

https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/running-pipelines/cr-gex-count

Due to file size limitations, raw FASTQ files, processed 10x matrices, and large Seurat RDS objects are not included in this repository.

## Software

The analyses were performed mainly in R using packages including:

* Seurat
* future
* ggplot2
* ggpubr
* harmony
* KEGGREST
* GSVA
* dplyr

Package versions can be checked using `sessionInfo()`.

## Data availability

All public datasets used in this analysis are available from GEO or NCBI BioProject/SRA under the accession numbers listed above. The analysis code and gene lists used for the intersection analysis are provided in this repository. Large raw data files and processed 10x matrices are not included due to file size limitations.

