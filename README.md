# ASD-Microbiome-16S-Analysis
Sex-specific gut microbiota dysbiosis in males with Autism Spectrum Disorder
# Sex-specific gut microbiota dysbiosis in males with Autism Spectrum Disorder

This repository contains the R source code and processed datasets used for the analysis and figure generation in the research article:

> **Title:** Sex-specific gut microbiota dysbiosis in males with Autism Spectrum Disorder: insights from 16S rRNA microarray and functional network analysis  
> **Authors:** Jiaying Zeng†, Wenxuan Li†, et al.

## File Descriptions

The following files are included in this repository to ensure reproducibility of the study results:

### 1. Source Code
* **`asd_allcode.R`**: The main R script containing the complete analysis workflow. It includes:
    * Data loading and preprocessing.
    * Alpha and Beta diversity analysis.
    * Differential abundance analysis (LEfSe preparation).
    * WGCNA network construction.
    * Random Forest classification model.
    * Code for generating Figures 1-5.

### 2. Data Files
* **`matrix_otu_altered.csv`**: The processed OTU (Operational Taxonomic Unit) abundance table derived from 16S rRNA microarray data.
    * Rows: Samples
    * Columns: Taxa/OTUs
* **`env_combined_noquestionarie.csv`**: Clinical metadata and phenotypic information for the study cohort.
    * Includes: Grouping information (ASD/Control), Age, and clinical scores (CARS, ABC, etc.).
    * *Note: All personal identifiable information has been removed.*
* **`matrix_altered.csv`**: The normalized or transformed data matrix used for downstream statistical analysis and network inference.

## Usage

To reproduce the analysis:

1.  Download all files to a local directory.
2.  Open `asd_allcode.R` in RStudio.
3.  Set your working directory to the folder containing the downloaded files:
    ```r
    setwd("path/to/your/folder")
    ```
4.  Ensure the required R packages (e.g., `microeco`, `WGCNA`, `randomForest`, `ggplot2`) are installed.
5.  Run the script line by line.

## Citation

If you use this code or data, please cite our paper (citation details to be updated upon publication).
