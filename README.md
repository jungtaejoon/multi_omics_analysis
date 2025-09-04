# multi_omics_analysis# Integrative Multi-omics Analysis of Hanwoo Steers

This repository contains the R script used for the integrative multi-omics analysis in the manuscript: "Integrative Multi-omics Analysis of Host Genetics, Rumen Transcriptome and Microbiome to Identify Biomarkers for Body Weight in Hanwoo Steers".

## Script Description

The `script.R` script performs the following analyses:
1.  Loads and preprocesses phenotype, SNP, rumen transcriptome, and microbiome data.
2.  Identifies differentially expressed genes and microbes between high and low body weight groups.
3.  Utilizes sPLS-DA and DIABLO for feature selection and integration of multi-omics data.
4.  Generates plots and tables to summarize the results.

## Instructions for Use

1.  **Prerequisites**: Ensure you have R and the following R libraries installed. You can install them using `install.packages("package_name")`. A full list of required libraries can be found at the top of the script.

2.  **Data**: Place the required data files in a `data` subfolder within the project directory. The script uses relative paths, so the directory structure should be maintained.

3.  **Running the script**:
    * Open `script.R` in RStudio or your preferred R environment.
    * Set the working directory to the project folder using `setwd()`.
    * Modify the file paths in the "Setup" section if your data is located elsewhere.
    * Run the entire script.

## Results

The script will generate a `results` folder containing all the output tables and plots from the analysis, organized into a subfolder named with the date of the analysis run.