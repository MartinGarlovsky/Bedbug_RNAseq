# Analysis and Code for Bedbug Postmating Transcriptomics

This repository contains the analysis scripts used in the study: **"Novel female reproductive organ differentiates postmating transcriptional response to insemination versus arrival of sperm in bedbugs."**

------------------------------------------------------------------------

## Repository Structure

### `code/` contains scripts used for genomic and bioinformatic analyses.

### `analysis/` contains R scripts used to perform statistical analyses.

These scripts require raw data available from the **Open Access
Repository of Saxon Universities ([OPARA](https://opara.zih.tu-dresden.de/home))**: [DOI: https://doi.org/10.25532/OPARA-1133](https://doi.org/10.25532/OPARA-1133)

------------------------------------------------------------------------

## Analysis Workflow

Run the scripts in the `analysis/` directory in the following order. Users should download the raw data and update file paths in the scripts accordingly. Outputs from each step should be saved to an `output/` directory for use
in downstream analyses.

1.  **MSL_sperm_counts.R**\
    Quantifies sperm counts in the mesospermalege after mating

2.  **MSL-LRT_sperm_presence.R**\
    Quantifies sperm presence/absence in mesospermalege and lower reproductive tract

3.  **tissue_specificity.R**\
    Analyse tissue-specific expression patterns in unmated tissues.

4.  **pmr_script.R**\
    Analyse postmating transcriptional responses in the mesospermalege and lower reproductive tract.

5.  **topGO_results.R**\
    Performs Gene Ontology enrichment analyses.

6.  **af3_interaction-results.R**\
    Analyses predicted protein interactions derived from AlphaFold3 results.

------------------------------------------------------------------------
