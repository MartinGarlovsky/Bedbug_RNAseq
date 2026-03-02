# Code

* nextflow_scripts: shell submission scripts, .csv files with paths to fastq data on the HPC and .config file to specify run time, CPUs and memory. The nextflow [nf-core/rnaseq pipeline](https://nf-co.re/rnaseq/3.14.0/) was run on the [TU Dresden HPC](https://tu-dresden.de/zih/hochleistungsrechnen/hpc?set_language=en). Fastq files are available through the Sequence Read Archive (SRA) under project accession [PRJNA1427960](https://dataview.ncbi.nlm.nih.gov/object/PRJNA1427960).


* merge_txis.R: R script to merge quant.sf output from nextflow for downstream differential gene expression analysis. 
