# Code

* nextflow_scripts: shell submission scripts, .csv files with paths to fastq data on the HPC and .config file to specify run time, CPUs and memory. The nextflow [nf-core/rnaseq pipeline](https://nf-co.re/rnaseq/3.14.0/) was run on the [TU Dresden HPC](https://tu-dresden.de/zih/hochleistungsrechnen/hpc?set_language=en). 

* merge_txis.R: R script to merge quant.sf output from nextflow for downstream differential gene expression analysis. 
