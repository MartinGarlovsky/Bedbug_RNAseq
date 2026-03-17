# Code

## nextflow_scripts
Shell submission scripts, `.csv` files with paths to FASTQ data on the HPC, and a `.config` file to specify run time, CPUs, and memory.

The Nextflow pipeline used was the **[nf-core/rnaseq pipeline](https://nf-co.re/rnaseq/3.14.0/)**, which was run on the **[TU Dresden HPC](https://tu-dresden.de/zih/hochleistungsrechnen/hpc?set_language=en)**.

FASTQ files are available through the Sequence Read Archive (SRA) under project accession **[PRJNA1427960](https://dataview.ncbi.nlm.nih.gov/object/PRJNA1427960)**.

---

## merge_txis.R
R script to merge `quant.sf` output from Nextflow for downstream differential gene expression analysis.

---

## map_genes_to_chromosomes.py
Python script to:

1. Extract sequences from *C. lectularius* GTF and FASTA from [NCBI]() using `gffread`.
2. Create a BLAST database from chromosome `.fasta` from  
   [Miles et al. (2025) *Journal of Heredity*](https://doi.org/10.1093/jhered/esae071).
3. BLAST genes to chromosomes.
4. Parse results.

---

## evolutionary_rates_analysis

### clean_header.py
Python script to create clean FASTA headers for input into the pipeline.

### run_full_pipeline.sh
Shell script to run the complete analysis:

1. **extract_longest_isoforms.py**
2. **run_dn_ds_pipeline.py**
   - Runs protein alignments
   - Generates codon alignments with **PAL2NAL**
   - Runs `codeml` for each ortholog pair  
     - A temporary `codeml.ctl` file is generated and overwritten for each gene (example included)

3. **parse_codeml_model0.py**  
   Python script to parse results into a `.csv` file.
