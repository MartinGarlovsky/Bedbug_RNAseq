#!/bin/bash
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=8:00:00
#SBATCH --job-name=cimex_pmr
#SBATCH --output=/data/horse/ws/maga112d-bedbug_rnaseq/postmating_response/cimex-pmr-rnaseq-17102024-%A_%a.out
#SBATCH --error=/data/horse/ws/maga112d-bedbug_rnaseq/postmating_response/cimex-pmr-rnaseq-17102024-%A_%a.err

module load release/23.04 Java/17.0.4

/home/maga112d/nextflow run nf-core/rnaseq --input /data/horse/ws/maga112d-bedbug_rnaseq/postmating_response/cimex_pmr_samples_17-Oct-2024.csv --outdir /data/horse/ws/maga112d-bedbug_rnaseq/postmating_response/NF_OUT/ --gtf /home/maga112d/cimex_ncbi/GCF_000648675.2/genomic.gtf --fasta /home/maga112d/cimex_ncbi/GCF_000648675.2/GCF_000648675.2_Clec_2.1_genomic.fna --igenomes_ignore --genome null -profile singularity -c /home/maga112d/ahmed_nextflow.config
