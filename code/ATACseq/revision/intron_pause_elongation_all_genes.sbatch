#!/bin/bash
#SBATCH --job-name=intron_pause
#SBATCH --account=siwase99
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=4:00:00
#SBATCH --mail-user=priggle@umich.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --output=results/ATACseq/RNA_correlation/intronic_pausing_all_genes/logs/intron_pause-%j.out
#SBATCH --error=results/ATACseq/RNA_correlation/intronic_pausing_all_genes/logs/intron_pause-%j.err

# Submit from the repository root (2025_rai1_hNeuron_public_atac/):
#   mkdir -p results/ATACseq/RNA_correlation/intronic_pausing_all_genes/logs
#   sbatch code/ATACseq/revision/intron_pause_elongation_all_genes.sbatch
# N_CORES in the R script follows --cpus-per-task. Each core reads one chromosome
# of a ~10 GB BAM at a time, so raise --mem if you raise --cpus-per-task.
# Per-sample reads are cached in .../intronic_pausing_all_genes/cache, so re-runs skip BAM parsing.

set -euo pipefail
# Purge modules inherited from the submitting shell (e.g. R/4.6.0 + Rtidyverse);
# otherwise Rtidyverse's gcc-15 Rcpp stays on the library path and fails to load.
module purge
module load R/4.4.3
unset R_LIBS R_LIBS_SITE

Rscript code/ATACseq/revision/intron_pause_elongation_all_genes.R
