#!/bin/bash
#SBATCH --job-name=pb_vs_bulk
#SBATCH --account=siwase99
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --mail-user=priggle@umich.edu
#SBATCH --mail-type=END, FAIL              
#SBATCH --output=results/scRNAseq/pseudobulk_vs_bulk/logs/pb_vs_bulk-%j.out
#SBATCH --error=results/scRNAseq/pseudobulk_vs_bulk/logs/pb_vs_bulk-%j.err

# Submit from the repository root (2025_rai1_hNeuron_public_atac/):
#   mkdir -p results/scRNAseq/pseudobulk_vs_bulk/logs
#   sbatch code/scRNAseq/pseudobulk_vs_bulk_concordance.sbatch
# Cell filter (see script header): PB_CELL_FILTER=none (published, default) or qc
# (nFeature_RNA > 500 & percent.mt < 15; outputs in pseudobulk_vs_bulk_cellqc/):
#   sbatch --export=ALL,PB_CELL_FILTER=qc code/scRNAseq/pseudobulk_vs_bulk_concordance.sbatch
# Peak memory is a few GB (Cell Ranger matrices are streamed in blocks of cells).

set -euo pipefail
module load singularity

SIF=../symlink_rai1_hesc/single_cell_env_0.12.0.sif
PB_CELL_FILTER=${PB_CELL_FILTER:-none}

# --cleanenv and R_LIBS_USER keep packages in ~/R (built for a different R) out
# of the container; otherwise DESeq2 fails to load.
singularity exec --cleanenv --env R_LIBS_USER=/nonexistent,PB_CELL_FILTER=${PB_CELL_FILTER} \
  -B /nfs/turbo/umms-siwase \
  "$SIF" Rscript code/scRNAseq/pseudobulk_vs_bulk_concordance.R
