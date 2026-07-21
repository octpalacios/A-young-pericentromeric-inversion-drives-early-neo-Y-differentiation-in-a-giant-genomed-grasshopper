#!/bin/bash -l
#SBATCH -J HiTE_Pdec
#SBATCH -o HiTE.%j.output
#SBATCH -e HiTE.%j.error
#SBATCH --mail-user=opalacios7@gmail.com
#SBATCH --mail-type=ALL
#SBATCH -t 07-00:00:00              # 5 days
#SBATCH -A uppmax2025-2-6
#SBATCH -p node
#SBATCH --cpus-per-task=20
#SBATCH -C fat

# Exit on errors, unset vars, or failed pipes
set -euo pipefail
echo "[$(date)] Job started on $HOSTNAME"

##############################
# Resources and paths
##############################
THREADS=${SLURM_CPUS_PER_TASK:-20}
SIF=/proj/snic2021-6-151/private/scripts/HiTE/hite_3.3.3.sif
#HITE_DIR=/proj/snic2021-6-151/private/scripts/HiTE/HiTE
OUTDIR=/proj/snic2021-6-151/nobackup/private/Octavio/SatDNAgrasshoopers/Pdechambrei/HiTE/HiTE_out

# Input genome
FASTA_GZ="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/YaHS_HiC_scaffolding/HiFi_ONT_primary_purge_dups_1_sca1/out_JBAT.FINAL.reordered.renamed.fa"
FASTA="${FASTA_GZ%.gz}"

##############################
# Prepare input genome
##############################
if [[ ! -f "$FASTA" ]]; then
    echo "[$(date)] Decompressing genome with pigz..."
    pigz -dk -p "$THREADS" "$FASTA_GZ"
else
    echo "[$(date)] Genome FASTA already decompressed: $FASTA"
fi

##############################
# Output directory
##############################
mkdir -p "$OUTDIR"

##############################
# Singularity bind setup
##############################
# Bind your project directory into the container.
# host_path = directory on cluster, container_path = where it appears inside container
HOST_PATH="/proj/snic2021-6-151"
CONTAINER_PATH="/proj"

##############################
# Run HiTE
##############################
echo "[$(date)] Running HiTE..."
singularity run -B ${HOST_PATH}:${CONTAINER_PATH} "$SIF" python /HiTE/main.py \
    --genome "${CONTAINER_PATH}/$(realpath --relative-to=$HOST_PATH $FASTA)" \
    --thread "$THREADS" \
    --out_dir "${CONTAINER_PATH}/$(realpath --relative-to=$HOST_PATH $OUTDIR)" \
    --plant 0 \
    --recover 1

echo "[$(date)] HiTE finished successfully."


