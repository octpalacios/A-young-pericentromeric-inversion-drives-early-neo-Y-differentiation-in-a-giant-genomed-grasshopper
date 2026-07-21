#!/bin/bash -l
#SBATCH -J annevoPdec
#SBATCH -o annevo.%j.output
#SBATCH -e annevo.%j.error
#SBATCH --mail-user opalacios7@gmail.com
#SBATCH --mail-type=ALL
#SBATCH -t 00-04:00:00
#SBATCH -A uppmax2025-2-421
#SBATCH -p gpu                   # haswell
#SBATCH --gpus=l40s:1            # for gpu partition --gpus=l40s:1; for haswell partition --gpus=t4
#SBATCH --mem=250G

set -euo pipefail
IFS=$'\n\t'

echo "[$(date)] Job started on $HOSTNAME"

# Resources
THREADS=${SLURM_CPUS_PER_TASK:-1}

# -----------------------------
# Load Miniconda
# -----------------------------
source /crex/proj/snic2021-6-151/private/scripts/miniconda3/bin/activate

# -----------------------------
# Create ANNEVO environment (if not already created)
# -----------------------------
if ! conda info --envs | grep -q "ANNEVO"; then
    echo "[INFO] Creating ANNEVO environment..."
    mamba create -n ANNEVO -c bioconda -c pytorch -c nvidia \
    python=3.8 \
    seqkit=2.9.0 \
    pytorch=1.10 torchvision torchaudio pytorch-cuda -y
else
    echo "[INFO] ANNEVO environment already exists, skipping creation."
fi

# -----------------------------
# Activate environment
# -----------------------------
set +u
conda activate ANNEVO
set -u

# -----------------------------
# Install  pyhton dependencies
# -----------------------------
# Go to ANNEVO folder
#cd /crex/proj/snic2021-6-151/private/scripts/
# Clone the ANNEVO repository into this directory
#git clone https://github.com/xjtu-omics/ANNEVO.git

ANNEVO_DIR="/crex/proj/snic2021-6-151/private/scripts/ANNEVO"
#cd "$ANNEVO_DIR"

# Install Python dependencies
#pip install -r requirements.txt

# Input FASTA (compressed or decompressed)
FASTA_BASE="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/YaHS_HiC_scaffolding/HiFi_ONT_primary_purge_dups_1_sca1/out_JBAT.FINAL.reordered.renamed.fa"
WORKDIR="$(dirname "$FASTA_BASE")"

if [[ -f "${FASTA_BASE}.gz" ]]; then
    FASTA_GZ="${FASTA_BASE}.gz"
    FASTA="${FASTA_BASE}"
    if [[ ! -f "$FASTA" ]]; then
        echo "[$(date)] Decompressing genome with pigz..."
        pigz -dk -p "${THREADS}" "$FASTA_GZ"
    fi
elif [[ -f "$FASTA_BASE" ]]; then
    FASTA="$FASTA_BASE"
    echo "[$(date)] Genome FASTA already decompressed: $FASTA"
else
    echo "[$(date)] ERROR: No FASTA file found (neither .fa nor .fa.gz)"
    exit 1
fi


# Script 1 — GPU node:
cd /crex/proj/snic2021-6-151/nobackup/private/Octavio/SatDNAgrasshoopers/Pdechambrei/ANNEVO

PREDICTION_OUT="prediction_result/P_dechambrei"
MODEL="/crex/proj/snic2021-6-151/private/scripts/ANNEVO/ANNEVO_model/ANNEVO_Insecta.pt"

mkdir -p "$PREDICTION_OUT"

echo "[INFO] Running ANNEVO prediction (GPU)..."
python "$ANNEVO_DIR/prediction.py" \
    --genome "$FASTA" \
    --model_path "$MODEL" \
    --model_prediction_path "$PREDICTION_OUT/model_prediction.h5" \
    --batch_size 4

echo "[INFO] Prediction finished. Output: $PREDICTION_OUT/model_prediction.h5"
