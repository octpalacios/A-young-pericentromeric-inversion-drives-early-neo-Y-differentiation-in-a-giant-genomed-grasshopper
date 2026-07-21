#!/bin/bash -l
#SBATCH -J juicebox
#SBATCH -o juicebox.%j.out
#SBATCH -e juicebox.%j.err
#SBATCH --mail-user=opalacios7@gmail.com
#SBATCH --mail-type=ALL
#SBATCH -t 00-02:00:00
#SBATCH -A uppmax2025-2-421
#SBATCH -p pelle
#SBATCH --cpus-per-task=1   
#SBATCH --mem=120G

set -euo pipefail   # Exit on error, undefined var, or failed pipe
IFS=$'\n\t'

JUICERDIR="/proj/snic2021-6-151/private/scripts/HapHiC/utils/"

# Adjust these if running on different resources
THREADS=${SLURM_CPUS_PER_TASK:-1}
JAVA_MEM="120g"

cd /proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/Phasing/phasing_pipeline_output

ml Bazel/7.4.1-GCCcore-13.3.0-Java-21

$JUICERDIR/juicer pre -a -q 1 \
	-o hapX_out_JBAT \
	hic_diploid/hapX_HiC.filtered.bam \
	hapX_scaffolded_scaffolds_final.agp hapX.asm.renamed.fa.fai \
	>hapX_out_JBAT.log 2>&1

(java -Djava.awt.headless=true -jar -Xmx"$JAVA_MEM" $JUICERDIR/juicer_tools.1.9.9_jcuda.0.8.jar pre \
	hapX_out_JBAT.txt hapX_out_JBAT.hic.part <(cat hapX_out_JBAT.log | grep PRE_C_SIZE | awk '{print $2" "$3}')) && (mv hapX_out_JBAT.hic.part hapX_out_JBAT.hic)

echo "[INFO] Done. Load 'hapX_out_JBAT.hic' + 'hapX_out_JBAT.assembly' in Juicebox for manual curation."

###############################
# Step 5: Post-processing (after manual curation)
###############################
# Once editing is completed in Juicebox, you should have a file:
#    out_JBAT.review.assembly
# This can be used with `juicer post` along with the liftover AGP file and original FASTA.

# Example:
YAHSDIR="/proj/gimenezlab/backup/private/scripts/YaHS"
FASTA=hapX.asm.renamed.fa

"$YAHSDIR/juicer" post -o hapX_out_JBAT hapX_out_JBAT.review.assembly hapX_out_JBAT.liftover.agp "$FASTA"
# 
# This produces:
#   out_JBAT.FINAL.agp   - Final AGP file
#   out_JBAT.FINAL.fa    - Final FASTA assembly
#
# You can then calculate stats for the final assembly:
#ml bioinfo-tools perl_modules/5.26.2
#perl "$ASSEMBLATHON" out_JBAT.FINAL.fa > out_JBAT.FINAL.fa.stats
#

"$YAHSDIR/juicer" post -o hapX_out_JBAT2 hapX_out_JBAT2.review.assembly hapX_out_JBAT2.liftover.agp "$FASTA"
# 
# This produces:
#   out_JBAT2.FINAL.agp   - Final AGP file
#   out_JBAT2.FINAL.fa    - Final FASTA assembly
#





