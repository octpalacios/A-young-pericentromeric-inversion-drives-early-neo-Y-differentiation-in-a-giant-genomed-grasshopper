#!/bin/bash -l 
#SBATCH -J fcs 
#SBATCH -o fcs.output 
#SBATCH -e fcs.error 
#SBATCH --mail-user opalacios7@gmail.com 
#SBATCH --mail-type=ALL 
#SBATCH -t 00-00:10:00                   
#SBATCH -A uppmax2025-2-6
#SBATCH -p core               
#SBATCH -n 1

ml bioinfo-tools python3/3.12.7

DB=/proj/snic2021-6-151/private/scripts/FCS-GX
FASTA=pr_032_Pdec.ab8k.plus_corrected.hifiasm0.20.0.default.bp.p_ctg.fasta
TAXID=109886   #P.pedestris
FCS=/proj/snic2021-6-151/private/scripts/FCS-GX
export FCS_DEFAULT_IMAGE=/proj/snic2021-6-151/private/scripts/FCS-GX/fcs-gx.sif

### Run FCS-GX (I ran this in galaxy)
python3 $FCS/fcs.py screen genome --fasta $FASTA \
 --out-dir ./gx_out/ \
 --gx-db $DB \
 --tax-id $TAXID \
 --debug

### Clean the genome
##1. Perform cleaning actions on input genome: By default this will exclude sequences (EXCLUDE in action report), trim sequences (TRIM), and hardmask sequences at internal contaminants (FIX):
#cat $FASTA | python3 $FCS/fcs.py clean genome \
# --action-report fcs_gx_report.txt \
# --output assembly.clean.fasta \
# --contam-fasta-out assembly.contam.fasta

##2.Split on internal contaminants instead of masking:
sed 's/FIX/SPLIT/g' pr_032_Podisma_pedestris.ab8k.plus_corrected.hifiasm0.20.0.default.bp.p_ctg.109886.taxonomy.rpt > assembly.431949.fcs_gx_report.split.txt
cat $FASTA | python3 $FCS/fcs.py clean genome \
 --action-report assembly.431949.fcs_gx_report.split.txt \
 --output pr_032_Pdec.ab8k.plus_corrected.hifiasm0.20.0.default.bp.p_ctg.clean.fasta \
 --contam-fasta-out assembly.contam.fasta

