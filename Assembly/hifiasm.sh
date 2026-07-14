#!/bin/bash -l 
#SBATCH -J hifiasmPdec
#SBATCH -o hifiasm.output 
#SBATCH -e hifiasm.error 
#SBATCH --mail-user opalacios7@gmail.com 
#SBATCH --mail-type=ALL 
#SBATCH -t 03-00:00:00          # 3days
#SBATCH -A uppmax2025-2-6
#SBATCH -p node
#SBATCH -n 20
#SBATCH -C mem512GB

# load required modules 
ml bioinfo-tools SMRT/13.0.0.207600

# List of BAM files to convert to FASTQ
bam_files=(
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240514_130949_s1.hifi_rea
ds.bc2001.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240517_085310_s1.hifi_rea
ds.bc2001.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240528_111859_s2.hifi_rea
ds.bc2001.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240531_105139_s2.hifi_rea
ds.bc2001.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240604_130021_s2.bc2001--
bc2001.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240612_144854_s2.hifi_rea
ds.bc2002.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240618_161051_s2.hifi_rea
ds.bc2002.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240702_080013_s1.hifi_rea
ds.bc2001.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240702_080013_s1.hifi_rea
ds.bc2002.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240702_095921_s2.hifi_rea
ds.bc2001.bam"
"/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_13-28-32_ugc00356/files/pr_032/hifidata/pr_032_001/m84045_240702_095921_s2.hifi_reads.bc2002.bam"
)

# Loop over each BAM file and convert it to FASTA
for bam_file in "${bam_files[@]}"; do
    # Get the base filename without extension
    base_name=$(basename "$bam_file" .bam)

    # Run bam2fastq for each BAM file
    echo "Converting $bam_file to FASTA..."
    bam2fasta "$bam_file" --output "$base_name" -c 9 --num-threads 20
done

ml purge 

# Define all FASTA file paths
FASTQFILES="
m84045_240514_130949_s1.hifi_reads.bc2001.fasta.gz
m84045_240517_085310_s1.hifi_reads.bc2001.fasta.gz
m84045_240528_111859_s2.hifi_reads.bc2001.fasta.gz
m84045_240531_105139_s2.hifi_reads.bc2001.fasta.gz
m84045_240604_130021_s2.bc2001--bc2001.fasta.gz
m84045_240612_144854_s2.hifi_reads.bc2002.fasta.gz
m84045_240618_161051_s2.hifi_reads.bc2002.fasta.gz
m84045_240702_080013_s1.hifi_reads.bc2001.fasta.gz
m84045_240702_080013_s1.hifi_reads.bc2002.fasta.gz
m84045_240702_095921_s2.hifi_reads.bc2001.fasta.gz
m84045_240702_095921_s2.hifi_reads.bc2002.fasta.gz
herro_both_flowcells_corrected.fasta
"

# Define ONT HERRO-corrected reads FASTA file
ONT_READS="
/crex/proj/snic2021-6-151/private/DataDelivery_2024-11-20_16-03-56_ugc00357/files/op_104/analysis/op_104_001/HERRO/herro_both_flowcells_corrected.fasta
"

# Run hifiasm with HiFi reads and ONT herro-corrected reads
HiFiasm=/crex/proj/snic2021-6-151/private/scripts/hifiasm
$HiFiasm/hifiasm -o P_dechambrei.asm -t 20 $PACBIO_READS $ONT

# Get the fasta file from the generated primary cgt .gfa file 
awk '/^S/{print ">"$2;print $3}' P_dechambrei.asm.hic.hap1.p_ctg.gfa > P_dechambrei.asm.hic.hap1.p_ctg.fasta
awk '/^S/{print ">"$2;print $3}' P_dechambrei.asm.hic.hap2.p_ctg.gfa > P_dechambrei.asm.hic.hap2.p_ctg.fasta
awk '/^S/{print ">"$2;print $3}' P_dechambrei.asm.hic.p_ctg.gfa > P_dechambrei.asm.hic.p_ctg.fasta

# Get stats
ml bioinfo-tools perl_modules/5.32.1
perl /crex/proj/snic2021-6-151/private/scripts/assemblathon_stats_updated.pl P_dechambrei.asm.hic.hap1.p_ctg.fasta > P_dechambrei.asm.hic.hap1.p_ctg.fasta.stats
perl /crex/proj/snic2021-6-151/private/scripts/assemblathon_stats_updated.pl P_dechambrei.asm.hic.hap2.p_ctg.fasta > P_dechambrei.asm.hic.hap2.p_ctg.fasta.stats
perl /crex/proj/snic2021-6-151/private/scripts/assemblathon_stats_updated.pl P_dechambrei.asm.hic.p_ctg.fasta > P_dechambrei.asm.hic.p_ctg.fasta.stats

