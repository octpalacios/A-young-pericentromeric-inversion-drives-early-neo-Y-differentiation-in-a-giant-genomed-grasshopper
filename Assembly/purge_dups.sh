#!/bin/bash -l 
#SBATCH -J purge_dups 
#SBATCH -o purge_dups.output                      # File to which STDOUT will be written
#SBATCH -e purge_dups.error                       # File to which STDERR will be written
#SBATCH --mail-user opalacios7@gmail.com          # Email to send notifications to
#SBATCH --mail-type=ALL                           # Type of email notification- BEGIN,END,FAIL,ALL
#SBATCH -t 01-00:00:00                            # Runtime in DD-HH:MM:SS
#SBATCH -A uppmax2025-2-6                         # Project name
#SBATCH -p core                                   # Partition to submit to
#SBATCH -n 10                                   # Cores Used for the job

# Define all FASTA file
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

# Genome
FASTA=P_dechambrei.HiFi.ONT.p_ctg.clean.fasta

ml bioinfo-tools purge_dups/1.2.6

# Step 1. 
# Run minimap2 to align pacbio data and generate paf files, then calculate read depth histogram and base-level read depth. For PacBio CCS reads commands are as follows (~4d to map everything):
minimap2 -t 16 -I 100G -d ref.mmi $FASTA  

for i in $FASTQFILES
do
    minimap2 -t 10 -x map-hifi ref.mmi $i | pigz -9 -kc -p 10 > "${i}.aln.paf.gz"
done


# Run minimap2 to align ont data and generate paf files, then calculate read depth histogram and base-level read depth.
pbcstat *aln.paf.gz   # (produces PB.base.cov and PB.stat files)
mv PB.base.cov PB.base.1.cov
mv PB.cov.wig PB.cov.1.wig
mv PB.stat PB.1.stat
calcuts PB.1.stat > cutoffs1 2>calcults1.log

# Generate a coverage histogram by running hist_plot.py. It will produce a histogram png image file to choose cutoffs for low coverage, low point between the two peaks, and high coverage. Then rewrite the cutoffs if needed (it takes ~3h).
ml bioinfo-tools gcc python3
python3 /sw/bioinfo/purge_dups/1.2.6/rackham/scripts/hist_plot.py PB.base.1.cov PB.base.cov.1.png

# Step 2. Split an assembly and do a self-self alignment. Commands are following (it requires -C fat and ~12h):
split_fa $FASTA > assembly.fasta.split
minimap2 -t 20 -I 100G -d ref.mmi.split assembly.fasta.split
minimap2 -t 20 -xasm5 -DP assembly.fasta.split assembly.fasta.split | pigz -9 -kc -p 20 > assembly.fasta.split.self.paf.gz

# Step 3. Purge haplotigs and overlaps with the following command.
purge_dups -2 -T cutoff1_rewrited -c PB.base.1.cov assembly.fasta.split.self.paf.gz > dups.1.bed 2> purge_dups1.log

# Step 4. Get purged primary and haplotig sequences from draft assembly (Step 3 and 5 take ~5h to complete).
get_seqs -e dups.1.bed $FASTA
mv purged.fa P_dechambrei.HiFi.ONT.p_ctg.clean.purged1.fasta
mv hap.fa hap1.fa
# Notice this command will only remove haplotypic duplications at the ends of the contigs. If you also want to remove the duplications in the middle, please remove -e option at your own risk, it may delete false positive duplications. For more options, please refer to get_seqs -h.
rm *aln.paf.gz ref.mmi ref.mmi.split

ml bioinfo-tools perl_modules/5.32.1
FASTA1=P_dechambrei.HiFi.ONT.p_ctg.clean.purged1.fasta
ml bioinfo-tools perl_modules/5.32.1
perl /crex/proj/snic2021-6-151/private/scripts/assemblathon_stats_updated.pl $FASTA1 > $FASTA1.stats

#####
ml bioinfo-tools purge_dups/1.2.6

# Step 5. Merge hap.fa and *purged1.hap.fa and redo the above steps to get a decent haplotig set.
cat P_dechambrei.HiFi.ONT.p_ctg.clean.purged1.fasta hap1.fa > P_dechambrei.HiFi.ONT.p_ctg.clean.purged1.fasta.hap.fa
FASTA=P_dechambrei.HiFi.ONT.p_ctg.clean.purged1.fasta.hap.fa

minimap2 -t 20 -I 100G -d ref.mmi2 $FASTA    # it needs -C fat

for i in $FASTQFILES
do
    minimap2 -t 10 -x map-hifi ref.mmi2 $i | pigz -9 -kc -p 10 > "${i}.aln2.paf.gz"
done

pbcstat *.aln2.paf.gz   # (produces PB.base.cov and PB.stat files)
mv PB.base.cov PB.base.2.cov
mv PB.cov.wig PB.cov.2.wig
mv PB.stat PB.2.stat
calcuts PB.2.stat > cutoffs2 2>calcults2.log

# ml bioinfo-tools gcc python3 (it takes ~4h)
hist_plot.py -c cutoffs2 PB.base.2.cov PB.base.2.cov.png

# Step 2. Split an assembly and do a self-self alignment. Commands are following (it requires -C fat and ~12h)
split_fa $FASTA > assembly.fasta.split2
minimap2 -t 20 -I 100G -d ref.mmi.split2 assembly.fasta.split2
minimap2 -t 20 -xasm5 -DP assembly.fasta.split2 assembly.fasta.split2 | pigz -9 -kc -p 20 > assembly.fasta.split.self2.paf.gz

# Step 3. Purge haplotigs and overlaps with the following command (it requires -C fat):.
purge_dups -2 -T cutoffs2 -c PB.base.2.cov assembly.fasta.split.self2.paf.gz > dups.2.bed 2> purge_dups2.log
purge_dups -2 -T cutoff2_rewrited -c PB.base.2.cov assembly.fasta.split2.self.paf.gz > dups.2.bed 2> purge_dups2.log

# Step 4. Get purged primary and haplotig sequences from draft assembly.
get_seqs -e dups.2.bed $FASTA
mv purged.fa P_dechambrei.HiFi.ONT.p_ctg.clean.purged2.fasta
mv hap.fa hap2.fa

ml bioinfo-tools perl_modules/5.32.1
FASTA=P_dechambrei.HiFi.ONT.p_ctg.clean.purged2.fasta
perl /crex/proj/snic2021-6-151/private/scripts/assemblathon_stats_updated.pl $FASTA > $FASTA.stats

