#!/bin/bash -l 
#SBATCH -J tideclusterPdec
#SBATCH -o tidecluster.output 
#SBATCH -e tidecluster.error 
#SBATCH --mail-user opalacios7@gmail.com 
#SBATCH --mail-type=ALL 
#SBATCH -t 00-10:00:00 
#SBATCH -A uppmax2025-2-6
#SBATCH -p core
#SBATCH -n 10

# Run TideCluster
#source /crex/proj/snic2021-6-151/private/scripts/miniconda3/bin/activate
##mamba create -n tidecluster -c conda-forge -c bioconda -c petrnovak tidecluster
#conda activate tidecluster
#FASTA=/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/YaHS_HiC_scaffolding/HiFi_ONT_primary_purge_dups_1_sca1/out_JBAT.FINAL.reordered.renamed.fa

# simpli run all steps at once
#TideCluster.py run_all -c 10 -pr Pdec_sat -f $FASTA

#conda deactivate
#conda deactivate

##############################################################################################################################################
# ================== TideCluster2RM =================
##############################################################################################################################################

# Script to process the output of TideCluster to produce a consensus library (Lore script) 

#ml bioinfo-tools python

# monomers
#python /crex/proj/snic2021-6-151/private/scripts/TideCluster2RM.py Pdec_sat_tarean_report.tsv -m > Pdec_sat_consensus_monomers_library.fasta

# dimers
#python /crex/proj/snic2021-6-151/private/scripts/TideCluster2RM.py Pdec_sat_tarean_report.tsv > Pdec_sat_consensus_dimers_library.fasta

#######################################################################
# ================== BLAST =================
#######################################################################

ml bioinfo-tools blast/2.15.0+ gnuparallel/20230422 SeqKit/2.4.0

# ================= SETTINGS =================
QUERY_FILE="Pdec_sat_consensus_monomers_library.fasta"
EVALUE="1e-10"
TOTAL_THREADS=10
CHUNKS=$TOTAL_THREADS
OUTPUT_FILE="${QUERY_FILE}.blastn.tsv"
FILTERED_FILE="${QUERY_FILE}.blastn.filtered.tsv"

# ================= SPLIT QUERY =================
echo "Splitting $QUERY_FILE into $CHUNKS chunks..."
seqkit split -p $CHUNKS "$QUERY_FILE"
CHUNK_DIR="${QUERY_FILE}.split"


# ================= RUN BLAST IN PARALLEL =================
echo "Running BLAST in parallel..."
ls "$CHUNK_DIR"/*.fasta | \
parallel -j $CHUNKS "blastn -task megablast \
    -query {} \
    -db nt \
    -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore stitle' \
    -evalue $EVALUE \
    -num_threads 1 \
    -max_target_seqs 5 \
    -out {}.blastn.tsv"


# ================= MERGE RESULTS =================
echo "Merging results into $OUTPUT_FILE..."
cat "$CHUNK_DIR"/*.blastn.tsv > "$OUTPUT_FILE"

# ================= CLEAN UP =================
echo "Removing intermediate files..."
rm -r "$CHUNK_DIR"

echo "Done! Results saved to $OUTPUT_FILE"


# ================= FILTER RESULTS =================
echo "Filtering results (80% identity, 80% coverage, >=80bp overlap)..."
awk '($3 >= 80) && ($4 >= 80) && (($4/$5 >= 0.8) || ($4/$6 >= 0.8))' "$OUTPUT_FILE" > "$FILTERED_FILE"

echo "Done!"
echo "Raw results:     $OUTPUT_FILE"
echo "Filtered results: $FILTERED_FILE"


###############################################################################################
# == rename all files (and folders) in that directory so that the prefix VvP24XY_sat becomes tc ==
###############################################################################################
#for f in Pdec_sat*; do mv "$f" "tc${f#Pdec_sat}"; done


###############################################################################################
# ======== ranames the sat_consensus_dimers_library.fasta to use in RepeatMasker =========== 
###############################################################################################

# Keep one line per unique value in column 1, choosing the line that has the highest value in column 12 (bit score), but only among those lines that also have the highest value in column 3 (percent identity)
awk -F'\t' '
{
    id = $1
    pid = $3
    bits = $12

    # Track order of first appearance
    if (!(id in order))
        order[++n] = id

    # Keep highest percent identity; break ties with bit score
    if (!(id in best_pid) || pid > best_pid[id] || (pid == best_pid[id] && bits > best_bits[id])) {
        best_pid[id] = pid
        best_bits[id] = bits
        line[id] = $0
    }
}
END {
    for (i = 1; i <= n; i++)
        print line[order[i]]
}' Pdec_sat_consensus_monomers_library.fasta.blastn.filtered.tsv \
| awk -F'\t' '!seen[$1]++' | less -S

# If no blast hit was found, just modified the lib like this:
#sed -i 's/^>/&Pdec-/' Pdec_sat_consensus_dimers_library.fasta
#sed -E -i 's/^(>)([^#]+)#Satellite$/\1\2#Satellite\/\2/' Pdec_sat_consensus_dimers_library.fasta

# If blast hit was found, then manualy replace some FASTA headers in the "Asim_sat_consensus_dimers_library.fasta" to add annotation
cat <<'EOF' > mapping.sed
s/^>TRC_1#Satellite/>TRC_1#Satellite\/Pkan_b-chr10/
s/^>TRC_7#Satellite/>TRC_7#Satellite\/SruSat04-301/
s/^>TRC_34#Satellite/>TRC_34#Satellite\/Pkan_b-chr37/
s/^>TRC_45#Satellite/>TRC_45#snRNA\/U1_snRNA/
s/^>TRC_48#Satellite/>TRC_48#rRNA\/5S_rRNA/
s/^>TRC_165#Satellite/>TRC_165#snRNA\/U2_snRNA/
s/^>TRC_380#Satellite/>TRC_380#snRNA\/U2_snRNA/
s/^>TRC_419#Satellite/>TRC_419#rRNA\/5S_rRNA/
EOF

sed -E -f mapping.sed Pdec_sat_consensus_dimers_library.fasta \
 > Pdec_sat_consensus_dimers_library_renamed.fasta

# Finally modify the lib to replace the species name like this:
sed -i 's/^>/&Pdec-/' Pdec_sat_consensus_dimers_library_renamed.fasta
sed -E -i 's/^(>)([^#]+)#Satellite$/\1\2#Satellite\/\2/' Pdec_sat_consensus_dimers_library_renamed.fasta



