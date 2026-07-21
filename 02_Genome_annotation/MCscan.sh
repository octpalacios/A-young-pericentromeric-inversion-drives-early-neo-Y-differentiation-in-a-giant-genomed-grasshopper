#!/bin/bash -l
#SBATCH -J MCscan
#SBATCH -o mcscan.%j.out
#SBATCH -e mcscan.%j.err
#SBATCH --mail-user=opalacios7@gmail.com
#SBATCH --mail-type=ALL
#SBATCH -t 0-03:00:00                 # 1 day runtime (adjust as needed)
#SBATCH -A uppmax2025-2-6
#SBATCH -p core
#SBATCH -n 8                          # Use 8 cores for better performance

# ================================================
#   MCscan pipeline for pairwise synteny analysis
#   Author: Octavio Palacios
#   Last updated: 2025-10-17
# ================================================

# -----------------------------
# 1. Load required modules
# -----------------------------
ml bioinfo-tools AGAT/1.3.2

# -----------------------------
# 2. Input arguments
# -----------------------------
# Usage: sbatch script_mcscan.sh PREFIX1 PREFIX2
set -euo pipefail
IFS=$'\n\t'

PREFIX1=${1:-Sgreg}
PREFIX2=${2:-Pdec}

# -----------------------------
# 3. File paths
# -----------------------------
Sgreg="/crex/proj/snic2021-6-151/private/Octavio/Genomes/S_gregaria/GCF_023897955.1_iqSchGreg1.2_genomic.fna"
Pdec="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/YaHS_HiC_scaffolding/HiFi_ONT_primary_purge_dups_1_sca1/out_JBAT.FINAL.reordered.renamed.fa"

SgregGFF="/crex/proj/snic2021-6-151/private/Octavio/Genomes/S_gregaria/GCF_023897955.1_iqSchGreg1.2_genomic.gff"
PdecGFF="/crex/proj/snic2021-6-151/nobackup/private/Octavio/P_dechambrei/ANNEVO/Pdechambrei.annevo.gff"

# -----------------------------
# 4. Extract CDS sequences
# -----------------------------
echo "Extracting CDS sequences..."
agat_sp_extract_sequences.pl \
    --gff "$SgregGFF" \
    --fasta "$Sgreg" \
    --type cds \
    --out "${PREFIX1}.cds.fa"

agat_sp_extract_sequences.pl \
    --gff "$PdecGFF" \
    --fasta "$Pdec" \
    --type cds \
    --out "${PREFIX2}.cds.fa"

# -----------------------------
# 5. Prepare conda environment
# -----------------------------
CONDA_BASE="/crex/proj/snic2021-6-151/private/scripts/miniconda3"
source "${CONDA_BASE}/bin/activate"

# Ensure jcvi environment exists
if ! conda env list | grep -q "jcvi"; then
    echo "Creating jcvi environment..."
    conda create -y -n jcvi -c conda-forge -c bioconda jcvi
fi

# -----------------------------
# 6. Convert GFF to BED
# -----------------------------
echo "Converting GFF to BED..."
conda activate jcvi

python3 -m jcvi.formats.gff bed --type=mRNA "$SgregGFF" --primary_only -o "${PREFIX1}.bed"
python3 -m jcvi.formats.gff bed --type=transcript "$PdecGFF" --primary_only -o "${PREFIX2}.bed"

# -----------------------------
# 7. Format FASTA for JCVI
# -----------------------------
echo "Formatting FASTA files..."
python3 -m jcvi.formats.fasta format "${PREFIX1}.cds.fa" "${PREFIX1}.cds"
python3 -m jcvi.formats.fasta format "${PREFIX2}.cds.fa" "${PREFIX2}.cds"

# -----------------------------
# 8. Run pairwise synteny
# -----------------------------
echo "Running MCscan ortholog analysis..."
python3 -m jcvi.compara.catalog ortholog "${PREFIX1}" "${PREFIX2}" --cpus 8 --no_strip_names

# Optional: Reciprocal best hits (1:1 orthologs)
#echo "Filtering for 1:1 orthologs (C-score ≥ 0.99)..."
#python3 -m jcvi.compara.catalog ortholog "${PREFIX1}" "${PREFIX2}" --cpus 8 --cscore 0.99 --no_strip_names

# -----------------------------
# 9. Visualization
# -----------------------------
echo "Generating dotplot..."
python3 -m jcvi.graphics.dotplot "${PREFIX1}.${PREFIX2}.anchors"

echo "Analyzing synteny depth..."
python3 -m jcvi.compara.synteny depth --histogram "${PREFIX1}.${PREFIX2}.anchors"

echo "Screening synteny blocks..."
python3 -m jcvi.compara.synteny screen --simple \
    "${PREFIX1}.${PREFIX2}.anchors" "${PREFIX1}.${PREFIX2}.anchors.new"

echo "Generating karyotype map..."
python3 -m jcvi.graphics.karyotype seqids layout -o "${PREFIX1}.${PREFIX2}.karyotype.pdf"

# If you want to apply your sed substitution (s/^/g*/g, which prepends b* (blue color) to the start of a line ending with a hyphen -) only on lines that also contain "chr_neo-X"
sed '/chr_neo-X/ { /-$/ s/^/b*/ }' Sgreg.Pdec.anchors.simple > Sgreg.Pdec.anchors.simple.inv

python3 -m jcvi.graphics.karyotype seqids layout -o "${PREFIX1}.${PREFIX2}.karyotype.2.pdf"

conda deactivate
conda deactivate

# -----------------------------
# 10. Cleanup
# -----------------------------
echo "Cleaning up temporary files..."
rm -f "${PREFIX1}.${PREFIX2}.last.filtered"

echo "MCscan pipeline completed successfully!"



