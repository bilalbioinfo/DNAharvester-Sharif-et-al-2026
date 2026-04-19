#!/bin/bash

#!/bin/bash -le

#SBATCH -A naiss2025-22-1155
#SBATCH --job-name=merge_reads
#SBATCH --partition=shared
#SBATCH --cpus-per-task=2
#SBATCH --time=10:00:00
#SBATCH --output=slurm_output/slurm_merge_%j.out
#SBATCH --error=slurm_output/slurm_merge_%j.out

# ============================================================
# Build Kraken2 DB from a concatenated GCF FASTA file (k=30)
# Starting point: you already have a single FASTA with all
# GCF (RefSeq) representative genomes from GTDB
# ============================================================

# output_dir=/cfs/klemming/projects/supr/sllstore2017093/dnaharvester/2_test_run_sim/1_data/databases/kraken2_gtdb/

# DB_NAME="kraken2_gtdb_db"
# KMER_SIZE=30
# THREADS=64
# INPUT_FASTA="/cfs/klemming/projects/snic/sllstore2017093/dnaharvester/2_test_run_sim/1_data/gargammel_input_2/bact/gtdb_bacteria_r226_GCF.fna"

# cd $output_dir



# ============================================================
# STEP 1: Download NCBI taxonomy
# ============================================================
# Since your genomes are GCF (RefSeq) accessions, they already
# exist in NCBI taxonomy — so we use the standard NCBI taxonomy.


# export KRAKEN2_USE_FTP=1
# kraken2-build --download-taxonomy --db $DB_NAME

# This downloads names.dmp, nodes.dmp, and accession2taxid maps
# into ${DB_NAME}/taxonomy/

# ============================================================
# STEP 2: Check your FASTA headers
# ============================================================
# Kraken2 needs headers it can map to taxids. Look at your headers:

# head -5 $INPUT_FASTA | grep "^>"

# Typical GTDB genomic FASTA headers look like:
#   >GCF_000123456.1_ASM12345v1_genomic ...
# or per-contig:
#   >NZ_CP012345.1 Some description

# Kraken2 uses the accession (first word after >) to look up the
# taxid via the nucl_accession2taxid file downloaded in Step 1.
# RefSeq contig accessions (e.g., NZ_CP012345.1, NC_000913.3)
# are already in that mapping — so they should work directly.

# If your headers use genome-level accessions (GCF_XXXXXXX)
# instead of contig accessions, you need to fix them (see Step 2b).

# # ============================================================
# # STEP 2b: (If needed) Fix headers with kraken:taxid
# # ============================================================
# # If the accession2taxid lookup fails for your headers, you can
# # explicitly add taxid to each header using kraken:taxid format.

# # First, get the assembly_summary to map GCF accessions to taxids:
# wget -O assembly_summary.txt \
#     https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt

# wget -O assembly_summary_archaea.txt \
#     https://ftp.ncbi.nlm.nih.gov/genomes/refseq/archaea/assembly_summary.txt

# cat assembly_summary.txt assembly_summary_archaea.txt > assembly_summary_all.txt

# # Extract GCF accession -> taxid mapping (columns 1 and 6)
# awk -F'\t' '$1 !~ /^#/ {print $1, $6}' assembly_summary_all.txt > gcf_to_taxid.tsv

# # Add kraken:taxid to each header in your FASTA
# # This script looks for GCF_ in the header and adds the taxid
# awk 'BEGIN {
#     while ((getline line < "gcf_to_taxid.tsv") > 0) {
#         split(line, a, " ")
#         # Store with and without version
#         taxid[a[1]] = a[2]
#         split(a[1], b, ".")
#         taxid[b[1]] = a[2]
#     }
# }
# /^>/ {
#     header = $0
#     # Try to extract GCF accession from the header
#     match(header, /GCF_[0-9]+\.[0-9]+/)
#     if (RSTART > 0) {
#         acc = substr(header, RSTART, RLENGTH)
#     } else {
#         match(header, /GCF_[0-9]+/)
#         acc = substr(header, RSTART, RLENGTH)
#     }
#     if (acc in taxid) {
#         sub(/^>/, ">kraken:taxid|" taxid[acc] "|", header)
#     }
#     print header
#     next
# }
# { print }
# ' $INPUT_FASTA > gcf_kraken_ready.fna

# INPUT_FASTA="gcf_kraken_ready.fna"

# # Verify some headers look correct:
# grep "^>" $INPUT_FASTA | head -10
# # Should show: >kraken:taxid|12345|GCF_000123456.1 ...

# # Count how many headers got a taxid vs missed:
# echo "With taxid:"
# grep -c "^>kraken:taxid" $INPUT_FASTA
# echo "Without taxid (will be unclassified):"
# grep "^>" $INPUT_FASTA | grep -cv "kraken:taxid"

# ============================================================
# STEP 3: Add the FASTA to the Kraken2 library
# ============================================================

# sbatch \
#   -A naiss2025-22-1155 \
#   --job-name=create_kraken2_db \
#   --partition=shared \
#   --cpus-per-task="$THREADS" \
#   --time=12:00:00 \
#   --output=slurm_output/slurm_%j.out \
#   --error=slurm_output/slurm_%j.out \
#   --export=ALL,output_dir="$output_dir",DB_NAME="$DB_NAME",INPUT_FASTA="$INPUT_FASTA",THREADS="$THREADS" \
# <<'EOF'
# #!/bin/bash -le

# ml PDC kraken2
# cd "$output_dir"
# kraken2-build --add-to-library "$INPUT_FASTA" --db "$DB_NAME" --threads "$THREADS"
# EOF


# ============================================================
# STEP 4: Build the database with k=30
# ============================================================


# sbatch \
#   -A naiss2025-22-1155 \
#   --job-name=create_kraken2_db \
#   --partition=main \
#   --cpus-per-task=64 \
#   --mem=300GB \
#   --time=1-00:00:00 \
#   --output=slurm_output/slurm_%j.out \
#   --error=slurm_output/slurm_%j.out \
#   --export=ALL,output_dir="$output_dir",DB_NAME="$DB_NAME" \
# <<'EOF'
# #!/bin/bash -le

# ml PDC kraken2
# cd "$output_dir"

# time kraken2-build --build --db $DB_NAME \
#   --kmer-len 30 \
#   --minimizer-len 27 \
#   --minimizer-spaces 6 \
#   --threads 64
# EOF

# ============================================================
# STEP 5: Clean up intermediate files (optional)
# ============================================================
# ml PDC kraken2
# kraken2-build --clean --db $DB_NAME

# printf "All DONE .....!\n"