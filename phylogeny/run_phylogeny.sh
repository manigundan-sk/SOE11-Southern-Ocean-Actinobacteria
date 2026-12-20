#!/usr/bin/env bash
###############################################################################
# 16S rRNA gene phylogeny of the 26 isolates and their closest type strains (Fig. 6c)
#
# Requirements (versions used in the manuscript):
#   R (>= 4.1), MAFFT v7.505, IQ-TREE v2.0.7 (command iqtree2), BLAST+ v2.12.0
#   e.g. conda install -c bioconda mafft=7.505 iqtree=2.0.7 blast=2.12.0
#
# Usage (from the repository root):  bash phylogeny/run_phylogeny.sh
# Outputs are written to phylogeny/output/
###############################################################################
set -euo pipefail
cd "$(dirname "$0")"
THREADS=${THREADS:-4}

# 1. Name sequences by accession and remove poly-T/A sequencing artefacts
Rscript 01_prepare_sequences.R

# 2. Multiple alignment (MAFFT L-INS-i, single thread: multithreaded runs can give a slightly different alignment)
mafft --quiet --maxiterate 1000 --localpair --adjustdirection \
      output/all_sequences.fasta > output/alignment_mafft.fasta

# 3. Trim to the shared region (957 positions in the published analysis)
Rscript 02_trim_alignment.R

# 4. Maximum-likelihood tree: ModelFinder (BIC) + 1,000 ultrafast bootstraps (+ 1,000 SH-aLRT)
#    The published tree (output/soe11.treefile) selected TIM3+F+I+G4. Bootstrap values can
#    differ by a few percent between runs; a seed is set here for repeatability.
iqtree2 -s output/alignment_trimmed.fasta -m MFP -B 1000 -alrt 1000 -T AUTO -ntmax "$THREADS" \
        -seed 20200301 --prefix output/soe11_rerun -redo -quiet

# 5. Closest type strain and % identity for each isolate (Table 2)
makeblastdb -in input/type_strains_16S_RefSeq.fasta -dbtype nucl -out output/type_strains_db > /dev/null
blastn -query output/isolates_trimmed.fasta -db output/type_strains_db \
       -outfmt "6 qseqid sseqid pident length qlen" -max_target_seqs 5 -max_hsps 1 \
       > output/blastn_isolates_vs_type_strains.tsv
Rscript 03_closest_type_strains.R

echo "Done. Tree: phylogeny/output/soe11_rerun.treefile (published tree: phylogeny/output/soe11.treefile)"
