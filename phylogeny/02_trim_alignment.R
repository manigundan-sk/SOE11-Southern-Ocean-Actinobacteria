###############################################################################
# Phylogeny step 3: trim the MAFFT alignment to the region shared by the sequences
#
# Input : output/alignment_mafft.fasta
# Output: output/alignment_trimmed.fasta (957 positions in the published analysis)
#
# Rule: keep the block between the first and last alignment column in which
# >= 80% of sequences have a base, and within that block drop columns in which
# more than 50% of sequences have a gap. Base R only; run from phylogeny/.
###############################################################################
x <- readLines("output/alignment_mafft.fasta"); h <- grep("^>", x)
aln <- mapply(function(a, b) paste(x[a:b], collapse = ""), h + 1, c(h[-1] - 1, length(x)))
names(aln) <- sub("^>(\\S+).*$", "\\1", x[h])
m <- do.call(rbind, strsplit(toupper(aln), ""))
cover <- colMeans(m != "-")
block <- range(which(cover >= 0.8))
keep  <- seq(block[1], block[2]); keep <- keep[cover[keep] >= 0.5]
trim  <- apply(m[, keep, drop = FALSE], 1, paste, collapse = "")
writeLines(paste0(">", names(trim), "\n", trim), "output/alignment_trimmed.fasta")
cat("Alignment:", ncol(m), "columns ->", length(keep), "positions retained\n")
