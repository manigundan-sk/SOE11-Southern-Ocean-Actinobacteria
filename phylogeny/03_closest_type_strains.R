###############################################################################
# Phylogeny step 5: closest type strain and % 16S rRNA gene similarity per isolate
# (Table 2 of the manuscript)
#
# Input : output/blastn_isolates_vs_type_strains.tsv  (BLASTn, outfmt 6, see run_phylogeny.sh)
#         input/isolates_16S_GenBank.fasta, input/type_strains_16S_RefSeq.fasta (names)
# Output: output/closest_type_strains.csv
###############################################################################
hdr <- function(f) { h <- grep("^>", readLines(f), value = TRUE)
  setNames(sub("^>\\S+\\s*", "", h), sub("\\.\\d+$", "", sub("^>(\\S+).*$", "\\1", h))) }
iso <- hdr("input/isolates_16S_GenBank.fasta")
ref <- hdr("input/type_strains_16S_RefSeq.fasta")
b <- read.delim("output/blastn_isolates_vs_type_strains.tsv", header = FALSE,
                col.names = c("isolate", "type_strain", "identity", "aligned_length", "isolate_length"))
b$type_strain <- sub("^ref\\|([^|]+)\\|$", "\\1", b$type_strain)   # BLAST may report ref|ACC|
b <- b[order(b$isolate, -b$identity), ]
best <- b[!duplicated(b$isolate), ]
out <- data.frame(
  GenBank_accession       = best$isolate,
  GenBank_record          = iso[best$isolate],
  Closest_type_strain     = sub(" \\(type strain\\).*$", "", ref[best$type_strain]),
  Type_strain_accession   = best$type_strain,
  Identity_percent        = round(best$identity + 1e-9, 2),        # round half up
  Aligned_length_bp       = best$aligned_length,
  Species_level_98.65     = best$identity >= 98.65)
out <- out[match(names(iso), out$GenBank_accession), ]
write.csv(out, "output/closest_type_strains.csv", row.names = FALSE)
print(out[, c(1, 3, 5)], row.names = FALSE)
