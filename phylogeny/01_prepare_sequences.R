###############################################################################
# Phylogeny step 1: prepare the 16S rRNA gene sequences for alignment
#
# Input : input/isolates_16S_GenBank.fasta     26 isolate sequences (GenBank)
#         input/type_strains_16S_RefSeq.fasta  23 closest type strains (NCBI RefSeq
#                                              16S type-material collection, PRJNA33175)
# Output: output/isolates_trimmed.fasta  isolate sequences named by accession, with
#                                        poly-T / poly-A sequencing artefacts removed
#         output/all_sequences.fasta     isolates + type strains (input to MAFFT)
#
# Three isolate records (OP168105, OP168107, OP168116) start with a run of T/A/N
# (and OP168105 / OP168116 end with a poly-A tail); these low-quality ends are
# removed before alignment. Base R only; run from the phylogeny/ folder.
###############################################################################
read_fasta <- function(f) {
  x <- readLines(f); h <- grep("^>", x)
  seqs <- mapply(function(a, b) paste(x[a:b], collapse = ""), h + 1, c(h[-1] - 1, length(x)))
  setNames(toupper(seqs), sub("^>(\\S+).*$", "\\1", x[h]))
}
write_fasta <- function(s, f) writeLines(paste0(">", names(s), "\n", s), f)

iso <- read_fasta("input/isolates_16S_GenBank.fasta")
names(iso) <- sub("\\.\\d+$", "", names(iso))                  # OP168111.1 -> OP168111
iso <- sub("^[TAN]{12,}", "", iso)                             # leading poly-T/A artefacts
iso <- sub("A{8,}$", "", iso)                                  # trailing poly-A artefacts
ref <- read_fasta("input/type_strains_16S_RefSeq.fasta")
stopifnot(length(iso) == 26, length(ref) == 23)

dir.create("output", showWarnings = FALSE)
write_fasta(iso, "output/isolates_trimmed.fasta")
write_fasta(c(iso, ref), "output/all_sequences.fasta")
cat("Isolate lengths after trimming:", paste(range(nchar(iso)), collapse = "-"), "bp\n")
