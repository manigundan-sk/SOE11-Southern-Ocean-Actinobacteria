###############################################################################
# SOE-11 Southern Ocean water column - Script 01: raw reads -> ASV table
#
# DADA2 workflow with the parameters given in Methods (Bioinformatic analysis): processing of the paired-end Illumina MiSeq
# V3-V4 reads (second-round primers 341F/785R after the nested 243F/A3R PCR),
# SILVA 138 taxonomy, and rarefaction to 23,262 reads per sample.
#
# Input : fastq/  folder with demultiplexed paired files, e.g.
#           SOE-11-15-200m_R1.fastq.gz / SOE-11-15-200m_R2.fastq.gz
#         silva_nr99_v138.1_train_set.fa.gz (https://doi.org/10.5281/zenodo.4587955)
# Output: dada2_out/ASV_counts.csv, ASV_taxonomy.csv, ASV_relative_abundance_rarefied.csv
#         (= Tables S2 and S3 of Additional file 1), ASV_sequences.fasta, read_tracking.csv
#
# Bioconductor packages: dada2 (>= 1.14), phyloseq, Biostrings
#   if (!require("BiocManager")) install.packages("BiocManager")
#   BiocManager::install(c("dada2", "phyloseq", "Biostrings"))
###############################################################################

suppressPackageStartupMessages({ library(dada2); library(phyloseq); library(Biostrings) })

fastq_dir <- "fastq"
silva     <- "silva_nr99_v138.1_train_set.fa.gz"
out       <- "dada2_out"; dir.create(out, showWarnings = FALSE)
filt_dir  <- file.path(out, "filtered")
threads   <- TRUE                      # use all cores (set FALSE on Windows)

fnFs <- sort(list.files(fastq_dir, pattern = "_R1(_001)?\\.fastq(\\.gz)?$", full.names = TRUE))
fnRs <- sort(list.files(fastq_dir, pattern = "_R2(_001)?\\.fastq(\\.gz)?$", full.names = TRUE))
sample_names <- sub("_R1(_001)?\\.fastq(\\.gz)?$", "", basename(fnFs))
stopifnot(length(fnFs) == length(fnRs), length(fnFs) > 0)

# Read-quality profiles (inspect before filtering)
pdf(file.path(out, "quality_profiles.pdf"), width = 10, height = 6)
print(plotQualityProfile(fnFs[1:min(4, length(fnFs))])); print(plotQualityProfile(fnRs[1:min(4, length(fnRs))]))
dev.off()

# --- 1. Filter and trim: first 25 bases removed, truncation at 245 bp, maxEE = 2 (both reads)
filtFs <- file.path(filt_dir, paste0(sample_names, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_dir, paste0(sample_names, "_R_filt.fastq.gz"))
names(filtFs) <- names(filtRs) <- sample_names
filt <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, trimLeft = c(25, 25), truncLen = c(245, 245),
                      maxN = 0, maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE,
                      compress = TRUE, multithread = threads)

# --- 2. Learn error rates and denoise
errF <- learnErrors(filtFs, multithread = threads)
errR <- learnErrors(filtRs, multithread = threads)
pdf(file.path(out, "error_models.pdf")); print(plotErrors(errF, nominalQ = TRUE)); print(plotErrors(errR, nominalQ = TRUE)); dev.off()
dadaFs <- dada(filtFs, err = errF, multithread = threads)
dadaRs <- dada(filtRs, err = errR, multithread = threads)

# --- 3. Merge pairs, build sequence table, remove chimeras
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = TRUE)
seqtab  <- makeSequenceTable(mergers)
table(nchar(getSequences(seqtab)))                          # expected V3-V4 length ~ 400-430 bp
seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = threads, verbose = TRUE)
cat("Fraction of reads retained after chimera removal:", sum(seqtab_nochim) / sum(seqtab), "\n")

# --- 4. Read tracking (Results 3.2: paired-end reads and non-chimeric reads per sample)
getN <- function(x) sum(getUniques(x))
track <- data.frame(sample = sample_names, input = filt[, 1], filtered = filt[, 2],
                    denoisedF = sapply(dadaFs, getN), denoisedR = sapply(dadaRs, getN),
                    merged = sapply(mergers, getN), nonchim = rowSums(seqtab_nochim))
write.csv(track, file.path(out, "read_tracking.csv"), row.names = FALSE)
print(summary(track[, -1]))

# --- 5. Taxonomy: naive Bayesian RDP classifier against SILVA 138
taxa <- assignTaxonomy(seqtab_nochim, silva, multithread = threads, minBoot = 50)
taxa[is.na(taxa)] <- "Un_classified"
colnames(taxa) <- c("domain", "phylum", "class", "order", "family", "genus")[seq_len(ncol(taxa))]
if (!"species" %in% colnames(taxa)) taxa <- cbind(taxa, species = "Un_classified")

# --- 6. Rename sequences ASV1..ASVn (ordered by total abundance), export
ord <- order(colSums(seqtab_nochim), decreasing = TRUE)
seqs <- colnames(seqtab_nochim)[ord]
asv_ids <- paste0("ASV", seq_along(seqs))
counts <- seqtab_nochim[, ord]; colnames(counts) <- asv_ids
taxa   <- taxa[seqs, ];         rownames(taxa)   <- asv_ids
writeXStringSet(setNames(DNAStringSet(seqs), asv_ids), file.path(out, "ASV_sequences.fasta"))
write.csv(counts, file.path(out, "ASV_counts.csv"))
write.csv(taxa,   file.path(out, "ASV_taxonomy.csv"))

# --- 7. Rarefy to 23,262 reads per sample (the depth used for all downstream analyses)
ps <- phyloseq(otu_table(counts, taxa_are_rows = FALSE), tax_table(as.matrix(taxa)))
ps_rar <- rarefy_even_depth(ps, sample.size = 23262, rngseed = 2020, replace = FALSE, trimOTUs = TRUE)
rar <- as(otu_table(ps_rar), "matrix")
write.csv(rar / rowSums(rar), file.path(out, "ASV_relative_abundance_rarefied.csv"))    # = Table S2
write.csv(as(tax_table(ps_rar), "matrix"), file.path(out, "ASV_taxonomy_rarefied.csv")) # = Table S3
cat("Rarefied table:", nrow(rar), "samples x", ncol(rar), "ASVs\n")
