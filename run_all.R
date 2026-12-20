###############################################################################
# Reproduce all statistics (Results, Table 3, Tables S5-S13) and Figures 2-6.
# Run from the repository root, e.g. in R:  setwd("path/to/SOE11-Southern-Ocean-Actinobacteria"); source("run_all.R")
# Before the first run:                     source("install_packages.R")
#
# The ASV table (Additional file 1: Tables S2, S3) is the input; R/01_dada2_asv_table.R
# (raw reads -> ASV table) and phylogeny/run_phylogeny.sh (Fig. 6c tree) are run
# separately because they need the raw sequencing reads / external programs.
###############################################################################
source("R/02_statistical_analysis.R", echo = FALSE)   # -> results/
source("R/03_figures_2-6.R", echo = FALSE)            # -> figures/
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
