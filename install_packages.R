# CRAN packages for R/02 and R/03 (tested with R 4.3.3)
cran <- c("readxl", "dplyr", "tidyr", "vegan", "permute", "openxlsx",
          "ggplot2", "patchwork", "svglite", "systemfonts", "ape", "phangorn")
new <- cran[!cran %in% rownames(installed.packages())]
if (length(new)) install.packages(new)

# Bioconductor packages, needed only for R/01_dada2_asv_table.R (raw reads -> ASV table)
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("dada2", "phyloseq", "Biostrings"))
