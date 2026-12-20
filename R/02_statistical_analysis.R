###############################################################################
# SOE-11 Southern Ocean water column - depth comparison & actinobacterial core
# Script 02: all statistical analyses reported in the manuscript
#
# Input : data/Additional_file_1.xlsx  (Additional file 1 of the article; sheets
#           "Table S1" = hydrochemistry, "Table S2" = ASV relative abundance
#           (rarefied to 23,262 reads per sample), "Table S3" = SILVA 138 taxonomy)
# Output: results/ (CSV of every result table),
#         results/Tables_S5-S13_from_R.xlsx and results/analysis_objects.RData
# Run from the repository root:  source("R/02_statistical_analysis.R")
#
# Results reproduced: hydrography and nutrients; sequencing output and alpha
# diversity; beta diversity (PERMANOVA, ANOSIM, PCoA; station-blocked tests);
# phylum composition; core microbiome, shared/unique ASVs and IndVal;
# actinobacterial community structure; Table 3 (Spearman correlations).
#
# Permutation p-values depend on the random seed and may differ from the
# manuscript in the third decimal place; test statistics (F, R2, chi2, rho)
# are deterministic and identical.
#
# R >= 4.1; packages: readxl, dplyr, tidyr, vegan (>= 2.6), permute, openxlsx
###############################################################################

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr)
  library(vegan); library(permute); library(openxlsx)
})
set.seed(2026)

in_xlsx <- "data/Additional_file_1.xlsx"
outdir  <- "results"
dir.create(outdir, showWarnings = FALSE)
DEPTHS  <- c("Surface", "DCM", "200 m")
NPERM   <- 4999
save_csv <- function(x, name) write.csv(x, file.path(outdir, paste0(name, ".csv")), row.names = FALSE)

# =============================================================================
# 1. Import data
# =============================================================================
# Each sheet: title in row 1, blank row 2, column names in row 3, notes below the data
read_tab <- function(sheet) {
  x <- as.data.frame(read_excel(in_xlsx, sheet = sheet, skip = 2, .name_repair = "minimal"))
  x[!is.na(x[[1]]) & rowSums(!is.na(x)) > 1, , drop = FALSE]      # drop the note rows
}
s2 <- read_tab("Table S2")
ra <- as.matrix(s2[, -1]); rownames(ra) <- s2[[1]]                  # samples x ASVs (proportions)

s3 <- read_tab("Table S3")
tax <- s3[, -1]; names(tax) <- tolower(names(tax)); rownames(tax) <- s3[[1]]; tax <- tax[colnames(ra), ]

# sample metadata parsed from sample names, e.g. "SOE-11-15-200m", "SOE11-2-DCM"
meta <- data.frame(
  sample  = rownames(ra),
  station = sub("^SOE-?11-(\\d+)-.*$", "\\1", rownames(ra)),
  depth   = sub("^.*-(Surface|DCM|200m)$", "\\1", rownames(ra))
)
meta$depth   <- factor(ifelse(meta$depth == "200m", "200 m", meta$depth), levels = DEPTHS)
meta$station <- factor(meta$station)
rownames(meta) <- meta$sample

# Table S2 holds relative abundances of a table rarefied to 23,262 reads/sample;
# multiply back to recover the integer counts
RAREFY_DEPTH <- 23262
counts <- round(ra * RAREFY_DEPTH)
stopifnot(all(rowSums(counts) == RAREFY_DEPTH))
ra100 <- ra * 100                                                    # percentages

act <- rownames(tax)[tax$phylum == "Actinobacteriota"]               # 151 actinobacterial ASVs
cat("Samples:", nrow(counts), " ASVs:", ncol(counts),
    " Bacteria:", sum(tax$domain == "Bacteria"), " Archaea:", sum(tax$domain == "Archaea"),
    " Actinobacterial ASVs:", length(act), "\n")

# Hydrochemistry (Table S1): one row per sample
s1 <- read_tab("Table S1")
names(s1) <- c("station_name", "lat", "lon", "depth", "depth_m", "NO3_NO2", "NO2", "SiO4", "PO4", "pH")
s1 <- s1 %>% mutate(across(c(depth_m, NO3_NO2, NO2, SiO4, PO4, pH), as.numeric),
                    station = sub("^SOE-?11-(\\d+)$", "\\1", station_name))

# =============================================================================
# 2. Section 3.1 - nutrients by depth (mean +/- SD)
# =============================================================================
nutr_summary <- s1 %>% group_by(depth = factor(depth, DEPTHS)) %>%
  summarise(across(c(NO3_NO2, NO2, SiO4, PO4, pH), list(mean = mean, sd = sd)), .groups = "drop")
print(nutr_summary, width = Inf); save_csv(nutr_summary, "S3.1_nutrients_by_depth")

# =============================================================================
# 3. Per-sample metrics (Table S5)
# =============================================================================
phylum <- t(rowsum(t(ra100), tax$phylum))                           # samples x phyla (%)
alpha <- data.frame(
  meta,
  observed         = rowSums(counts > 0),
  shannon          = diversity(counts, "shannon"),
  actino_pct       = rowSums(ra100[, act]),
  actino_asvs      = rowSums(counts[, act] > 0),
  actino_reads     = rowSums(counts[, act]),
  dominant_phylum  = colnames(phylum)[apply(phylum, 1, which.max)]
)
alpha$pielou        <- alpha$shannon / log(alpha$observed)
alpha$actino_rank   <- apply(-phylum, 1, rank, ties.method = "min")["Actinobacteriota", ]
alpha$actino_subset <- alpha$actino_reads >= 900
save_csv(alpha, "S5_per_sample_metrics")

# Section 3.2 descriptive statistics (mean +/- SD, ranges)
alpha %>% group_by(depth) %>%
  summarise(obs_min = min(observed), obs_max = max(observed), obs_mean = mean(observed), obs_sd = sd(observed),
            H_mean = mean(shannon), H_sd = sd(shannon), .groups = "drop") %>% print()

# =============================================================================
# 4. Paired (station-blocked) alpha-diversity tests (Table S6)
# =============================================================================
wide <- function(v) {
  w <- alpha %>% select(station, depth, value = all_of(v)) %>%
    pivot_wider(names_from = depth, values_from = value)
  m <- as.matrix(w[, DEPTHS]); rownames(m) <- w$station; m
}
pairs <- list(c("Surface", "DCM"), c("Surface", "200 m"), c("DCM", "200 m"))
alpha_tests <- lapply(c(observed = "observed", shannon = "shannon", pielou = "pielou",
                        actino_pct = "actino_pct", actino_asvs = "actino_asvs"), function(v) {
  m  <- wide(v)
  fr <- friedman.test(m)
  pw <- sapply(pairs, function(p) suppressWarnings(wilcox.test(m[, p[1]], m[, p[2]], paired = TRUE)$p.value))
  data.frame(metric = v,
             t(sapply(DEPTHS, function(d) sprintf("%.2f (%.2f-%.2f)", median(m[, d]),
                                                  quantile(m[, d], .25), quantile(m[, d], .75)))),
             friedman_chi2 = unname(fr$statistic), friedman_p = fr$p.value,
             wilcox_surf_dcm = pw[1], wilcox_surf_200 = pw[2], wilcox_dcm_200 = pw[3],
             check.names = FALSE)
})
alpha_tests <- bind_rows(alpha_tests); print(alpha_tests); save_csv(alpha_tests, "S6_alpha_paired_tests")

# =============================================================================
# 5. Beta diversity: PERMANOVA, ANOSIM, PCoA (Table S7, Fig. 2c; the partial PCoA is computed for reference only)
# =============================================================================
bc  <- vegdist(ra, method = "bray")
jac <- vegdist(counts > 0, method = "jaccard", binary = TRUE)
meta$libtype <- factor(ifelse(alpha$actino_pct > 50, "actino", "other"))

perm_tab <- function(fit, term, label, dist) {
  i <- which(rownames(fit) == term)
  data.frame(distance = dist, model = label, pseudo_F = fit$F[i], R2 = fit$R2[i],
             df = paste(fit$Df[i], fit$Df[rownames(fit) == "Residual"], sep = ","), p = fit$`Pr(>F)`[i])
}
blocked <- function(n_blocks) how(nperm = NPERM, blocks = n_blocks)
res_perm <- list()
for (dn in c("Bray-Curtis", "Jaccard")) {
  D <- if (dn == "Bray-Curtis") bc else jac
  # (a) depth ignoring station (as in the original analysis)
  f1 <- adonis2(D ~ depth, data = meta, permutations = NPERM)
  # (b) depth after station, permutations restricted within station
  f2 <- adonis2(D ~ station + depth, data = meta, by = "terms", permutations = blocked(meta$station))
  # (c) as (b) with library type (Actinobacteriota > 50% of reads) as covariate
  f3 <- adonis2(D ~ station + libtype + depth, data = meta, by = "terms", permutations = blocked(meta$station))
  # (d) station
  f4 <- adonis2(D ~ station, data = meta, permutations = 999)
  res_perm[[length(res_perm) + 1]] <- rbind(
    perm_tab(f1, "depth", "Depth only (unrestricted permutations)", dn),
    perm_tab(f2, "depth", "Depth | Station (permutations within station)", dn),
    perm_tab(f3, "depth", "Depth | Station + library type", dn),
    perm_tab(f4, "station", "Station (unrestricted)", dn))
  # (e) pairwise depth contrasts, station-blocked, BH-adjusted
  pw <- lapply(pairs, function(p) {
    keep <- meta$depth %in% p; mm <- droplevels(meta[keep, ])
    Dk <- as.dist(as.matrix(D)[keep, keep])
    fk <- suppressMessages(adonis2(Dk ~ station + depth, data = mm, by = "terms", permutations = blocked(mm$station)))
    perm_tab(fk, "depth", paste("Pairwise", p[1], "vs", p[2], "| Station"), dn)
  })
  pw <- bind_rows(pw); pw$p_BH <- p.adjust(pw$p, "BH")
  res_perm[[length(res_perm) + 1]] <- pw
}
perm_all <- bind_rows(res_perm); print(perm_all); save_csv(perm_all, "S7_PERMANOVA")

# ANOSIM (reported in Section 3.3)
an_depth   <- anosim(bc, meta$depth,   permutations = 9999)
an_station <- anosim(bc, meta$station, permutations = 9999)
cat(sprintf("ANOSIM depth R = %.3f p = %.4f; station R = %.3f p = %.4f\n",
            an_depth$statistic, an_depth$signif, an_station$statistic, an_station$signif))

# Mean within-depth Bray-Curtis dissimilarity
bcm <- as.matrix(bc)
sapply(DEPTHS, function(d) { i <- meta$depth == d; x <- bcm[i, i]; mean(x[upper.tri(x)]) }) %>% print()

# PCoA (Fig. 2c) and partial PCoA after removing the station effect (Fig. 2d)
gower <- function(D) { A <- -0.5 * as.matrix(D)^2; n <- nrow(A); J <- diag(n) - 1 / n; J %*% A %*% J }
pcoa_from_G <- function(G) {
  e <- eigen(G, symmetric = TRUE)
  list(points = sweep(e$vectors[, 1:2], 2, sqrt(e$values[1:2]), "*"),
       var_pct = 100 * e$values[1:2] / sum(e$values[e$values > 0]))
}
pcoa_bc <- pcoa_from_G(gower(bc))
Xs  <- model.matrix(~ station, meta)
Rs  <- diag(nrow(Xs)) - Xs %*% solve(crossprod(Xs)) %*% t(Xs)
pcoa_partial <- pcoa_from_G(Rs %*% gower(bc) %*% Rs)
cat("PCoA % variance:", round(pcoa_bc$var_pct, 1), "| partial PCoA:", round(pcoa_partial$var_pct, 1), "\n")
ord <- data.frame(meta[, c("sample", "station", "depth")],
                  PCo1 = pcoa_bc$points[, 1], PCo2 = pcoa_bc$points[, 2],
                  pPCo1 = pcoa_partial$points[, 1], pPCo2 = pcoa_partial$points[, 2])
save_csv(ord, "Fig2_ordination_scores")

# =============================================================================
# 6. Table 3 - Spearman correlations with hydrochemistry
# =============================================================================
env <- alpha %>% mutate(station = as.character(station), depth = as.character(depth)) %>%
  left_join(s1 %>% select(station, depth, depth_m, NO3_NO2, NO2, SiO4, PO4, pH), by = c("station", "depth"))
tab3 <- expand.grid(metric = c("observed", "shannon", "actino_pct"),
                    variable = c("depth_m", "NO3_NO2", "NO2", "SiO4", "PO4", "pH"), stringsAsFactors = FALSE)
tab3[, c("rho", "p")] <- t(mapply(function(a, b) {
  ct <- suppressWarnings(cor.test(env[[a]], env[[b]], method = "spearman", exact = FALSE))
  c(ct$estimate, ct$p.value) }, tab3$metric, tab3$variable))
print(tab3); save_csv(tab3, "Table3_spearman")

# =============================================================================
# 7. Section 3.4 - phylum composition and bimodal Actinobacteriota
# =============================================================================
phy_mean       <- sort(colMeans(phylum), decreasing = TRUE)
phy_depth_mean <- aggregate(phylum, by = list(depth = meta$depth), FUN = mean)
print(round(phy_mean, 2)); save_csv(phy_depth_mean, "S3.4_phylum_mean_by_depth")
cat("Libraries with >=98.7% Actinobacteriota:", sum(alpha$actino_pct >= 98.7),
    " | <2% Actinobacteriota:", sum(alpha$actino_pct < 2), "\n")

# =============================================================================
# 8. Section 3.5 - core microbiome (Tables S8, S9)
# =============================================================================
core_members <- function(prev_thr) setNames(lapply(DEPTHS, function(d) {
  sub <- counts[meta$depth == d, , drop = FALSE]
  colnames(sub)[colMeans(sub > 0) >= prev_thr] }), DEPTHS)
core_summary <- bind_rows(lapply(c(0.7, 0.8, 0.9, 1.0), function(thr) {
  cm <- core_members(thr)
  rows <- lapply(DEPTHS, function(d) {
    ids <- cm[[d]]; a_ids <- intersect(ids, act); sub <- ra100[meta$depth == d, , drop = FALSE]
    core_ab <- mean(rowSums(sub[, ids, drop = FALSE])); act_ab <- mean(rowSums(sub[, a_ids, drop = FALSE]))
    data.frame(threshold = paste0(">=", thr * 100, "%"), depth = d, core_ASVs = length(ids),
               actino_core_ASVs = length(a_ids), actino_share_ASVs = 100 * length(a_ids) / length(ids),
               core_RA = core_ab, actino_core_RA = act_ab, actino_share_RA = 100 * act_ab / core_ab,
               core_phyla = paste(names(table(tax[ids, "phylum"])), table(tax[ids, "phylum"]), collapse = "; "))
  })
  shared <- Reduce(intersect, cm)
  rbind(bind_rows(rows), data.frame(threshold = paste0(">=", thr * 100, "%"), depth = "Shared by all three depths",
        core_ASVs = length(shared), actino_core_ASVs = length(intersect(shared, act)),
        actino_share_ASVs = 100 * length(intersect(shared, act)) / max(1, length(shared)),
        core_RA = NA, actino_core_RA = NA, actino_share_RA = NA, core_phyla = NA))
}))
print(core_summary); save_csv(core_summary, "S8_core_summary")

cm80 <- core_members(0.8)
core_asvs <- bind_rows(lapply(DEPTHS, function(d) {
  sub <- ra100[meta$depth == d, cm80[[d]], drop = FALSE]
  data.frame(depth = d, ASV = colnames(sub), tax[colnames(sub), c("phylum", "class", "order", "family", "genus")],
             prevalence_n10 = colSums(sub > 0), mean_RA = colMeans(sub), median_RA = apply(sub, 2, median))
})) %>% arrange(factor(depth, DEPTHS), desc(mean_RA))
save_csv(core_asvs, "S9_core_ASVs_80pct")

prev30 <- colMeans(counts > 0) * 100; mean30 <- colMeans(ra100)
cat("ASVs present in all 30 samples:", paste(names(prev30)[prev30 == 100], collapse = ", "), "\n")

# =============================================================================
# 9. Shared / unique ASVs among depths (Table S10, Fig. 4d)
# =============================================================================
present <- lapply(setNames(DEPTHS, DEPTHS), function(d) colnames(counts)[colSums(counts[meta$depth == d, ] > 0) > 0])
combos <- list("Surface only" = "Surface", "DCM only" = "DCM", "200 m only" = "200 m",
               "Surface & DCM only" = c("Surface", "DCM"), "Surface & 200 m only" = c("Surface", "200 m"),
               "DCM & 200 m only" = c("DCM", "200 m"), "All three depths" = DEPTHS)
shared_tab <- bind_rows(lapply(names(combos), function(k) {
  inn <- combos[[k]]; out <- setdiff(DEPTHS, inn)
  s <- Reduce(intersect, present[inn]); if (length(out)) s <- setdiff(s, unlist(present[out]))
  data.frame(set = k, ASVs = length(s), actino_ASVs = length(intersect(s, act)),
             actino_pct = 100 * length(intersect(s, act)) / max(1, length(s)))
}))
print(shared_tab); save_csv(shared_tab, "S10_shared_unique_ASVs")

# =============================================================================
# 10. Indicator ASVs (IndVal.g, permutations within station; Table S11)
#     Equivalent to indicspecies::multipatt(ra, meta$depth, func = "IndVal.g", duleg = TRUE,
#                                            control = how(nperm = 1999, blocks = meta$station))
# =============================================================================
indval_g <- function(X, g) {
  lv <- levels(g)
  M  <- sapply(lv, function(k) colMeans(X[g == k, , drop = FALSE]))      # ASV x group mean abundance
  Bm <- sapply(lv, function(k) colMeans(X[g == k, , drop = FALSE] > 0))  # ASV x group fidelity
  A  <- M / pmax(rowSums(M), .Machine$double.eps)
  IV <- A * Bm
  list(iv = apply(IV, 1, max), group = lv[apply(IV, 1, which.max)])
}
keep <- colSums(counts > 0) >= 3
X <- ra100[, keep]
iv0 <- indval_g(X, meta$depth)
NP_IV <- 1999; ge <- numeric(ncol(X))
ctrl <- how(nperm = NP_IV, blocks = meta$station)
permset <- shuffleSet(nrow(X), control = ctrl)
for (k in seq_len(nrow(permset))) ge <- ge + (indval_g(X, meta$depth[permset[k, ]])$iv >= iv0$iv)
indval <- data.frame(ASV = colnames(X), indicator_depth = iv0$group, IndVal = iv0$iv,
                     p = (ge + 1) / (nrow(permset) + 1), tax[colnames(X), c("phylum", "class", "order", "family", "genus")])
indval$q_BH <- p.adjust(indval$p, "BH")
indval_sig <- indval %>% filter(p < 0.05) %>% arrange(indicator_depth, desc(IndVal))
print(indval_sig); save_csv(indval_sig, "S11_indicator_ASVs")

# =============================================================================
# 11. Section 3.6 - actinobacterial community structure
# =============================================================================
# 11a. Class / order / family / genus summaries (% of total community; pooled % of actinobacterial reads)
for (lvl in c("class", "order", "family", "genus")) {
  tt <- t(rowsum(t(ra100[, act]), tax[act, lvl]))
  cat("\n--", lvl, "(% of total community; overall mean and by depth)\n")
  print(round(rbind(overall = colMeans(tt), aggregate(tt, list(meta$depth), mean)[, -1] %>% as.matrix() %>%
                      `rownames<-`(DEPTHS)), 2))
}
gen_pooled <- rowsum(counts[, act], meta$depth)                      # depth x ASV read sums
gen_pooled <- t(rowsum(t(gen_pooled), tax[act, "genus"]))
print(round(100 * gen_pooled / rowSums(gen_pooled), 1))              # % of actinobacterial reads per depth
cat("Genus-assigned share of actinobacterial reads (%):",
    round(100 * sum(counts[, act][, tax[act, "genus"] != "Unclassified"]) / sum(counts[, act]), 1), "\n")

# 11b. Friedman tests for the four depth-enriched genera (Fig. 5c)
gen_all <- t(rowsum(t(ra100[, act]), tax[act, "genus"]))
fig5c <- bind_rows(lapply(c("Sva0996 marine group", "Nocardioides", "Pseudonocardia", "Brachybacterium"), function(g) {
  m <- tapply(gen_all[, g], list(meta$station, meta$depth), sum)[, DEPTHS]
  fr <- friedman.test(m); data.frame(genus = g, chi2 = unname(fr$statistic), p = fr$p.value)
}))
print(fig5c); save_csv(fig5c, "Fig5c_friedman")

# 11c. Actinobacterial fraction: the 16 samples with >= 900 actinobacterial reads.
#      Composition is expressed as % of each sample's actinobacterial reads (deterministic).
#      Bray-Curtis PERMANOVA uses these proportions; the Jaccard (presence/absence) test needs
#      equal read depth, so it is repeated on 100 rarefactions to the smallest library (922 reads)
#      and the median statistics are reported.
act_counts <- counts[alpha$actino_subset, act]
N_ACT <- min(rowSums(act_counts))                                    # 922 reads
act_rel <- act_counts / rowSums(act_counts) * 100
am <- droplevels(meta[rownames(act_counts), ])
cat("Actinobacterial subset: n =", nrow(act_counts), "samples; smallest library =", N_ACT, "reads\n")
f_bc <- adonis2(vegdist(act_rel, "bray") ~ depth, data = am, permutations = NPERM)
jac_rar <- t(replicate(100, {
  r <- rrarefy(act_counts, N_ACT)
  f <- adonis2(vegdist(r > 0, "jaccard", binary = TRUE) ~ depth, data = am, permutations = 999)
  c(F = f$F[1], R2 = f$R2[1], p = f$`Pr(>F)`[1]) }))
act_perm <- rbind(
  perm_tab(f_bc, "depth", "Depth (actinobacterial fraction, proportions)", "Bray-Curtis"),
  data.frame(distance = "Jaccard", model = "Depth (actinobacterial fraction, median of 100 rarefactions to 922 reads)",
             pseudo_F = median(jac_rar[, "F"]), R2 = median(jac_rar[, "R2"]), df = "2,13", p = median(jac_rar[, "p"])))
act_perm$p_BH <- NA
print(act_perm); save_csv(act_perm, "S7b_PERMANOVA_actino_fraction")
cat("Jaccard p across rarefactions (5th-95th percentile):", round(quantile(jac_rar[, "p"], c(.05, .95)), 3), "\n")

lineage <- ifelse(tax[act, "genus"] != "Unclassified", tax[act, "genus"],
                  ifelse(tax[act, "family"] != "Unclassified", paste("Unclassified", tax[act, "family"]),
                         ifelse(tax[act, "order"] != "Unclassified", paste("Unclassified", tax[act, "order"]),
                                "Unclassified Actinobacteria")))
names(lineage) <- act
kw_level <- function(tab, level) {
  top <- names(sort(colMeans(tab), decreasing = TRUE))[1:min(15, ncol(tab))]
  out <- bind_rows(lapply(top, function(tx) {
    k <- kruskal.test(tab[, tx] ~ am$depth)
    data.frame(level = level, taxon = tx, t(tapply(tab[, tx], am$depth, mean)),
               H = unname(k$statistic), p = k$p.value, check.names = FALSE)
  }))
  out$q_BH <- p.adjust(out$p, "BH"); out
}
ord_tab <- t(rowsum(t(act_rel), ifelse(tax[act, "order"] == "Unclassified", "Unclassified Actinobacteria", tax[act, "order"])))
gen_tab <- t(rowsum(t(act_rel), lineage[colnames(act_rel)]))
act_taxa <- rbind(kw_level(ord_tab, "Order"), kw_level(gen_tab, "Genus/lineage"))
print(act_taxa); save_csv(act_taxa, "S12_actino_taxa_by_depth")

# =============================================================================
# 12. Co-variation of dominant ASV pairs (Table S13)
# =============================================================================
covar <- bind_rows(lapply(list(c("ASV3", "ASV5"), c("ASV12", "ASV13")), function(pr) {
  m <- (counts[, pr[1]] + counts[, pr[2]]) >= 50
  ct <- suppressWarnings(cor.test(counts[m, pr[1]], counts[m, pr[2]], method = "spearman", exact = FALSE))
  r  <- counts[m, pr[1]] / ifelse(counts[m, pr[2]] == 0, NA, counts[m, pr[2]])
  data.frame(pair = paste(pr, collapse = "/"), n = sum(m), rho = unname(ct$estimate), p = ct$p.value,
             median_ratio = median(r, na.rm = TRUE),
             IQR_ratio = paste(round(quantile(r, c(.25, .75), na.rm = TRUE), 2), collapse = "-"))
}))
print(covar); save_csv(covar, "S13_ASV_pair_covariation")

# =============================================================================
# 13. Export Tables S5-S13 as one workbook
# =============================================================================
wb <- createWorkbook()
for (nm in names(L <- list("Table S5" = alpha, "Table S6" = alpha_tests, "Table S7" = bind_rows(perm_all, act_perm),
                           "Table S8" = core_summary, "Table S9" = core_asvs, "Table S10" = shared_tab,
                           "Table S11" = indval_sig, "Table S12" = act_taxa, "Table S13" = covar))) {
  addWorksheet(wb, nm); writeData(wb, nm, L[[nm]])
}
saveWorkbook(wb, file.path(outdir, "Tables_S5-S13_from_R.xlsx"), overwrite = TRUE)

# objects used by 03_figures.R
save(ra, ra100, counts, tax, meta, alpha, act, phylum, alpha_tests, perm_all, pcoa_bc, pcoa_partial, act_perm,
     core_summary, prev30, mean30, shared_tab, act_rel, am, lineage, gen_all, fig5c,
     file = file.path(outdir, "analysis_objects.RData"))
cat("\nDone. Results written to", normalizePath(outdir), "\n")
