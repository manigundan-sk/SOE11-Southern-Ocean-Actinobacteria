###############################################################################
# SOE-11 Southern Ocean water column - final Figures 2-6 (journal format)
# Script 03: run after R/02_statistical_analysis.R (uses results/analysis_objects.RData)
# and from the repository root:  source("R/03_figures_2-6.R")
#
# Format (Nature / Springer Nature artwork guidelines):
#   * width 170 mm (BMC full-page width); height <= 225 mm including legend
#   * Arial throughout (Liberation Sans, metrically identical, is used to render
#     the PDF/TIFF where Arial is not installed; SVG text is tagged "Arial")
#   * axis tick labels, legends and in-plot text 7 pt; axis titles and panel
#     strips 8 pt; nothing smaller than 5 pt; bold lower-case panel letters 10 pt
#   * lines >= 0.25 pt; one colour code per variable in every figure
#     (depth: Surface green, DCM red, 200 m blue; phylum colours shared by Figs 3-6)
# Output: figures/FigX.svg (editable, Inkscape), .pdf (vector), .tiff (600 dpi)
###############################################################################
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(readxl)
  library(vegan); library(svglite)
})
load("results/analysis_objects.RData")
dir.create("figures", showWarnings = FALSE)
MM <- 1 / 25.4                                     # mm -> inch
PT <- 1 / .pt                                      # pt -> ggplot text size (mm)

DEPTHS <- c("Surface", "DCM", "200 m")
DC  <- c(Surface = "#55C443", DCM = "#E0342E", `200 m` = "#2F7BDB")      # depth colours (as Fig. 2)
PHY <- c(Actinobacteriota = "#4a3aa7", Proteobacteria = "#eda100", Bacteroidota = "#e87ba4",
         Verrucomicrobiota = "#008300", Firmicutes = "#e34948", `Other phyla` = "#c9c8c3")
CAT <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948")
ST_ORDER <- c("39", "38", "37", "36", "2", "25", "9", "3", "15", "7")     # north -> south

theme_nat <- function() theme_bw(base_size = 7, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.35),
        strip.background = element_rect(fill = "grey88", colour = "black", linewidth = 0.35),
        strip.text = element_text(size = 8, colour = "black", margin = margin(2, 2, 2, 2)),
        axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 8, colour = "black"),
        axis.ticks = element_line(colour = "black", linewidth = 0.3),
        axis.ticks.length = unit(1.2, "mm"),
        plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7),
        legend.key.size = unit(3.2, "mm"), legend.background = element_blank(),
        plot.tag = element_text(size = 10, face = "bold"),
        plot.margin = margin(3, 7, 3, 3))
fp <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

alpha$depth   <- factor(alpha$depth, levels = DEPTHS)
alpha$station <- factor(as.character(alpha$station), levels = ST_ORDER)
at <- alpha_tests; rownames(at) <- at$metric

# one style for every per-sample alpha metric (Figs 2a, 2b, 3c)
alpha_plot <- function(var, strip, ylab, note = NULL) {
  d <- alpha; d$strip <- strip
  set.seed(7)
  g <- ggplot(d, aes(depth, .data[[var]], colour = depth)) +
    geom_boxplot(fill = NA, outlier.shape = NA, linewidth = 0.45, width = 0.62) +
    geom_jitter(width = 0.14, height = 0, size = 1.3, alpha = 0.85) +
    facet_wrap(~ strip) + scale_colour_manual(values = DC, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, if (is.null(note)) 0.05 else 0.12 * (lengths(regmatches(note, gregexpr("\n", note))) + 1)))) +
    labs(x = NULL, y = ylab) + theme_nat()
  if (!is.null(note)) g <- g + annotate("text", x = 0.55, y = Inf, label = note, hjust = 0, vjust = 1.25,
                                        size = 7 * PT, lineheight = 0.95)
  g
}

# Arial where installed (Windows/macOS); otherwise its metric clone Liberation Sans
SANS <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "Liberation Sans"
save_fig <- function(p, name, w_mm, h_mm) {
  # BMC full-page width is 170 mm: every figure is drawn at that width (height scaled)
  h_mm <- h_mm * 170 / w_mm; w_mm <- 170
  f <- file.path("figures", name)
  svglite(paste0(f, ".svg"), width = w_mm * MM, height = h_mm * MM, system_fonts = list(sans = SANS))
  print(p); dev.off()
  s <- readLines(paste0(f, ".svg"), warn = FALSE); writeLines(gsub(SANS, "Arial", s, fixed = TRUE), paste0(f, ".svg"))
  ggsave(paste0(f, ".pdf"), p, width = w_mm * MM, height = h_mm * MM, device = cairo_pdf)
  ggsave(paste0(f, ".tiff"), p, width = w_mm * MM, height = h_mm * MM, dpi = 600, compression = "lzw", bg = "white")
}

# ============================================================== FIGURE 2
s7 <- as.data.frame(read_excel("data/Additional_file_1.xlsx", sheet = "Table S7", skip = 2, .name_repair = "minimal"))
names(s7)[1:8] <- c("dataset", "distance", "model", "F", "R2", "df", "p", "pBH")
pick <- function(m) s7[which(s7$distance == "Bray-Curtis" & s7$model == m)[1], ]
dep <- pick("Depth only (unrestricted permutations)"); sta <- pick("Station (unrestricted)")
blk <- pick("Depth | Station (permutations within station)")
bc <- vegdist(ra, "bray")
gower <- function(D) { A <- -0.5 * as.matrix(D)^2; n <- nrow(A); J <- diag(n) - 1/n; J %*% A %*% J }
pco <- function(G) { e <- eigen(G, symmetric = TRUE)
  list(x = sweep(e$vectors[, 1:2], 2, sqrt(e$values[1:2]), "*"), v = 100 * e$values[1:2] / sum(e$values[e$values > 0])) }
p1 <- pco(gower(bc))
X  <- model.matrix(~ station, meta); Rm <- diag(nrow(X)) - X %*% solve(crossprod(X)) %*% t(X)
p2 <- pco(Rm %*% gower(bc) %*% Rm)
ord <- data.frame(meta, a1 = p1$x[, 1], a2 = -p1$x[, 2], b1 = p2$x[, 1], b2 = p2$x[, 2])
ord$depth <- factor(ord$depth, DEPTHS)

f2a <- alpha_plot("observed", "Observed ASVs", "Number of ASVs")
f2b <- alpha_plot("shannon", "Shannon diversity", "Shannon index (H\u2032)")
# (c) PCoA on Bray-Curtis distances: points only, no ellipses (partial PCoA dropped)
d2c <- ord; d2c$strip <- "PCoA-Bray-Curtis"
f2c <- ggplot(d2c, aes(a1, a2, colour = depth)) +
  geom_point(size = 2, alpha = 0.9) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 1.2, size = 7 * PT, lineheight = 0.95,
           label = sprintf("PERMANOVA\nDepth: R\u00b2 = %.2f, %s\nStation: R\u00b2 = %.2f, %s", dep$R2, fp(dep$p), sta$R2, fp(sta$p))) +
  facet_wrap(~ strip) + scale_colour_manual(values = DC, name = "Depth") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.34))) +
  labs(x = sprintf("PCo1 (%.1f%%)", p1$v[1]), y = sprintf("PCo2 (%.1f%%)", p1$v[2])) + theme_nat() +
  theme(legend.position = "right", legend.margin = margin(0, 0, 0, 2))
fig2 <- (f2a | f2b | f2c) + plot_layout(widths = c(1, 1, 1.25)) + plot_annotation(tag_levels = "a")
save_fig(fig2, "Fig2_alpha_beta_diversity", 180, 68)

# ============================================================== FIGURE 3
phy_long <- data.frame(sample = rownames(phylum), phylum, check.names = FALSE) %>%
  mutate(`Other phyla` = pmax(0, 100 - rowSums(across(all_of(names(PHY)[1:5]))))) %>%
  select(sample, all_of(names(PHY))) %>%
  left_join(alpha[, c("sample", "station", "depth")], by = "sample") %>%
  pivot_longer(all_of(names(PHY)), names_to = "phylum", values_to = "pct") %>%
  mutate(phylum = factor(phylum, levels = rev(names(PHY))))
f3a <- ggplot(phy_long, aes(station, pct, fill = phylum)) +
  geom_col(width = 0.85, colour = "white", linewidth = 0.1) + facet_grid(. ~ depth) +
  scale_fill_manual(values = PHY, breaks = names(PHY), name = NULL) +
  scale_y_continuous(expand = c(0, 0)) + coord_cartesian(ylim = c(0, 100.5)) +
  labs(x = "Station (north \u2192 south)", y = "Relative abundance (%)") + theme_nat() +
  theme(legend.position = "right", axis.text.x = element_text(size = 7))
phy_mean <- phy_long %>% group_by(depth, phylum) %>% summarise(pct = mean(pct), .groups = "drop") %>%
  mutate(depth = factor(depth, rev(DEPTHS)), strip = "Mean phylum composition")
f3b <- ggplot(phy_mean, aes(pct, depth, fill = phylum)) +
  geom_col(width = 0.66, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = ifelse(pct >= 7, sprintf("%.1f", pct), "")), position = position_stack(vjust = 0.5), size = 7 * PT,
            colour = ifelse(phy_mean$phylum %in% c("Actinobacteriota", "Verrucomicrobiota"), "white", "black")) +
  facet_wrap(~ strip) + scale_fill_manual(values = PHY, guide = "none") +
  scale_x_continuous(expand = c(0, 0)) + coord_cartesian(xlim = c(0, 100.5)) +
  labs(x = "Mean relative abundance (%)", y = NULL) + theme_nat() + theme(plot.margin = margin(3, 12, 3, 3))
f3c <- alpha_plot("actino_asvs", "Actinobacterial ASVs", "ASVs per sample",
                  sprintf("Friedman \u03c7\u00b2 = %.2f, p = %.3f\nDCM vs 200 m (Wilcoxon):\np = %.3f",
                          at["actino_asvs", "friedman_chi2"], at["actino_asvs", "friedman_p"], at["actino_asvs", "wilcox_dcm_200"]))
fig3 <- f3a / ((f3b | f3c) + plot_layout(widths = c(1.25, 1))) + plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = "a")
save_fig(fig3, "Fig3_phylum_composition", 180, 140)

# ============================================================== FIGURE 4
pa <- data.frame(ASV = names(prev30), prev = prev30, mean = mean30,
                 group = ifelse(names(prev30) %in% act, "Actinobacteriota", "Other phyla"), strip = "Prevalence vs abundance (30 samples)")
lab4a <- merge(data.frame(ASV = c("ASV3", "ASV5", "ASV12", "ASV13"), lx = c(62, 62, 70, 70), ly = c(40, 15, 0.35, 0.12),
                          label = c("ASV3 (PeM15)", "ASV5 (PeM15)", "ASV12 (Nocardioidaceae)", "ASV13 (Nocardioidaceae)")),
               pa[, c("ASV", "prev", "mean")], by = "ASV")
set.seed(3)
f4a <- ggplot(pa, aes(prev, mean, colour = group)) +
  geom_vline(xintercept = 80, linetype = 3, linewidth = 0.3) +
  geom_jitter(data = subset(pa, group == "Other phyla"), width = 0.8, height = 0, size = 0.8) +
  geom_jitter(data = subset(pa, group == "Actinobacteriota"), width = 0.8, height = 0, size = 1.3) +
  geom_segment(data = lab4a, aes(x = lx, y = ly, xend = prev, yend = mean), inherit.aes = FALSE, linewidth = 0.25) +
  geom_label(data = lab4a, aes(x = lx, y = ly, label = label), inherit.aes = FALSE, size = 7 * PT,
             hjust = 1, label.size = 0, label.padding = unit(0.4, "mm"), fill = "white") +
  facet_wrap(~ strip) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  scale_x_continuous(limits = c(-1, 105)) +
  scale_colour_manual(values = c(Actinobacteriota = "#4a3aa7", `Other phyla` = "#bdbcb7"), name = NULL) +
  labs(x = "Prevalence (% of samples)", y = "Mean relative abundance (%)") + theme_nat() +
  theme(legend.position = c(0.22, 0.9))
cs <- core_summary %>% filter(depth %in% DEPTHS) %>%
  mutate(depth = factor(depth, DEPTHS), threshold = factor(threshold, c(">=70%", ">=80%", ">=90%", ">=100%")),
         strip = "Actinobacteriota in the core")
f4b <- ggplot(cs, aes(threshold, actino_share_ASVs, colour = depth, group = depth)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.8) + facet_wrap(~ strip) +
  scale_colour_manual(values = DC, name = NULL) +
  scale_x_discrete(labels = c("\u226570", "\u226580", "\u226590", "100")) + scale_y_continuous(limits = c(0, 105)) +
  labs(x = "Core prevalence threshold (%)", y = "Share of core ASVs (%)") + theme_nat() +
  theme(legend.position = c(0.3, 0.2))
c80 <- cs %>% filter(threshold == ">=80%")
c80_long <- bind_rows(data.frame(depth = c80$depth, phylum = "Actinobacteriota", pct = c80$actino_core_RA),
                      data.frame(depth = c80$depth, phylum = "Proteobacteria", pct = c80$core_RA - c80$actino_core_RA)) %>%
  mutate(phylum = factor(phylum, c("Proteobacteria", "Actinobacteriota")))
c80$strip <- c80_long$strip <- "Core (\u226580%) abundance"
f4c <- ggplot(c80_long, aes(depth, pct, fill = phylum)) + geom_col(width = 0.64, colour = "white", linewidth = 0.2) +
  geom_text(data = c80, aes(depth, actino_core_RA / 2, label = sprintf("%.0f%%", actino_share_RA)), inherit.aes = FALSE,
            colour = "white", fontface = "bold", size = 7 * PT) +
  geom_text(data = c80, aes(depth, core_RA + 2, label = sprintf("%d ASVs\n(%d actino.)", core_ASVs, actino_core_ASVs)),
            inherit.aes = FALSE, size = 7 * PT, vjust = 0, lineheight = 0.9) +
  facet_wrap(~ strip) + scale_fill_manual(values = PHY, name = NULL) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 75)) +
  labs(x = NULL, y = "Core abundance (% of community)") + theme_nat() + theme(legend.position = "bottom")
sh <- shared_tab %>% mutate(set = factor(set, set[order(ASVs)]))
sh_long <- bind_rows(data.frame(set = sh$set, grp = "Other phyla", n = sh$ASVs - sh$actino_ASVs),
                     data.frame(set = sh$set, grp = "Actinobacteriota", n = sh$actino_ASVs)) %>%
  mutate(grp = factor(grp, c("Actinobacteriota", "Other phyla")), strip = "Shared and depth-unique ASVs")
f4d <- ggplot(sh_long, aes(n, set, fill = grp)) + geom_col(width = 0.64) +
  geom_text(data = sh, aes(ASVs + 5, set, label = sprintf("%d (%d)", ASVs, actino_ASVs)), inherit.aes = FALSE,
            hjust = 0, size = 7 * PT) +
  facet_wrap(~ strip) +
  scale_fill_manual(values = c(Actinobacteriota = "#4a3aa7", `Other phyla` = "#bdbcb7"), name = NULL) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 360)) +
  labs(x = "Number of ASVs (actinobacterial ASVs)", y = NULL) + theme_nat() + theme(legend.position = c(0.78, 0.18))
fig4 <- (f4a + f4b + plot_layout(widths = c(1.6, 1))) / (f4c + f4d + plot_layout(widths = c(1, 1.6))) +
  plot_annotation(tag_levels = "a")
save_fig(fig4, "Fig4_core_microbiome", 180, 150)

# ============================================================== FIGURE 5
gen_lin <- t(rowsum(t(counts[, act]), lineage[act]))
gen_pct <- sweep(gen_lin, 1, pmax(rowSums(gen_lin), 1), "/") * 100
TOP <- c("Unclassified PeM15", "Unclassified Nocardioidaceae", "Sva0996 marine group", "Dietzia",
         "Corynebacterium", "Mycobacterium", "Nocardioides", "Rhodococcus")
g5 <- data.frame(sample = rownames(gen_pct), gen_pct[, TOP], check.names = FALSE) %>%
  mutate(`Other Actinobacteriota` = 100 - rowSums(across(all_of(TOP)))) %>%
  left_join(alpha[, c("sample", "station", "depth")], by = "sample") %>%
  pivot_longer(c(all_of(TOP), `Other Actinobacteriota`), names_to = "taxon", values_to = "pct") %>%
  mutate(taxon = factor(taxon, rev(c(TOP, "Other Actinobacteriota"))))
low <- alpha %>% filter(actino_reads < 900)
f5a <- ggplot(g5, aes(station, pct, fill = taxon)) + geom_col(width = 0.85, colour = "white", linewidth = 0.1) +
  geom_text(data = low, aes(station, 103, label = "*"), inherit.aes = FALSE, size = 9 * PT) +
  facet_grid(. ~ depth) +
  scale_fill_manual(values = setNames(c(CAT, "#c9c8c3"), c(TOP, "Other Actinobacteriota")),
                    breaks = c(TOP, "Other Actinobacteriota"), name = NULL) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 107), breaks = seq(0, 100, 25)) +
  labs(x = "Station (north \u2192 south)", y = "Actinobacterial reads (%)") + theme_nat() +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
top20 <- names(sort(colMeans(act_rel), decreasing = TRUE))[1:20]
lab_asv <- function(a) paste0(a, " (", sub("Unclassified ", "", lineage[a]), ")")
hm <- data.frame(sample = rownames(act_rel), act_rel[, top20], check.names = FALSE) %>%
  left_join(alpha[, c("sample", "station", "depth")], by = "sample") %>%
  pivot_longer(all_of(top20), names_to = "ASV", values_to = "pct") %>%
  mutate(ASV = factor(ASV, rev(top20), labels = lab_asv(rev(top20))), log_pct = log10(pct + 0.01))
f5b <- ggplot(hm, aes(station, ASV, fill = log_pct)) + geom_tile(colour = "white", linewidth = 0.1) +
  facet_grid(. ~ depth, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(colours = c("#f7f7f5", "#cde2fb", "#6da7ec", "#256abf", "#0d366b"), limits = c(-2, 2),
                       breaks = -2:2, labels = c("0.01", "0.1", "1", "10", "100"),
                       name = "% of actinobacterial reads") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Station", y = NULL) + theme_nat() +
  guides(fill = guide_colourbar(raster = FALSE, title.position = "top", title.hjust = 0.5, barwidth = unit(38, "mm"), barheight = unit(2.5, "mm"))) +
  theme(legend.position = "bottom", plot.margin = margin(3, 10, 3, 3), axis.text.x = element_text(size = 6, angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(size = 6.5))
g4 <- c("Sva0996 marine group", "Nocardioides", "Pseudonocardia", "Brachybacterium")
gb <- data.frame(alpha[, c("station", "depth")], gen_all[, g4], check.names = FALSE) %>%
  pivot_longer(all_of(g4), names_to = "genus", values_to = "pct") %>%
  mutate(lp = log10(pct + 1e-3))
lab5c <- setNames(sprintf("%s\n\u03c7\u00b2 = %.1f, p = %.2f", fig5c$genus, fig5c$chi2, fig5c$p), fig5c$genus)
gb$genus <- factor(gb$genus, g4, labels = lab5c[g4]); gb$depth <- factor(gb$depth, rev(DEPTHS))
set.seed(5)
f5c <- ggplot(gb, aes(lp, depth, colour = depth)) +
  geom_boxplot(fill = NA, outlier.shape = NA, linewidth = 0.4, width = 0.7) +
  geom_jitter(height = 0.15, width = 0, size = 1) +
  facet_wrap(~ genus, ncol = 1) +
  scale_colour_manual(values = DC, guide = "none") +
  scale_x_continuous(limits = c(-3.2, 2.2), breaks = c(-3, -1, 1), labels = c("n.d.", "0.1", "10")) +
  labs(x = "Relative abundance (% of community)", y = NULL) + theme_nat() +
  theme(strip.text = element_text(size = 6.5, lineheight = 0.95))
fig5 <- free(f5a) / ((f5b | f5c) + plot_layout(widths = c(1.35, 1))) + plot_layout(heights = c(1, 1.6)) +
  plot_annotation(tag_levels = "a")
save_fig(fig5, "Fig5_actinobacterial_community", 180, 210)

# ============================================================== FIGURE 6
TEMP <- setNames(c("#2F7BDB", "#E0342E"), c("Psychrophilic (7 \u00b0C)", "Psychrotolerant (20 \u00b0C)"))
t1 <- data.frame(station = c("2", "3", "7", "9", "15", "25", "36", "37", "38", "39"),
                 psychrotolerant = c(12, 7, 2, 4, 35, 30, 7, 25, 11, 9),
                 psychrophilic   = c(10, 8, 0, 10, 12, 41, 9, 14, 6, 3))
stopifnot(sum(t1$psychrotolerant) == 142, sum(t1$psychrophilic) == 113)
a6 <- t1 %>% pivot_longer(-station, names_to = "temp", values_to = "n") %>%
  mutate(temp = factor(ifelse(temp == "psychrophilic", names(TEMP)[1], names(TEMP)[2]), names(TEMP)),
         station = factor(station, ST_ORDER), strip = "Culturable isolates per station")
f6a <- ggplot(a6, aes(station, n, fill = temp)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.35, size = 6 * PT) +
  facet_wrap(~ strip) + scale_fill_manual(values = TEMP, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Station (north \u2192 south)", y = "Number of isolates") + theme_nat() +
  theme(legend.position = c(0.33, 0.86))
s4 <- data.frame(temp = factor(rep(names(TEMP), each = 3), names(TEMP)),
                 stage = factor(rep(c("Total", "KOH\nnegative", "Gram-\npositive"), 2), c("Total", "KOH\nnegative", "Gram-\npositive")),
                 n = c(113, 69, 28, 142, 75, 18), strip = "Screening of isolates (n = 255)")
f6b <- ggplot(s4, aes(stage, n, fill = temp)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "black", linewidth = 0.2) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.35, size = 7 * PT) +
  facet_wrap(~ strip) + scale_fill_manual(values = TEMP, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Number of isolates") + theme_nat()
# (c) circular ML tree (built by R/fig6c_tree.R in its own environment)
te <- new.env()
assign("FONT", "sans", te); assign("TIP_SZ", 6 * PT, te); assign("BS_SZ", 5 * PT, te); assign("LAB_SZ", 7 * PT, te)
assign("PHY6", c(Actinobacteria = PHY[["Actinobacteriota"]], Bacillota = PHY[["Firmicutes"]],
                 Proteobacteria = PHY[["Proteobacteria"]]), te)
sys.source("R/fig6c_tree.R", envir = te)
R6 <- te$R; L6 <- R6 * 2.25; PHY6 <- te$PHY6
leg <- data.frame(x = -L6 * 0.97, y = L6 * c(0.93, 0.86, 0.79, 0.68, 0.61),
                  lab = c("Actinobacteria", "Bacillota", "Proteobacteria", "SOE-11 isolate", "Type strain (T)"),
                  col = c(PHY6, "grey45", "grey45"), shp = c(22, 22, 22, 21, 24))
f6c <- te$p + facet_wrap(~ "16S rRNA gene phylogeny of the 26 isolates and their closest type strains") +
  geom_point(data = leg, aes(x, y), shape = leg$shp, fill = leg$col, size = 2, stroke = 0.25, inherit.aes = FALSE) +
  geom_text(data = leg, aes(x + L6 * 0.045, y, label = lab), hjust = 0, size = 7 * PT, inherit.aes = FALSE) +
  annotate("text", x = L6 * 0.97, y = -L6 * 0.95, hjust = 1, size = 6 * PT, colour = "grey25",
           label = "ML, TIM3+F+I+G4, 957 positions\nUFBoot \u2265 70% shown") +
  scale_x_continuous(limits = c(-L6, L6), expand = c(0, 0)) + scale_y_continuous(limits = c(-L6, L6), expand = c(0, 0)) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.35),
        strip.background = element_rect(fill = "grey88", colour = "black", linewidth = 0.35),
        strip.text = element_text(size = 8, margin = margin(2, 2, 2, 2)),
        plot.tag = element_text(size = 10, face = "bold"), plot.margin = margin(3, 3, 3, 3))
fig6 <- ((f6a | f6b) + plot_layout(widths = c(1.9, 1))) / f6c + plot_layout(heights = c(1, 3.1)) +
  plot_annotation(tag_levels = "a")
save_fig(fig6, "Fig6_culturable_isolates", 180, 220)
cat("Figures written to figures/\n")
