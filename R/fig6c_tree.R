###############################################################################
# SOE-11 - Fig. 6c: circular maximum-likelihood tree of the 26 identified isolates
# and their closest type strains (16S rRNA gene).
# Inputs : phylogeny/output/soe11.treefile (IQ-TREE 2, TIM3+F+I+G4, 1,000 UFBoot / SH-aLRT)
# Drawn natively in ggplot2 (no ggtree), so every line/label stays editable in SVG.
###############################################################################
suppressPackageStartupMessages({ library(ape); library(phangorn); library(ggplot2); library(dplyr) })
# defaults; the calling figure script may set these first
if (!exists("FONT"))    FONT    <- "sans"
if (!exists("PHY6"))    PHY6    <- c(Actinobacteria = "#4a3aa7", Bacillota = "#e34948", Proteobacteria = "#eda100")
if (!exists("TIP_SZ"))  TIP_SZ  <- 2.1    # mm (about 6 pt)
if (!exists("BS_SZ"))   BS_SZ   <- 1.8    # mm (about 5 pt)
if (!exists("LAB_SZ"))  LAB_SZ  <- 2.46   # mm (7 pt)
PHY <- PHY6

# ---- tip metadata -----------------------------------------------------------
# isolates: strain numbers as in Table 2 (SOE11-21 -> SOE11-25, SOE11-27 -> SOE11-37)
iso <- read.csv(text = "acc,strain,phylum
OP168111,SOE11-25-PP9,Actinobacteria
OP168110,SOE11-25-PP15,Actinobacteria
OP168124,SOE11-37-PP3,Actinobacteria
OP168115,SOE11-37-9,Actinobacteria
OP168105,SOE11-02-4,Actinobacteria
OP186204,SOE11-25-PP2,Bacillota
OP168151,SOE11-25-PP16,Bacillota
OP168112,SOE11-25-PP13,Bacillota
OP168150,SOE11-09-PP13,Bacillota
OP168103,SOE11-02-PP2,Bacillota
OP168114,SOE11-25-PP28,Bacillota
OP186205,SOE11-02-PP9,Bacillota
OP168121,SOE11-03-PP3,Bacillota
OP168120,SOE11-03-PP13,Bacillota
OP168104,SOE11-03-PP34a,Proteobacteria
OP168113,SOE11-25-PP15,Proteobacteria
OP168109,SOE11-25-PP14,Proteobacteria
OP168108,SOE11-25-PP11,Proteobacteria
OP168123,SOE11-25-PP16,Proteobacteria
OP168122,SOE11-25-PP10,Proteobacteria
OP168107,SOE11-02-7,Proteobacteria
OP186206,SOE11-02-6,Proteobacteria
OP168116,SOE11-03-3,Proteobacteria
OP186207,SOE11-07-42,Proteobacteria
OP168118,SOE11-09-26,Proteobacteria
OP168125,SOE11-09-4,Proteobacteria")
ref <- read.csv(text = "acc,species,strain,phylum
NR_180771,Microcella indica,CTD02-10-2,Actinobacteria
NR_075062,Micrococcus luteus,NCTC 2665,Actinobacteria
NR_115708,Rhodococcus qingshengii,djl-6-2,Actinobacteria
NR_037024,Rhodococcus erythropolis,N11,Actinobacteria
NR_042109,Brachybacterium rhamnosum,H-6S,Actinobacteria
NR_025241,Rossellomorea aquimaris,TF-12,Bacillota
NR_118455,Fictibacillus phosphorivorans,Ca7,Bacillota
NR_025240,Rossellomorea marisflavi,TF-11,Bacillota
NR_181247,Staphylococcus borealis,51-48,Bacillota
NR_036956,Staphylococcus hominis,DM 122,Bacillota
NR_029022,Metabacillus indicus,Sd/3,Bacillota
NR_115211,Lacrimispora amygdalina,BR-10,Bacillota
NR_036904,Staphylococcus epidermidis,Fussel,Bacillota
NR_044024,Salinicola socius,SMB35,Proteobacteria
NR_118432,Vibrio neocaledonicus,NC470,Proteobacteria
NR_043764,Aureimonas altamirensis,S21B,Proteobacteria
NR_028741,Qipengyuania citrea,RE35F/1,Proteobacteria
NR_125458,Pseudoalteromonas shioyasakiensis,SE3,Proteobacteria
NR_042490,Salinicola salarius,M27,Proteobacteria
NR_114479,Pseudomonas putida,ATCC 12633,Proteobacteria
NR_156986,Pseudomonas lactis,DSM 29167,Proteobacteria
NR_043068,Martelella mediterranea,MACL11,Proteobacteria
NR_117300,Vreelandella titanicae,BH1,Proteobacteria")

# ---- tree: root between Proteobacteria and Actinobacteria + Bacillota --------
tr <- read.tree("phylogeny/output/soe11.treefile")
prot <- c(iso$acc[iso$phylum == "Proteobacteria"], ref$acc[ref$phylum == "Proteobacteria"])
tr <- if (is.monophyletic(tr, prot)) root(tr, outgroup = prot, resolve.root = TRUE) else midpoint(tr)
tr <- ladderize(tr, right = FALSE)
nt <- Ntip(tr); nn <- tr$Nnode
sup <- c(rep(NA, nt), sapply(strsplit(ifelse(is.na(tr$node.label) | tr$node.label == "", "/", tr$node.label), "/"),
                             function(x) suppressWarnings(as.numeric(x[2]))))   # UFBoot

# ---- polar layout -------------------------------------------------------------
GAP <- 14                                     # degrees left open for the scale bar
r  <- node.depth.edgelength(tr)               # radius = distance from root
ord <- tr$edge[tr$edge[, 2] <= nt, 2]          # tips in plotting order
ang <- numeric(nt + nn); ang[ord] <- seq(GAP / 2, 360 - GAP / 2, length.out = nt)
internal_ang <- function(node) { ch <- tr$edge[tr$edge[, 1] == node, 2]
  a <- sapply(ch, function(c) if (c <= nt) ang[c] else internal_ang(c)); ang[node] <<- mean(range(a)); ang[node] }
internal_ang(nt + 1)
rad <- function(d) d * pi / 180
pol <- function(rr, a) data.frame(x = rr * cos(rad(a)), y = rr * sin(rad(a)))

# radial branches
E <- data.frame(p = tr$edge[, 1], c = tr$edge[, 2])
radial <- cbind(pol(r[E$p], ang[E$c]), setNames(pol(r[E$c], ang[E$c]), c("xend", "yend")))
# arcs at internal nodes
arcs <- do.call(rbind, lapply((nt + 1):(nt + nn), function(n) { ch <- E$c[E$p == n]
  a <- seq(min(ang[ch]), max(ang[ch]), length.out = 60); cbind(pol(r[n], a), id = n) }))

R  <- max(r); lab_r <- R * 1.075
meta <- rbind(data.frame(acc = iso$acc, phylum = iso$phylum, isolate = TRUE,
                         label = paste0("bold('", iso$strain, "')~'(", iso$acc, ")'")),
              data.frame(acc = ref$acc, phylum = ref$phylum, isolate = FALSE,
                         label = paste0("italic('", ref$species, "')~'", ref$strain, "'^T")))
tips <- data.frame(acc = tr$tip.label, a = ang[1:nt], rr = r[1:nt]) %>% left_join(meta, by = "acc")
tips <- cbind(tips, pol(lab_r, tips$a), setNames(pol(tips$rr, tips$a), c("tx", "ty")))
tips$rot <- ifelse(tips$a > 90 & tips$a < 270, tips$a + 180, tips$a)
tips$hj  <- ifelse(tips$a > 90 & tips$a < 270, 1, 0)
dots <- cbind(pol(R * 1.005, tips$a), phylum = tips$phylum, isolate = tips$isolate)
# dotted leaders from tip to label start
lead <- cbind(pol(tips$rr, tips$a), setNames(pol(R * 0.99, tips$a), c("xend", "yend")))

# bootstrap (UFBoot >= 70) just outside each internal node
bs <- data.frame(n = (nt + 2):(nt + nn), s = sup[(nt + 2):(nt + nn)]) %>% filter(!is.na(s), s >= 70)
bs <- cbind(bs, pol(r[bs$n] + R * 0.012, ang[bs$n] + 0))

# phylum band between tree and labels (one arc per run of consecutive tips)
ph_r <- R * 1.035
tips <- tips[order(tips$a), ]
run  <- cumsum(c(TRUE, tips$phylum[-1] != tips$phylum[-nrow(tips)]))
step <- diff(tips$a[1:2])
ring <- tips %>% mutate(run = run) %>% group_by(run, phylum) %>%
  summarise(a0 = min(a) - step / 2 + 0.4, a1 = max(a) + step / 2 - 0.4, n = n(), .groups = "drop")
ring_df <- do.call(rbind, lapply(seq_len(nrow(ring)), function(i)
  cbind(pol(ph_r, seq(ring$a0[i], ring$a1[i], length.out = 120)), run = ring$run[i], phylum = ring$phylum[i])))
# scale bar in the open gap
sb <- 0.02; y0 <- R * 0.02
p <- ggplot() +
  geom_path(data = ring_df, aes(x, y, group = run, colour = phylum), linewidth = 1.8, lineend = "butt") +
  geom_segment(data = lead, aes(x, y, xend = xend, yend = yend), colour = "grey70", linewidth = 0.2, linetype = "dotted") +
  geom_path(data = arcs, aes(x, y, group = id), linewidth = 0.3) +
  geom_segment(data = radial, aes(x, y, xend = xend, yend = yend), linewidth = 0.3, lineend = "round") +
  geom_point(data = dots, aes(x, y, fill = phylum, shape = isolate), size = 1.5, stroke = 0.25) +
  geom_text(data = bs, aes(x, y, label = s), family = FONT, size = BS_SZ, colour = "grey25") +
  geom_text(data = tips, aes(x, y, label = label, angle = rot, hjust = hj), colour = "black",
            parse = TRUE, family = FONT, size = TIP_SZ) +
  annotate("segment", x = R * 0.80, xend = R * 0.80 + sb, y = y0, yend = y0, linewidth = 0.5) +
  annotate("text", x = R * 0.80 + sb / 2, y = y0 - R * 0.035, label = sb, family = FONT, size = LAB_SZ) +
  scale_colour_manual(values = c(PHY, ref = "black"), guide = "none") +
  scale_fill_manual(values = PHY, guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 24), guide = "none") +
  coord_equal(clip = "off") + theme_void(base_family = FONT)
attr(p, "tree") <- tr
