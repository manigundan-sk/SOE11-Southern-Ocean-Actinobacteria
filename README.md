# SOE11-Southern-Ocean-Actinobacteria

Code and data for the article:

> Kaari M, Manikkam R, Baskaran A, Venugopal G, Ramakodi MP, Bhaskar PV. **Depth-resolved actinobacterial diversity in the water column of the Indian sector of the Southern Ocean.** *BMC Microbiology* (submitted).

The repository reproduces every statistical result, Table 3, Additional file 1 Tables S5–S13 and Figures 2–6 of the article, starting from the ASV table and the isolate 16S rRNA gene sequences.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25443963.svg)](https://doi.org/10.5281/zenodo.25443963)

## Study in brief

Thirty seawater samples were collected at the surface, the deep chlorophyll maximum (DCM) and 200 m at ten stations in the Indian sector of the Southern Ocean (11th Indian Scientific Expedition to the Southern Ocean, ISOE-11, January–March 2020). Actinobacteria-targeted 16S rRNA gene amplicon sequencing (nested PCR, Illumina MiSeq, DADA2, SILVA 138) was combined with cultivation at 7 and 20 °C. Twenty-six isolates were identified by 16S rRNA gene sequencing and placed in a maximum-likelihood phylogeny with their closest type strains.

## Repository structure

```
SOE11-Southern-Ocean-Actinobacteria/
├── README.md
├── LICENSE                       MIT licence
├── CITATION.cff                  how to cite this repository
├── install_packages.R            installs the R packages
├── run_all.R                     runs R/02 and R/03 (all statistics + Figures 2-6)
├── data/
│   └── Additional_file_1.xlsx    Additional file 1 of the article (Tables S1-S13)
├── R/
│   ├── 01_dada2_asv_table.R      raw MiSeq reads -> ASV table (needs the raw FASTQ files)
│   ├── 02_statistical_analysis.R all statistics -> results/
│   ├── 03_figures_2-6.R          Figures 2-6 -> figures/
│   └── fig6c_tree.R              circular tree for Fig. 6c (called by 03)
├── phylogeny/
│   ├── run_phylogeny.sh          16S rRNA gene phylogeny of the isolates (Fig. 6c, Table 2)
│   ├── 01_prepare_sequences.R
│   ├── 02_trim_alignment.R
│   ├── 03_closest_type_strains.R
│   ├── input/                    isolate (GenBank) and type-strain (NCBI RefSeq) sequences
│   └── output/                   alignment, IQ-TREE tree and report, closest type strains
├── results/                      outputs of R/02 (CSV files, Tables S5-S13, sessionInfo)
└── figures/                      outputs of R/03 (PDF and editable SVG)
```

## Data

| File | Content |
|---|---|
| `data/Additional_file_1.xlsx` | Table S1 hydrochemistry; Table S2 ASV relative abundance (rarefied to 23,262 reads per sample); Table S3 ASV taxonomy (SILVA 138); Tables S4–S13 supplementary results |
| `phylogeny/input/isolates_16S_GenBank.fasta` | 16S rRNA gene sequences of the 26 isolates (GenBank OP168103–OP168105, OP168107–OP168116, OP168118, OP168120–OP168125, OP168150, OP168151, OP186204–OP186207) |
| `phylogeny/input/type_strains_16S_RefSeq.fasta` | 16S rRNA gene sequences of the 23 closest type strains (NCBI RefSeq type-material collection, BioProject PRJNA33175) |

Raw amplicon reads: NCBI Sequence Read Archive, BioProject **PRJNA_______**.

## Requirements

* R ≥ 4.1 (tested with R 4.3.3) and the packages in `install_packages.R`
  (readxl, dplyr, tidyr, vegan 2.6-4, permute 0.9-7, openxlsx, ggplot2 3.4.4, patchwork 1.2.0, svglite, systemfonts, ape 5.7-1, phangorn).
* For the phylogeny only: MAFFT v7.505, IQ-TREE v2.0.7 and BLAST+ v2.12.0 (Linux, macOS or Windows Subsystem for Linux), e.g.
  `conda install -c bioconda mafft=7.505 iqtree=2.0.7 blast=2.12.0`
* For the raw-read step only: Bioconductor packages dada2, phyloseq, Biostrings and the SILVA 138 training set.

## How to reproduce the results

1. Download or clone the repository:
   ```bash
   git clone https://github.com/<your-username>/SOE11-Southern-Ocean-Actinobacteria.git
   ```
2. Statistics and Figures 2–6 (about 1 minute). In R, from the repository folder:
   ```r
   setwd("path/to/SOE11-Southern-Ocean-Actinobacteria")
   source("install_packages.R")   # first time only
   source("run_all.R")
   ```
   Results are written to `results/` and figures to `figures/`.
3. Phylogeny of the isolates (Fig. 6c, Table 2), from a terminal:
   ```bash
   bash phylogeny/run_phylogeny.sh
   ```
4. Optional, raw reads to ASV table: place the demultiplexed FASTQ files in `fastq/` and the SILVA training set in the repository folder, then run `R/01_dada2_asv_table.R`.

## Where each result appears in the article

| Output | Article |
|---|---|
| `results/S3.1_nutrients_by_depth.csv` | Results: Hydrography and nutrient distribution |
| `results/S5_per_sample_metrics.csv`, `S6_alpha_paired_tests.csv` | Results: alpha diversity; Tables S5, S6; Fig. 2a, b |
| `results/S7_PERMANOVA.csv`, `Fig2_ordination_scores.csv` | Results: beta diversity; Table S7; Fig. 2c |
| `results/Table3_spearman.csv` | Table 3 |
| `results/S3.4_phylum_mean_by_depth.csv` | Results: phylum composition; Fig. 3 |
| `results/S8_core_summary.csv`, `S9_core_ASVs_80pct.csv`, `S10_shared_unique_ASVs.csv` | Tables S8–S10; Fig. 4 |
| `results/S11_indicator_ASVs.csv` | Table S11 |
| `results/S12_actino_taxa_by_depth.csv`, `S7b_PERMANOVA_actino_fraction.csv`, `Fig5c_friedman.csv` | Table S12; Fig. 5 |
| `results/S13_ASV_pair_covariation.csv` | Table S13 |
| `phylogeny/output/soe11.treefile`, `closest_type_strains.csv` | Fig. 6c; Table 2 |
| `figures/Fig2_*.pdf` … `figures/Fig6_*.pdf` | Figures 2–6 |

## Notes on reproducibility

* Test statistics (pseudo-F, R², χ², ρ, IndVal) are deterministic. Permutation p-values depend on the random seed (`set.seed(2026)` in R/02) and can differ in the third decimal place on other systems.
* Station-blocked pairwise PERMANOVA has only 2¹⁰ = 1,024 possible permutations, which vegan enumerates completely, so those p-values are exact.
* The Jaccard test on the actinobacterial fraction is repeated on 100 rarefactions to 922 reads, and the median is reported.
* `phylogeny/output/soe11.treefile` is the tree shown in Fig. 6c. Re-running `run_phylogeny.sh` (fixed seed) reproduces the same alignment (957 positions), model (TIM3+F+I+G4) and topology; ultrafast bootstrap values can differ by a few percent between runs. MAFFT is run single-threaded because multithreaded runs can return a slightly different alignment.
* Figures are drawn at 170 mm width (BMC full-page width) in Arial; where Arial is not installed, the metric-identical Liberation Sans is used and the SVG text is tagged Arial.

## Software availability

* Project name: SOE11-Southern-Ocean-Actinobacteria
* Project home page: https://github.com/<your-username>/SOE11-Southern-Ocean-Actinobacteria
* Archived version: https://doi.org/10.5281/zenodo.XXXXXXX
* Operating system(s): platform independent (phylogeny step: Linux, macOS or Windows Subsystem for Linux)
* Programming language: R (≥ 4.1), Bash
* Other requirements: R packages listed in `install_packages.R`; MAFFT 7.505, IQ-TREE 2.0.7 and BLAST+ 2.12.0 for the phylogeny
* License: MIT
* Any restrictions to use by non-academics: none

## Citation

Please cite the article and this repository (see `CITATION.cff`).

## Contact

Radhakrishnan Manikkam (corresponding author), Centre for Drug Discovery and Development, Sathyabama Institute of Science and Technology, Chennai, India — radhakrishnan.cddd@sathyabama.ac.in
