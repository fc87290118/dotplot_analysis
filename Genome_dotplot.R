getwd()

devtools::install_github("dwinter/pafr")
library(pafr, quietly=TRUE)
library(tidyverse)
library(dplyr)

# Build query ordering: first by target (chromosome), then by mapped position
# 060 oriented
# Read PAF
WPMUSA_vs_060_oriented_Dgenies <- read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_060.flye.corrected.medaka.ntLink.k25.w300.rounds5.scaffolds.gap_fill.polypolish_to_Bgt_USA_2_genome_v1.paf")
# filter like D-genies effectively does (reduces repeat noise)
WPMUSA_vs_060_oriented_filter <- subset(WPMUSA_vs_060_oriented, tp == "P" & mapq >= 20 & alen >= 20000)
# read the D-genies association table
assoc_060 <- read.delim("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/060.flye.corrected.medaka.ntLink.k25.w300.rounds5.scaffolds.gap_fill.polypolish_Bgt_USA_2_genome_v1_assoc.tsv", sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# --- you may need to adjust these column names depending on the TSV ---
# common idea: assoc has one row per query contig with its assigned target contig + position
# For example columns might be: contig, target, start (or pos)
# Check with: names(assoc)

# Build query ordering: first by target (chromosome), then by mapped position
# (edit the column names below to match yours)
# Convert T.start to numeric (it is currently character)
assoc_060$T.start <- as.numeric(assoc_060$T.start)
# Extract chromosome number from Target
assoc_060$chrnum <- suppressWarnings(
  as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_060$Target))
)
assoc_060$chrnum[is.na(assoc_060$chrnum)] <- 999

# Order queries exactly like D-genies
assoc_060_ord <- assoc_060[order(
  assoc_060$chrnum,
  assoc_060$T.start,
  assoc_060$Query
), ]

# This is the query (060) contig order to give pafr
qlev <- assoc_060_ord$Query

# Target (USA) order — keep chromosomes in numeric order
tlev <- unique(assoc_060$Target)
tlev <- tlev[order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev))))]

# ---- minimal but necessary: make sure ordering names exist in the PAF ----
qlev <- trimws(qlev)
tlev <- trimws(tlev)

qlev <- qlev[qlev %in% unique(WPMUSA_vs_060_oriented_Dgenies$qname)]
tlev <- tlev[tlev %in% unique(WPMUSA_vs_060_oriented_Dgenies$tname)]

# Target (USA) order — keep chromosomes in numeric order
tlev <- unique(assoc_060$Target)
tlev <- tlev[order(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev)))]

WPMUSA_vs_060_oriented_plot <- dotplot(WPMUSA_vs_060_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev, target = tlev),
  label_seqs = TRUE,
  xlab = "060 (query)",
  ylab = "USA reference")

##########################################################################

# 104 oriented
WPMUSA_vs_104_oriented_Dgenies <- read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_104.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_to_Bgt_USA_2_genome_v1.paf")
assoc_104 <- read.delim("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/104.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_Bgt_USA_2_genome_v1_assoc.tsv", 
                        sep = "\t", 
                        header = TRUE, 
                        stringsAsFactors = FALSE)
# Clean assoc: drop placeholder rows (Target == "None") and trim whitespace
assoc_104$Query  <- trimws(assoc_104$Query)
assoc_104$Target <- trimws(assoc_104$Target)
assoc_104 <- subset(assoc_104, !is.na(Target) & Target != "" & Target != "None")
assoc_104$T.start <- as.numeric(assoc_104$T.start)

# Build ordering
assoc_104$T.start <- as.numeric(assoc_104$T.start)

# Extract chromosome number from Target
assoc_104$chrnum <- suppressWarnings(
  as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_104$Target)))

assoc_104$chrnum[is.na(assoc_104$chrnum)] <- 999

# Order queries exactly like D-genies
assoc_104_ord <- assoc_104[order(assoc_104$chrnum, 
                                 assoc_104$T.start, 
                                 assoc_104$Query), ]


# This is the query (104) contig order to give pafr
qlev_104 <- assoc_104_ord$Query

# Target (USA) order — keep chromosomes in numeric order
tlev_104 <- unique(assoc_104_ord$Target)
tlev_104 <- tlev_104[order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", 
                                                           "\\1", 
                                                           tlev_104))))]

# Make sure ordering names exist in the PAF
qlev_104 <- qlev_104[qlev_104 %in% unique(WPMUSA_vs_104_oriented_Dgenies$qname)]
tlev_104 <- tlev_104[tlev_104 %in% unique(WPMUSA_vs_104_oriented_Dgenies$tname)]

# Plot
WPMUSA_vs_104_oriented_plot <- dotplot(
  WPMUSA_vs_104_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_104, target = tlev_104),
  label_seqs = FALSE,   # TRUE will likely be unreadable for many scaffolds
  xlab = "104 (query)",
  ylab = "USA reference")

########################################################################

#Bgt21_2
#Bgt21_2 oriented (D-genies exported)
WPMUSA_vs_Bgt21_2_oriented_Dgenies  <- 
  read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_Bgt21_2_GWHFLAB00000000.1.genome_to_Bgt_USA_2_genome_v1.paf")
assoc_Bgt21_2 <- read.delim(
  "Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/Bgt21_2_GWHFLAB00000000.1.genome_Bgt_USA_2_genome_v1_assoc.tsv",
  sep = "\t", header = TRUE, stringsAsFactors = FALSE
)

# --- clean assoc (handles D-genies placeholders like "None") ---
assoc_Bgt21_2$Query  <- trimws(assoc_Bgt21_2$Query)
assoc_Bgt21_2$Target <- trimws(assoc_Bgt21_2$Target)
assoc_Bgt21_2 <- subset(assoc_Bgt21_2, !is.na(Target) & Target != "" & Target != "None")

# --- build ordering from assoc ---
assoc_Bgt21_2$T.start <- as.numeric(assoc_Bgt21_2$T.start)
assoc_Bgt21_2$chrnum <- suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_Bgt21_2$Target)))
assoc_Bgt21_2$chrnum[is.na(assoc_Bgt21_2$chrnum)] <- 999

assoc_Bgt21_2_ord <- assoc_Bgt21_2[order(
  assoc_Bgt21_2$chrnum,
  assoc_Bgt21_2$T.start,
  assoc_Bgt21_2$Query
), ]

qlev_Bgt21_2 <- assoc_Bgt21_2_ord$Query

tlev_Bgt21_2 <- unique(assoc_Bgt21_2_ord$Target)
tlev_Bgt21_2 <- tlev_Bgt21_2[order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev_Bgt21_2))))]

# --- ensure ordering names exist in the PAF ---
qlev_Bgt21_2 <- qlev_Bgt21_2[qlev_Bgt21_2 %in% unique(WPMUSA_vs_Bgt21_2_oriented_Dgenies$qname)]
tlev_Bgt21_2 <- tlev_Bgt21_2[tlev_Bgt21_2 %in% unique(WPMUSA_vs_Bgt21_2_oriented_Dgenies$tname)]

# --- plot ---
WPMUSA_vs_Bgt21_2_oriented_plot <- 
  dotplot(
  WPMUSA_vs_Bgt21_2_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_Bgt21_2, target = tlev_Bgt21_2),
  label_seqs = FALSE,
  xlab = "Bgt21_2 (query)",
  ylab = "USA reference"
)

########################################################################
# THUN12 .paf oriented
WPMUSA_vs_THUN12_oriented_Dgenies  <- 
  read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_GCA_905067625.1_Bgtriticale_THUN12_genome_v1_2_genomic_to_Bgt_USA_2_genome_v1.paf")

assoc_THUN12 <- read.delim(
  "Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/GCA_905067625.1_Bgtriticale_THUN12_genome_v1_2_genomic_Bgt_USA_2_genome_v1_assoc.tsv",
  sep = "\t", header = TRUE, stringsAsFactors = FALSE
)

# --- clean assoc (handles D-genies placeholders like "None") ---
assoc_THUN12$Query  <- trimws(assoc_THUN12$Query)
assoc_THUN12$Target <- trimws(assoc_THUN12$Target)
assoc_THUN12 <- subset(assoc_THUN12, !is.na(Target) & Target != "" & Target != "None")

# --- build ordering from assoc ---
assoc_THUN12$T.start <- as.numeric(assoc_THUN12$T.start)
assoc_THUN12$chrnum <- suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", 
                                                       assoc_THUN12$Target)))
assoc_THUN12$chrnum[is.na(assoc_THUN12$chrnum)] <- 999

assoc_THUN12_ord <- assoc_THUN12[order(
  assoc_THUN12$chrnum,
  assoc_THUN12$T.start,
  assoc_THUN12$Query
), ]

qlev_THUN12 <- assoc_THUN12_ord$Query

tlev_THUN12 <- unique(assoc_THUN12_ord$Target)
tlev_THUN12 <- tlev_THUN12[order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", 
                                                                 "\\1", 
                                                                 tlev_THUN12))))]
# --- ensure ordering names exist in the PAF ---
qlev_THUN12 <- qlev_THUN12[qlev_THUN12 %in% unique(WPMUSA_vs_THUN12_oriented_Dgenies$qname)]
tlev_THUN12 <- tlev_THUN12[tlev_THUN12 %in% unique(WPMUSA_vs_THUN12_oriented_Dgenies$tname)]

# --- plot ---
WPMUSA_vs_THUN12_oriented_plot <- 
  dotplot(
  WPMUSA_vs_THUN12_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_THUN12, target = tlev_THUN12),
  label_seqs = TRUE,   # THUN12 is chromosome-level, so this should stay readable
  xlab = "THUN12 (query)",
  ylab = "USA reference"
)

########################################################################
#172 .paf oriented
WPMUSA_vs_172_oriented_Dgenies  <- 
  read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_172.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_to_Bgt_USA_2_genome_v1.paf")

assoc_172 <- read.delim(
  "Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/172.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_Bgt_USA_2_genome_v1_assoc.tsv",
  sep = "\t", header = TRUE, stringsAsFactors = FALSE
)

# --- clean assoc (handles D-genies placeholders like "None") ---
assoc_172$Query  <- trimws(assoc_172$Query)
assoc_172$Target <- trimws(assoc_172$Target)
assoc_172 <- subset(assoc_172, !is.na(Target) & Target != "" & Target != "None")

# --- build ordering from assoc ---
assoc_172$T.start <- as.numeric(assoc_172$T.start)
assoc_172$chrnum <- suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_172$Target)))
assoc_172$chrnum[is.na(assoc_172$chrnum)] <- 999

assoc_172_ord <- assoc_172[order(
  assoc_172$chrnum,
  assoc_172$T.start,
  assoc_172$Query
), ]

qlev_172 <- assoc_172_ord$Query
tlev_172 <- unique(assoc_172_ord$Target)
tlev_172 <- tlev_172[order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev_172))))]

# --- ensure ordering names exist in the PAF ---
qlev_172 <- qlev_172[qlev_172 %in% unique(WPMUSA_vs_172_oriented_Dgenies$qname)]
tlev_172 <- tlev_172[tlev_172 %in% unique(WPMUSA_vs_172_oriented_Dgenies$tname)]

# --- plot ---
WPMUSA_vs_172_oriented_plot <- dotplot(
  WPMUSA_vs_172_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_172, target = tlev_172),
  label_seqs = FALSE,
  xlab = "172 (query)",
  ylab = "USA reference"
)

########################################################################
# 046 .paf oriented 
WPMUSA_vs_046_oriented_Dgenies  <- 
  read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_046.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_to_Bgt_USA_2_genome_v1.paf")

assoc_046 <- read.delim(
  "Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/046.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_Bgt_USA_2_genome_v1_assoc.tsv",
  sep = "\t", header = TRUE, stringsAsFactors = FALSE
)

# --- clean assoc (handles D-genies placeholders like "None") ---
assoc_046$Query  <- trimws(as.character(assoc_046$Query))
assoc_046$Target <- trimws(as.character(assoc_046$Target))
assoc_046 <- subset(assoc_046, !is.na(Target) & Target != "" & Target != "None")

# --- build ordering from assoc (force atomic vectors to avoid order() issues) ---
assoc_046$T.start <- as.numeric(as.character(assoc_046$T.start))
assoc_046$chrnum <- suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_046$Target)))
assoc_046$chrnum[is.na(assoc_046$chrnum)] <- 999

assoc_046_ord <- assoc_046[order(
  assoc_046$chrnum,
  assoc_046$T.start,
  assoc_046$Query
), ]

qlev_046 <- assoc_046_ord$Query

tlev_046 <- unique(assoc_046_ord$Target)
tlev_046 <- tlev_046[order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev_046))))]

# --- ensure ordering names exist in the PAF ---
qlev_046 <- qlev_046[qlev_046 %in% unique(WPMUSA_vs_046_oriented_Dgenies$qname)]
tlev_046 <- tlev_046[tlev_046 %in% unique(WPMUSA_vs_046_oriented_Dgenies$tname)]

# --- plot ---
WPMUSA_vs_046_oriented_plot <- dotplot(
  WPMUSA_vs_046_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_046, target = tlev_046),
  label_seqs = FALSE,
  xlab = "046 (query)",
  ylab = "USA reference"
)

########################################################################
#130 .paf oriented
WPMUSA_vs_130_oriented_Dgenies  <- 
  read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_130.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_to_Bgt_USA_2_genome_v1.paf")

assoc_130 <- read.delim(
  "Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/130.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_Bgt_USA_2_genome_v1_assoc.tsv",
  sep = "\t", header = TRUE, stringsAsFactors = FALSE
)


# --- clean assoc (handles D-genies placeholders like "None") ---
assoc_130$Query  <- trimws(as.character(assoc_130$Query))
assoc_130$Target <- trimws(as.character(assoc_130$Target))
assoc_130 <- subset(assoc_130, !is.na(Target) & Target != "" & Target != "None")

# --- build ordering from assoc ---
assoc_130$T.start <- as.numeric(as.character(assoc_130$T.start))
assoc_130$chrnum <- suppressWarnings(
  as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_130$Target))
)
assoc_130$chrnum[is.na(assoc_130$chrnum)] <- 999

assoc_130_ord <- assoc_130[order(
  assoc_130$chrnum,
  assoc_130$T.start,
  assoc_130$Query
), ]

qlev_130 <- assoc_130_ord$Query

tlev_130 <- unique(assoc_130_ord$Target)
tlev_130 <- tlev_130[
  order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev_130))))
]

# --- ensure ordering names exist in the PAF ---
qlev_130 <- qlev_130[qlev_130 %in% unique(WPMUSA_vs_130_oriented_Dgenies$qname)]
tlev_130 <- tlev_130[tlev_130 %in% unique(WPMUSA_vs_130_oriented_Dgenies$tname)]

# --- plot ---
WPMUSA_vs_130_oriented_plot <- dotplot(
  WPMUSA_vs_130_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_130, target = tlev_130),
  label_seqs = FALSE,
  xlab = "130 (query)",
  ylab = "USA reference"
)

########################################################################
#171 .paf oriented
WPMUSA_vs_171_oriented_Dgenies  <- 
  read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_171.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_to_Bgt_USA_2_genome_v1.paf")

assoc_171 <- read.delim(
  "Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/171.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_Bgt_USA_2_genome_v1_assoc.tsv",
  sep = "\t", header = TRUE, stringsAsFactors = FALSE
)

# --- clean assoc (handles D-genies placeholders like "None") ---
assoc_171$Query  <- trimws(as.character(assoc_171$Query))
assoc_171$Target <- trimws(as.character(assoc_171$Target))
assoc_171 <- subset(assoc_171, !is.na(Target) & Target != "" & Target != "None")

# --- build ordering from assoc ---
assoc_171$T.start <- as.numeric(as.character(assoc_171$T.start))
assoc_171$chrnum <- suppressWarnings(
  as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_171$Target))
)
assoc_171$chrnum[is.na(assoc_171$chrnum)] <- 999

assoc_171_ord <- assoc_171[order(
  assoc_171$chrnum,
  assoc_171$T.start,
  assoc_171$Query
), ]

qlev_171 <- assoc_171_ord$Query

tlev_171 <- unique(assoc_171_ord$Target)
tlev_171 <- tlev_171[
  order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev_171))))
]

# --- ensure ordering names exist in the PAF ---
qlev_171 <- qlev_171[qlev_171 %in% unique(WPMUSA_vs_171_oriented_Dgenies$qname)]
tlev_171 <- tlev_171[tlev_171 %in% unique(WPMUSA_vs_171_oriented_Dgenies$tname)]

# --- plot ---
WPMUSA_vs_171_oriented_plot <- dotplot(
  WPMUSA_vs_171_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_171, target = tlev_171),
  label_seqs = FALSE,
  xlab = "171 (query)",
  ylab = "USA reference"
)

########################################################################
# 127 .paf oriented
WPMUSA_vs_127_oriented_Dgenies  <- 
  read_paf("Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/map_127.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_to_Bgt_USA_2_genome_v1.paf")

assoc_127 <- read.delim(
  "Z:/WPM_project/WPM_genome/ONT_assembly/mapping_paf/D_genies_mapping/127.flye.medaka.fasta.k25.w300.z1000.ntLink.scaffolds.gap_fill_Bgt_USA_2_genome_v1_assoc.tsv",
  sep = "\t", header = TRUE, stringsAsFactors = FALSE
)

# --- clean assoc (handles D-genies placeholders like "None") ---
assoc_127$Query  <- trimws(as.character(assoc_127$Query))
assoc_127$Target <- trimws(as.character(assoc_127$Target))
assoc_127 <- subset(assoc_127, !is.na(Target) & Target != "" & Target != "None")

# --- build ordering from assoc ---
assoc_127$T.start <- as.numeric(as.character(assoc_127$T.start))
assoc_127$chrnum <- suppressWarnings(
  as.integer(sub(".*chr-0*([0-9]+).*", "\\1", assoc_127$Target))
)
assoc_127$chrnum[is.na(assoc_127$chrnum)] <- 999

assoc_127_ord <- assoc_127[order(
  assoc_127$chrnum,
  assoc_127$T.start,
  assoc_127$Query
), ]

qlev_127 <- assoc_127_ord$Query

tlev_127 <- unique(assoc_127_ord$Target)
tlev_127 <- tlev_127[
  order(suppressWarnings(as.integer(sub(".*chr-0*([0-9]+).*", "\\1", tlev_127))))
]

# --- ensure ordering names exist in the PAF ---
qlev_127 <- qlev_127[qlev_127 %in% unique(WPMUSA_vs_127_oriented_Dgenies$qname)]
tlev_127 <- tlev_127[tlev_127 %in% unique(WPMUSA_vs_127_oriented_Dgenies$tname)]

# --- plot ---
WPMUSA_vs_127_oriented_plot <- dotplot(
  WPMUSA_vs_127_oriented_Dgenies,
  order_by = "provided",
  ordering = list(query = qlev_127, target = tlev_127),
  label_seqs = TRUE,
  xlab = "127 (query)",
  ylab = "USA reference"
)

WPMUSA_vs_127_oriented_plot +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

########################################################################
devtools::install_github("thomasp85/patchwork")
library(ggplot2)
library(patchwork)

grid9 <-
  (WPMUSA_vs_046_oriented_plot   | WPMUSA_vs_060_oriented_plot   | WPMUSA_vs_104_oriented_plot) /
  (WPMUSA_vs_127_oriented_plot   | WPMUSA_vs_130_oriented_plot   | WPMUSA_vs_171_oriented_plot) /
  (WPMUSA_vs_172_oriented_plot   | WPMUSA_vs_THUN12_oriented_plot| WPMUSA_vs_Bgt21_2_oriented_plot)

