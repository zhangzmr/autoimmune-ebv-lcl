# Cell-type annotation.
# UMAP, marker dot plot, lineage markers, cluster composition, and Tables S1, S2, and S5.

rm(list = ls())
# Project root contains object/ and table/. Run from that directory, or set SLCL_ROOT.
slcl_root <- Sys.getenv("SLCL_ROOT", unset = "")
if (!nzchar(slcl_root)) {
  cand <- c(getwd(), normalizePath("..", mustWork = FALSE), normalizePath("../..", mustWork = FALSE))
  ok <- function(d) {
    file.exists(file.path(d, "object", "HCSLERA_clustered_demux.rds")) ||
      file.exists(file.path(d, "object", "HCSLERA_clustered.rds")) ||
      file.exists(file.path(d, "object", "allcells_clustered.rds"))
  }
  hit <- cand[vapply(cand, ok, logical(1))]
  if (!length(hit)) stop("Set the working directory to the project root, or set SLCL_ROOT.")
  slcl_root <- hit[1]
}
setwd(slcl_root)
library(SingleCellExperiment)
library(bioscrna)
library(ggplot2)
set.seed(12343258)

dir.create("plot/figure1", showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered.rds")

# Manuscript1-style cell types (1:1 with renumbered clusters); colors = cluster colors
celltype_map <- c(
  "1" = "Cycling_S",
  "2" = "Cycling_G2M",
  "3" = "Plasmablast_like",
  "4" = "Resting_B_like",
  "5" = "Activated_B_like",
  "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG",
  "8" = "GC_like",
  "9" = "Plasmablast_like_IFN"
)
sce$cellcluster <- factor(
  paste0("c", as.character(sce$cluster_MNN)),
  levels = paste0("c", names(celltype_map))
)
sce$celltype <- factor(
  unname(celltype_map[as.character(sce$cluster_MNN)]),
  levels = unname(celltype_map)
)
if (!"disease_group" %in% colnames(colData(sce))) {
  sce$disease_group <- paste0(sce$disease, "_", sce$Group)
}

cluster_colors <- c(
  "c1" = "#E6A817", "c2" = "#F4D03F", "c3" = "#C0392B", "c4" = "#2980B9",
  "c5" = "#1ABC9C", "c6" = "#8E44AD", "c7" = "#27AE60", "c8" = "#E67E22",
  "c9" = "#2C3E50"
)
cluster_colors <- cluster_colors[levels(sce$cellcluster)]
# Same palette keyed by celltype name (keeps UMAP/dotplot colors aligned with clusters)
celltype_colors <- setNames(unname(cluster_colors), unname(celltype_map))

###########################################################
# Cell-type UMAP
###########################################################
pdf("plot/figure1/HCSLERA_UMAP_celltypes.pdf", width = 9, height = 6)
print(
  reducedPlot(sce, var = "celltype", reduction.use = "UMAP_corrected",
              size = 0.5, do.raster = TRUE, do.label = FALSE, main = "Cell Types") +
    scale_color_manual(values = celltype_colors) +
    theme(legend.title = element_blank())
)
dev.off()
message("Wrote plot/figure1/HCSLERA_UMAP_celltypes.pdf")

######################################################################
# Marker dot plot
######################################################################

# Cell-type marker dot plot
# Saves: plot/figure1/HCSLERA_dotplot_celltypes.pdf
rm(list = ls())
# Project root contains object/ and table/. Run from that directory, or set SLCL_ROOT.
slcl_root <- Sys.getenv("SLCL_ROOT", unset = "")
if (!nzchar(slcl_root)) {
  cand <- c(getwd(), normalizePath("..", mustWork = FALSE), normalizePath("../..", mustWork = FALSE))
  ok <- function(d) {
    file.exists(file.path(d, "object", "HCSLERA_clustered_demux.rds")) ||
      file.exists(file.path(d, "object", "HCSLERA_clustered.rds")) ||
      file.exists(file.path(d, "object", "allcells_clustered.rds"))
  }
  hit <- cand[vapply(cand, ok, logical(1))]
  if (!length(hit)) stop("Set the working directory to the project root, or set SLCL_ROOT.")
  slcl_root <- hit[1]
}
setwd(slcl_root)
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
})
set.seed(12343258)

dir.create("plot/figure1", showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered.rds")
celltype_map <- c(
  "1" = "Cycling_S",
  "2" = "Cycling_G2M",
  "3" = "Plasmablast_like",
  "4" = "Resting_B_like",
  "5" = "Activated_B_like",
  "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG",
  "8" = "GC_like",
  "9" = "Plasmablast_like_IFN"
)
ct_order <- c(
  "Resting_B_like", "Activated_B_like", "Activated_MIR155HG", "GC_like",
  "Plasmablast_like", "Plasmablast_like_IFN",
  "Cycling_S", "Cycling_G2M", "Lytic_EBV"
)
ct_lab <- c(
  Resting_B_like = "Resting B",
  Activated_B_like = "Activated B",
  Activated_MIR155HG = "Activated B (miR155)",
  GC_like = "GC-like",
  Plasmablast_like = "Plasmablast",
  Plasmablast_like_IFN = "Plasmablast IFN",
  Cycling_S = "Cycling S",
  Cycling_G2M = "Cycling G2M",
  Lytic_EBV = "Lytic EBV"
)
sce$celltype <- factor(
  unname(celltype_map[as.character(sce$cluster_MNN)]),
  levels = ct_order
)

cluster_colors <- c(
  "c1" = "#E6A817", "c2" = "#F4D03F", "c3" = "#C0392B", "c4" = "#2980B9",
  "c5" = "#1ABC9C", "c6" = "#8E44AD", "c7" = "#27AE60", "c8" = "#E67E22",
  "c9" = "#2C3E50"
)
ct_from_cluster <- setNames(unname(celltype_map), paste0("c", names(celltype_map)))
celltype_colors <- setNames(
  unname(cluster_colors[names(ct_from_cluster)]),
  unname(ct_from_cluster)
)
celltype_colors <- celltype_colors[ct_order]

# Revised identity markers (vs manuscript1 panel):
# - add MIR155HG/IKZF3/IRF4, TCL1A, HIST1H4C, UBE2C, MX1/IFITM1, CD83
# - EBV: popular latency genes EBNA-1/EBNA-2/EBNA-3A/LMP-1 (BZLF1/BMRF1 undetectable here)
# - drop weak/nonspecific: CD19, CD24, CD79A, BCL2, INPP5D, ST6GAL1, SLAMF1,
#   STAT1, IGHM/IGHG3, HSPA5, PRKCB; drop less-common lytic BHLF1/BALF2/BARF1/BRLF1
markers_order <- c(
  "MS4A1", "IGHD", "TCL1A", "FCER2", "CR2", "MEF2C",
  "HLA-DRA", "HLA-DRB1", "SRGN", "CD83",
  "MIR155HG", "IKZF3", "IRF4",
  "AICDA", "GCSAM", "CCR7",
  "JCHAIN", "MZB1", "XBP1", "IGHG1", "CD38",
  "ISG15", "IFI44L", "MX1", "IFITM1",
  "MKI67", "PCNA", "TYMS", "HIST1H4C", "TOP2A", "CENPF", "UBE2C",
  "EBNA-1", "EBNA-2", "EBNA-3A", "LMP-1"
)
blocks <- c(
  rep("Resting_B", 6),
  rep("Activated_B", 4),
  rep("Activated_MIR155HG", 3),
  rep("GC_like", 3),
  rep("Plasmablast", 5),
  rep("IFN", 4),
  rep("Cycling", 7),
  rep("EBV", 4)
)
stopifnot(length(markers_order) == length(blocks))

missing <- setdiff(markers_order, rownames(sce))
if (length(missing)) message("Missing (skipped): ", paste(missing, collapse = ", "))
markers <- markers_order[markers_order %in% rownames(sce)]
markers <- markers[apply(logcounts(sce)[markers, , drop = FALSE], 1, var) > 0]
markers <- markers_order[markers_order %in% markers]
blocks <- blocks[markers_order %in% markers]

write.csv(
  data.frame(gene = markers, block = blocks, stringsAsFactors = FALSE),
  "table/HCSLERA_figure1_celltype_markers.csv",
  row.names = FALSE
)

###########################################################
# Horizontal dotplot: genes on x, cell types on y
###########################################################
expr <- as.matrix(logcounts(sce)[markers, , drop = FALSE])
cnt <- as.matrix(counts(sce)[markers, , drop = FALSE])
ct <- as.character(sce$celltype)

dot_df <- bind_rows(lapply(ct_order, function(ctype) {
  ii <- ct == ctype
  data.frame(
    gene = markers,
    celltype = ctype,
    mean_expr = Matrix::rowMeans(expr[, ii, drop = FALSE]),
    pct = 100 * Matrix::rowMeans(cnt[, ii, drop = FALSE] > 0),
    stringsAsFactors = FALSE
  )
}))
dot_df <- dot_df %>%
  group_by(gene) %>%
  mutate(zscore = as.numeric(scale(mean_expr))) %>%
  ungroup()
dot_df$zscore[!is.finite(dot_df$zscore)] <- 0
# Resting at top
dot_df$celltype_lab <- unname(ct_lab[as.character(dot_df$celltype)])
dot_df$celltype_lab <- factor(dot_df$celltype_lab, levels = rev(unname(ct_lab[ct_order])))
dot_df$gene <- factor(dot_df$gene, levels = markers)
zlim <- max(abs(dot_df$zscore), na.rm = TRUE)

p <- ggplot(dot_df, aes(x = gene, y = celltype_lab)) +
  geom_point(aes(size = pct, color = zscore), alpha = 0.95) +
  scale_color_gradient2(
    low = "#1B3B70", mid = "#F8F4F2", high = "#700C22",
    midpoint = 0, limits = c(-zlim, zlim), name = "Scaled\nexpression"
  ) +
  scale_size_area(max_size = 9, name = "% expressing", limits = c(0, 100)) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(
      face = "italic", size = 15, angle = 45, hjust = 1, vjust = 1
    ),
    axis.text.y = element_text(size = 20, color = "black"),
    axis.title = element_blank(),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 18),
    legend.position = "right",
    plot.margin = margin(8, 10, 8, 8)
  )

pdf("plot/figure1/HCSLERA_dotplot_celltypes.pdf", width = 15, height = 5)
print(p)
dev.off()
message("Wrote plot/figure1/HCSLERA_dotplot_celltypes.pdf")

######################################################################
# Cluster composition
######################################################################

# Cell-type composition by disease and virus group.
# Output: plot/supplement/HCSLERA_prop_celltype_by_disease_Group.pdf
rm(list = ls())
# Project root contains object/ and table/. Run from that directory, or set SLCL_ROOT.
slcl_root <- Sys.getenv("SLCL_ROOT", unset = "")
if (!nzchar(slcl_root)) {
  cand <- c(getwd(), normalizePath("..", mustWork = FALSE), normalizePath("../..", mustWork = FALSE))
  ok <- function(d) {
    file.exists(file.path(d, "object", "HCSLERA_clustered_demux.rds")) ||
      file.exists(file.path(d, "object", "HCSLERA_clustered.rds")) ||
      file.exists(file.path(d, "object", "allcells_clustered.rds"))
  }
  hit <- cand[vapply(cand, ok, logical(1))]
  if (!length(hit)) stop("Set the working directory to the project root, or set SLCL_ROOT.")
  slcl_root <- hit[1]
}
setwd(slcl_root)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(scales)
})

out_dir <- "plot/supplement"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered.rds")
celltype_map <- c(
  "1" = "Cycling_S",
  "2" = "Cycling_G2M",
  "3" = "Plasmablast_like",
  "4" = "Resting_B_like",
  "5" = "Activated_B_like",
  "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG",
  "8" = "GC_like",
  "9" = "Plasmablast_like_IFN"
)
ct_order <- c(
  "Resting_B_like", "Activated_B_like", "Activated_MIR155HG", "GC_like",
  "Plasmablast_like", "Plasmablast_like_IFN",
  "Cycling_S", "Cycling_G2M", "Lytic_EBV"
)
ct_lab <- c(
  Resting_B_like = "Resting B",
  Activated_B_like = "Activated B",
  Activated_MIR155HG = "Activated B (miR155)",
  GC_like = "GC-like",
  Plasmablast_like = "Plasmablast",
  Plasmablast_like_IFN = "Plasmablast IFN",
  Cycling_S = "Cycling S",
  Cycling_G2M = "Cycling G2M",
  Lytic_EBV = "Lytic EBV"
)

sce$celltype <- factor(
  unname(celltype_map[as.character(sce$cluster_MNN)]),
  levels = ct_order
)
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spont.", "B95.8")
)

cluster_colors <- c(
  "c1" = "#E6A817", "c2" = "#F4D03F", "c3" = "#C0392B", "c4" = "#2980B9",
  "c5" = "#1ABC9C", "c6" = "#8E44AD", "c7" = "#27AE60", "c8" = "#E67E22",
  "c9" = "#2C3E50"
)
ct_from_cluster <- setNames(unname(celltype_map), paste0("c", names(celltype_map)))
celltype_colors <- setNames(
  unname(cluster_colors[names(ct_from_cluster)]),
  unname(ct_lab[unname(ct_from_cluster)])
)
celltype_colors <- celltype_colors[unname(ct_lab[ct_order])]

meta <- as.data.frame(colData(sce)) %>%
  mutate(
    disease = factor(as.character(disease), levels = c("HC", "SLE", "RA")),
    Group = factor(as.character(Group), levels = c("Spont.", "B95.8")),
    celltype = factor(unname(ct_lab[as.character(celltype)]), levels = unname(ct_lab[ct_order]))
  )

p_prop <- ggplot(meta, aes(x = Group, fill = celltype)) +
  geom_bar(position = "fill", width = 0.75) +
  facet_grid(~ disease, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = celltype_colors, drop = FALSE) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    x = NULL, y = "Proportion",
    title = "Cell type composition"
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    axis.title = element_text(size = 16),
    legend.text = element_text(size = 13),
    legend.title = element_blank(),
    plot.title = element_text(size = 16, face = "bold"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 15),
    panel.spacing.x = unit(1.2, "lines")
  )

out_pdf <- file.path(out_dir, "HCSLERA_prop_celltype_by_disease_Group.pdf")
pdf(out_pdf, width = 8.5, height = 4.6)
print(p_prop)
dev.off()
message("Wrote ", out_pdf)

######################################################################
# Lineage markers
######################################################################

# Lineage-marker dot plot.
# Facets: B95.8 | Spontaneous; x = HC / SLE / RA.
# Dot size = % expressing; only show genes with mean log2(counts+1) > 0.2.
# Output: plot/supplement/HCSLERA_lineage_markers_dotplot_by_disease_group.pdf
rm(list = ls())
# Project root contains object/ and table/. Run from that directory, or set SLCL_ROOT.
slcl_root <- Sys.getenv("SLCL_ROOT", unset = "")
if (!nzchar(slcl_root)) {
  cand <- c(getwd(), normalizePath("..", mustWork = FALSE), normalizePath("../..", mustWork = FALSE))
  ok <- function(d) {
    file.exists(file.path(d, "object", "HCSLERA_clustered_demux.rds")) ||
      file.exists(file.path(d, "object", "HCSLERA_clustered.rds")) ||
      file.exists(file.path(d, "object", "allcells_clustered.rds"))
  }
  hit <- cand[vapply(cand, ok, logical(1))]
  if (!length(hit)) stop("Set the working directory to the project root, or set SLCL_ROOT.")
  slcl_root <- hit[1]
}
setwd(slcl_root)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
  library(ggplot2)
})

out_dir <- "plot/supplement"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

# Rebuild the lineage-marker tables from the clustered object when they are absent.
mean_file <- "table/HCSLERA_lineage_markers_mean_by_disease_group.csv"
pct_file <- "table/HCSLERA_lineage_markers_pct_by_disease_group.csv"
if (!file.exists(mean_file) || !file.exists(pct_file)) {
  sce <- readRDS("object/HCSLERA_clustered.rds")
  genes <- c("CD8A", "CD14", "CD19", "MS4A1", "FCGR3A", "LYZ", "CD4", "FCER1A")
  stopifnot(all(genes %in% rownames(sce)))
  dg <- paste0(as.character(sce$disease), "_", as.character(sce$Group))
  dg_levels <- c("HC_VLCL", "SLE_VLCL", "RA_VLCL", "HC_SLCL", "SLE_SLCL", "RA_SLCL")
  cnt <- counts(sce)[genes, , drop = FALSE]
  logx <- log2(cnt + 1)
  mean_mat <- sapply(dg_levels, function(g) Matrix::rowMeans(logx[, dg == g, drop = FALSE]))
  pct_mat <- sapply(dg_levels, function(g) 100 * Matrix::rowMeans(cnt[, dg == g, drop = FALSE] > 0))
  rownames(mean_mat) <- genes
  rownames(pct_mat) <- genes
  write.csv(mean_mat, mean_file)
  write.csv(pct_mat, pct_file)
  message("Wrote lineage-marker tables")
}

mat <- as.matrix(read.csv(
  "table/HCSLERA_lineage_markers_mean_by_disease_group.csv",
  row.names = 1, check.names = FALSE
))
pct <- as.matrix(read.csv(
  "table/HCSLERA_lineage_markers_pct_by_disease_group.csv",
  row.names = 1, check.names = FALSE
))
genes <- rownames(mat)
gene_levels <- rev(genes)
thresh <- 0.2
col_hi <- "#2171B5"

strain_lab <- c(VLCL = "B95.8", SLCL = "Spontaneous")

dot <- as.data.frame(as.table(mat))
names(dot) <- c("gene", "disease_group", "mean_expr")
pct_df <- as.data.frame(as.table(pct))
names(pct_df) <- c("gene", "disease_group", "pct")
dot$pct <- pct_df$pct[match(
  paste(dot$gene, dot$disease_group),
  paste(pct_df$gene, pct_df$disease_group)
)]
dot$gene <- factor(as.character(dot$gene), levels = gene_levels)
dot$Strain <- factor(
  unname(strain_lab[sub(".*_", "", as.character(dot$disease_group))]),
  levels = c("B95.8", "Spontaneous")
)
dot$Disease <- factor(
  sub("_.*", "", as.character(dot$disease_group)),
  levels = c("HC", "SLE", "RA")
)
dot_plot <- dot[is.finite(dot$mean_expr) & dot$mean_expr > thresh, , drop = FALSE]

p <- ggplot(dot, aes(x = Disease, y = gene)) +
  geom_point(
    data = dot_plot,
    aes(size = pct),
    color = col_hi,
    alpha = 0.95
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  scale_size_area(
    max_size = 14,
    name = "% expressing",
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100)
  ) +
  facet_grid(~ Strain, scales = "free_x", space = "free_x") +
  theme_classic(base_size = 20) +
  theme(
    axis.text.y = element_text(face = "italic", size = 20),
    axis.text.x = element_text(size = 22),
    axis.title = element_blank(),
    strip.background = element_rect(fill = "grey92", color = "grey60"),
    strip.text = element_text(face = "bold", size = 20),
    plot.title = element_text(face = "bold", size = 22, hjust = 0),
    legend.position = "right",
    legend.title = element_text(size = 26),
    legend.text = element_text(size = 24),
    panel.spacing = unit(1.0, "lines"),
    plot.margin = margin(10, 12, 8, 8)
  ) +
  labs(title = "Lineage markers")

out_pdf <- file.path(out_dir, "HCSLERA_lineage_markers_dotplot_by_disease_group.pdf")
pdf(out_pdf, width = 10.5, height = 6.2)
print(p)
dev.off()
message("Wrote ", out_pdf)

######################################################################
# Sample, composition, and marker tables
######################################################################

# Supporting-information tables from the single-cell object.
# S1 sample list, S2 cluster composition, S5 annotation-marker statistics.
rm(list = ls())
# Project root contains object/ and table/. Run from that directory, or set SLCL_ROOT.
slcl_root <- Sys.getenv("SLCL_ROOT", unset = "")
if (!nzchar(slcl_root)) {
  cand <- c(getwd(), normalizePath("..", mustWork = FALSE), normalizePath("../..", mustWork = FALSE))
  ok <- function(d) {
    file.exists(file.path(d, "object", "HCSLERA_clustered_demux.rds")) ||
      file.exists(file.path(d, "object", "HCSLERA_clustered.rds")) ||
      file.exists(file.path(d, "object", "allcells_clustered.rds"))
  }
  hit <- cand[vapply(cand, ok, logical(1))]
  if (!length(hit)) stop("Set the working directory to the project root, or set SLCL_ROOT.")
  slcl_root <- hit[1]
}
setwd(slcl_root)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
})

out_dir <- "table/si"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

id_map <- c(
  HC1 = "HC17", HC2 = "HC18", HC3 = "HC21", HC4 = "HC26",
  SLE1 = "Biobank 0291", SLE2 = "Biobank 0422", SLE3 = "RVA147", SLE4 = "RVA168",
  RA1 = "RVA130", RA2 = "RVA131", RA3 = "RVA153", RA4 = "RVA164"
)
disease_lab <- c(HC = "Healthy", SLE = "SLE", RA = "RA")
strain_lab <- c(SLCL = "Spontaneous", VLCL = "B95.8")
celltype_map <- c(
  "1" = "Cycling_S", "2" = "Cycling_G2M", "3" = "Plasmablast_like",
  "4" = "Resting_B_like", "5" = "Activated_B_like", "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG", "8" = "GC_like", "9" = "Plasmablast_like_IFN"
)
ct_order <- c(
  "Resting_B_like", "Activated_B_like", "Activated_MIR155HG", "GC_like",
  "Plasmablast_like", "Plasmablast_like_IFN",
  "Cycling_S", "Cycling_G2M", "Lytic_EBV"
)
ct_lab <- c(
  Resting_B_like = "Resting B",
  Activated_B_like = "Activated B",
  Activated_MIR155HG = "Activated B (miR155)",
  GC_like = "GC-like",
  Plasmablast_like = "Plasmablast",
  Plasmablast_like_IFN = "Plasmablast IFN",
  Cycling_S = "Cycling S",
  Cycling_G2M = "Cycling G2M",
  Lytic_EBV = "Lytic EBV"
)

message("Loading demux SCE")
sce <- readRDS("object/HCSLERA_clustered_demux.rds")
stopifnot("sample_group" %in% colnames(colData(sce)))
donor <- sub("_SLCL$|_VLCL$", "", as.character(sce$sample_group))
sce$donor_id <- unname(id_map[donor])
stopifnot(!anyNA(sce$donor_id))
sce$disease_lab <- unname(disease_lab[as.character(sce$disease)])
sce$strain <- unname(strain_lab[as.character(sce$Group)])
sce$celltype <- unname(celltype_map[as.character(sce$cluster_MNN)])
stopifnot(!anyNA(sce$celltype), !anyNA(sce$disease_lab), !anyNA(sce$strain))

donor_order <- unname(id_map)
meta <- data.frame(
  donor = sce$donor_id,
  disease = sce$disease_lab,
  strain = sce$strain,
  celltype = sce$celltype,
  stringsAsFactors = FALSE
)
meta$donor <- factor(meta$donor, levels = donor_order)
meta$disease <- factor(meta$disease, levels = c("Healthy", "SLE", "RA"))
meta$strain <- factor(meta$strain, levels = c("Spontaneous", "B95.8"))
meta$celltype <- factor(meta$celltype, levels = ct_order)

s1 <- aggregate(list(cells = rep(1, nrow(meta))), meta[, c("donor", "disease", "strain")], sum)
s1 <- s1[order(s1$disease, s1$donor, s1$strain), ]
write.csv(s1, file.path(out_dir, "Table_S1_samples.csv"), row.names = FALSE)
message("S1 rows ", nrow(s1), " cells ", sum(s1$cells))

s2 <- aggregate(list(n = rep(1, nrow(meta))), meta, sum)
s2_wide <- reshape(s2, idvar = c("donor", "disease", "strain"), timevar = "celltype", direction = "wide")
s2_wide[is.na(s2_wide)] <- 0
s2_wide <- s2_wide[order(s2_wide$disease, s2_wide$donor, s2_wide$strain), ]
count_cols <- paste0("n.", ct_order)
s2_wide$cells <- rowSums(s2_wide[, count_cols])
for (ct in ct_order) {
  n <- s2_wide[[paste0("n.", ct)]]
  s2_wide[[unname(ct_lab[ct])]] <- sprintf("%d (%.1f)", n, 100 * n / s2_wide$cells)
}
s2_out <- s2_wide[, c("donor", "disease", "strain", "cells", unname(ct_lab[ct_order]))]
write.csv(s2_out, file.path(out_dir, "Table_S2_composition.csv"), row.names = FALSE)
message("S2 rows ", nrow(s2_out))

message("Loading clustered SCE for marker statistics")
rm(sce)
gc()
sce <- readRDS("object/HCSLERA_clustered.rds")
sce$celltype <- unname(celltype_map[as.character(sce$cluster_MNN)])
stopifnot(!anyNA(sce$celltype))

markers <- list(
  "Resting B" = c("MS4A1", "IGHD", "TCL1A", "FCER2", "CR2", "MEF2C"),
  "Activated B" = c("HLA-DRA", "HLA-DRB1", "SRGN", "CD83"),
  "Activated B (miR155)" = c("MIR155HG", "IKZF3", "IRF4"),
  "GC-like" = c("AICDA", "GCSAM", "CCR7"),
  "Plasmablast" = c("JCHAIN", "MZB1", "XBP1", "IGHG1", "CD38"),
  "Plasmablast IFN" = c("ISG15", "IFI44L", "MX1", "IFITM1"),
  "Cycling S" = c("MKI67", "PCNA", "TYMS", "HIST1H4C", "TOP2A", "CENPF", "UBE2C"),
  "Cycling G2M" = c("MKI67", "PCNA", "TYMS", "HIST1H4C", "TOP2A", "CENPF", "UBE2C"),
  "Lytic EBV" = c("BHLF1", "BALF2", "BFLF1", "BKRF2", "BARF1")
)
lab_to_ct <- setNames(names(ct_lab), unname(ct_lab))
genes <- unique(unlist(markers))
stopifnot(all(genes %in% rownames(sce)))
cnt <- counts(sce)[genes, , drop = FALSE]
rows <- list()
for (lab in names(markers)) {
  ii <- sce$celltype == lab_to_ct[[lab]]
  stopifnot(any(ii))
  for (g in markers[[lab]]) {
    x <- cnt[g, ]
    mean_in <- mean(x[ii])
    mean_out <- mean(x[!ii])
    rows[[length(rows) + 1L]] <- data.frame(
      cluster = lab,
      gene = g,
      pct_in = 100 * mean(x[ii] > 0),
      pct_out = 100 * mean(x[!ii] > 0),
      log2fc = log2((mean_in + 1) / (mean_out + 1)),
      stringsAsFactors = FALSE
    )
  }
}
s5 <- do.call(rbind, rows)
write.csv(s5, file.path(out_dir, "Table_S5_markers.csv"), row.names = FALSE)
message("S5 rows ", nrow(s5))
message("Done")
