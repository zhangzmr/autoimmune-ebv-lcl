# Supplement. Composition, lineage markers, EBV heatmap, boxplots, and Tables S1, S2, and S5.


######################################################################
# Fig. S1C composition
######################################################################

# Supplement: cell-type composition stack with cleaned labels.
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
# Fig. S1B lineage markers
######################################################################

# Supplement: lineage-marker purity dotplot.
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
# Fig. S3A EBV expression
######################################################################

# Figure 1: EBV genes × cell type heatmap (SLCL pooled, no disease split)
# Horizontal layout (genes on x, cell types on y) matching figure1 marker dotplot
# Output: plot/figure1/HCSLERA_EBV_genes_by_celltype_SLCL_heatmap.pdf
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
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})
set.seed(12343258)

dir.create("plot/figure1", showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered.rds")
sce <- sce[, as.character(sce$Group) == "SLCL"]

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
)[ct_order]

genes_all <- rownames(sce)
ebv_start <- which(genes_all == "BNRF1")[1]
stopifnot(!is.na(ebv_start))
ebv_genes <- genes_all[ebv_start:length(genes_all)]
tot <- Matrix::rowSums(counts(sce)[ebv_genes, , drop = FALSE])
ebv_in <- ebv_genes[tot > 0]
ebv_drop <- c(
  "LF3", "BBLF4", "BGRF1/BDRF1", "BVRF2", "BBRF3", "BRRF1", "BOLF1", "BRRF2",
  "BORF1", "BSRF1", "BVLF1", "BKRF2", "BSLF1", "BFLF1", "BFRF1A", "BLLF3",
  "BBLF2/BBLF3", "BGLF3", "BDLF3.5", "BXRF1", "BNRF1", "BDLF1"
)
ebv_in <- setdiff(ebv_in, ebv_drop)

mat <- sapply(ct_order, function(ct) {
  ii <- as.character(sce$celltype) == ct
  if (!any(ii)) return(rep(NA_real_, length(ebv_in)))
  Matrix::rowMeans(log2(as.matrix(counts(sce)[ebv_in, ii, drop = FALSE]) + 1))
})
rownames(mat) <- ebv_in
colnames(mat) <- ct_order
write.csv(mat, "table/HCSLERA_figure1_EBV_genes_mean_by_celltype_SLCL.csv")

mat_z <- t(scale(t(mat)))
mat_z[is.nan(mat_z)] <- 0
write.csv(mat_z, "table/HCSLERA_figure1_EBV_genes_zscore_by_celltype_SLCL.csv")

# Display labels for genes
gene_labels <- ebv_in
gene_labels[gene_labels == "EBNA-3B/EBNA-3C"] <- "EBNA-3B/3C"

mat_plot <- t(mat_z)[rev(ct_order), ebv_in, drop = FALSE]
colnames(mat_plot) <- gene_labels
q <- stats::quantile(mat_plot, c(0.05, 0.5, 0.95), na.rm = TRUE)
if (diff(range(q)) < 1e-8) q <- c(-1, 0, 1)
col_fun <- colorRamp2(q, c("#2166AC", "#FFFFFF", "#B2182B"))

ht <- Heatmap(
  mat_plot,
  name = "Row\nz-score",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  row_names_side = "left",
  show_column_names = TRUE,
  row_names_gp = gpar(fontsize = 16),
  column_names_gp = gpar(fontsize = 14, fontface = "italic"),
  column_names_rot = 45,
  border = TRUE,
  rect_gp = gpar(col = "grey75", lwd = 0.3),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 12),
    labels_gp = gpar(fontsize = 11)
  )
)

pdf(
  "plot/figure1/HCSLERA_EBV_genes_by_celltype_SLCL_heatmap.pdf",
  width = 13.5, height = 5.2
)
draw(
  ht,
  column_title = "EBV genes in spontaneous LCLs",
  column_title_gp = gpar(fontsize = 15, fontface = "bold")
)
dev.off()
message("Wrote plot/figure1/HCSLERA_EBV_genes_by_celltype_SLCL_heatmap.pdf")


######################################################################
# Fig. S3A heatmap
######################################################################

# Supplement: EBV genes × cell type heatmap (SLCL pooled).
# Cleaned cell-type labels, larger fonts, legend = Scaled expression.
# Output: plot/supplement/HCSLERA_EBV_genes_by_celltype_SLCL_heatmap.pdf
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
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

out_dir <- "plot/supplement"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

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

mat_z <- as.matrix(read.csv(
  "table/HCSLERA_figure1_EBV_genes_zscore_by_celltype_SLCL.csv",
  row.names = 1, check.names = FALSE
))
stopifnot(all(ct_order %in% colnames(mat_z)))

ebv_in <- rownames(mat_z)
gene_labels <- ebv_in
gene_labels[gene_labels == "EBNA-3B/EBNA-3C"] <- "EBNA-3B/3C"

mat_plot <- t(mat_z)[rev(ct_order), ebv_in, drop = FALSE]
rownames(mat_plot) <- unname(ct_lab[rownames(mat_plot)])
colnames(mat_plot) <- gene_labels

q <- stats::quantile(mat_plot, c(0.05, 0.5, 0.95), na.rm = TRUE)
if (diff(range(q)) < 1e-8) q <- c(-1, 0, 1)
col_fun <- colorRamp2(q, c("#2166AC", "#FFFFFF", "#B2182B"))

ht <- Heatmap(
  mat_plot,
  name = "Scaled\nexpression",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_max_width = max_text_width(
    rownames(mat_plot),
    gp = gpar(fontsize = 20)
  ) + unit(4, "mm"),
  show_column_names = TRUE,
  row_names_gp = gpar(fontsize = 20),
  column_names_gp = gpar(fontsize = 16, fontface = "italic"),
  column_names_rot = 45,
  border = TRUE,
  rect_gp = gpar(col = "grey75", lwd = 0.3),
  show_heatmap_legend = FALSE
)

lgd <- Legend(
  col_fun = col_fun,
  title = "Scaled\nexpression",
  title_gp = gpar(fontsize = 21),
  labels_gp = gpar(fontsize = 20),
  title_position = "topleft",
  title_gap = unit(4, "mm"),
  legend_height = unit(4.2, "cm"),
  grid_width = unit(5, "mm")
)

out_pdf <- file.path(out_dir, "HCSLERA_EBV_genes_by_celltype_SLCL_heatmap.pdf")
pdf(out_pdf, width = 15, height = 6)
draw(
  ht,
  column_title = "EBV genes in spontaneous LCLs",
  column_title_gp = gpar(fontsize = 24, fontface = "bold"),
  heatmap_legend_list = list(lgd),
  padding = unit(c(2, 4, 2, 10), "mm")
)
dev.off()
message("Wrote ", out_pdf)


######################################################################
# Fig. S3B and S3C boxplots
######################################################################

# Supplement: all-cells sample 3-group boxplots in figure4_final format.
# Genes: EBER-1, EBER-2, TBX21; pathways: APC, B Activation, Proliferation.
# 7 x 5 in, no sample ID labels.
# Output: plot/supplement/HCSLERA_<name>_sample_3group.pdf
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

out_dir <- "plot/supplement"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

cols_dis <- c(HC = "#59B78F", SLE = "#E84446", RA = "#7B68EE")
box_a <- 0.7
fmtp <- function(p) {
  if (length(p) != 1 || is.na(p)) return("p = NA")
  if (p < 0.001) "p < 0.001" else sprintf("p = %.3g", p)
}
safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  suppressWarnings(tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_))
}
lab_map3 <- c(
  "Spont. autoimmune" = "Spont.\nautoimmune",
  "Spont. HC" = "Spont.\nHC",
  "B95.8" = "B95.8"
)
cols3 <- c("Spont.\nautoimmune" = "#C0392B", "Spont.\nHC" = "#59B78F", "B95.8" = "#E67E22")

message("Loading SCE")
sce <- readRDS("object/HCSLERA_clustered_demux.rds")
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)
genes_all <- rownames(sce)

module_score <- function(genes) {
  genes <- intersect(genes, genes_all)
  stopifnot(length(genes) > 0)
  as.numeric(Matrix::colMeans(log2(counts(sce)[genes, , drop = FALSE] + 1)))
}
gene_score <- function(gene) {
  stopifnot(gene %in% genes_all)
  as.numeric(log2(counts(sce)[gene, ] + 1))
}

leu <- read.csv("table/HCSLERA_GO_leukocyte_proliferation_genes.csv", stringsAsFactors = FALSE)$gene
lym <- read.csv("table/HCSLERA_GO_lymphocyte_proliferation_genes.csv", stringsAsFactors = FALSE)$gene

tasks <- list(
  list(
    key = "EBER1", title = "EBER-1", y = "EBER-1",
    score = gene_score("EBER-1")
  ),
  list(
    key = "EBER2", title = "EBER-2", y = "EBER-2",
    score = gene_score("EBER-2")
  ),
  list(
    key = "TBX21", title = "TBX21", y = "TBX21",
    score = gene_score("TBX21")
  ),
  list(
    key = "APC", title = "APC", y = "APC",
    score = module_score(
      read.csv("table/HCSLERA_GO_antigen_presentation_genes.csv", stringsAsFactors = FALSE)$gene
    )
  ),
  list(
    key = "B_Activation", title = "B Activation", y = "B Activation",
    score = module_score(
      read.csv("table/HCSLERA_GO_Bcell_activation_reg_genes.csv", stringsAsFactors = FALSE)$gene
    )
  ),
  list(
    key = "Proliferation", title = "Proliferation", y = "Proliferation",
    score = module_score(unique(c(leu, lym)))
  )
)

draw_one <- function(score_vec, title, y_lab, file_key) {
  meta <- data.frame(
    score = score_vec,
    disease = sce$disease,
    Group = sce$Group,
    sample = as.character(sce$sample_group),
    stringsAsFactors = FALSE
  )
  samp <- meta %>%
    group_by(sample, disease, Group) %>%
    summarise(score = mean(score), n_cells = n(), .groups = "drop") %>%
    mutate(
      contrast3 = dplyr::case_when(
        Group == "Spontaneous" & disease == "HC" ~ "Spont. HC",
        Group == "Spontaneous" & disease %in% c("SLE", "RA") ~ "Spont. autoimmune",
        Group == "B95.8" ~ "B95.8",
        TRUE ~ NA_character_
      )
    )
  write.csv(
    samp,
    file.path("table", sprintf("HCSLERA_supplement_%s_sample_scores.csv", file_key)),
    row.names = FALSE
  )

  samp$disease <- factor(samp$disease, levels = c("HC", "SLE", "RA"))
  samp$contrast3 <- factor(
    unname(lab_map3[samp$contrast3]),
    levels = c("Spont.\nautoimmune", "Spont.\nHC", "B95.8")
  )
  a <- samp$score[samp$contrast3 == "Spont.\nautoimmune"]
  b <- samp$score[samp$contrast3 == "Spont.\nHC"]
  cvec <- samp$score[samp$contrast3 == "B95.8"]
  p_ah <- safe_wilcox(a, b)
  p_ab <- safe_wilcox(a, cvec)
  y_max <- max(samp$score, na.rm = TRUE)
  if (!is.finite(y_max) || y_max == 0) y_max <- 0.1
  y1 <- y_max * 1.16
  y2 <- y_max * 1.36
  lab_h <- y_max * 0.06
  y_lo <- min(samp$score, na.rm = TRUE) * 0.85
  set.seed(1)
  samp$xj <- as.numeric(samp$contrast3) + runif(nrow(samp), -0.12, 0.12)

  p <- ggplot(samp, aes(x = xj, y = score)) +
    geom_boxplot(
      aes(x = as.numeric(contrast3), fill = contrast3, group = contrast3),
      width = 0.55, outlier.shape = NA, alpha = box_a, linewidth = 0.5
    ) +
    geom_point(aes(color = disease), size = 3.4, alpha = 0.95) +
    annotate("segment", x = 1, xend = 2, y = y1, yend = y1, linewidth = 0.7) +
    annotate("text", x = 1.5, y = y1 + lab_h, label = fmtp(p_ah), size = 6.5, vjust = 0) +
    annotate("segment", x = 1, xend = 3, y = y2, yend = y2, linewidth = 0.7) +
    annotate("text", x = 2, y = y2 + lab_h, label = fmtp(p_ab), size = 6.5, vjust = 0) +
    scale_x_continuous(breaks = 1:3, labels = levels(samp$contrast3)) +
    scale_fill_manual(values = cols3, guide = "none") +
    scale_color_manual(values = cols_dis) +
    coord_cartesian(ylim = c(y_lo, y2 + lab_h * 2.4), xlim = c(0.4, 3.6)) +
    labs(x = NULL, y = y_lab, title = title) +
    theme_classic(base_size = 22) +
    theme(
      legend.title = element_blank(),
      legend.text = element_text(size = 20),
      legend.key.size = unit(1.15, "lines"),
      plot.title = element_text(face = "bold", size = 22),
      axis.text.x = element_text(size = 20, lineheight = 0.9),
      axis.text.y = element_text(size = 22),
      axis.title.y = element_text(size = 20),
      plot.margin = margin(8, 10, 6, 6)
    )

  out <- file.path(out_dir, sprintf("HCSLERA_%s_sample_3group.pdf", file_key))
  pdf(out, width = 7, height = 5)
  print(p)
  dev.off()
  message("Wrote ", out, "  pHC=", fmtp(p_ah), "  pB95=", fmtp(p_ab))
  invisible(data.frame(
    name = title, p_HC = p_ah, p_B95 = p_ab,
    mean_auto = mean(a), mean_HC = mean(b), mean_B95 = mean(cvec),
    stringsAsFactors = FALSE
  ))
}

hits <- lapply(tasks, function(t) {
  message("Plotting ", t$title)
  draw_one(t$score, t$title, t$y, t$key)
})
tab <- do.call(rbind, hits)
write.csv(tab, file.path(out_dir, "HCSLERA_supplement_3group_tests.csv"), row.names = FALSE)
print(tab)


######################################################################
# Tables S1, S2, and S5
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
