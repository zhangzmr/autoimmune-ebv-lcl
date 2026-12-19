# Figure 1. UMAP, marker dot plot, sample PCA, and sample-mean boxplots.
# All HCSLERA figures from object/HCSLERA_clustered.rds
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
# Fig. 1B cell-type UMAP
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
# Fig. 1D marker dot plot
######################################################################

# Figure 1: revised cell-type marker dotplot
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
# Fig. 1C sample PCA
######################################################################

# Figure 1: sample-level PCA on raw pseudobulk counts (no RUV)
# Groups: HC / SLE / RA × SLCL / VLCL; features = top 500 HVGs
# Same approach as SLCL_VLCL/code/SLE_analysis.R (raw PCA block)
# Output: plot/figure1/HCSLERA_sample_PCA_raw.pdf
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
  library(grid)
  library(dplyr)
  library(bioscrna)
  library(scgtest)
  library(edgeR)
  library(ggrepel)
})
set.seed(12343258)

dir.create("plot/figure1", showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered_demux.rds")
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(as.character(sce$Group), levels = c("SLCL", "VLCL"))

# Pseudobulk by sample_group
bulk <- convertBulkFilter(sce, group = sce$sample_group, filter = TRUE)
counts <- bulk$counts
metadata <- bulk$metadata

# Standardize ids (convertBulkFilter / scuttle naming varies)
if (!"ids" %in% colnames(metadata) && "sample" %in% colnames(metadata)) {
  metadata$ids <- metadata$sample
}
if (!"ids" %in% colnames(metadata)) {
  metadata$ids <- rownames(metadata)
}
metadata$ids <- as.character(metadata$ids)

# Parse disease × Group from sample ids (e.g. SLE1_SLCL)
metadata$group <- ifelse(grepl("SLCL", metadata$ids), "SLCL", "VLCL")
metadata$sample <- gsub("_SLCL|_VLCL", "", metadata$ids)
metadata$disease <- dplyr::case_when(
  grepl("^HC", metadata$ids) ~ "HC",
  grepl("^SLE", metadata$ids) ~ "SLE",
  grepl("^RA", metadata$ids) ~ "RA",
  TRUE ~ NA_character_
)
stopifnot(!anyNA(metadata$disease), !anyNA(metadata$group))
metadata$disease <- factor(metadata$disease, levels = c("HC", "SLE", "RA"))
metadata$group <- factor(
  metadata$group,
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)
metadata$disease_group <- factor(
  paste0(as.character(metadata$disease), "_", as.character(metadata$group)),
  levels = c(
    "HC_Spontaneous", "HC_B95.8",
    "SLE_Spontaneous", "SLE_B95.8",
    "RA_Spontaneous", "RA_B95.8"
  )
)

# Top 500 HVGs by variance of log2(counts+1); PCA on those genes (scaled)
n_hvg <- 500
counts <- counts[apply(counts, 1, var) != 0, ]
logc <- log2(as.matrix(counts) + 1)
gene_var <- apply(logc, 1, var)
hvg <- names(sort(gene_var, decreasing = TRUE))[seq_len(min(n_hvg, length(gene_var)))]
write.csv(
  data.frame(gene = hvg, variance = gene_var[hvg], rank = seq_along(hvg)),
  "table/HCSLERA_figure1_sample_PCA_raw_top500HVG.csv",
  row.names = FALSE
)

mat <- logc[hvg, , drop = FALSE]
pca_res <- prcomp(t(mat), scale. = TRUE, center = TRUE)
pca_data <- cbind(as.data.frame(pca_res$x), metadata)

pca_var <- pca_res$sdev^2
pca_var_pct <- round(pca_var / sum(pca_var) * 100, 1)

# Color by Group (Spontaneous vs B95.8); shape by disease; large fonts
group_cols <- c(Spontaneous = "#2C3E50", "B95.8" = "#E67E22")
disease_shapes <- c(HC = 16, SLE = 17, RA = 15)
ellipse_level <- 0.99
theme_pca <- theme_classic(base_size = 18) +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 15),
    legend.key.size = unit(1.1, "lines"),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    plot.title = element_text(face = "bold", size = 17),
    plot.margin = margin(10, 10, 8, 8)
  )

p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = group)) +
  geom_point(aes(shape = disease), size = 4.0, stroke = 0.8) +
  scale_color_manual(values = group_cols) +
  scale_shape_manual(values = disease_shapes) +
  guides(
    color = guide_legend(order = 1, override.aes = list(size = 4, shape = 16)),
    shape = guide_legend(order = 2, override.aes = list(size = 4, color = "grey30"))
  ) +
  theme_pca +
  stat_ellipse(aes(group = group), show.legend = FALSE, level = ellipse_level) +
  labs(
    x = paste0("PC1 (", pca_var_pct[1], "%)"),
    y = paste0("PC2 (", pca_var_pct[2], "%)"),
    title = paste0("Sample PCA (raw pseudobulk, top ", length(hvg), " HVGs)")
  )

pdf("plot/figure1/HCSLERA_sample_PCA_raw.pdf", height = 5.2, width = 7.0)
print(p)
dev.off()

# Also write PC scores + metadata for reuse
write.csv(
  pca_data[, c("ids", "sample", "disease", "group", "disease_group", "PC1", "PC2", "PC3")],
  "table/HCSLERA_figure1_sample_PCA_raw_scores.csv",
  row.names = FALSE
)

message("Wrote plot/figure1/HCSLERA_sample_PCA_raw.pdf")
message("HVGs: ", length(hvg), " | Samples: ", nrow(pca_data),
        " | disease_group: ", paste(levels(metadata$disease_group), collapse = ", "))

###########################################################
# TMM-normalized PCA (edgeR TMM → log-CPM; top 500 HVGs)
###########################################################
dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge, method = "TMM")
logcpm <- cpm(dge, log = TRUE, prior.count = 1)
logcpm <- logcpm[apply(logcpm, 1, var) != 0, , drop = FALSE]
gene_var_tmm <- apply(logcpm, 1, var)
hvg_tmm <- names(sort(gene_var_tmm, decreasing = TRUE))[seq_len(min(n_hvg, length(gene_var_tmm)))]
write.csv(
  data.frame(gene = hvg_tmm, variance = gene_var_tmm[hvg_tmm], rank = seq_along(hvg_tmm)),
  "table/HCSLERA_figure1_sample_PCA_TMM_top500HVG.csv",
  row.names = FALSE
)

mat_tmm <- logcpm[hvg_tmm, , drop = FALSE]
pca_tmm <- prcomp(t(mat_tmm), scale. = TRUE, center = TRUE)
pca_data_tmm <- cbind(as.data.frame(pca_tmm$x), metadata)
pca_var_tmm <- pca_tmm$sdev^2
pca_var_pct_tmm <- round(pca_var_tmm / sum(pca_var_tmm) * 100, 1)

p_tmm <- ggplot(pca_data_tmm, aes(x = PC1, y = PC2, color = group)) +
  geom_point(aes(shape = disease), size = 4.0, stroke = 0.8) +
  scale_color_manual(values = group_cols) +
  scale_shape_manual(values = disease_shapes) +
  guides(
    color = guide_legend(order = 1, override.aes = list(size = 4, shape = 16)),
    shape = guide_legend(order = 2, override.aes = list(size = 4, color = "grey30"))
  ) +
  theme_pca +
  stat_ellipse(aes(group = group), show.legend = FALSE, level = ellipse_level) +
  labs(
    x = paste0("PC1 (", pca_var_pct_tmm[1], "%)"),
    y = paste0("PC2 (", pca_var_pct_tmm[2], "%)"),
    title = paste0("Sample PCA (TMM log-CPM, top ", length(hvg_tmm), " HVGs)")
  )

pdf("plot/figure1/HCSLERA_sample_PCA_TMM.pdf", height = 5.2, width = 7.0)
print(p_tmm)
dev.off()

write.csv(
  pca_data_tmm[, c("ids", "sample", "disease", "group", "disease_group", "PC1", "PC2", "PC3")],
  "table/HCSLERA_figure1_sample_PCA_TMM_scores.csv",
  row.names = FALSE
)

message("Wrote plot/figure1/HCSLERA_sample_PCA_TMM.pdf")
message("TMM HVGs: ", length(hvg_tmm), " | Samples: ", nrow(pca_data_tmm))

# Labeled copy: disease-specific sample IDs from hashtag demux
id_map <- c(
  HC1 = "HC17", HC2 = "HC18", HC3 = "HC21", HC4 = "HC26",
  SLE1 = "Biobank 0291", SLE2 = "Biobank 0422", SLE3 = "RVA147", SLE4 = "RVA168",
  RA1 = "RVA130", RA2 = "RVA131", RA3 = "RVA153", RA4 = "RVA164"
)
pca_data_tmm$sample_id <- unname(id_map[as.character(pca_data_tmm$sample)])
stopifnot(!anyNA(pca_data_tmm$sample_id))

p_tmm_lab <- p_tmm +
  geom_text_repel(
    data = subset(pca_data_tmm, group == "Spontaneous"),
    aes(label = sample_id),
    nudge_x = -1.5,
    size = 2.8, fontface = "bold",
    box.padding = 0.25, point.padding = 0.25,
    min.segment.length = 0, segment.size = 0.3,
    max.overlaps = Inf, seed = 1, show.legend = FALSE
  ) +
  geom_text_repel(
    data = subset(pca_data_tmm, group == "B95.8"),
    aes(label = sample_id),
    xlim = c(34, 48), ylim = c(-20, 22),
    direction = "y", hjust = 0,
    size = 2.8, fontface = "bold",
    box.padding = 0.15, point.padding = 0.2,
    min.segment.length = 0, segment.size = 0.3,
    max.overlaps = Inf, seed = 1, show.legend = FALSE
  ) +
  coord_cartesian(xlim = c(-32, 50)) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.margin = margin(12, 14, 8, 8)
  )

pdf("plot/figure1/HCSLERA_sample_PCA_TMM_labeled.pdf", height = 7.0, width = 8.6)
print(p_tmm_lab)
dev.off()
message("Wrote plot/figure1/HCSLERA_sample_PCA_TMM_labeled.pdf")


######################################################################
# Fig. 1E gene boxplots
######################################################################

# Figure 1: gene boxplots by Group (Spontaneous vs B95.8)
# Genes: XBP1, CD1C, ITGAM, GPR183, EBI3, CD70
# Sample-level only
# Output: plot/figure1/HCSLERA_boxplot_<gene>_sample_by_Group.pdf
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
  library(ggrepel)
})
set.seed(12343258)

dir.create("plot/figure1", showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered_demux.rds")
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)

genes <- c("XBP1", "CD1C", "ITGAM", "GPR183", "EBI3", "CD70")
# Display labels (GPR183 = EBI2)
gene_lab <- c(
  XBP1 = "XBP1", CD1C = "CD1C", ITGAM = "ITGAM",
  GPR183 = "GPR183 (EBI2)", EBI3 = "EBI3", CD70 = "CD70"
)
stopifnot(all(genes %in% rownames(sce)))

cols_dis <- c(HC = "#59B78F", SLE = "#E84446", RA = "#7B68EE")
group_cols <- c(Spontaneous = "#2C3E50", "B95.8" = "#E67E22")
box_a <- 0.7
fmtp <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) "p < 0.001" else sprintf("p = %.3g", p)
}
safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_)
}
theme_box <- theme_classic(base_size = 22) +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 22),
    plot.title = element_text(face = "bold", size = 20),
    axis.text.x = element_text(size = 24),
    axis.text.y = element_text(size = 22),
    axis.title.x = element_text(size = 22),
    axis.title.y = element_text(size = 24),
    plot.margin = margin(12, 14, 10, 10)
  )

stats_rows <- list()

for (g in genes) {
  lab <- unname(gene_lab[g])
  message("==== ", g, " (", lab, ") ====")
  expr <- as.numeric(log2(counts(sce)[g, ] + 1))
  meta <- data.frame(
    expr = expr,
    disease = sce$disease,
    Group = sce$Group,
    sample = as.character(sce$sample_group),
    stringsAsFactors = FALSE
  )

  # ----- sample-level -----
  samp <- meta %>%
    group_by(sample, disease, Group) %>%
    summarise(expr = mean(expr), n_cells = n(), .groups = "drop")
  write.csv(
    samp,
    sprintf("table/HCSLERA_figure1_%s_sample_by_Group_scores.csv", g),
    row.names = FALSE
  )
  p_samp <- safe_wilcox(
    samp$expr[samp$Group == "Spontaneous"],
    samp$expr[samp$Group == "B95.8"]
  )
  y_max <- max(samp$expr)
  y_br <- y_max * 1.08
  y_lab <- y_max * 1.18
  if (!is.finite(y_max) || y_max == 0) {
    y_max <- 0.1; y_br <- 0.12; y_lab <- 0.14
  }
  y_lo <- min(samp$expr) * 0.9
  y_hi <- y_lab * 1.08

  p_s <- ggplot(samp, aes(x = Group, y = expr, fill = Group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = box_a, linewidth = 0.45) +
    geom_jitter(aes(color = disease), width = 0.12, size = 3.0, alpha = 0.95) +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.6) +
    annotate("text", x = 1.5, y = y_lab, label = fmtp(p_samp), size = 9) +
    scale_x_discrete(labels = c(Spontaneous = "Spontaneous\nLCLs", "B95.8" = "B95.8\nLCLs")) +
    scale_fill_manual(values = group_cols, guide = "none") +
    scale_color_manual(values = cols_dis) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    coord_cartesian(ylim = c(y_lo, y_hi)) +
    labs(
      x = NULL,
      y = lab,
      title = lab
    ) +
    theme_box +
    theme(axis.text.x = element_text(size = 24, lineheight = 0.95))
  pdf(
    sprintf("plot/figure1/HCSLERA_boxplot_%s_sample_by_Group.pdf", g),
    width = 6.6, height = 5.8
  )
  print(p_s); dev.off()

  # Labeled copy: disease-specific sample IDs from hashtag demux
  id_map <- c(
    HC1 = "HC17", HC2 = "HC18", HC3 = "HC21", HC4 = "HC26",
    SLE1 = "Biobank 0291", SLE2 = "Biobank 0422", SLE3 = "RVA147", SLE4 = "RVA168",
    RA1 = "RVA130", RA2 = "RVA131", RA3 = "RVA153", RA4 = "RVA164"
  )
  samp_lab <- samp %>%
    mutate(
      donor = sub("_SLCL|_VLCL$", "", as.character(sample)),
      sample_id = unname(id_map[donor])
    )
  set.seed(1)
  samp_lab$xj <- as.numeric(samp_lab$Group) +
    runif(nrow(samp_lab), -0.12, 0.12)
  p_lab <- ggplot(samp_lab, aes(x = xj, y = expr)) +
    geom_boxplot(
      aes(x = as.numeric(Group), fill = Group, group = Group),
      width = 0.55, outlier.shape = NA, alpha = box_a, linewidth = 0.45
    ) +
    geom_point(aes(color = disease), size = 3.0, alpha = 0.95) +
    geom_text_repel(
      aes(label = sample_id, color = disease),
      size = 3.2, fontface = "bold",
      box.padding = 0.35, point.padding = 0.25,
      min.segment.length = 0, segment.size = 0.25,
      max.overlaps = Inf, seed = 1, show.legend = FALSE
    ) +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.6) +
    annotate("text", x = 1.5, y = y_lab, label = fmtp(p_samp), size = 9) +
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c("Spontaneous\nLCLs", "B95.8\nLCLs")
    ) +
    scale_fill_manual(values = group_cols, guide = "none") +
    scale_color_manual(values = cols_dis) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    coord_cartesian(xlim = c(0.45, 2.55), ylim = c(y_lo, y_hi)) +
    labs(
      x = NULL,
      y = lab,
      title = lab
    ) +
    theme_box +
    theme(axis.text.x = element_text(size = 24, lineheight = 0.95))
  pdf(
    sprintf("plot/figure1/HCSLERA_boxplot_%s_sample_by_Group_labeled.pdf", g),
    width = 8.2, height = 6.4
  )
  print(p_lab); dev.off()

  stats_rows[[g]] <- data.frame(
    gene = g, label = lab,
    mean_Spontaneous_sample = mean(samp$expr[samp$Group == "Spontaneous"]),
    mean_B95.8_sample = mean(samp$expr[samp$Group == "B95.8"]),
    p_sample = p_samp,
    stringsAsFactors = FALSE
  )
  message("  sample p=", fmtp(p_samp))
}

stats <- bind_rows(stats_rows)
write.csv(stats, "table/HCSLERA_figure1_gene_boxplots_by_Group_wilcox.csv", row.names = FALSE)
message("Wrote plot/figure1/HCSLERA_boxplot_*_sample_by_Group.pdf")
message("Done.")
