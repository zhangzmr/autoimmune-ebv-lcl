# Sample-level PCA.
# All LCLs, then spontaneous LCLs only.

######################################################################
# Sample PCA, all LCLs
######################################################################

# Sample-level PCA on raw pseudobulk counts (no RUV)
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
# Sample PCA, spontaneous LCLs
######################################################################

# Sample-level PCA on spontaneous LCL cells only.
# Same raw approach as 24_HCSLERA_figure1_sample_PCA_raw.R:
# pseudobulk, log2(counts+1), top 500 HVGs, scaled PCA.
# Also writes TMM log-CPM PCA on all genes (no RUV), then the same
# PCA after RUV k=1 to 5 (control genes from Autoimmune vs HC), one page each.
# Output: plot/figure5_human/HCSLERA_SLCL_sample_PCA_raw_labeled.pdf
#         plot/figure5_human/HCSLERA_SLCL_sample_PCA_RUV_k1to5_labeled.pdf
#         plot/figure5_human/HCSLERA_SLCL_sample_PCA_TMM_allgenes_labeled.pdf
#         plot/figure5_human/HCSLERA_SLCL_sample_PCA_TMM_allgenes_RUV_k1to5_labeled.pdf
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
  library(RUVSeq)
  library(ggrepel)
})
set.seed(12343258)

out_dir <- "plot/figure5_human"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered_demux.rds")
sce <- sce[, as.character(sce$Group) == "SLCL"]
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(as.character(sce$Group), levels = "SLCL")
stopifnot(ncol(sce) > 0)

# Pseudobulk by sample_group (SLCL donors only)
bulk <- convertBulkFilter(sce, group = sce$sample_group, filter = TRUE)
counts <- bulk$counts
metadata <- bulk$metadata

if (!"ids" %in% colnames(metadata) && "sample" %in% colnames(metadata)) {
  metadata$ids <- metadata$sample
}
if (!"ids" %in% colnames(metadata)) {
  metadata$ids <- rownames(metadata)
}
metadata$ids <- as.character(metadata$ids)
stopifnot(all(grepl("SLCL", metadata$ids)))

metadata$sample <- gsub("_SLCL|_VLCL", "", metadata$ids)
metadata$disease <- dplyr::case_when(
  grepl("^HC", metadata$ids) ~ "HC",
  grepl("^SLE", metadata$ids) ~ "SLE",
  grepl("^RA", metadata$ids) ~ "RA",
  TRUE ~ NA_character_
)
stopifnot(!anyNA(metadata$disease))
metadata$disease <- factor(metadata$disease, levels = c("HC", "SLE", "RA"))
metadata$group <- factor("Spontaneous", levels = "Spontaneous")

# Top 500 HVGs by variance of log2(counts+1); PCA on those genes (scaled)
n_hvg <- 500
counts <- counts[apply(counts, 1, var) != 0, ]
logc <- log2(as.matrix(counts) + 1)
gene_var <- apply(logc, 1, var)
hvg <- names(sort(gene_var, decreasing = TRUE))[seq_len(min(n_hvg, length(gene_var)))]
write.csv(
  data.frame(gene = hvg, variance = gene_var[hvg], rank = seq_along(hvg)),
  "table/HCSLERA_figure5_human_SLCL_sample_PCA_raw_top500HVG.csv",
  row.names = FALSE
)

mat <- logc[hvg, , drop = FALSE]
pca_res <- prcomp(t(mat), scale. = TRUE, center = TRUE)
pca_data <- cbind(as.data.frame(pca_res$x), metadata)

pca_var <- pca_res$sdev^2
pca_var_pct <- round(pca_var / sum(pca_var) * 100, 1)

cols_dis <- c(HC = "#59B78F", SLE = "#E84446", RA = "#7B68EE")
disease_shapes <- c(HC = 16, SLE = 17, RA = 15)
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

id_map <- c(
  HC1 = "HC17", HC2 = "HC18", HC3 = "HC21", HC4 = "HC26",
  SLE1 = "Biobank 0291", SLE2 = "Biobank 0422", SLE3 = "RVA147", SLE4 = "RVA168",
  RA1 = "RVA130", RA2 = "RVA131", RA3 = "RVA153", RA4 = "RVA164"
)
pca_data$sample_id <- unname(id_map[as.character(pca_data$sample)])
stopifnot(!anyNA(pca_data$sample_id))

write.csv(
  pca_data[, c("ids", "sample", "disease", "group", "sample_id", "PC1", "PC2", "PC3")],
  "table/HCSLERA_figure5_human_SLCL_sample_PCA_raw_scores.csv",
  row.names = FALSE
)

p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = disease, shape = disease)) +
  geom_point(size = 4.0, stroke = 0.8) +
  geom_text_repel(
    aes(label = sample_id),
    size = 3.2, fontface = "bold",
    box.padding = 0.35, point.padding = 0.3,
    min.segment.length = 0, segment.size = 0.3,
    max.overlaps = Inf, seed = 1, show.legend = FALSE
  ) +
  scale_color_manual(values = cols_dis) +
  scale_shape_manual(values = disease_shapes) +
  guides(
    color = guide_legend(order = 1, override.aes = list(size = 4)),
    shape = "none"
  ) +
  theme_pca +
  theme(plot.margin = margin(12, 14, 8, 8)) +
  labs(
    x = paste0("PC1 (", pca_var_pct[1], "%)"),
    y = paste0("PC2 (", pca_var_pct[2], "%)"),
    title = paste0("SLCL sample PCA (raw pseudobulk, top ", length(hvg), " HVGs)")
  )

pdf(file.path(out_dir, "HCSLERA_SLCL_sample_PCA_raw_labeled.pdf"), height = 5.6, width = 7.2)
print(p)
dev.off()

message("Wrote ", file.path(out_dir, "HCSLERA_SLCL_sample_PCA_raw_labeled.pdf"))
message(
  "HVGs: ", length(hvg),
  " | Samples: ", nrow(pca_data),
  " | PC1 ", pca_var_pct[1], "% | PC2 ", pca_var_pct[2], "%",
  " | disease: ", paste(levels(metadata$disease), collapse = ", ")
)

###########################################################
# TMM log-CPM, all genes. One plot with no RUV, then RUV k=1 to 5.
# RUV control genes come from Autoimmune (SLE+RA) vs HC.
###########################################################
tmm_logcpm <- function(mat) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  mat[!is.finite(mat)] <- 0
  mat[mat < 0] <- 0
  dge <- DGEList(counts = mat)
  dge <- calcNormFactors(dge, method = "TMM")
  logcpm <- cpm(dge, log = TRUE, prior.count = 1)
  logcpm[apply(logcpm, 1, var) > 0, , drop = FALSE]
}

plot_labeled_pca <- function(pca_data, var_pct, title) {
  ggplot(pca_data, aes(x = PC1, y = PC2, color = disease, shape = disease)) +
    geom_point(size = 4.0, stroke = 0.8) +
    geom_text_repel(
      aes(label = sample_id),
      size = 3.2, fontface = "bold",
      box.padding = 0.35, point.padding = 0.3,
      min.segment.length = 0, segment.size = 0.3,
      max.overlaps = Inf, seed = 1, show.legend = FALSE
    ) +
    scale_color_manual(values = cols_dis) +
    scale_shape_manual(values = disease_shapes) +
    guides(
      color = guide_legend(order = 1, override.aes = list(size = 4)),
      shape = "none"
    ) +
    theme_pca +
    theme(plot.margin = margin(12, 14, 8, 8)) +
    labs(
      x = paste0("PC1 (", var_pct[1], "%)"),
      y = paste0("PC2 (", var_pct[2], "%)"),
      title = title
    )
}

run_pca <- function(mat) {
  pca_res <- prcomp(t(mat), scale. = TRUE, center = TRUE)
  pca_data <- cbind(as.data.frame(pca_res$x), metadata)
  pca_data$sample_id <- unname(id_map[as.character(pca_data$sample)])
  stopifnot(!anyNA(pca_data$sample_id))
  var_pct <- round(pca_res$sdev^2 / sum(pca_res$sdev^2) * 100, 1)
  list(data = pca_data, var_pct = var_pct)
}

logcpm <- tmm_logcpm(counts)
pca_tmm <- run_pca(logcpm)
write.csv(
  pca_tmm$data[, c("ids", "sample", "disease", "group", "sample_id", "PC1", "PC2", "PC3")],
  "table/HCSLERA_figure5_human_SLCL_sample_PCA_TMM_allgenes_scores.csv",
  row.names = FALSE
)
p_tmm <- plot_labeled_pca(
  pca_tmm$data, pca_tmm$var_pct,
  paste0("SLCL sample PCA (TMM log-CPM, all ", nrow(logcpm), " genes)")
)
tmm_pdf <- file.path(out_dir, "HCSLERA_SLCL_sample_PCA_TMM_allgenes_labeled.pdf")
pdf(tmm_pdf, height = 5.6, width = 7.2)
print(p_tmm)
dev.off()
message("Wrote ", tmm_pdf)
message(
  "TMM no RUV | genes: ", nrow(logcpm),
  " | PC1 ", pca_tmm$var_pct[1], "% | PC2 ", pca_tmm$var_pct[2], "%"
)

metadata$status <- factor(
  ifelse(as.character(metadata$disease) == "HC", "HC", "Autoimmune"),
  levels = c("HC", "Autoimmune")
)
design <- model.matrix(~ 0 + status, data = metadata)
colnames(design) <- gsub("status", "", colnames(design))
ruv_contrast <- "Autoimmune-HC"
ruv_pdf <- file.path(out_dir, "HCSLERA_SLCL_sample_PCA_TMM_allgenes_RUV_k1to5_labeled.pdf")
pdf(ruv_pdf, height = 5.6, width = 7.2)

for (k_ruv in 1:5) {
  ruv <- RUVcorrection(
    counts, metadata, design,
    group = "status",
    contrasts = ruv_contrast,
    k = k_ruv, nGenes = 5000
  )
  logcpm_ruv <- tmm_logcpm(ruv$normalizedCounts)
  pca_ruv <- run_pca(logcpm_ruv)
  write.csv(
    pca_ruv$data[, c("ids", "sample", "disease", "group", "sample_id", "PC1", "PC2", "PC3")],
    paste0("table/HCSLERA_figure5_human_SLCL_sample_PCA_TMM_allgenes_RUV", k_ruv, "_scores.csv"),
    row.names = FALSE
  )
  p_ruv <- plot_labeled_pca(
    pca_ruv$data, pca_ruv$var_pct,
    paste0(
      "SLCL sample PCA (TMM log-CPM, RUV k=", k_ruv,
      ", Autoimmune vs HC, all ", nrow(logcpm_ruv), " genes)"
    )
  )
  print(p_ruv)
  message(
    "TMM RUV k=", k_ruv, " | contrast ", ruv_contrast,
    " | genes: ", nrow(logcpm_ruv),
    " | PC1 ", pca_ruv$var_pct[1], "% | PC2 ", pca_ruv$var_pct[2], "%"
  )
}
dev.off()
message("Wrote ", ruv_pdf)

###########################################################
# Top 500 HVG PCA after RUV k = 1 to 5 (no TMM). Kept as its own PDF.
###########################################################
ruv500_pdf <- file.path(out_dir, "HCSLERA_SLCL_sample_PCA_RUV_k1to5_labeled.pdf")
pdf(ruv500_pdf, height = 5.6, width = 7.2)
for (k_ruv in 1:5) {
  ruv <- RUVcorrection(
    counts, metadata, design,
    group = "status",
    contrasts = ruv_contrast,
    k = k_ruv, nGenes = 5000
  )
  ruvcounts <- log2(as.matrix(ruv$normalizedCounts) + 1)
  ruvcounts <- ruvcounts[apply(ruvcounts, 1, var) != 0, , drop = FALSE]
  gene_var_ruv <- apply(ruvcounts, 1, var)
  hvg_ruv <- names(sort(gene_var_ruv, decreasing = TRUE))[seq_len(min(n_hvg, length(gene_var_ruv)))]
  write.csv(
    data.frame(gene = hvg_ruv, variance = gene_var_ruv[hvg_ruv], rank = seq_along(hvg_ruv)),
    paste0("table/HCSLERA_figure5_human_SLCL_sample_PCA_RUV", k_ruv, "_top500HVG.csv"),
    row.names = FALSE
  )
  pca_ruv <- run_pca(ruvcounts[hvg_ruv, , drop = FALSE])
  write.csv(
    pca_ruv$data[, c("ids", "sample", "disease", "group", "sample_id", "PC1", "PC2", "PC3")],
    paste0("table/HCSLERA_figure5_human_SLCL_sample_PCA_RUV", k_ruv, "_scores.csv"),
    row.names = FALSE
  )
  print(plot_labeled_pca(
    pca_ruv$data, pca_ruv$var_pct,
    paste0("SLCL sample PCA (RUV k=", k_ruv, ", Autoimmune vs HC, top ", length(hvg_ruv), " HVGs)")
  ))
  if (k_ruv == 2) {
    p_k2 <- ggplot(pca_ruv$data, aes(x = PC1, y = PC2, color = disease)) +
      geom_point(size = 4.5) +
      stat_ellipse(aes(group = disease), level = 0.80, show.legend = FALSE) +
      scale_color_manual(values = cols_dis) +
      theme_pca +
      theme(
        plot.margin = margin(10, 12, 8, 8),
        legend.text = element_text(size = 20),
        axis.title = element_text(size = 22),
        axis.text = element_text(size = 18),
        plot.title = element_text(face = "bold", size = 22)
      ) +
      labs(
        x = paste0("PC1 (", pca_ruv$var_pct[1], "%)"),
        y = paste0("PC2 (", pca_ruv$var_pct[2], "%)"),
        title = "Spontaneous LCLs"
      )
    k2_pdf <- file.path(out_dir, "HCSLERA_SLCL_sample_PCA_RUV2_ellipse.pdf")
    pdf(k2_pdf, height = 5, width = 6)
    print(p_k2)
    dev.off()
    message("Wrote ", k2_pdf)
  }
  message(
    "RUV k=", k_ruv, " top ", length(hvg_ruv),
    " | PC1 ", pca_ruv$var_pct[1], "% | PC2 ", pca_ruv$var_pct[2], "%"
  )
}
dev.off()
message("Wrote ", ruv500_pdf)
