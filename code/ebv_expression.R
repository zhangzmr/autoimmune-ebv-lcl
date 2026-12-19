# EBV gene expression.
# Sample-level tests for all EBV genes, latency III difference heatmap,
# and EBV expression by cell type in spontaneous LCLs.
# Run this before host_pathways.R. The cell-type heatmap reads the EBV test table.

######################################################################
# EBV gene sample tests
######################################################################

# All EBV genes: sample-level 3-group boxplots, all cells and each cell type.
# Output:
#   plot/figure4_add/EBV_genes/
#   plot/figure4_add/EBV_genes/<celltype>/
#   plot/figure4_add/EBV_genes/HCSLERA_EBV_genes_3group_tests.csv
#   plot/figure4_add/EBV_genes/HCSLERA_EBV_genes_3group_both_higher.csv
# both_higher = both Wilcoxon p < 0.05 and Spontaneous autoimmune mean higher.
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

root <- "plot/figure4_add/EBV_genes"
dir.create(root, showWarnings = FALSE, recursive = TRUE)

id_map <- c(
  HC1 = "HC17", HC2 = "HC18", HC3 = "HC21", HC4 = "HC26",
  SLE1 = "Biobank 0291", SLE2 = "Biobank 0422", SLE3 = "RVA147", SLE4 = "RVA168",
  RA1 = "RVA130", RA2 = "RVA131", RA3 = "RVA153", RA4 = "RVA164"
)
cols_dis <- c(HC = "#59B78F", SLE = "#E84446", RA = "#7B68EE")
box_a <- 0.7
celltype_map <- c(
  "1" = "Cycling_S", "2" = "Cycling_G2M", "3" = "Plasmablast_like",
  "4" = "Resting_B_like", "5" = "Activated_B_like", "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG", "8" = "GC_like", "9" = "Plasmablast_like_IFN"
)
ct_order <- unname(celltype_map)
ct_lab <- c(
  Cycling_S = "Cycling S",
  Cycling_G2M = "Cycling G2M",
  Plasmablast_like = "Plasmablast-like",
  Resting_B_like = "Resting B-like",
  Activated_B_like = "Activated B-like",
  Lytic_EBV = "Lytic EBV",
  Activated_MIR155HG = "Activated MIR155HG",
  GC_like = "GC-like",
  Plasmablast_like_IFN = "Plasmablast-like IFN"
)

fmtp <- function(p) {
  if (length(p) != 1 || is.na(p)) return("p = NA")
  if (p < 0.001) "p < 0.001" else sprintf("p = %.3g", p)
}
safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  suppressWarnings(tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_))
}
theme_sc <- theme_classic(base_size = 18) +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    plot.title = element_text(face = "bold", size = 16),
    axis.text.x = element_text(size = 14, lineheight = 0.95),
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 16),
    plot.margin = margin(12, 14, 8, 8)
  )

message("Loading SCE")
sce <- readRDS("object/HCSLERA_clustered_demux.rds")
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)
sce$celltype <- unname(celltype_map[as.character(sce$cluster_MNN)])
stopifnot(!anyNA(sce$celltype))

genes_all <- rownames(sce)
ebv_start <- which(genes_all == "BNRF1")[1]
stopifnot(!is.na(ebv_start))
ebv_genes <- genes_all[ebv_start:length(genes_all)]
message("EBV genes: ", length(ebv_genes))

panel <- dplyr::bind_rows(
  read.csv("table/HCSLERA_autoimmune_panel_EBV_latent.csv", stringsAsFactors = FALSE) %>%
    mutate(panel = "latent"),
  read.csv("table/HCSLERA_autoimmune_panel_EBV_early_lytic.csv", stringsAsFactors = FALSE) %>%
    mutate(panel = "early lytic"),
  read.csv("table/HCSLERA_autoimmune_panel_EBV_IE_lytic.csv", stringsAsFactors = FALSE) %>%
    mutate(panel = "IE lytic")
)
panel_map <- setNames(panel$panel, panel$gene)

message("Scoring EBV genes")
expr <- log2(as.matrix(counts(sce)[ebv_genes, , drop = FALSE]) + 1)
rownames(expr) <- ebv_genes

meta <- data.frame(
  disease = as.character(sce$disease),
  Group = as.character(sce$Group),
  celltype = sce$celltype,
  sample = as.character(sce$sample_group),
  stringsAsFactors = FALSE
)
meta$donor <- sub("_SLCL|_VLCL$", "", meta$sample)
meta$sample_id <- unname(id_map[meta$donor])
stopifnot(!anyNA(meta$sample_id))

subset_index <- c(
  list(All_cells = seq_len(nrow(meta))),
  lapply(ct_order, function(ct) which(meta$celltype == ct))
)
names(subset_index) <- c("All_cells", ct_order)

# Sample-level means: list of matrices, genes x samples, plus sample metadata.
prep_subset <- function(ii) {
  sp <- meta$sample[ii]
  samples <- sort(unique(sp))
  means <- sapply(samples, function(s) {
    rowMeans(expr[, ii[sp == s], drop = FALSE])
  })
  if (is.null(dim(means))) {
    means <- matrix(means, nrow = length(ebv_genes), dimnames = list(ebv_genes, samples))
  }
  info <- meta[match(samples, meta$sample), c("sample", "disease", "Group", "sample_id")]
  info$contrast3 <- dplyr::case_when(
    info$Group == "Spontaneous" & info$disease == "HC" ~ "Spont. HC",
    info$Group == "Spontaneous" & info$disease %in% c("SLE", "RA") ~ "Spont. autoimmune",
    info$Group == "B95.8" ~ "B95.8",
    TRUE ~ NA_character_
  )
  list(means = means, info = info)
}

message("Sample means by subset")
prepared <- lapply(subset_index, prep_subset)

lab_map3 <- c(
  "Spont. autoimmune" = "Spont.\nautoimmune",
  "Spont. HC" = "Spont.\nHC",
  "B95.8" = "B95.8"
)
cols3 <- c("Spont.\nautoimmune" = "#C0392B", "Spont.\nHC" = "#59B78F", "B95.8" = "#E67E22")

draw_one <- function(score, info, y_title, file_label, ct = NULL) {
  samp <- info
  samp$score <- score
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
  y1 <- y_max * 1.06
  y2 <- y_max * 1.20
  lab_h <- y_max * 0.04
  y_lo <- min(samp$score, na.rm = TRUE) * 0.85
  set.seed(1)
  samp$xj <- as.numeric(samp$contrast3) + runif(nrow(samp), -0.12, 0.12)
  plot_title <- if (is.null(ct)) y_title else paste0(y_title, ", ", ct_lab[[ct]])
  pA <- ggplot(samp, aes(x = xj, y = score)) +
    geom_boxplot(
      aes(x = as.numeric(contrast3), fill = contrast3, group = contrast3),
      width = 0.55, outlier.shape = NA, alpha = box_a, linewidth = 0.45
    ) +
    geom_point(aes(color = disease), size = 3.0, alpha = 0.95) +
    geom_text_repel(
      aes(label = sample_id, color = disease),
      size = 2.6, fontface = "bold",
      box.padding = 0.15, point.padding = 0.12,
      min.segment.length = 0, segment.size = 0.25,
      max.overlaps = Inf, seed = 1, show.legend = FALSE,
      ylim = c(y_lo, y1 * 0.98)
    ) +
    annotate("segment", x = 1, xend = 2, y = y1, yend = y1, linewidth = 0.6) +
    annotate("text", x = 1.5, y = y1 + lab_h, label = fmtp(p_ah), size = 5) +
    annotate("segment", x = 1, xend = 3, y = y2, yend = y2, linewidth = 0.6) +
    annotate("text", x = 2, y = y2 + lab_h, label = fmtp(p_ab), size = 5) +
    scale_x_continuous(breaks = 1:3, labels = levels(samp$contrast3)) +
    scale_fill_manual(values = cols3, guide = "none") +
    scale_color_manual(values = cols_dis) +
    coord_cartesian(ylim = c(y_lo, y2 + lab_h * 2.2), xlim = c(0.45, 3.55)) +
    labs(x = NULL, y = y_title, title = plot_title) +
    theme_sc
  out_dir <- if (is.null(ct)) root else file.path(root, ct)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out <- file.path(out_dir, sprintf("HCSLERA_%s_sample_3group_labeled.pdf", file_label))
  pdf(out, width = 8.2, height = 5.8)
  print(pA)
  dev.off()
  mean_a <- mean(a); mean_b <- mean(b); mean_c <- mean(cvec)
  higher <- is.finite(mean_a) && is.finite(mean_b) && is.finite(mean_c) &&
    mean_a > mean_b && mean_a > mean_c
  both <- !is.na(p_ah) && !is.na(p_ab) && p_ah < 0.05 && p_ab < 0.05 && isTRUE(higher)
  data.frame(
    subset = if (is.null(ct)) "All_cells" else ct,
    gene = y_title,
    mean_auto = mean_a, mean_HC = mean_b, mean_B95 = mean_c,
    p_HC = p_ah, p_B95 = p_ab, both_higher = both,
    stringsAsFactors = FALSE
  )
}

rows <- list()
for (i in seq_along(ebv_genes)) {
  g <- ebv_genes[[i]]
  file_label <- gsub("/", "-", g)
  if (i %% 5 == 1) message(i, "/", length(ebv_genes), " ", g)
  for (nm in names(prepared)) {
    ct <- if (nm == "All_cells") NULL else nm
    rows[[length(rows) + 1L]] <- draw_one(
      prepared[[nm]]$means[g, ],
      prepared[[nm]]$info,
      g,
      file_label,
      ct
    )
  }
}

tab <- do.call(rbind, rows)
tab$panel <- ifelse(tab$gene %in% names(panel_map), unname(panel_map[tab$gene]), "other")
tab <- tab[, c("subset", "gene", "panel", "mean_auto", "mean_HC", "mean_B95", "p_HC", "p_B95", "both_higher")]
tab <- tab[order(
  !tab$both_higher,
  is.na(tab$p_B95), tab$p_B95,
  is.na(tab$p_HC), tab$p_HC,
  tab$gene, tab$subset
), ]
write.csv(tab, file.path(root, "HCSLERA_EBV_genes_3group_tests.csv"), row.names = FALSE)
write.csv(
  tab[tab$both_higher, , drop = FALSE],
  file.path(root, "HCSLERA_EBV_genes_3group_both_higher.csv"),
  row.names = FALSE
)
message("Both-significant and higher: ", sum(tab$both_higher), " of ", nrow(tab))
message("Done")

######################################################################
# Latency III difference heatmap
######################################################################

# Latency III genes: sample-mean difference by cell type.
# Left: sample-mean difference, Spontaneous autoimmune minus Spontaneous HC.
# Right: Spontaneous autoimmune minus B95.8.
# Star: p < 0.05 and autoimmune higher.
# Output: plot/figure4_final/HCSLERA_latencyIII_autoimmune_difference_by_celltype.pdf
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

dir.create("plot/figure4_final", showWarnings = FALSE, recursive = TRUE)

d <- read.csv(
  "plot/figure4_add/EBV_genes/HCSLERA_EBV_genes_3group_tests.csv",
  stringsAsFactors = FALSE
)
genes <- c("EBNA-2", "EBNA-3A", "EBNA-3B/EBNA-3C", "LMP-1", "LMP-2A", "LMP-2B")
d <- d[d$gene %in% genes, , drop = FALSE]
gene_lab <- c("EBNA-2", "EBNA-3A", "EBNA-3B/3C", "LMP-1", "LMP-2A", "LMP-2B")
ct_levels <- c(
  "All_cells", "Resting_B_like", "Activated_B_like", "Activated_MIR155HG",
  "GC_like", "Plasmablast_like", "Plasmablast_like_IFN",
  "Cycling_S", "Cycling_G2M", "Lytic_EBV"
)
ct_lab <- c(
  All_cells = "All cells",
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
stopifnot(all(genes %in% d$gene), all(ct_levels %in% d$subset), nrow(d) == length(genes) * length(ct_levels))

d$subset <- factor(d$subset, levels = ct_levels)
d$gene <- factor(d$gene, levels = genes)
d <- d[order(d$subset, d$gene), ]

mat_of <- function(value) {
  m <- matrix(value, nrow = length(ct_levels), ncol = length(genes), byrow = TRUE)
  rownames(m) <- unname(ct_lab[ct_levels])
  colnames(m) <- gene_lab
  # This ComplexHeatmap draws row 1 at the top. Reverse so the order matches
  # the latent-gene heatmap: Lytic EBV at the top, All cells at the bottom.
  m[rev(seq_len(nrow(m))), , drop = FALSE]
}
flag_of <- function(p, delta) {
  ok <- !is.na(p) & p < 0.05 & is.finite(delta) & delta > 0
  ok[is.na(ok)] <- FALSE
  mat_of(ok)
}

delta_hc <- d$mean_auto - d$mean_HC
delta_b95 <- d$mean_auto - d$mean_B95
delta_hc[is.na(d$p_HC)] <- NA_real_
delta_b95[is.na(d$p_B95)] <- NA_real_

mat_hc <- mat_of(delta_hc)
mat_b95 <- mat_of(delta_b95)
star_hc <- flag_of(d$p_HC, d$mean_auto - d$mean_HC)
star_b95 <- flag_of(d$p_B95, d$mean_auto - d$mean_B95)
both <- mat_of(d$both_higher %in% TRUE)
lim <- 0.5
col_fun <- colorRamp2(c(-lim, 0, lim), c("#2166AC", "#F7F7F7", "#B2182B"))

cell_draw <- function(mat, star) {
  function(j, i, x, y, w, h, fill) {
    if (!isTRUE(star[i, j])) return(invisible(NULL))
    grid.text("*", x, y, gp = gpar(fontsize = 16, col = "black", fontface = "bold"))
  }
}

hm_args <- list(
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  na_col = "grey92",
  row_names_side = "left",
  row_names_gp = gpar(
    fontsize = 12,
    fontface = ifelse(
      rownames(mat_hc) %in% c("Cycling G2M", "Cycling S", "Activated B", "Activated B (miR155)"),
      "bold", "plain"
    )
  ),
  column_names_gp = gpar(fontsize = 12, fontface = "italic"),
  column_names_rot = 45,
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 1.2),
  row_split = factor(
    ifelse(rownames(mat_hc) == "All cells", "Whole culture", "Cell type"),
    levels = c("Cell type", "Whole culture")
  ),
  row_title = NULL,
  row_gap = unit(2.5, "mm"),
  heatmap_legend_param = list(
    title = "Mean Diff.",
    at = c(-0.5, -0.25, 0, 0.25, 0.5),
    labels = c("-0.5", "-0.25", "0", "0.25", "0.5"),
    title_gp = gpar(fontsize = 11),
    labels_gp = gpar(fontsize = 10),
    legend_height = unit(3.6, "cm")
  )
)

ht_hc <- do.call(Heatmap, c(list(
  mat_hc,
  name = "Difference",
  col = col_fun,
  column_title = "Spont. Autoimmune\nvs. Spont. HC",
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  cell_fun = cell_draw(mat_hc, star_hc)
), hm_args))
ht_b95 <- do.call(Heatmap, c(list(
  mat_b95,
  name = "Difference_B95",
  col = col_fun,
  column_title = "Spont. Autoimmune\nvs. B95.8",
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  show_heatmap_legend = FALSE,
  cell_fun = cell_draw(mat_b95, star_b95)
), hm_args))

out <- "plot/figure4_final/HCSLERA_latencyIII_autoimmune_difference_by_celltype.pdf"
pdf(out, width = 7, height = 5)
draw(
  ht_hc + ht_b95,
  padding = unit(c(4, 8, 12, 8), "mm")
)
grid.text(
  "EBV Latency III Genes",
  x = 0.5, y = 0.97, just = "center",
  gp = gpar(fontsize = 16, fontface = "bold")
)
dev.off()
message("Wrote ", out)

######################################################################
# EBV expression by cell type
######################################################################

# EBV genes by cell type in spontaneous LCLs.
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
# EBV expression heatmap
######################################################################

# EBV genes by cell type heatmap.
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
