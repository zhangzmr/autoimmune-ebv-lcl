# Figure 5. Spontaneous-LCL PCA, cell-type difference heatmap, and boxplots.


######################################################################
# Host genes and pathway scores
######################################################################

# Figure 4 add-on: sample-level 3-group boxplots.
# 1 GO:0050864 B-cell activation module score
# 2 GO:0019882 antigen presentation (APC) module score
# 3-6 Panel D gene groups, one plot per gene
# 7 Genes already plotted in plot/EBV/sample_3group
# Each set gets plot/figure4_add/<set>/ plus a subfolder per cell type.
# Score = per-sample mean of log2(counts+1). Module score = mean across genes.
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

root <- "plot/figure4_add"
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
add_ids <- function(df) {
  df$donor <- sub("_SLCL|_VLCL$", "", as.character(df$sample))
  df$sample_id <- unname(id_map[df$donor])
  if (anyNA(df$sample_id)) {
    stop("Unmapped sample: ", paste(unique(df$donor[is.na(df$sample_id)]), collapse = ", "))
  }
  df
}

hits <- list()
draw_3group <- function(samp, y_title, file_label, folder, ct = NULL) {
  samp <- add_ids(samp)
  lab_map3 <- c(
    "Spont. autoimmune" = "Spont.\nautoimmune",
    "Spont. HC" = "Spont.\nHC",
    "B95.8" = "B95.8"
  )
  samp$contrast3 <- dplyr::case_when(
    samp$Group == "Spontaneous" & samp$disease == "HC" ~ "Spont. HC",
    samp$Group == "Spontaneous" & samp$disease %in% c("SLE", "RA") ~ "Spont. autoimmune",
    samp$Group == "B95.8" ~ "B95.8",
    TRUE ~ NA_character_
  )
  samp3 <- samp %>%
    mutate(contrast3 = factor(
      unname(lab_map3[as.character(contrast3)]),
      levels = c("Spont.\nautoimmune", "Spont.\nHC", "B95.8")
    ))
  a <- samp3$score[samp3$contrast3 == "Spont.\nautoimmune"]
  b <- samp3$score[samp3$contrast3 == "Spont.\nHC"]
  cvec <- samp3$score[samp3$contrast3 == "B95.8"]
  p_ah <- safe_wilcox(a, b)
  p_ab <- safe_wilcox(a, cvec)
  y_max <- max(samp3$score, na.rm = TRUE)
  if (!is.finite(y_max) || y_max == 0) y_max <- 0.1
  y1 <- y_max * 1.06
  y2 <- y_max * 1.20
  lab_h <- y_max * 0.04
  y_lo <- min(samp3$score, na.rm = TRUE) * 0.85
  set.seed(1)
  samp3$xj <- as.numeric(samp3$contrast3) + runif(nrow(samp3), -0.12, 0.12)
  cols3 <- c("Spont.\nautoimmune" = "#C0392B", "Spont.\nHC" = "#59B78F", "B95.8" = "#E67E22")
  plot_title <- if (is.null(ct)) y_title else paste0(y_title, ", ", ct_lab[[ct]])
  pA <- ggplot(samp3, aes(x = xj, y = score)) +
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
    scale_x_continuous(breaks = 1:3, labels = levels(samp3$contrast3)) +
    scale_fill_manual(values = cols3, guide = "none") +
    scale_color_manual(values = cols_dis) +
    coord_cartesian(ylim = c(y_lo, y2 + lab_h * 2.2), xlim = c(0.45, 3.55)) +
    labs(x = NULL, y = y_title, title = plot_title) +
    theme_sc
  out_dir <- if (is.null(ct)) file.path(root, folder) else file.path(root, folder, ct)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out <- file.path(out_dir, sprintf("HCSLERA_%s_sample_3group_labeled.pdf", file_label))
  pdf(out, width = 8.2, height = 5.8)
  print(pA)
  dev.off()
  mean_a <- mean(a); mean_b <- mean(b); mean_c <- mean(cvec)
  higher <- is.finite(mean_a) && is.finite(mean_b) && is.finite(mean_c) &&
    mean_a > mean_b && mean_a > mean_c
  both <- !is.na(p_ah) && !is.na(p_ab) && p_ah < 0.05 && p_ab < 0.05 && isTRUE(higher)
  subset_name <- if (is.null(ct)) "All_cells" else ct
  if (both) {
    message(sprintf(
      "BOTH %s | %s | %s  auto=%.3f HC=%.3f B95=%.3f  pHC=%s pB95=%s",
      folder, subset_name, y_title, mean_a, mean_b, mean_c, fmtp(p_ah), fmtp(p_ab)
    ))
  }
  hits[[length(hits) + 1L]] <<- data.frame(
    folder = folder, subset = subset_name, name = y_title,
    mean_auto = mean_a, mean_HC = mean_b, mean_B95 = mean_c,
    p_HC = p_ah, p_B95 = p_ab, both_higher = both,
    stringsAsFactors = FALSE
  )
  invisible(out)
}

plot_vector <- function(score_vec, y_title, file_label, folder) {
  base <- data.frame(
    score = score_vec,
    disease = meta$disease,
    Group = meta$Group,
    celltype = meta$celltype,
    sample = meta$sample,
    stringsAsFactors = FALSE
  )
  samp_all <- base %>%
    group_by(sample, disease, Group) %>%
    summarise(score = mean(score), n_cells = n(), .groups = "drop")
  draw_3group(samp_all, y_title, file_label, folder, ct = NULL)
  for (ct in ct_order) {
    sub <- base[base$celltype == ct, , drop = FALSE]
    if (!nrow(sub)) next
    samp <- sub %>%
      group_by(sample, disease, Group) %>%
      summarise(score = mean(score), n_cells = n(), .groups = "drop")
    draw_3group(samp, y_title, file_label, folder, ct = ct)
  }
}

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
meta <- data.frame(
  disease = sce$disease,
  Group = sce$Group,
  celltype = sce$celltype,
  sample = as.character(sce$sample_group),
  stringsAsFactors = FALSE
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

message("Module scores")
act_genes <- read.csv("table/HCSLERA_GO_Bcell_activation_reg_genes.csv", stringsAsFactors = FALSE)$gene
apc_genes <- read.csv("table/HCSLERA_GO_antigen_presentation_genes.csv", stringsAsFactors = FALSE)$gene
message("B cell activation genes in SCE: ", sum(act_genes %in% genes_all), "/", length(act_genes))
message("Antigen presentation genes in SCE: ", sum(apc_genes %in% genes_all), "/", length(apc_genes))
act_vec <- module_score(act_genes)
apc_vec <- module_score(apc_genes)

ebv_genes <- genes_all[which(genes_all == "BNRF1")[1]:length(genes_all)]
message("EBV total")
ebv_vec <- as.numeric(log2(Matrix::colSums(counts(sce)[ebv_genes, , drop = FALSE]) + 1))

tasks <- list(
  list(vec = act_vec, title = "B cell activation", label = "Bcell_activation", folder = "GO_cell_activation"),
  list(vec = apc_vec, title = "Antigen presentation", label = "antigen_presentation", folder = "APC")
)

panel_genes <- list(
  list(gene = "TRAF2", title = "TRAF2", folder = "Survival_NFkB"),
  list(gene = "TRAF1", title = "TRAF1", folder = "Survival_NFkB"),
  list(gene = "REL", title = "REL", folder = "Survival_NFkB"),
  list(gene = "NFKB2", title = "NF-kB2", folder = "Survival_NFkB"),
  list(gene = "BCL10", title = "BCL10", folder = "Survival_NFkB"),
  list(gene = "RELA", title = "RELA", folder = "Survival_NFkB"),
  list(gene = "BAG1", title = "BAG1", folder = "Anti_apoptotic"),
  list(gene = "MCL1", title = "MCL1", folder = "Anti_apoptotic"),
  list(gene = "BCL2L1", title = "BCL2L1", folder = "Anti_apoptotic"),
  list(gene = "FAS", title = "FAS", folder = "Death_receptor_inhibitor"),
  list(gene = "CFLAR", title = "CFLAR", folder = "Death_receptor_inhibitor"),
  list(gene = "CD59", title = "CD59", folder = "Complement_inhibitor"),
  list(gene = "CD55", title = "CD55", folder = "Complement_inhibitor")
)
ebv_marker_genes <- list(
  list(gene = "CD27", title = "CD27"),
  list(gene = "CD70", title = "CD70"),
  list(gene = "CXCR3", title = "CXCR3"),
  list(gene = "EBNA-2", title = "EBNA-2"),
  list(gene = "TBX21", title = "TBX21"),
  list(gene = "ZEB2", title = "ZEB2"),
  list(gene = "CR2", title = "CD21"),
  list(gene = "FCER2", title = "FCER2"),
  list(gene = "CCL22", title = "CCL22"),
  list(gene = "EBI3", title = "EBI3"),
  list(gene = "TRAF1", title = "TRAF1")
)

message("Plotting module scores")
for (task in tasks) {
  plot_vector(task$vec, task$title, task$label, task$folder)
}

message("Plotting panel D genes")
for (g in panel_genes) {
  plot_vector(gene_score(g$gene), g$title, g$gene, g$folder)
}

message("Plotting EBV sample_3group genes")
for (g in ebv_marker_genes) {
  file_label <- if (g$title == "EBNA-2") "EBNA2" else if (g$title == "CD21") "CD21" else g$gene
  plot_vector(gene_score(g$gene), g$title, file_label, "EBV_sample_3group")
}
plot_vector(ebv_vec, "EBV", "EBV", "EBV_sample_3group")

tab <- do.call(rbind, hits)
tab <- tab[order(
  !tab$both_higher,
  is.na(tab$p_B95), tab$p_B95,
  is.na(tab$p_HC), tab$p_HC,
  tab$folder, tab$subset, tab$name
), ]
write.csv(tab, file.path(root, "HCSLERA_figure4_add_3group_tests.csv"), row.names = FALSE)
write.csv(
  tab[tab$both_higher, , drop = FALSE],
  file.path(root, "HCSLERA_figure4_add_3group_both_higher.csv"),
  row.names = FALSE
)
message("Plots done. Both-significant and higher: ", sum(tab$both_higher))
message("Wrote ", file.path(root, "HCSLERA_figure4_add_3group_tests.csv"))


######################################################################
# CCR7 sample tests
######################################################################

# Recommended host/EBV panel: sample-level screens.
# 1) Spont. autoimmune vs Spont. HC and vs B95.8 (all cells and each cell type)
# 2) SLCL only: SLE vs HC and RA vs HC
# Plots are kept when the autoimmune group is higher and the test is p < 0.05.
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
ct_lab <- c(
  All_cells = "all cells",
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
ct_order <- c("All_cells", unname(celltype_map))

specs <- list(
  list("1", "EBV-associated phenotype", "GPR183", c("GPR183")),
  list("1", "EBV-associated phenotype", "EBI3", c("EBI3")),
  list("1", "EBV-associated phenotype", "CD23", c("FCER2", "CD23")),
  list("1", "EBV-associated phenotype", "CD70", c("CD70")),
  list("1", "EBV-associated phenotype", "CD30", c("TNFRSF8", "CD30")),
  list("1", "EBV-associated phenotype", "CD39", c("ENTPD1", "CD39")),
  list("1", "EBV-associated phenotype", "ICAM1", c("ICAM1", "CD54")),
  list("1", "EBV-associated phenotype", "CD58", c("CD58")),
  list("1", "EBV-associated phenotype", "CCR7", c("CCR7")),
  list("1", "EBV-associated phenotype", "MGST1", c("MGST1")),
  list("2", "Immune evasion / NK", "HLA-E", c("HLA-E")),
  list("2", "Immune evasion / NK", "HLA-F", c("HLA-F")),
  list("2", "Immune evasion / NK", "HLA-G", c("HLA-G")),
  list("2", "Immune evasion / NK", "CD274", c("CD274", "PDCD1LG1")),
  list("2", "Immune evasion / NK", "PVR", c("PVR", "CD155")),
  list("2", "Immune evasion / NK", "NECTIN2", c("NECTIN2", "PVRL2")),
  list("2", "Immune evasion / NK", "CD48", c("CD48")),
  list("2", "Immune evasion / NK", "ICAM1", c("ICAM1", "CD54")),
  list("3", "NF-kB / survival", "NFKBIA", c("NFKBIA")),
  list("3", "NF-kB / survival", "TNFAIP3", c("TNFAIP3")),
  list("3", "NF-kB / survival", "REL", c("REL")),
  list("3", "NF-kB / survival", "STAT1", c("STAT1")),
  list("3", "NF-kB / survival", "BCL2", c("BCL2")),
  list("3", "NF-kB / survival", "MCL1", c("MCL1")),
  list("3", "NF-kB / survival", "MYC", c("MYC")),
  list("3", "NF-kB / survival", "IRF4", c("IRF4")),
  list("4", "Lytic reactivation", "XBP1", c("XBP1")),
  list("4", "Lytic reactivation", "PRDM1", c("PRDM1")),
  list("4", "Lytic reactivation", "IRF4", c("IRF4")),
  list("4", "Lytic reactivation", "JUN", c("JUN")),
  list("4", "Lytic reactivation", "FOS", c("FOS")),
  list("4", "Lytic reactivation", "BZLF1", c("BZLF1")),
  list("4", "Lytic reactivation", "BRLF1", c("BRLF1")),
  list("4", "Lytic reactivation", "BMRF1", c("BMRF1")),
  list("4", "Lytic reactivation", "BALF5", c("BALF5"))
)

fmt_mean <- function(x) {
  ifelse(!is.finite(x), "NA", ifelse(x == 0, "0", ifelse(x < 0.001, sprintf("%.1e", x), sprintf("%.3f", x))))
}
fmt_p <- function(p) {
  ifelse(!is.finite(p), "NA", ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
}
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
add_ids <- function(df) {
  df$donor <- sub("_SLCL|_VLCL$", "", as.character(df$sample))
  df$sample_id <- unname(id_map[df$donor])
  if (anyNA(df$sample_id)) stop("Unmapped sample")
  df
}

root <- "plot/figure5_related"
dir.create(root, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "significant"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "SLCL_significant"), showWarnings = FALSE, recursive = TRUE)

message("Loading SCE")
sce <- readRDS("object/HCSLERA_clustered_demux.rds")
rn <- rownames(sce)
resolved <- lapply(specs, function(s) {
  hit <- s[[4]][s[[4]] %in% rn]
  data.frame(
    priority = s[[1]], priority_name = s[[2]], gene = s[[3]],
    symbol = if (length(hit)) hit[1] else NA_character_,
    stringsAsFactors = FALSE
  )
})
panel <- bind_rows(resolved)
missing <- panel[is.na(panel$symbol), ]
if (nrow(missing)) {
  message("Missing genes: ", paste(unique(missing$gene), collapse = ", "))
}
panel <- panel[!is.na(panel$symbol), ]
panel <- panel %>%
  group_by(symbol) %>%
  summarise(
    gene = gene[1],
    priority = paste(unique(priority), collapse = ";"),
    priority_name = paste(unique(priority_name), collapse = "; "),
    .groups = "drop"
  )
panel <- panel[match(unique(panel$symbol), panel$symbol), ]
write.csv(panel, file.path(root, "HCSLERA_related_gene_panel.csv"), row.names = FALSE)
message("Genes used: ", nrow(panel))

sce$celltype <- unname(celltype_map[as.character(sce$cluster_MNN)])
sce$Group_lab <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)
sg <- as.character(sce$sample_group)
logc <- log2(as.matrix(counts(sce)[panel$symbol, , drop = FALSE]) + 1)
rownames(logc) <- panel$symbol

sample_meta <- function(samples) {
  meta <- data.frame(sample = samples, stringsAsFactors = FALSE)
  meta$disease <- sub("[0-9]+_.*$", "", meta$sample)
  meta$Group <- ifelse(grepl("_SLCL$", meta$sample), "Spontaneous", "B95.8")
  meta
}

means_for <- function(keep) {
  sub_sg <- sg[keep]
  samples <- sort(unique(sub_sg))
  mat <- sapply(samples, function(s) rowMeans(logc[, keep[sub_sg == s], drop = FALSE]))
  if (is.null(dim(mat))) mat <- matrix(mat, nrow = nrow(logc), dimnames = list(rownames(logc), samples))
  rownames(mat) <- rownames(logc)
  colnames(mat) <- samples
  mat
}

screen_3group <- function(mat) {
  meta <- sample_meta(colnames(mat))
  meta$contrast3 <- dplyr::case_when(
    meta$Group == "Spontaneous" & meta$disease == "HC" ~ "Spont. HC",
    meta$Group == "Spontaneous" & meta$disease %in% c("SLE", "RA") ~ "Spont. autoimmune",
    meta$Group == "B95.8" ~ "B95.8"
  )
  idx <- split(seq_len(nrow(meta)), meta$contrast3)
  bind_rows(lapply(seq_len(nrow(panel)), function(i) {
    v <- mat[panel$symbol[i], ]
    a <- v[idx[["Spont. autoimmune"]]]
    h <- v[idx[["Spont. HC"]]]
    b <- v[idx[["B95.8"]]]
    data.frame(
      gene = panel$gene[i], symbol = panel$symbol[i], priority = panel$priority[i],
      mean_auto = mean(a), mean_HC = mean(h), mean_B95 = mean(b),
      p_HC = safe_wilcox(a, h), p_B95 = safe_wilcox(a, b),
      stringsAsFactors = FALSE
    )
  }))
}

screen_slcl <- function(mat) {
  meta <- sample_meta(colnames(mat))
  meta <- meta[meta$Group == "Spontaneous", , drop = FALSE]
  mat <- mat[, meta$sample, drop = FALSE]
  idx <- split(seq_len(nrow(meta)), meta$disease)
  bind_rows(lapply(seq_len(nrow(panel)), function(i) {
    v <- mat[panel$symbol[i], ]
    sle <- if ("SLE" %in% names(idx)) v[idx[["SLE"]]] else numeric()
    ra <- if ("RA" %in% names(idx)) v[idx[["RA"]]] else numeric()
    hc <- if ("HC" %in% names(idx)) v[idx[["HC"]]] else numeric()
    data.frame(
      gene = panel$gene[i], symbol = panel$symbol[i], priority = panel$priority[i],
      mean_SLE = if (length(sle)) mean(sle) else NA_real_,
      mean_RA = if (length(ra)) mean(ra) else NA_real_,
      mean_HC = if (length(hc)) mean(hc) else NA_real_,
      p_SLE = safe_wilcox(sle, hc), p_RA = safe_wilcox(ra, hc),
      stringsAsFactors = FALSE
    )
  }))
}

write_3_table <- function(res, path) {
  res <- res[order(is.na(res$p_B95), res$p_B95, is.na(res$p_HC), res$p_HC, res$gene), ]
  tab <- data.frame(
    Gene = res$gene, Symbol = res$symbol, Priority = res$priority,
    "Spont. autoimmune" = fmt_mean(res$mean_auto),
    "Spont. HC" = fmt_mean(res$mean_HC),
    "B95.8" = fmt_mean(res$mean_B95),
    "p vs HC" = fmt_p(res$p_HC),
    "p vs B95.8" = fmt_p(res$p_B95),
    check.names = FALSE
  )
  write.csv(tab, path, row.names = FALSE)
  message("Wrote ", path)
}

write_slcl_table <- function(res, path) {
  res$min_p <- pmin(res$p_SLE, res$p_RA, na.rm = TRUE)
  res$min_p[!is.finite(res$min_p)] <- NA_real_
  res <- res[order(is.na(res$min_p), res$min_p, is.na(res$p_SLE), res$p_SLE, is.na(res$p_RA), res$p_RA, res$gene), ]
  tab <- data.frame(
    Gene = res$gene, Symbol = res$symbol, Priority = res$priority,
    SLE = fmt_mean(res$mean_SLE), RA = fmt_mean(res$mean_RA), HC = fmt_mean(res$mean_HC),
    "p SLE vs HC" = fmt_p(res$p_SLE), "p RA vs HC" = fmt_p(res$p_RA),
    check.names = FALSE
  )
  write.csv(tab, path, row.names = FALSE)
  message("Wrote ", path)
}

plot_3group <- function(mat, gene_row, subset_name) {
  meta <- add_ids(sample_meta(colnames(mat)))
  meta$score <- as.numeric(mat[gene_row$symbol, meta$sample])
  meta$disease <- factor(meta$disease, levels = c("HC", "SLE", "RA"))
  meta$contrast3 <- dplyr::case_when(
    meta$Group == "Spontaneous" & meta$disease == "HC" ~ "Spont.\nHC",
    meta$Group == "Spontaneous" & meta$disease %in% c("SLE", "RA") ~ "Spont.\nautoimmune",
    meta$Group == "B95.8" ~ "B95.8"
  )
  meta$contrast3 <- factor(meta$contrast3, levels = c("Spont.\nautoimmune", "Spont.\nHC", "B95.8"))
  p_ah <- safe_wilcox(meta$score[meta$contrast3 == "Spont.\nautoimmune"], meta$score[meta$contrast3 == "Spont.\nHC"])
  p_ab <- safe_wilcox(meta$score[meta$contrast3 == "Spont.\nautoimmune"], meta$score[meta$contrast3 == "B95.8"])
  y_max <- max(meta$score, na.rm = TRUE)
  if (!is.finite(y_max) || y_max == 0) y_max <- 0.1
  y1 <- y_max * 1.06
  y2 <- y_max * 1.20
  lab_h <- y_max * 0.04
  y_lo <- min(meta$score, na.rm = TRUE) * 0.85
  set.seed(1)
  meta$xj <- as.numeric(meta$contrast3) + runif(nrow(meta), -0.12, 0.12)
  cols3 <- c("Spont.\nautoimmune" = "#C0392B", "Spont.\nHC" = "#59B78F", "B95.8" = "#E67E22")
  title <- paste0(gene_row$gene, ", ", ct_lab[[subset_name]])
  p <- ggplot(meta, aes(x = xj, y = score)) +
    geom_boxplot(aes(x = as.numeric(contrast3), fill = contrast3, group = contrast3),
                 width = 0.55, outlier.shape = NA, alpha = box_a, linewidth = 0.45) +
    geom_point(aes(color = disease), size = 3.0, alpha = 0.95) +
    geom_text_repel(aes(label = sample_id, color = disease), size = 2.6, fontface = "bold",
                    box.padding = 0.15, point.padding = 0.12, min.segment.length = 0,
                    segment.size = 0.25, max.overlaps = Inf, seed = 1, show.legend = FALSE,
                    ylim = c(y_lo, y1 * 0.98)) +
    annotate("segment", x = 1, xend = 2, y = y1, yend = y1, linewidth = 0.6) +
    annotate("text", x = 1.5, y = y1 + lab_h, label = fmtp(p_ah), size = 5) +
    annotate("segment", x = 1, xend = 3, y = y2, yend = y2, linewidth = 0.6) +
    annotate("text", x = 2, y = y2 + lab_h, label = fmtp(p_ab), size = 5) +
    scale_x_continuous(breaks = 1:3, labels = levels(meta$contrast3)) +
    scale_fill_manual(values = cols3, guide = "none") +
    scale_color_manual(values = cols_dis) +
    coord_cartesian(ylim = c(y_lo, y2 + lab_h * 2.2), xlim = c(0.45, 3.55)) +
    labs(x = NULL, y = gene_row$gene, title = title) +
    theme_sc
  out_pdf <- file.path(root, "significant", sprintf("HCSLERA_%s_%s_sample_3group_labeled.pdf", subset_name, gene_row$gene))
  pdf(out_pdf, width = 8.2, height = 5.8)
  print(p)
  dev.off()
}

plot_slcl <- function(mat, gene_row, subset_name) {
  meta <- sample_meta(colnames(mat))
  meta <- meta[meta$Group == "Spontaneous", , drop = FALSE]
  meta <- add_ids(meta)
  meta$score <- as.numeric(mat[gene_row$symbol, meta$sample])
  meta$disease <- factor(meta$disease, levels = c("HC", "SLE", "RA"))
  p_sle <- safe_wilcox(meta$score[meta$disease == "SLE"], meta$score[meta$disease == "HC"])
  p_ra <- safe_wilcox(meta$score[meta$disease == "RA"], meta$score[meta$disease == "HC"])
  y_max <- max(meta$score, na.rm = TRUE)
  if (!is.finite(y_max) || y_max == 0) y_max <- 0.1
  y1 <- y_max * 1.08
  y2 <- y_max * 1.24
  lab_h <- y_max * 0.045
  y_lo <- min(meta$score, na.rm = TRUE) * 0.85
  set.seed(1)
  meta$xj <- as.numeric(meta$disease) + runif(nrow(meta), -0.12, 0.12)
  title_lab <- if (subset_name == "All_cells") "all SLCL cells" else ct_lab[[subset_name]]
  title <- paste0(gene_row$gene, ", ", title_lab)
  p <- ggplot(meta, aes(x = xj, y = score)) +
    geom_boxplot(aes(x = as.numeric(disease), fill = disease, group = disease),
                 width = 0.55, outlier.shape = NA, alpha = box_a, linewidth = 0.45) +
    geom_point(aes(color = disease), size = 3.0, alpha = 0.95) +
    geom_text_repel(aes(label = sample_id, color = disease), size = 2.8, fontface = "bold",
                    box.padding = 0.2, point.padding = 0.15, min.segment.length = 0,
                    segment.size = 0.25, max.overlaps = Inf, seed = 1, show.legend = FALSE,
                    ylim = c(y_lo, y1 * 0.97)) +
    annotate("segment", x = 1, xend = 2, y = y1, yend = y1, linewidth = 0.6) +
    annotate("text", x = 1.5, y = y1 + lab_h, label = paste0("SLE vs HC\n", fmtp(p_sle)), size = 4.2, lineheight = 0.9) +
    annotate("segment", x = 1, xend = 3, y = y2, yend = y2, linewidth = 0.6) +
    annotate("text", x = 2, y = y2 + lab_h, label = paste0("RA vs HC\n", fmtp(p_ra)), size = 4.2, lineheight = 0.9) +
    scale_x_continuous(breaks = 1:3, labels = c("HC", "SLE", "RA")) +
    scale_fill_manual(values = cols_dis, guide = "none") +
    scale_color_manual(values = cols_dis, guide = "none") +
    coord_cartesian(ylim = c(y_lo, y2 + lab_h * 2.6), xlim = c(0.45, 3.55)) +
    labs(x = NULL, y = gene_row$gene, title = title) +
    theme_sc
  out_pdf <- file.path(root, "SLCL_significant", sprintf("HCSLERA_%s_%s_SLCL_sample_HC_SLE_RA_labeled.pdf", subset_name, gene_row$gene))
  pdf(out_pdf, width = 7.4, height = 5.8)
  print(p)
  dev.off()
}

sig3_all <- list()
sigsl_all <- list()
mats <- list()

for (subset_name in ct_order) {
  message("Subset ", subset_name)
  keep <- if (subset_name == "All_cells") seq_along(sg) else which(sce$celltype == subset_name)
  if (length(keep) == 0) next
  mat <- means_for(keep)
  mats[[subset_name]] <- mat
  res3 <- screen_3group(mat)
  res3$higher <- res3$mean_auto > res3$mean_HC & res3$mean_auto > res3$mean_B95
  res3$both <- !is.na(res3$p_HC) & !is.na(res3$p_B95) & res3$p_HC < 0.05 & res3$p_B95 < 0.05
  out_dir <- if (subset_name == "All_cells") root else file.path(root, subset_name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write_3_table(res3, file.path(out_dir, "HCSLERA_related_gene_sample_3group_table.csv"))
  hit3 <- res3[res3$both & res3$higher, , drop = FALSE]
  if (nrow(hit3)) {
    hit3$subset <- subset_name
    sig3_all[[subset_name]] <- hit3
  }
  resl <- screen_slcl(mat)
  out_dir_l <- out_dir
  write_slcl_table(resl, file.path(out_dir_l, "HCSLERA_related_gene_SLCL_SLE_RA_vs_HC_table.csv"))
  hitl <- resl[
    (!is.na(resl$p_SLE) & resl$p_SLE < 0.05 & resl$mean_SLE > resl$mean_HC) |
      (!is.na(resl$p_RA) & resl$p_RA < 0.05 & resl$mean_RA > resl$mean_HC),
    , drop = FALSE
  ]
  if (nrow(hitl)) {
    hitl$subset <- subset_name
    sigsl_all[[subset_name]] <- hitl
  }
}

sig3 <- bind_rows(sig3_all)
sigsl <- bind_rows(sigsl_all)

if (nrow(sig3)) {
  sig3$cell_type <- unname(ct_lab[sig3$subset])
  sig3 <- sig3[order(match(sig3$subset, ct_order), sig3$p_HC, sig3$gene), ]
  tab3 <- data.frame(
    "Cell type" = sig3$cell_type, Gene = sig3$gene, Symbol = sig3$symbol, Priority = sig3$priority,
    "Spont. autoimmune" = fmt_mean(sig3$mean_auto),
    "Spont. HC" = fmt_mean(sig3$mean_HC),
    "B95.8" = fmt_mean(sig3$mean_B95),
    "p vs HC" = fmt_p(sig3$p_HC),
    "p vs B95.8" = fmt_p(sig3$p_B95),
    check.names = FALSE
  )
  write.csv(tab3, file.path(root, "significant", "HCSLERA_related_gene_3group_significant.csv"), row.names = FALSE)
  for (i in seq_len(nrow(sig3))) {
    plot_3group(mats[[sig3$subset[i]]], sig3[i, ], sig3$subset[i])
    message("3-group plot ", sig3$subset[i], " ", sig3$gene[i])
  }
} else {
  message("No 3-group genes with both tests significant and autoimmune higher")
}

if (nrow(sigsl)) {
  sigsl$cell_type <- ifelse(sigsl$subset == "All_cells", "All SLCL cells", unname(ct_lab[sigsl$subset]))
  sigsl <- sigsl[order(match(sigsl$subset, ct_order), pmin(sigsl$p_SLE, sigsl$p_RA, na.rm = TRUE), sigsl$gene), ]
  tabsl <- data.frame(
    "Cell type" = sigsl$cell_type, Gene = sigsl$gene, Symbol = sigsl$symbol, Priority = sigsl$priority,
    SLE = fmt_mean(sigsl$mean_SLE), RA = fmt_mean(sigsl$mean_RA), HC = fmt_mean(sigsl$mean_HC),
    "p SLE vs HC" = fmt_p(sigsl$p_SLE), "p RA vs HC" = fmt_p(sigsl$p_RA),
    check.names = FALSE
  )
  write.csv(tabsl, file.path(root, "SLCL_significant", "HCSLERA_related_gene_SLCL_significant.csv"), row.names = FALSE)
  for (i in seq_len(nrow(sigsl))) {
    plot_slcl(mats[[sigsl$subset[i]]], sigsl[i, ], sigsl$subset[i])
    message("SLCL plot ", sigsl$subset[i], " ", sigsl$gene[i])
  }
} else {
  message("No SLCL genes with SLE or RA higher than HC at p < 0.05")
}

message("3-group plots: ", nrow(sig3), " | SLCL plots: ", nrow(sigsl))


######################################################################
# Pathway screen, including proliferation
######################################################################

# Screen additional pathway / module scores for figure5 heatmap.
# Same 3-group sample-mean Wilcoxon as figure4_add (Spont. autoimmune vs Spont. HC).
# Modules from plot/autoimmune GO panels + curated host panels not yet in figure4_add.
# Output: plot/figure5_human/HCSLERA_pathway_3group_screen.csv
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
  library(dplyr)
})

out_dir <- "plot/figure5_human"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

celltype_map <- c(
  "1" = "Cycling_S", "2" = "Cycling_G2M", "3" = "Plasmablast_like",
  "4" = "Resting_B_like", "5" = "Activated_B_like", "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG", "8" = "GC_like", "9" = "Plasmablast_like_IFN"
)
ct_order <- unname(celltype_map)

safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  suppressWarnings(tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_))
}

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
meta <- data.frame(
  disease = as.character(sce$disease),
  Group = as.character(sce$Group),
  celltype = sce$celltype,
  sample = as.character(sce$sample_group),
  stringsAsFactors = FALSE
)
genes_all <- rownames(sce)

module_score <- function(genes) {
  genes <- intersect(genes, genes_all)
  if (!length(genes)) return(NULL)
  list(
    n = length(genes),
    score = as.numeric(Matrix::colMeans(log2(counts(sce)[genes, , drop = FALSE] + 1)))
  )
}

read_genes <- function(path) {
  read.csv(path, stringsAsFactors = FALSE)$gene
}

# GO modules from plot/autoimmune (07_HCSLERA_autoimmune_GO_modules.R)
leu <- read_genes("table/HCSLERA_GO_leukocyte_proliferation_genes.csv")
lym <- read_genes("table/HCSLERA_GO_lymphocyte_proliferation_genes.csv")

modules <- list(
  list(
    key = "APC", label = "APC", source = "GO",
    genes = read_genes("table/HCSLERA_GO_antigen_presentation_genes.csv"),
    in_figure4_add = TRUE
  ),
  list(
    key = "B_Activation", label = "B Activation", source = "GO",
    genes = read_genes("table/HCSLERA_GO_Bcell_activation_reg_genes.csv"),
    in_figure4_add = TRUE
  ),
  list(
    key = "type_I_IFN", label = "Type I IFN", source = "GO",
    genes = read_genes("table/HCSLERA_GO_type_I_IFN_genes.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "viral_life_cycle", label = "Viral life cycle", source = "GO",
    genes = read_genes("table/HCSLERA_GO_viral_life_cycle_genes.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "viral_process", label = "Viral process", source = "GO",
    genes = read_genes("table/HCSLERA_GO_viral_process_genes.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "Prolif", label = "Proliferation", source = "GO",
    genes = unique(c(leu, lym)),
    in_figure4_add = FALSE
  ),
  # Curated host panels from plot/autoimmune (06_HCSLERA_autoimmune_transcription.R)
  list(
    key = "Activation", label = "Activation", source = "curated",
    genes = read_genes("table/HCSLERA_autoimmune_panel_Activation.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "Differentiation", label = "Differentiation", source = "curated",
    genes = read_genes("table/HCSLERA_autoimmune_panel_Differentiation.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "Proliferation_curated", label = "Proliferation (curated)", source = "curated",
    genes = read_genes("table/HCSLERA_autoimmune_panel_Proliferation.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "HLA", label = "HLA", source = "curated",
    genes = read_genes("table/HCSLERA_autoimmune_panel_HLA.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "Immunoglobulin", label = "Immunoglobulin", source = "curated",
    genes = read_genes("table/HCSLERA_autoimmune_panel_Immunoglobulin.csv"),
    in_figure4_add = FALSE
  ),
  list(
    key = "TLR", label = "TLR", source = "curated",
    genes = read_genes("table/HCSLERA_autoimmune_panel_TLR.csv"),
    in_figure4_add = FALSE
  )
)

test_one <- function(score_vec, label, key, source, in_figure4_add, n_genes) {
  base <- data.frame(
    score = score_vec,
    disease = meta$disease,
    Group = meta$Group,
    celltype = meta$celltype,
    sample = meta$sample,
    stringsAsFactors = FALSE
  )
  run_subset <- function(df, subset_name) {
    samp <- df %>%
      group_by(sample, disease, Group) %>%
      summarise(score = mean(score), n_cells = n(), .groups = "drop")
    samp$contrast3 <- dplyr::case_when(
      samp$Group == "Spontaneous" & samp$disease == "HC" ~ "Spont. HC",
      samp$Group == "Spontaneous" & samp$disease %in% c("SLE", "RA") ~ "Spont. autoimmune",
      samp$Group == "B95.8" ~ "B95.8",
      TRUE ~ NA_character_
    )
    a <- samp$score[samp$contrast3 == "Spont. autoimmune"]
    b <- samp$score[samp$contrast3 == "Spont. HC"]
    cvec <- samp$score[samp$contrast3 == "B95.8"]
    p_HC <- safe_wilcox(a, b)
    p_B95 <- safe_wilcox(a, cvec)
    mean_auto <- mean(a)
    mean_HC <- mean(b)
    mean_B95 <- mean(cvec)
    delta <- mean_auto - mean_HC
    data.frame(
      key = key, label = label, source = source,
      in_figure4_add = in_figure4_add, n_genes = n_genes,
      subset = subset_name,
      mean_auto = mean_auto, mean_HC = mean_HC, mean_B95 = mean_B95,
      delta = delta, p_HC = p_HC, p_B95 = p_B95,
      sig_auto_gt_HC = !is.na(p_HC) & p_HC < 0.05 & is.finite(delta) & delta > 0,
      stringsAsFactors = FALSE
    )
  }
  rows <- list(run_subset(base, "All_cells"))
  for (ct in ct_order) {
    sub <- base[base$celltype == ct, , drop = FALSE]
    if (!nrow(sub)) next
    rows[[length(rows) + 1L]] <- run_subset(sub, ct)
  }
  do.call(rbind, rows)
}

hits <- list()
for (m in modules) {
  ms <- module_score(m$genes)
  if (is.null(ms)) {
    message("SKIP ", m$label, ": 0 genes in SCE")
    next
  }
  message(sprintf(
    "%s (%s): %d/%d genes in SCE%s",
    m$label, m$source, ms$n, length(m$genes),
    if (isTRUE(m$in_figure4_add)) " [already in figure4_add]" else ""
  ))
  hits[[length(hits) + 1L]] <- test_one(
    ms$score, m$label, m$key, m$source, m$in_figure4_add, ms$n
  )
}

tab <- do.call(rbind, hits)
tab <- tab[order(
  !tab$sig_auto_gt_HC,
  is.na(tab$p_HC), tab$p_HC,
  tab$label, tab$subset
), ]

out_csv <- file.path(out_dir, "HCSLERA_pathway_3group_screen.csv")
write.csv(tab, out_csv, row.names = FALSE)

sig <- tab[tab$sig_auto_gt_HC, , drop = FALSE]
message("\nWrote ", out_csv)
message("Significant Spont. autoimmune > Spont. HC (p_HC < 0.05):")
if (!nrow(sig)) {
  message("  (none)")
} else {
  print(sig[, c("label", "source", "in_figure4_add", "subset", "delta", "p_HC")], row.names = FALSE)
}

message("\nNew modules (not in figure4_add) with any sig cell type:")
new_sig <- sig[!sig$in_figure4_add, , drop = FALSE]
if (!nrow(new_sig)) {
  message("  (none)")
} else {
  print(unique(new_sig$label))
  print(new_sig[, c("label", "subset", "delta", "p_HC")], row.names = FALSE)
}

message("\nPer-module best p_HC (auto > HC preferred; else lowest p among positive delta):")
best <- tab %>%
  group_by(label, source, in_figure4_add, n_genes) %>%
  summarise(
    n_sig = sum(sig_auto_gt_HC, na.rm = TRUE),
    best_subset = {
      pos <- which(is.finite(delta) & delta > 0 & !is.na(p_HC))
      if (!length(pos)) NA_character_ else subset[pos][which.min(p_HC[pos])]
    },
    best_delta = {
      pos <- which(is.finite(delta) & delta > 0 & !is.na(p_HC))
      if (!length(pos)) NA_real_ else delta[pos][which.min(p_HC[pos])]
    },
    best_p_HC = {
      pos <- which(is.finite(delta) & delta > 0 & !is.na(p_HC))
      if (!length(pos)) NA_real_ else min(p_HC[pos])
    },
    .groups = "drop"
  ) %>%
  arrange(in_figure4_add, desc(n_sig), best_p_HC)
print(as.data.frame(best), row.names = FALSE)


######################################################################
# Fig. 5A sample PCA
######################################################################

# Figure 5 human: sample-level PCA on spontaneous (SLCL) cells only.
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


######################################################################
# Fig. 5B cell-type heatmap
######################################################################

# Spontaneous cell-type heatmap for figure 5.
# Sample-mean difference, autoimmune (SLE+RA) minus spontaneous HC.
# Star: p < 0.05 and autoimmune higher.
# Grey: too few samples to test.
# Output: plot/figure5_human/HCSLERA_SLCL_celltype_heatmap_autoimmune_vs_HC.pdf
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

out_dir <- "plot/figure5_human"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

features <- c(
  "ZEB2", "TBX21", "CD70", "CCR7", "CD55", "EBI3", "NFKB2", "CFLAR", "CD59",
  "APC", "B Activation", "Proliferation",
  "LMP-2A", "EBNA-2"
)
feature_group <- c(
  ZEB2 = "Human Host", TBX21 = "Human Host", CD70 = "Human Host",
  CCR7 = "Human Host", CD55 = "Human Host", EBI3 = "Human Host",
  NFKB2 = "Human Host", CFLAR = "Human Host", CD59 = "Human Host",
  APC = "Pathway", "B Activation" = "Pathway", Proliferation = "Pathway",
  "LMP-2A" = "Latency III", "EBNA-2" = "Latency III"
)
pathway_features <- c("APC", "B Activation", "Proliferation")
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

tests <- read.csv(
  "plot/figure4_add/HCSLERA_figure4_add_3group_tests.csv",
  stringsAsFactors = FALSE
)
host <- tests[
  tests$folder == "EBV_sample_3group" & tests$name %in% c("ZEB2", "TBX21", "CD70", "EBI3"),
  , drop = FALSE
]
host$gene <- host$name
extra_names <- c(NFKB2 = "NF-kB2", CFLAR = "CFLAR", CD55 = "CD55", CD59 = "CD59")
extra <- tests[tests$name %in% extra_names, , drop = FALSE]
extra$gene <- names(extra_names)[match(extra$name, extra_names)]
host <- rbind(host, extra)

viral <- read.csv(
  "plot/figure4_add/EBV_genes/HCSLERA_EBV_genes_3group_tests.csv",
  stringsAsFactors = FALSE
)
viral <- viral[viral$gene %in% c("LMP-2A", "EBNA-2"), , drop = FALSE]

ccr7_paths <- c(
  All_cells = "plot/figure5_related/HCSLERA_related_gene_sample_3group_table.csv",
  Cycling_S = "plot/figure5_related/Cycling_S/HCSLERA_related_gene_sample_3group_table.csv",
  Cycling_G2M = "plot/figure5_related/Cycling_G2M/HCSLERA_related_gene_sample_3group_table.csv",
  Plasmablast_like = "plot/figure5_related/Plasmablast_like/HCSLERA_related_gene_sample_3group_table.csv",
  Resting_B_like = "plot/figure5_related/Resting_B_like/HCSLERA_related_gene_sample_3group_table.csv",
  Activated_B_like = "plot/figure5_related/Activated_B_like/HCSLERA_related_gene_sample_3group_table.csv",
  Lytic_EBV = "plot/figure5_related/Lytic_EBV/HCSLERA_related_gene_sample_3group_table.csv",
  Activated_MIR155HG = "plot/figure5_related/Activated_MIR155HG/HCSLERA_related_gene_sample_3group_table.csv",
  GC_like = "plot/figure5_related/GC_like/HCSLERA_related_gene_sample_3group_table.csv",
  Plasmablast_like_IFN = "plot/figure5_related/Plasmablast_like_IFN/HCSLERA_related_gene_sample_3group_table.csv"
)
ccr7 <- do.call(rbind, lapply(names(ccr7_paths), function(ct) {
  tab <- read.csv(ccr7_paths[[ct]], stringsAsFactors = FALSE, check.names = FALSE)
  row <- tab[tab$Gene == "CCR7", , drop = FALSE]
  stopifnot(nrow(row) == 1)
  data.frame(
    subset = ct,
    gene = "CCR7",
    mean_auto = row[["Spont. autoimmune"]],
    mean_HC = row[["Spont. HC"]],
    p_HC = suppressWarnings(as.numeric(sub("^<\\s*", "", as.character(row[["p vs HC"]])))),
    stringsAsFactors = FALSE
  )
}))

path <- tests[tests$folder %in% c("APC", "GO_cell_activation"), , drop = FALSE]
path$gene <- ifelse(path$folder == "APC", "APC", "B Activation")

# GO leukocyte/lymphocyte proliferation union (screened in script 51)
prolif_screen <- read.csv(
  file.path(out_dir, "HCSLERA_pathway_3group_screen.csv"),
  stringsAsFactors = FALSE
)
prolif <- prolif_screen[
  prolif_screen$label == "Proliferation" & prolif_screen$source == "GO",
  , drop = FALSE
]
stopifnot(nrow(prolif) == length(ct_levels))
prolif$gene <- "Proliferation"

keep <- c("subset", "gene", "mean_auto", "mean_HC", "p_HC")
d <- rbind(host[, keep], viral[, keep], ccr7, path[, keep], prolif[, keep])
stopifnot(nrow(d) == length(features) * length(ct_levels))
stopifnot(all(features %in% d$gene), all(ct_levels %in% d$subset))

d$subset <- factor(d$subset, levels = ct_levels)
d$gene <- factor(d$gene, levels = features)
d <- d[order(d$subset, d$gene), ]
d$delta <- d$mean_auto - d$mean_HC
d$delta[is.na(d$p_HC)] <- NA_real_
d$star <- !is.na(d$p_HC) & d$p_HC < 0.05 & is.finite(d$delta) & d$delta > 0

mat_of <- function(value) {
  m <- matrix(value, nrow = length(ct_levels), ncol = length(features), byrow = TRUE)
  rownames(m) <- unname(ct_lab[ct_levels])
  colnames(m) <- features
  # ComplexHeatmap draws row 1 at the top. Reverse so Lytic EBV is at the
  # top and All cells is at the bottom, matching the latency III heatmap.
  m[rev(seq_len(nrow(m))), , drop = FALSE]
}
mat <- mat_of(d$delta)
star <- mat_of(d$star)

stopifnot(
  abs(mat["All cells", "ZEB2"] - (0.242622222862815 - 0.0719810490243333)) < 1e-8,
  abs(mat["Activated B (miR155)", "CD70"] - (3.33137560662082 - 2.69443739302324)) < 1e-8,
  abs(mat["All cells", "LMP-2A"] - (0.496580761866743 - 0.22324043785266)) < 1e-8,
  abs(mat["Activated B (miR155)", "CCR7"] - (2.812 - 1.642)) < 1e-8,
  abs(mat["Cycling G2M", "APC"] - (1.25626366470379 - 1.07157524521929)) < 1e-8,
  isTRUE(star["All cells", "ZEB2"]),
  isTRUE(star["Activated B (miR155)", "CD70"]),
  isTRUE(star["Cycling G2M", "CCR7"]),
  isTRUE(star["All cells", "LMP-2A"]),
  isTRUE(star["Activated B", "EBNA-2"]),
  isTRUE(star["Cycling G2M", "CD55"]),
  isTRUE(star["Cycling S", "CD55"]),
  isTRUE(star["Activated B (miR155)", "EBI3"]),
  isTRUE(star["Activated B (miR155)", "NFKB2"]),
  isTRUE(star["Activated B (miR155)", "CFLAR"]),
  isTRUE(star["Activated B (miR155)", "CD59"]),
  isTRUE(star["Cycling G2M", "APC"]),
  !isTRUE(star["All cells", "CD70"]),
  !isTRUE(star["All cells", "EBI3"]),
  !isTRUE(star["All cells", "EBNA-2"]),
  !isTRUE(star["All cells", "APC"]),
  !isTRUE(star["Cycling G2M", "B Activation"]),
  !isTRUE(star["Cycling G2M", "Proliferation"]),
  abs(mat["Cycling G2M", "Proliferation"] - (0.824442018910522 - 0.705967556682345)) < 1e-6,
  is.na(mat["GC-like", "ZEB2"]),
  is.na(mat["Plasmablast IFN", "CCR7"]),
  is.na(mat["Plasmablast IFN", "APC"])
)

lim <- 1.2
col_fun <- colorRamp2(c(-lim, 0, lim), c("#2166AC", "#F7F7F7", "#B2182B"))
cell_draw <- function(j, i, x, y, w, h, fill) {
  if (!isTRUE(star[i, j])) return(invisible(NULL))
  grid.text("*", x, y, gp = gpar(fontsize = 16, col = "black", fontface = "bold"))
}

ht <- Heatmap(
  mat,
  name = "Difference",
  col = col_fun,
  na_col = "grey92",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_title = c("Human Host", "Pathway", "Latency III"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  column_split = factor(
    unname(feature_group[colnames(mat)]),
    levels = c("Human Host", "Pathway", "Latency III")
  ),
  column_gap = unit(3.5, "mm"),
  row_names_side = "left",
  row_names_gp = gpar(
    fontsize = 12,
    fontface = ifelse(
      rownames(mat) %in% c(
        "Cycling S", "Cycling G2M", "Activated B", "Activated B (miR155)"
      ),
      "bold", "plain"
    )
  ),
  column_names_gp = gpar(
    fontsize = 11,
    fontface = ifelse(colnames(mat) %in% pathway_features, "plain", "italic")
  ),
  column_names_rot = 45,
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 1.2),
  width = unit(10.4, "cm"),
  height = unit(5.8, "cm"),
  row_split = factor(
    ifelse(rownames(mat) == "All cells", "Whole culture", "Cell type"),
    levels = c("Cell type", "Whole culture")
  ),
  row_title = NULL,
  row_gap = unit(2.5, "mm"),
  cell_fun = cell_draw,
  heatmap_legend_param = list(
    title = "Mean Diff.",
    at = c(-1.2, -0.6, 0, 0.6, 1.2),
    labels = c("-1.2", "-0.6", "0", "0.6", "1.2"),
    title_gp = gpar(fontsize = 11),
    labels_gp = gpar(fontsize = 10),
    legend_height = unit(3.6, "cm")
  )
)

out_pdf <- file.path(out_dir, "HCSLERA_SLCL_celltype_heatmap_autoimmune_vs_HC.pdf")
pdf(out_pdf, width = 8.0, height = 4)
draw(
  ht,
  column_title = "Spont. Autoimmune vs. Spont. HC",
  column_title_gp = gpar(fontsize = 16, fontface = "bold"),
  padding = unit(c(4, 8, 8, 8), "mm")
)
dev.off()

out_csv <- file.path(out_dir, "HCSLERA_SLCL_celltype_heatmap_autoimmune_vs_HC.csv")
write.csv(d, out_csv, row.names = FALSE)
message("Wrote ", out_pdf)
message("Starred cells:")
print(d[d$star, c("subset", "gene", "delta", "p_HC")])


######################################################################
# Fig. 5C ZEB2
######################################################################

# ZEB2 sample 3-group boxplot in the figure4_final EBNA-2 format.
# 7 x 5 in, no sample ID labels.
# Output: plot/figure5_human/HCSLERA_ZEB2_sample_3group.pdf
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

dir.create("plot/figure5_human", showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

gene <- "ZEB2"
message("Loading SCE")
sce <- readRDS("object/HCSLERA_clustered_demux.rds")
stopifnot(gene %in% rownames(sce))
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)

meta <- data.frame(
  score = as.numeric(log2(counts(sce)[gene, ] + 1)),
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
    ),
    dg6 = paste(as.character(Group), as.character(disease), sep = " ")
  )
write.csv(samp, "table/HCSLERA_figure5_ZEB2_sample_scores.csv", row.names = FALSE)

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
  labs(x = NULL, y = gene, title = gene) +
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

out <- "plot/figure5_human/HCSLERA_ZEB2_sample_3group.pdf"
pdf(out, width = 7, height = 5)
print(p)
dev.off()
message("Wrote ", out, "  pHC=", fmtp(p_ah), "  pB95=", fmtp(p_ab))
stopifnot(abs(p_ah - 0.00808080808080808) < 1e-8)


######################################################################
# Fig. 5C Activated B (miR155)
######################################################################

# Activated MIR155HG host genes, same 7 x 5 in format as the EBNA-2 plot.
# No sample ID labels.
# Output: plot/figure5_human/HCSLERA_Activated_MIR155HG_<gene>_sample_3group.pdf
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

dir.create("plot/figure5_human", showWarnings = FALSE, recursive = TRUE)
dir.create("table", showWarnings = FALSE, recursive = TRUE)

message("Loading SCE")
sce <- readRDS("object/HCSLERA_clustered_demux.rds")
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)
sce$celltype <- c(
  "1" = "Cycling_S", "2" = "Cycling_G2M", "3" = "Plasmablast_like",
  "4" = "Resting_B_like", "5" = "Activated_B_like", "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG", "8" = "GC_like", "9" = "Plasmablast_like_IFN"
)[as.character(sce$cluster_MNN)]
stopifnot(!anyNA(sce$celltype))
keep <- sce$celltype == "Activated_MIR155HG"
sce <- sce[, keep]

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

draw_gene <- function(gene, expect_p_hc) {
  stopifnot(gene %in% rownames(sce))
  meta <- data.frame(
    score = as.numeric(log2(counts(sce)[gene, ] + 1)),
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
    sprintf("table/HCSLERA_figure5_Activated_MIR155HG_%s_sample_scores.csv", gene),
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
    labs(x = NULL, y = gene, title = paste0(gene, ", Activated B (miR155)")) +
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

  out <- sprintf(
    "plot/figure5_human/HCSLERA_Activated_MIR155HG_%s_sample_3group.pdf",
    gene
  )
  pdf(out, width = 7, height = 5)
  print(p)
  dev.off()
  message("Wrote ", out, "  pHC=", fmtp(p_ah), "  pB95=", fmtp(p_ab))
  if (is.finite(expect_p_hc)) stopifnot(abs(p_ah - expect_p_hc) < 1e-8)
  invisible(out)
}

draw_gene("CD70", 0.0161616161616162)
draw_gene("EBI3", 0.0282828282828283)
draw_gene("CCR7", NA_real_)
draw_gene("CD59", 0.0484848484848485)
draw_gene("NFKB2", 0.0282828282828283)
