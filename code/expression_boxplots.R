# Sample-level expression boxplots.
# Spontaneous versus B95.8, and the 3-group autoimmune comparisons.

######################################################################
# Spontaneous versus B95.8 boxplots
######################################################################

# Gene boxplots by virus group (Spontaneous vs B95.8)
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

######################################################################
# Latency gene boxplots
######################################################################

# 3-group sample boxplots for latency genes.
# Output: plot/figure4_final/HCSLERA_<gene>_sample_3group.pdf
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

dir.create("plot/figure4_final", showWarnings = FALSE, recursive = TRUE)

sce <- readRDS("object/HCSLERA_clustered_demux.rds")
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)
celltype_map <- c(
  "1" = "Cycling_S", "2" = "Cycling_G2M", "3" = "Plasmablast_like",
  "4" = "Resting_B_like", "5" = "Activated_B_like", "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG", "8" = "GC_like", "9" = "Plasmablast_like_IFN"
)
sce$celltype <- unname(celltype_map[as.character(sce$cluster_MNN)])
stopifnot(!anyNA(sce$celltype))

sample_scores <- function(gene, celltype = NULL) {
  keep <- rep(TRUE, ncol(sce))
  if (!is.null(celltype)) keep <- sce$celltype == celltype
  stopifnot(gene %in% rownames(sce), any(keep))
  meta <- data.frame(
    score = as.numeric(log2(counts(sce)[gene, keep] + 1)),
    disease = as.character(sce$disease[keep]),
    Group = as.character(sce$Group[keep]),
    sample = as.character(sce$sample_group[keep]),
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
  stopifnot(!anyNA(samp$contrast3))
  samp
}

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

draw_gene <- function(gene, celltype = NULL, title = gene, out_name = gene) {
  samp <- sample_scores(gene, celltype)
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
    labs(x = NULL, y = gene, title = title) +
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

  out <- sprintf("plot/figure4_final/HCSLERA_%s_sample_3group.pdf", out_name)
  pdf(out, width = 7, height = 5)
  print(p)
  dev.off()
  message("Wrote ", out, "  pHC=", fmtp(p_ah), "  pB95=", fmtp(p_ab))
}

draw_gene("EBNA-2")
draw_gene("LMP-2A")
draw_gene(
  "EBNA-2",
  celltype = "Cycling_G2M",
  title = "EBNA-2, Cycling G2M",
  out_name = "Cycling_G2M_EBNA-2"
)
draw_gene(
  "LMP-2A",
  celltype = "Activated_MIR155HG",
  title = "LMP-2A, Activated B (miR155)",
  out_name = "Activated_MIR155HG_LMP-2A"
)

######################################################################
# Lytic gene boxplots
######################################################################

# 3-group sample boxplots for expressed lytic genes.
# Same style as code/42: 7 x 5 in, large type, no sample ID labels.
# All cells. Output: plot/figure4_final/HCSLERA_<gene>_sample_3group.pdf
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

dir.create("plot/figure4_final", showWarnings = FALSE, recursive = TRUE)

genes <- c("BRLF1", "BLRF1", "BSLF1")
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
stopifnot(all(genes %in% rownames(sce)))

meta <- data.frame(
  disease = as.character(sce$disease),
  Group = as.character(sce$Group),
  sample = as.character(sce$sample_group),
  stringsAsFactors = FALSE
)
expr <- log2(as.matrix(counts(sce)[genes, , drop = FALSE]) + 1)

draw_gene <- function(gene) {
  score <- tapply(expr[gene, ], meta$sample, mean)
  info <- meta[match(names(score), meta$sample), c("sample", "disease", "Group")]
  info$score <- as.numeric(score)
  info$contrast3 <- ifelse(
    info$Group == "B95.8", "B95.8",
    ifelse(info$disease == "HC", "Spont. HC", "Spont. autoimmune")
  )
  stopifnot(!anyNA(info$contrast3))
  info$contrast3 <- factor(
    unname(lab_map3[info$contrast3]),
    levels = c("Spont.\nautoimmune", "Spont.\nHC", "B95.8")
  )
  a <- info$score[info$contrast3 == "Spont.\nautoimmune"]
  b <- info$score[info$contrast3 == "Spont.\nHC"]
  cvec <- info$score[info$contrast3 == "B95.8"]
  p_ah <- safe_wilcox(a, b)
  p_ab <- safe_wilcox(a, cvec)
  y_max <- max(info$score, na.rm = TRUE)
  if (!is.finite(y_max) || y_max == 0) y_max <- 0.1
  y1 <- y_max * 1.16
  y2 <- y_max * 1.36
  lab_h <- y_max * 0.06
  y_lo <- min(0, min(info$score, na.rm = TRUE))
  set.seed(1)
  info$xj <- as.numeric(info$contrast3) + runif(nrow(info), -0.12, 0.12)

  p <- ggplot(info, aes(x = xj, y = score)) +
    geom_boxplot(
      aes(x = as.numeric(contrast3), fill = contrast3, group = contrast3),
      width = 0.55, outlier.shape = NA, alpha = box_a, linewidth = 0.5
    ) +
    geom_point(aes(color = disease), size = 3.4, alpha = 0.95) +
    annotate("segment", x = 1, xend = 2, y = y1, yend = y1, linewidth = 0.7) +
    annotate("text", x = 1.5, y = y1 + lab_h, label = fmtp(p_ah), size = 6.5, vjust = 0) +
    annotate("segment", x = 1, xend = 3, y = y2, yend = y2, linewidth = 0.7) +
    annotate("text", x = 2, y = y2 + lab_h, label = fmtp(p_ab), size = 6.5, vjust = 0) +
    scale_x_continuous(breaks = 1:3, labels = levels(info$contrast3)) +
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

  out <- sprintf("plot/figure4_final/HCSLERA_%s_sample_3group.pdf", gene)
  pdf(out, width = 7, height = 5)
  print(p)
  dev.off()
  message(
    "Wrote ", out,
    "  mean ", sprintf("%.3f", mean(a)), " / ", sprintf("%.3f", mean(b)), " / ", sprintf("%.3f", mean(cvec)),
    "  ", fmtp(p_ah), "  ", fmtp(p_ab)
  )
  invisible(c(p_ah = p_ah, p_ab = p_ab))
}

res <- lapply(genes, draw_gene)
names(res) <- genes

######################################################################
# EBNA-2 in activated B cells
######################################################################

# EBNA-2 in activated B cells.
# No sample ID labels.
# Output: plot/figure4_final/HCSLERA_EBNA-2_Activated_B_sample_3group.pdf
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

dir.create("plot/figure4_final", showWarnings = FALSE, recursive = TRUE)

gene <- "EBNA-2"
message("Loading SCE")
sce <- readRDS("object/HCSLERA_clustered_demux.rds")
stopifnot(gene %in% rownames(sce))
sce$disease <- factor(as.character(sce$disease), levels = c("HC", "SLE", "RA"))
sce$Group <- factor(
  as.character(sce$Group),
  levels = c("SLCL", "VLCL"),
  labels = c("Spontaneous", "B95.8")
)
celltype <- c(
  "1" = "Cycling_S", "2" = "Cycling_G2M", "3" = "Plasmablast_like",
  "4" = "Resting_B_like", "5" = "Activated_B_like", "6" = "Lytic_EBV",
  "7" = "Activated_MIR155HG", "8" = "GC_like", "9" = "Plasmablast_like_IFN"
)[as.character(sce$cluster_MNN)]
stopifnot(!anyNA(celltype))
sce <- sce[, celltype == "Activated_B_like"]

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
  labs(x = NULL, y = gene, title = "EBNA-2, Activated B") +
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

out <- "plot/figure4_final/HCSLERA_EBNA-2_Activated_B_sample_3group.pdf"
pdf(out, width = 7, height = 5)
print(p)
dev.off()
message("Wrote ", out, "  pHC=", fmtp(p_ah), "  pB95=", fmtp(p_ab))

######################################################################
# ZEB2 boxplot
######################################################################

# ZEB2 sample 3-group boxplot.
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

######################################################################
# Activated B (miR155) host-gene boxplots
######################################################################

# Host-gene boxplots in activated B (miR155) cells.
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

draw_gene <- function(gene) {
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
  invisible(out)
}

draw_gene("CD70")
draw_gene("EBI3")
draw_gene("CCR7")
draw_gene("CD59")
draw_gene("NFKB2")

######################################################################
# EBV, host, and pathway boxplots
######################################################################

# All-cells sample 3-group boxplots.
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
