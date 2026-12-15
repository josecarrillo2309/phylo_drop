#!/usr/bin/env Rscript
# ==============================================================================
#  phylodrop — Integrated R Publication Graphics
#  Parametrized for any Solanum sect. Petota gene (with optional domains & synteny).
#  Generates Figures 1, 2, 3, 4, 4b, and 5 directly from Nextflow outputs.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
  library(gggenes)
  library(igraph)
  library(ggraph)
  library(ggrepel)
  library(ape)
  library(ggtree)
  library(maps)
  library(viridisLite)
})

parse_args <- function(args) {
  opts <- list(
    gene_name       = "GAME9",
    locus_label     = "Soltu.DM.01G031000",
    ref_id          = "StGAME9_Ref_DM_PER",
    outgroup_id     = "SlJRE4_Outgroup_Tomato",
    outgroup_label  = "S. lycopersicum (Outgroup)",
    metadata        = "GAME9_master_samples_metadata.csv",
    tree            = "GAME9_ML.treefile",
    haplotypes      = "GAME9_haplotype_network_haplotypes.tsv",
    edges           = "GAME9_haplotype_network_edges.tsv",
    sliding_window  = "game9_sliding_window_popgen.tsv",
    domains         = "",
    synteny         = "",
    ploidy_geo      = "game9_ploidy_geo.csv",
    lollipop        = "game9_lollipop_variants.csv",
    domain_variants = "game9_domain_variants.csv",
    domain_summary  = "GAME9_selection_domain_summary.tsv",
    outdir          = "."
  )
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    key <- gsub("-", "_", key)
    if (i + 1 <= length(args) && key %in% names(opts)) {
      opts[[key]] <- args[i + 1]
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
  opts
}

save_fig <- function(out_dir, base_name, plot_obj, width, height) {
  pdf_dev <- if (capabilities("cairo")) cairo_pdf else "pdf"
  ggsave(file.path(out_dir, paste0(base_name, ".pdf")), plot_obj, width = width, height = height, device = pdf_dev)
  ggsave(file.path(out_dir, paste0(base_name, ".png")), plot_obj, width = width, height = height, dpi = 300)
}

has_valid_file <- function(p) {
  !is.null(p) && nzchar(p) && !grepl("^NO_", basename(p)) && file.exists(p) && file.info(p)$size > 0
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(opts$outdir, showWarnings = FALSE, recursive = TRUE)

gene <- opts$gene_name
gene_tag <- if (grepl("^St", gene, ignore.case = TRUE)) gene else paste0("St", gene)

# Shared metadata and sample counts
meta_all <- read.csv(opts$metadata, stringsAsFactors = FALSE)
n_total  <- nrow(meta_all)
n_wild   <- sum(meta_all$broad_class == "Wild", na.rm = TRUE)
n_dom    <- n_total - n_wild

df_win   <- read.delim(opts$sliding_window, stringsAsFactors = FALSE)
L_nt     <- max(df_win$end_bp, na.rm = TRUE)
L_prot   <- as.integer(round(L_nt / 3))
if (is.na(L_prot) || L_prot < 10) {
  ref_row <- meta_all[meta_all$sample_id == opts$ref_id, ]
  L_prot <- if (nrow(ref_row) > 0) as.integer(ref_row$pep_len_aa[1]) else 222L
  L_nt <- L_prot * 3L
}

dom_sel_df <- read.delim(opts$domain_summary, stringsAsFactors = FALSE)

# Load optional domains TSV (defaulting to viridis palette)
vir_palette <- function(n, begin = 0.08, end = 0.92) {
  viridisLite::viridis(n, option = "D", begin = begin, end = end)
}
is_light_hex <- function(hex) {
  rgb_v <- col2rgb(hex)
  (0.299 * rgb_v[1, ] + 0.587 * rgb_v[2, ] + 0.114 * rgb_v[3, ]) > 175
}

dom_tbl <- NULL
if (has_valid_file(opts$domains)) {
  dom_tbl <- read.delim(opts$domains, stringsAsFactors = FALSE)
  if (!"level" %in% names(dom_tbl)) dom_tbl$level <- "domain"
  if (!"highlight" %in% names(dom_tbl)) dom_tbl$highlight <- FALSE
  if (!"color" %in% names(dom_tbl)) dom_tbl$color <- NA_character_
  dom_tbl$level     <- tolower(trimws(dom_tbl$level))
  dom_tbl$highlight <- tolower(as.character(dom_tbl$highlight)) %in% c("true", "t", "1", "yes")
  dom_tbl$aa_start  <- pmax(1L, as.integer(dom_tbl$aa_start))
  dom_tbl$aa_end    <- pmin(L_prot, as.integer(dom_tbl$aa_end))
  dom_tbl           <- dom_tbl[dom_tbl$aa_start <= dom_tbl$aa_end, , drop = FALSE]
}

major_doms <- if (!is.null(dom_tbl) && any(dom_tbl$level == "domain")) {
  dom_tbl[dom_tbl$level == "domain", , drop = FALSE]
} else {
  data.frame(
    name      = sprintf("%s CDS (1-%d aa)", gene_tag, L_prot),
    aa_start  = 1L,
    aa_end    = L_prot,
    level     = "domain",
    highlight = FALSE,
    color     = vir_palette(1, begin = 0.35, end = 0.35),
    stringsAsFactors = FALSE
  )
}
maj_auto <- vir_palette(nrow(major_doms), begin = 0.10, end = 0.85)
for (k in seq_len(nrow(major_doms))) {
  if (is.na(major_doms$color[k]) || !nzchar(major_doms$color[k])) {
    major_doms$color[k] <- maj_auto[k]
  }
}

motif_doms <- if (!is.null(dom_tbl) && any(dom_tbl$level == "motif")) {
  dom_tbl[dom_tbl$level == "motif", , drop = FALSE]
} else {
  data.frame(name = character(0), aa_start = integer(0), aa_end = integer(0), stringsAsFactors = FALSE)
}

hl_rows <- major_doms[major_doms$highlight, , drop = FALSE]
has_hl  <- nrow(hl_rows) > 0
hl_box  <- if (has_hl) c((hl_rows$aa_start[1] - 1) * 3 + 1, hl_rows$aa_end[1] * 3) else NULL
hl_name <- if (has_hl) hl_rows$name[1] else ""
hl_omega <- NA_real_
if (has_hl && nrow(dom_sel_df) > 0) {
  m_idx <- which(grepl(hl_name, dom_sel_df$domain, fixed = TRUE))
  if (length(m_idx) == 0) {
    rng_str <- sprintf("%d-%d", hl_rows$aa_start[1], hl_rows$aa_end[1])
    m_idx <- which(dom_sel_df$aa_range == rng_str)
  }
  if (length(m_idx) > 0) {
    hl_omega <- suppressWarnings(as.numeric(dom_sel_df$petota_omega[m_idx[1]]))
  }
}

# ==============================================================================
#  FIGURA 1: VENTANA DESLIZANTE MULTI-PISTA EN LA CDS DEL GEN
# ==============================================================================
message(sprintf("[1/5] Generando Fig1_Sliding_Window_%s...", gene))

xlim_cds <- c(1, L_nt)
nt_step  <- if (L_nt <= 800) 100 else if (L_nt <= 2000) 250 else 500

genes_track <- data.frame(
  nombre = sprintf("%s\n(%d–%d pb)", major_doms$name, (major_doms$aa_start - 1) * 3 + 1, major_doms$aa_end * 3),
  start  = (major_doms$aa_start - 1) * 3 + 1,
  end    = major_doms$aa_end * 3,
  fila   = 2.0,
  fill_c = major_doms$color,
  is_mot = FALSE,
  stringsAsFactors = FALSE
)
if (has_hl && !is.na(hl_omega)) {
  hl_i <- which(major_doms$highlight)[1]
  genes_track$nombre[hl_i] <- sprintf("%s\n(%d–%d pb | ω=%.3f)",
                                      major_doms$name[hl_i], genes_track$start[hl_i], genes_track$end[hl_i], hl_omega)
}
if (nrow(motif_doms) > 0) {
  mot_df <- data.frame(
    nombre = motif_doms$name,
    start  = (motif_doms$aa_start - 1) * 3 + 1,
    end    = motif_doms$aa_end * 3,
    fila   = 1.0,
    fill_c = "#21918C",
    is_mot = TRUE,
    stringsAsFactors = FALSE
  )
  genes_track <- bind_rows(genes_track, mot_df)
}

tema_genomico <- theme_classic(base_size = 10) +
  theme(
    axis.title.x    = element_blank(),
    axis.text.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    axis.line.x     = element_blank(),
    plot.margin     = margin(2, 12, 2, 10),
    legend.position = "none"
  )

add_hl_band <- function(p) {
  if (has_hl) {
    p + annotate("rect", xmin = hl_box[1], xmax = hl_box[2],
                 ymin = -Inf, ymax = Inf, fill = "#21918C", alpha = 0.14)
  } else {
    p
  }
}

sub_fig1 <- if (has_hl) {
  sprintf("Arquitectura de dominios (franja sombreada = %s)", hl_name)
} else {
  sprintf("Secuencia codificante completa de %s (%d pb / %d aa)", gene_tag, L_nt, L_prot)
}

p_genes <- ggplot(genes_track) %>%
  add_hl_band() +
  geom_rect(aes(xmin = start, xmax = end, ymin = fila - 0.28, ymax = fila + 0.28, fill = fill_c),
            color = "grey20", linewidth = 0.35) +
  geom_text(data = subset(genes_track, !is_mot),
            aes(x = (start + end) / 2, y = fila + 0.56, label = nombre),
            size = 2.75, color = "#440154", fontface = "bold", lineheight = 0.95) +
  scale_fill_identity() +
  scale_x_continuous(limits = xlim_cds, expand = c(0, 0), position = "top",
                     breaks = seq(0, L_nt, by = nt_step), labels = function(x) paste0(x, " pb")) +
  scale_y_continuous(limits = c(if (nrow(motif_doms) > 0) 0.25 else 1.25, 3.15)) +
  labs(
    title = sprintf("Locus %s (%s | CDS %d pb / %d aa) — Domesticadas (n=%d) vs. Silvestres (n=%d)",
                    gene_tag, opts$locus_label, L_nt, L_prot, n_dom, n_wild),
    subtitle = sub_fig1,
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.title    = element_blank(),
    axis.text.y   = element_blank(),
    axis.ticks.y  = element_blank(),
    axis.line.y   = element_blank(),
    plot.title    = element_text(size = 10.5, face = "bold"),
    plot.subtitle = element_text(size = 8.5, face = "italic", color = "grey30"),
    plot.margin   = margin(5, 12, 2, 10)
  )

if (nrow(motif_doms) > 0) {
  p_genes <- p_genes +
    geom_text(data = subset(genes_track, is_mot),
              aes(x = (start + end) / 2, y = fila - 0.48, label = nombre),
              size = 2.3, color = "#31688E", fontface = "italic")
}

pi_q95 <- quantile(c(df_win$pi_dom, df_win$pi_wild), 0.95, na.rm = TRUE)
pi_q05 <- quantile(c(df_win$pi_dom, df_win$pi_wild), 0.05, na.rm = TRUE)
pi_max <- max(c(df_win$pi_dom, df_win$pi_wild, 1.0), na.rm = TRUE) * 1.18

p_pi <- ggplot(df_win, aes(x = pos_bp)) %>%
  add_hl_band() +
  geom_hline(yintercept = c(pi_q05, pi_q95), linetype = "dashed", color = "grey55", linewidth = 0.4) +
  annotate("text", x = L_nt * 0.018, y = pi_q95 + pi_max * 0.04, label = "Top 5% (π)", size = 2.5, color = "#31688E", hjust = 0) +
  annotate("text", x = L_nt * 0.018, y = pi_q05 + pi_max * 0.04, label = "Bottom 5% (π)", size = 2.5, color = "#31688E", hjust = 0) +
  geom_line(aes(y = pi_wild), color = "#21918C", linewidth = 0.65) +
  geom_point(aes(y = pi_wild), color = "#21918C", size = 1.0) +
  geom_line(aes(y = pi_dom), color = "#440154", linewidth = 0.65) +
  geom_point(aes(y = pi_dom), color = "#440154", size = 1.0) +
  annotate("text", x = L_nt * 0.022, y = pi_max * 0.95, label = sprintf("1. Domesticadas (n=%d)", n_dom), color = "#440154", size = 2.9, fontface = "bold", hjust = 0) +
  annotate("text", x = L_nt * 0.27,  y = pi_max * 0.95, label = sprintf("2. Silvestres (n=%d)", n_wild), color = "#21918C", size = 2.9, fontface = "bold", hjust = 0) +
  scale_x_continuous(limits = xlim_cds, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, pi_max)) +
  labs(y = expression(pi ~ "(por kb)")) +
  tema_genomico

fst_q95 <- quantile(df_win$fst, 0.95, na.rm = TRUE)
fst_q05 <- quantile(df_win$fst, 0.05, na.rm = TRUE)
fst_max <- max(df_win$fst, 0.1, na.rm = TRUE) * 1.18

p_fst <- ggplot(df_win, aes(x = pos_bp, y = fst)) %>%
  add_hl_band() +
  geom_hline(yintercept = c(fst_q05, fst_q95), linetype = "dashed", color = "grey55", linewidth = 0.4) +
  annotate("text", x = L_nt * 0.018, y = fst_q95 + fst_max * 0.06, label = sprintf("Top 5%% (Fst = %.2f)", fst_q95), size = 2.5, color = "#31688E", hjust = 0) +
  geom_line(color = "#3B528B", linewidth = 0.65) +
  geom_point(color = "#3B528B", size = 1.0) +
  scale_x_continuous(limits = xlim_cds, expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.02, fst_max)) +
  labs(y = expression(F[ST] ~ "(Dom vs. Wild)")) +
  tema_genomico

taj_min      <- min(c(df_win$tajima_dom, df_win$tajima_wild, -0.5), na.rm = TRUE) - 0.25
taj_max      <- max(c(df_win$tajima_dom, df_win$tajima_wild, 0.5), na.rm = TRUE) + 0.55
mean_taj_dom <- mean(df_win$tajima_dom, na.rm = TRUE)
mean_taj_wld <- mean(df_win$tajima_wild, na.rm = TRUE)

p_tajima <- ggplot(df_win, aes(x = pos_bp)) %>%
  add_hl_band() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.45) +
  geom_line(aes(y = tajima_wild), color = "#35B779", linewidth = 0.65) +
  geom_point(aes(y = tajima_wild), color = "#35B779", size = 1.0) +
  geom_line(aes(y = tajima_dom), color = "#440154", linewidth = 0.65) +
  geom_point(aes(y = tajima_dom), color = "#440154", size = 1.0) +
  annotate("text", x = L_nt * 0.022, y = taj_max - 0.12, label = sprintf("1. Domesticadas (media D = %.2f)", mean_taj_dom), color = "#440154", size = 2.9, fontface = "bold", hjust = 0) +
  annotate("text", x = L_nt * 0.35,  y = taj_max - 0.12, label = sprintf("2. Silvestres (media D = %.2f)", mean_taj_wld), color = "#21918C", size = 2.9, fontface = "bold", hjust = 0) +
  scale_x_continuous(limits = xlim_cds, expand = c(0, 0)) +
  scale_y_continuous(limits = c(taj_min, taj_max)) +
  labs(y = "Tajima's D") +
  tema_genomico

om_max <- max(df_win$omega_local, 1.15, na.rm = TRUE) * 1.12

p_omega <- ggplot(df_win, aes(x = pos_bp)) %>%
  add_hl_band() +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#440154", linewidth = 0.5) +
  annotate("text", x = L_nt * 0.68, y = 1.09, label = "Neutralidad (ω = 1.0)", size = 2.6, color = "#440154", hjust = 0, fontface = "bold") +
  geom_point(aes(y = omega_local), color = "#31688E", size = 1.25, alpha = 0.85) +
  scale_x_continuous(expand = c(0, 0), breaks = seq(0, L_nt, by = nt_step), labels = scales::comma) +
  coord_cartesian(xlim = xlim_cds, ylim = c(-0.05, om_max)) +
  labs(y = expression(omega == d[N]/d[S]), x = sprintf("Posición en la secuencia codificante de %s (pb)", gene_tag)) +
  theme_classic(base_size = 10) +
  theme(plot.margin = margin(2, 12, 8, 10))

if (nrow(df_win) >= 8) {
  p_omega <- p_omega + geom_smooth(aes(y = omega_local), method = "loess", formula = y ~ x, span = 0.25, se = FALSE, color = "#31688E", linewidth = 0.85)
} else {
  p_omega <- p_omega + geom_line(aes(y = omega_local), color = "#31688E", linewidth = 0.85)
}
if (has_hl && !is.na(hl_omega)) {
  p_omega <- p_omega + annotate("text", x = mean(hl_box), y = om_max * 0.84,
                                label = sprintf("%s: ω ≈ %.3f", hl_name, hl_omega),
                                size = 2.7, color = "#440154", fontface = "bold")
}

fig1 <- p_genes / p_pi / p_fst / p_tajima / p_omega +
  plot_layout(heights = c(1.15, 1.25, 1.05, 1.20, 1.30))

save_fig(opts$outdir, sprintf("Fig1_Sliding_Window_%s", gene), fig1, 12, 9.0)

# ==============================================================================
#  FIGURA 2: MICROSINTENIA OPCIONAL + RED DE HAPLOTIPOS MSN
# ==============================================================================
message(sprintf("[2/5] Generando Fig2_Microsintenia_y_Red_%s...", gene))

haps_df  <- read.delim(opts$haplotypes, stringsAsFactors = FALSE)
edges_df <- read.delim(opts$edges, stringsAsFactors = FALSE)
n_haps   <- nrow(haps_df)

haps_df <- haps_df %>%
  mutate(
    dom_region = str_trim(str_extract(macro_regions, "^[^:]+")),
    dom_region = ifelse(is.na(dom_region) | dom_region == "", "Europe (West & Central)", dom_region),
    lbl_node   = ifelse(n_genomes >= max(2, floor(n_total * 0.02)), paste0(haplotype, " (n=", n_genomes, ")"), "")
  )

g_haps <- graph_from_data_frame(
  d = edges_df %>% select(from = hap_1, to = hap_2, steps = mutational_steps, edge_type),
  vertices = haps_df %>% select(name = haplotype, n_genomes, dom_region, lbl_node),
  directed = FALSE
)

regiones_orden <- c(
  "Wild (Americas)",
  "South America (Andes/Chile)",
  "Europe (West & Central)",
  "Europe (Eastern / Russia)",
  "North America",
  "Asia (East & South)",
  "Mesoamerica"
)
paleta_regiones <- setNames(vir_palette(length(regiones_orden), begin = 0.05, end = 0.95), regiones_orden)

max_hap_n   <- max(haps_df$n_genomes, 1)
size_breaks <- unique(pmin(max_hap_n, c(1, 5, 25, max_hap_n)))

set.seed(123)
p_red_ggraph <- ggraph(g_haps, layout = "fr") +
  geom_edge_link(aes(linetype = edge_type), color = "grey65", alpha = 0.7, linewidth = 0.45) +
  geom_node_point(aes(color = dom_region, size = n_genomes), alpha = 0.92) +
  geom_node_text(aes(label = lbl_node), repel = TRUE, size = 2.7, fontface = "bold",
                 color = "grey10", box.padding = 0.50, point.padding = 0.40,
                 force = 3.0, min.segment.length = 0.15, max.overlaps = 40) +
  scale_edge_linetype_manual(values = c("MST_primary" = "solid", "MSN_reticulate" = "dashed"), guide = "none") +
  scale_color_manual(values = paleta_regiones, name = "Macro-Región dominante") +
  scale_size_continuous(range = c(2.0, 9.5), breaks = size_breaks, name = "Genomas (n)") +
  labs(title = sprintf("Red de comunidades haplotípicas de %s (%d haplotipos, n = %d secuencias Petota)", gene, n_haps, n_total)) +
  theme_void(base_size = 10) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 11, margin = margin(b = 6)),
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 9.0),
    legend.text     = element_text(size = 8.2)
  )

if (has_valid_file(opts$synteny)) {
  syn_df <- read.delim(opts$synteny, stringsAsFactors = FALSE)
  target_col <- if ("is_target" %in% names(syn_df)) "is_target" else if ("is_game9" %in% names(syn_df)) "is_game9" else NULL
  if (!is.null(target_col)) {
    syn_df$is_target <- as.logical(syn_df[[target_col]])
  } else {
    syn_df$is_target <- grepl(gene, syn_df$gene_id, ignore.case = TRUE)
  }

  especies_orden <- rev(unique(syn_df$species))
  max_kb <- max(syn_df$end_kb, na.rm = TRUE)
  syn_df <- syn_df %>%
    mutate(
      especie    = factor(species, levels = especies_orden),
      forward    = as.logical(forward),
      mid_kb     = (start_kb + end_kb) / 2,
      half_w     = pmax((end_kb - start_kb) / 2, max_kb * 0.012),
      plot_start = pmax(0.5, mid_kb - half_w),
      plot_end   = pmin(max_kb + 1, mid_kb + half_w)
    )

  top_sp <- tail(especies_orden, 1)
  etiquetas_top <- syn_df %>%
    filter(species == top_sp) %>%
    mutate(lbl = ifelse(is_target, gene, str_trunc(gene_id, 14)))

  scale_bar_kb <- if (max_kb >= 100) 30 else if (max_kb >= 40) 10 else 5

  p_cluster <- ggplot() +
    geom_segment(
      data = data.frame(especie = factor(especies_orden, levels = especies_orden)),
      aes(x = 0, xend = max_kb + 2, y = especie, yend = especie),
      color = "grey30", linewidth = 0.55
    ) +
    geom_gene_arrow(
      data = syn_df,
      aes(xmin = plot_start, xmax = plot_end, y = especie,
          forward = forward, color = is_target),
      fill = ifelse(syn_df$is_target, "#21918C", "#440154"),
      arrowhead_height = unit(2.8, "mm"),
      arrowhead_width  = unit(1.7, "mm"),
      arrow_body_height = unit(1.9, "mm"),
      linewidth = 0.35
    ) +
    geom_text(
      data = etiquetas_top,
      aes(x = mid_kb, y = length(especies_orden) + 0.48, label = lbl,
          fontface = ifelse(is_target, "bold.italic", "italic"),
          color = is_target),
      size = 2.55, lineheight = 0.9, check_overlap = TRUE
    ) +
    annotate("segment", x = max_kb - scale_bar_kb, xend = max_kb, y = 0.35, yend = 0.35, linewidth = 0.9) +
    annotate("text", x = max_kb - scale_bar_kb / 2, y = 0.08, label = sprintf("%d kb", scale_bar_kb), size = 2.8, fontface = "bold") +
    scale_color_manual(values = c("TRUE" = "#21918C", "FALSE" = "#440154"), guide = "none") +
    scale_y_discrete(expand = expansion(add = c(0.85, 1.05))) +
    coord_cartesian(xlim = c(0, max_kb + 4), clip = "off") +
    labs(title = sprintf("A. Microsintenia del locus %s (ventana de %.0f kb)", gene, max_kb)) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid      = element_blank(),
      axis.title      = element_blank(),
      axis.text.x     = element_blank(),
      axis.text.y     = element_text(face = "italic", color = "black", size = 9.2),
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 11)
    )

  p_red_panel <- p_red_ggraph +
    labs(title = sprintf("B. Red de comunidades haplotípicas de %s (%d haplotipos, n = %d secuencias Petota)", gene, n_haps, n_total))
  fig2 <- p_cluster / p_red_panel + plot_layout(heights = c(0.95, 1.35))
  save_fig(opts$outdir, sprintf("Fig2_Microsintenia_y_Red_%s", gene), fig2, 10.2, 9.8)
} else {
  save_fig(opts$outdir, sprintf("Fig2_Microsintenia_y_Red_%s", gene), p_red_ggraph, 10.2, 7.2)
}

# ==============================================================================
#  FIGURA 3: RED MSN + RECUADRO RESUMEN + FILOGENIA ML (ggtree)
# ==============================================================================
message(sprintf("[3/5] Generando Fig3_Filogenia_y_Red_%s...", gene))

tree_full <- read.tree(opts$tree)
if (opts$outgroup_id %in% tree_full$tip.label) {
  tree_full <- root(tree_full, outgroup = opts$outgroup_id, resolve.root = TRUE)
}

sid_to_hap <- haps_df %>%
  separate_rows(sample_ids, sep = ",") %>%
  select(sample_id = sample_ids, hap_msn = haplotype, n_genomes, dom_region)

haps_shared <- haps_df %>% filter(n_genomes >= 2)
if (nrow(haps_shared) == 0) haps_shared <- head(haps_df, 12)

rep_ids <- sapply(haps_shared$sample_ids, function(s) {
  mems <- strsplit(s, ",")[[1]]
  if (opts$ref_id %in% mems) return(opts$ref_id)
  mems[1]
})

wild_extras <- meta_all %>%
  filter(broad_class == "Wild", !sample_id %in% rep_ids) %>%
  group_by(species) %>% slice(1) %>% ungroup() %>%
  arrange(desc(as.numeric(snps_vs_DM))) %>%
  slice(1:min(6, n())) %>% pull(sample_id)

keep_tips <- unique(c(rep_ids, wild_extras, opts$outgroup_id))
keep_tips <- keep_tips[keep_tips %in% tree_full$tip.label]

tree_rep <- ladderize(keep.tip(tree_full, keep_tips), right = TRUE)

tip_meta <- data.frame(label = tree_rep$tip.label, stringsAsFactors = FALSE) %>%
  left_join(meta_all, by = c("label" = "sample_id")) %>%
  left_join(sid_to_hap, by = c("label" = "sample_id")) %>%
  mutate(
    hap_use = ifelse(is.na(hap_msn), haplotype, hap_msn),
    clado = case_when(
      label == opts$outgroup_id ~ NA_character_,
      broad_class == "Wild" ~ "Wild (Americas)",
      !is.na(dom_region) ~ dom_region,
      grepl("South America|Andes|Chile", region) ~ "South America (Andes/Chile)",
      grepl("Eastern", region) | country == "Russia" ~ "Europe (Eastern / Russia)",
      grepl("Europe", region) ~ "Europe (West & Central)",
      grepl("North America", region) ~ "North America",
      grepl("Asia", region) ~ "Asia (East & South)",
      TRUE ~ "Europe (West & Central)"
    ),
    tip_pretty = case_when(
      label == opts$outgroup_id ~ opts$outgroup_label,
      label == opts$ref_id ~ paste0(hap_use, " (n=", n_genomes, ") — DM1-3 Ref [Perú]"),
      !is.na(n_genomes) & n_genomes >= 2 ~ paste0(hap_use, " (n=", n_genomes, ") — ", str_trunc(cultivar_or_line, 20), " [", country, "]"),
      TRUE ~ paste0(hap_use, " (n=1) — ", sub("^Solanum ", "S. ", species))
    )
  )

boot_vals <- suppressWarnings(as.numeric(tree_rep$node.label))
tree_rep$node.label <- ifelse(!is.na(boot_vals) & boot_vals >= 70, as.character(round(boot_vals)), "")

tree_ultra <- tree_rep
tree_ultra$edge.length[is.na(tree_ultra$edge.length) | tree_ultra$edge.length <= 1e-6] <- 1e-5
tree_ultra <- suppressWarnings(tryCatch(
  chronos(tree_ultra, lambda = 1, quiet = TRUE,
          control = chronos.control(eval.max = 20000, iter.max = 20000)),
  error = function(e) compute.brlen(tree_rep, method = "Grafen")
))
class(tree_ultra) <- "phylo"
max_x <- max(node.depth.edgelength(tree_ultra))

p_arbol <- ggtree(tree_ultra, ladderize = FALSE, linewidth = 0.48, color = "grey20") %<+% tip_meta +
  geom_tippoint(aes(subset = !is.na(clado), fill = clado), shape = 21, size = 2.7, color = "black", stroke = 0.4) +
  geom_tiplab(aes(label = tip_pretty), size = 2.65, offset = max_x * 0.022, color = "grey10") +
  geom_text2(aes(subset = !isTip & label != "", label = label), hjust = 1.25, vjust = -0.35, size = 2.2, color = "grey30") +
  geom_treescale(x = max_x * 0.04, y = 2.0, width = 0.2, fontsize = 2.8, offset = 0.55) +
  scale_fill_manual(values = paleta_regiones, na.translate = FALSE, name = "Macro-Región") +
  scale_x_continuous(limits = c(0, max_x * 1.56), expand = c(0.01, 0)) +
  labs(title = sprintf("B. Filogenia ML ultramétrica representativa de %s (IQ-TREE2, UFBoot)", gene)) +
  theme(
    plot.title      = element_text(size = 10.8, face = "bold", hjust = 0.5, margin = margin(b = 4)),
    legend.position = "bottom",
    legend.title    = element_text(size = 8.4, face = "bold"),
    legend.text     = element_text(size = 7.6),
    plot.margin     = margin(6, 4, 6, 4)
  ) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 3.2)))

top_haps <- head(haps_df$haplotype, min(14, nrow(haps_df)))
g_sub    <- induced_subgraph(g_haps, vids = intersect(top_haps, V(g_haps)$name))
if (!is_connected(g_sub)) {
  comps <- components(g_sub)$membership
  for (cid in unique(comps)[-1]) {
    v1 <- names(comps)[comps == 1][1]
    v2 <- names(comps)[comps == cid][1]
    sp_dist <- distances(g_haps, v = v1, to = v2, weights = E(g_haps)$steps)[1, 1]
    g_sub <- add_edges(g_sub, c(v1, v2), attr = list(steps = as.integer(sp_dist), edge_type = "MST_bridge"))
  }
}

set.seed(42)
lay_sub <- layout_with_fr(g_sub)
nodos_sub <- data.frame(
  id    = V(g_sub)$name,
  x     = lay_sub[, 1],
  y     = lay_sub[, 2],
  n     = V(g_sub)$n_genomes,
  clado = V(g_sub)$dom_region,
  stringsAsFactors = FALSE
)
e_sub <- igraph::as_data_frame(g_sub, what = "edges") %>%
  left_join(nodos_sub %>% select(id, x_ini = x, y_ini = y), by = c("from" = "id")) %>%
  left_join(nodos_sub %>% select(id, x_fin = x, y_fin = y), by = c("to" = "id")) %>%
  mutate(mx = (x_ini + x_fin) / 2, my = (y_ini + y_fin) / 2)
e_largas <- e_sub %>% filter(steps >= 3)

p_inset_red <- ggplot() +
  geom_segment(data = e_sub, aes(x = x_ini, y = y_ini, xend = x_fin, yend = y_fin),
               color = "grey50", linewidth = 0.55) +
  geom_point(data = e_largas, aes(x = mx, y = my), shape = 47, size = 3.5, color = "#440154") +
  geom_text(data = e_largas, aes(x = mx + 0.16, y = my + 0.14, label = steps),
            size = 2.55, color = "#440154", fontface = "bold") +
  geom_point(data = nodos_sub, aes(x = x, y = y, size = n, fill = clado),
             shape = 21, color = "black", stroke = 0.7) +
  geom_text_repel(data = nodos_sub, aes(x = x, y = y, label = paste0(id, " (n=", n, ")")),
                  size = 2.55, fontface = "bold", color = "grey10",
                  box.padding = 0.40, point.padding = 0.30, min.segment.length = 0.15) +
  scale_fill_manual(values = paleta_regiones, guide = "none") +
  scale_size_area(max_size = 13.5, guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.18)) +
  scale_y_continuous(expand = expansion(mult = 0.16)) +
  labs(title = sprintf("A. Red MSN de los %d haplotipos principales\n(marcas = pasos mutacionales ≥ 3)", length(top_haps))) +
  theme_void() +
  theme(
    plot.title       = element_text(size = 10.2, face = "bold", hjust = 0.5, color = "grey15", margin = margin(b = 6)),
    panel.background = element_rect(fill = "#FAFBFC", color = "grey78", linewidth = 0.4),
    plot.margin      = margin(6, 6, 6, 6)
  )

top_summary_df <- haps_df %>% filter(n_genomes >= 2) %>% slice(1:min(9, n()))
summary_lines <- apply(top_summary_df, 1, function(row) {
  mems <- strsplit(row[["sample_ids"]], ",")[[1]]
  cult_names <- unique(meta_all$cultivar_or_line[match(mems, meta_all$sample_id)])
  cult_names <- cult_names[!is.na(cult_names)]
  cult_preview <- paste(head(cult_names, 4), collapse = ", ")
  if (length(cult_names) > 4) cult_preview <- paste0(cult_preview, ", ...")
  sprintf("• %s (n=%s): %s", row[["haplotype"]], row[["n_genomes"]], str_trunc(cult_preview, 66))
})
texto_caja <- paste(c(sprintf("Resumen de haplotipos colapsados (n = %d Petota):", n_total), summary_lines), collapse = "\n")

p_caja <- ggplot() +
  annotate("label", x = 0.02, y = 0.5, label = texto_caja,
           hjust = 0, vjust = 0.5, size = 2.40, lineheight = 1.32,
           fill = "#F4F6F7", color = "grey15", linewidth = 0.35,
           label.padding = unit(0.55, "lines")) +
  xlim(0, 1) + ylim(0, 1) +
  theme_void() +
  theme(plot.margin = margin(2, 6, 6, 6))

col_izq <- p_inset_red / p_caja + plot_layout(heights = c(1.65, 0.85))
fig3 <- (col_izq | p_arbol) +
  plot_layout(widths = c(0.95, 1.48)) +
  plot_annotation(
    title = sprintf("Filogenia ML y Red de Haplotipos Codificantes de %s en Solanum sect. Petota (n = %d + Outgroup)", gene, n_total),
    theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 6)))
  )

save_fig(opts$outdir, sprintf("Fig3_Filogenia_y_Red_%s", gene), fig3, 15.0, 10.8)

# ==============================================================================
#  FIGURA 4: MAPA GLOBAL DE DISTRIBUCIÓN POR NIVEL DE PLOIDÍA (2x a 6x)
# ==============================================================================
message(sprintf("[4/5] Generando Fig4 y Fig4b de ploidías para %s...", gene))

datos_pl <- read.csv(opts$ploidy_geo, stringsAsFactors = FALSE)

niveles_pl <- c("2x (Diploide)", "3x (Triploide)", "4x (Tetraploide)",
                "5x (Pentaploide)", "6x (Hexaploide)")
datos_pl$ploidia <- factor(datos_pl$ploidia, levels = niveles_pl)

conteos_pl <- datos_pl %>% count(ploidia)
etq_pl <- setNames(
  paste0(conteos_pl$ploidia, " (n=", conteos_pl$n, ")"),
  as.character(conteos_pl$ploidia)
)

datos_plot <- datos_pl %>%
  add_count(ploidia) %>%
  arrange(desc(n))

mundo <- map_data("world") %>%
  filter(region != "Antarctica")

paleta_ploidia <- setNames(vir_palette(length(niveles_pl), begin = 0.05, end = 0.95), niveles_pl)

p_mapa <- ggplot() +
  geom_polygon(data = mundo, aes(x = long, y = lat, group = group),
               fill = "#E8E8E8", color = "white", linewidth = 0.12) +
  geom_point(data = datos_plot,
             aes(x = longitud, y = latitud, fill = ploidia,
                 size = ifelse(n <= 5, 2.9, 2.0)),
             shape = 21, color = "grey15", stroke = 0.35, alpha = 0.85) +
  scale_fill_manual(values = paleta_ploidia, labels = etq_pl, name = sprintf("Nivel de ploidía (n = %d)", nrow(datos_pl))) +
  scale_size_identity() +
  guides(fill = guide_legend(override.aes = list(alpha = 1, size = 3.4))) +
  scale_x_continuous(breaks = seq(-150, 150, by = 50), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-50, 80, by = 50), expand = c(0, 0)) +
  coord_quickmap(xlim = c(-170, 180), ylim = c(-58, 82)) +
  labs(
    title = sprintf("Distribución Geográfica Global por Nivel de Ploidía en Solanum sect. Petota (n = %d secuencias %s)", nrow(datos_pl), gene),
    x = "Longitud (°)", y = "Latitud (°)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title             = element_text(face = "bold", size = 11.5, hjust = 0.5, margin = margin(b = 6)),
    axis.text              = element_text(color = "black"),
    axis.line              = element_line(linewidth = 0.5),
    legend.position        = "inside",
    legend.position.inside = c(0.15, 0.27),
    legend.background      = element_rect(fill = alpha("white", 0.90), color = "grey78", linewidth = 0.3),
    legend.title           = element_text(face = "bold", size = 9.0),
    legend.text            = element_text(size = 8.4),
    legend.key.height      = unit(0.45, "cm")
  )

p_mapa_facet <- ggplot() +
  geom_polygon(data = mundo, aes(x = long, y = lat, group = group),
               fill = "#E8E8E8", color = "white", linewidth = 0.1) +
  geom_point(data = datos_plot, aes(x = longitud, y = latitud, fill = ploidia),
             shape = 21, color = "grey15", stroke = 0.3, size = 2.0, alpha = 0.88) +
  scale_fill_manual(values = paleta_ploidia, guide = "none") +
  facet_wrap(~ ploidia, ncol = 3, labeller = labeller(ploidia = etq_pl)) +
  scale_x_continuous(breaks = seq(-150, 150, by = 100), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-40, 80, by = 40), expand = c(0, 0)) +
  coord_quickmap(xlim = c(-165, 175), ylim = c(-55, 78)) +
  labs(
    title = sprintf("Distribución Geográfica Separada por Nivel de Ploidía (Solanum sect. Petota — %s, n = %d)", gene, nrow(datos_pl)),
    x = "Longitud (°)", y = "Latitud (°)"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title       = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 8)),
    strip.background = element_rect(fill = "#F4F6F7", color = "grey75", linewidth = 0.4),
    strip.text       = element_text(face = "bold", size = 9.2),
    axis.text        = element_text(color = "black", size = 7.8)
  )

save_fig(opts$outdir, sprintf("Fig4_Mapa_Global_Ploidias_%s", gene), p_mapa, 11.0, 6.0)
save_fig(opts$outdir, sprintf("Fig4b_Mapa_Facetas_Ploidias_%s", gene), p_mapa_facet, 12.5, 6.8)

# ==============================================================================
#  FIGURA 5: LOLLIPOP DE VARIANTES PROTEICAS + DOMINIOS + PRUEBA ESTADÍSTICA
# ==============================================================================
message(sprintf("[5/5] Generando Fig5_Lollipop_y_Dominios_%s...", gene))

dominios_main <- data.frame(
  nombre  = str_trunc(major_doms$name, 16),
  start   = major_doms$aa_start,
  end     = major_doms$aa_end,
  color   = major_doms$color,
  txt_col = ifelse(is_light_hex(major_doms$color), "black", "white"),
  stringsAsFactors = FALSE
)

sub_raw <- if (!is.null(dom_tbl) && any(dom_tbl$level == "subdomain")) {
  dom_tbl[dom_tbl$level == "subdomain", , drop = FALSE]
} else {
  major_doms
}
sub_auto <- vir_palette(nrow(sub_raw), begin = 0.08, end = 0.92)
sub_cols <- vapply(seq_len(nrow(sub_raw)), function(k) {
  cval <- sub_raw$color[k]
  if (is.na(cval) || !nzchar(cval)) sub_auto[k] else cval
}, character(1))
subdominios <- data.frame(
  nombre  = str_trunc(sub_raw$name, 16),
  start   = sub_raw$aa_start,
  end     = sub_raw$aa_end,
  color   = sub_cols,
  txt_col = ifelse(is_light_hex(sub_cols), "black", "white"),
  stringsAsFactors = FALSE
)

df_lolli <- read.csv(opts$lollipop, stringsAsFactors = FALSE)

mut_silvestres <- df_lolli %>%
  filter(grupo == "Wild") %>%
  mutate(label = ifelse(n >= max(5, n_wild * 0.5), top_change, ""))

mut_cultivadas <- df_lolli %>%
  filter(grupo == "Cultivated") %>%
  mutate(label = ifelse(n >= max(5, n_dom * 0.25), top_change, ""))

resumen_dom <- read.csv(opts$domain_variants, stringsAsFactors = FALSE) %>%
  rename(cat1 = ns_alleles, cat2 = syn_alleles)
resumen_dom$dominio <- factor(resumen_dom$dominio, levels = rev(resumen_dom$dominio))

mat_cont <- as.matrix(resumen_dom[, c("cat1", "cat2")])
if (nrow(mat_cont) >= 2 && all(colSums(mat_cont) > 0) && all(rowSums(mat_cont) > 0)) {
  exp_min <- suppressWarnings(min(chisq.test(mat_cont)$expected))
  if (!is.na(exp_min) && exp_min >= 5) {
    test_chi <- suppressWarnings(chisq.test(mat_cont))
    texto_p  <- ifelse(test_chi$p.value < 0.0001,
                       sprintf("Chi-square test P < 0.0001 (χ² = %.1f)", as.numeric(test_chi$statistic)),
                       sprintf("Chi-square test P = %.4f (χ² = %.1f)", test_chi$p.value, as.numeric(test_chi$statistic)))
  } else {
    test_fish <- fisher.test(mat_cont, simulate.p.value = TRUE, B = 10000)
    texto_p   <- ifelse(test_fish$p.value < 0.0001,
                        "Fisher exact test P < 0.0001",
                        sprintf("Fisher exact test P = %.4f", test_fish$p.value))
  }
} else {
  texto_p <- "Sin contraste multi-dominio (CDS completo)"
}

paleta_mut <- setNames(vir_palette(2, begin = 0.22, end = 0.72), c("Missense", "In-frame"))
aa_step <- if (L_prot <= 300) 50 else if (L_prot <= 700) 100 else 200
aa_breaks <- unique(c(seq(0, L_prot - aa_step * 0.4, by = aa_step), L_prot))
aa_labels <- ifelse(aa_breaks == L_prot, paste0(L_prot, " aa"), as.character(aa_breaks))

hacer_lollipop <- function(df_mut, titulo, ymax, tag_letra = NULL, mostrar_leyenda = FALSE) {
  y_barra_inf <- -ymax * 0.16
  y_barra_sup <- -ymax * 0.04
  y_caja_inf  <- -ymax * 0.20
  y_caja_sup  <- -ymax * 0.01

  ggplot() +
    geom_segment(data = df_mut, aes(x = pos, xend = pos, y = 0, yend = n), color = "grey65", linewidth = 0.45) +
    geom_point(data = df_mut, aes(x = pos, y = n, color = tipo), size = 2.15, alpha = 0.92) +
    geom_text_repel(
      data = subset(df_mut, label != ""),
      aes(x = pos, y = n, label = label),
      size = 2.75, fontface = "bold", color = "grey15",
      nudge_y = ymax * 0.08, direction = "x", segment.color = "grey55",
      segment.size = 0.3, box.padding = 0.22, min.segment.length = 0.1,
      max.overlaps = 20
    ) +
    annotate("rect", xmin = 1, xmax = L_prot, ymin = y_barra_inf, ymax = y_barra_sup, fill = "#BDBDBD", color = NA) +
    geom_rect(data = dominios_main, aes(xmin = start, xmax = end, ymin = y_caja_inf, ymax = y_caja_sup),
              fill = dominios_main$color, color = "white", linewidth = 0.3) +
    geom_text(data = dominios_main, aes(x = (start + end) / 2, y = (y_caja_inf + y_caja_sup) / 2, label = nombre),
              color = dominios_main$txt_col, size = 2.55, fontface = "bold") +
    scale_color_manual(values = paleta_mut, name = "Tipo de variante") +
    scale_x_continuous(limits = c(0, L_prot + max(3, L_prot * 0.015)), breaks = aa_breaks,
                       labels = aa_labels, expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(y_caja_inf * 1.15, ymax * 1.24), breaks = pretty(c(0, ymax), n = 3)) +
    labs(title = titulo, y = "# Genomas", x = NULL, tag = tag_letra) +
    theme_classic(base_size = 10) +
    theme(
      plot.title           = element_text(face = "bold", size = 10.5, color = "#2C3E50"),
      plot.tag             = element_text(face = "bold", size = 13),
      axis.line.y          = element_line(color = "grey75", linewidth = 0.4),
      axis.ticks.y         = element_line(color = "grey75"),
      axis.line.x          = element_line(color = "grey50", linewidth = 0.4),
      legend.position      = if (mostrar_leyenda) "top" else "none",
      legend.justification = "right",
      legend.title         = element_text(size = 8.5, face = "bold"),
      legend.text          = element_text(size = 8.2),
      plot.margin          = margin(4, 14, 2, 10)
    )
}

ymax_wild <- max(c(mut_silvestres$n, 10), na.rm = TRUE) * 1.05
ymax_dom  <- max(c(mut_cultivadas$n, 10), na.rm = TRUE) * 1.05

p_top <- hacer_lollipop(mut_silvestres, sprintf("Papas Silvestres — Solanum sect. Petota (n = %d)", n_wild),
                        ymax = ymax_wild, tag_letra = "a", mostrar_leyenda = TRUE)
p_mid <- hacer_lollipop(mut_cultivadas, sprintf("Papas Cultivadas — Landraces + Cultivares Globales (n = %d)", n_dom),
                        ymax = ymax_dom, tag_letra = NULL, mostrar_leyenda = FALSE)

bordes_sub <- unique(c(1, subdominios$end))

p_dom <- ggplot(subdominios) +
  geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1), fill = subdominios$color, color = "white", linewidth = 0.4) +
  geom_text(aes(x = (start + end) / 2, y = 0.5, label = nombre), color = subdominios$txt_col, size = 2.6, fontface = "bold") +
  annotate("text", x = -max(2.5, L_prot * 0.012), y = 0.5, label = "Dominio", hjust = 1, size = 3.0, fontface = "bold", color = "grey25") +
  scale_x_continuous(breaks = bordes_sub, expand = c(0.01, 0)) +
  coord_cartesian(xlim = c(0, L_prot + max(3, L_prot * 0.015)), clip = "off") +
  theme_void(base_size = 10) +
  theme(axis.text.x = element_text(color = "black", size = 8.2, margin = margin(t = 2)), plot.margin = margin(2, 14, 10, 44))

df_barras <- resumen_dom %>%
  mutate(total = cat1 + cat2) %>%
  pivot_longer(cols = c(cat1, cat2), names_to = "grupo", values_to = "n") %>%
  mutate(grupo = factor(grupo, levels = c("cat1", "cat2"), labels = c("No sinónimo / Indel", "Sinónimo")))

p_b <- ggplot(df_barras, aes(x = n, y = dominio, fill = grupo)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.62) +
  scale_fill_manual(values = c("No sinónimo / Indel" = "#440154", "Sinónimo" = "#5EC962"), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100 %"), expand = c(0, 0)) +
  scale_y_discrete(position = "right") +
  labs(title = "Proporción de Variantes por Dominio", x = NULL, y = NULL, tag = "b") +
  theme_classic(base_size = 10) +
  theme(
    plot.title           = element_text(face = "bold", size = 10.5, hjust = 0),
    plot.tag             = element_text(face = "bold", size = 13),
    axis.line.y.right    = element_line(color = "grey40", linewidth = 0.45),
    axis.line.x          = element_line(color = "grey40", linewidth = 0.45),
    axis.text.y.right    = element_text(face = "bold", color = "black", size = 8.6),
    axis.text.x          = element_text(face = "bold", color = "black"),
    legend.position      = "top",
    legend.justification = "left",
    legend.key.size      = unit(0.35, "cm"),
    plot.margin          = margin(8, 12, 8, 10)
  )

tot1       <- sum(resumen_dom$cat1)
tot2       <- sum(resumen_dom$cat2)
tot_global <- tot1 + tot2
n_rows_dom <- nrow(resumen_dom)
y_top_line <- n_rows_dom + 0.5

df_tabla <- resumen_dom %>%
  mutate(
    y    = as.numeric(dominio),
    txt1 = sprintf("%d (%d%%)", cat1, round(100 * cat1 / pmax(1, cat1 + cat2))),
    txt2 = sprintf("%d (%d%%)", cat2, round(100 * cat2 / pmax(1, cat1 + cat2)))
  )

p_c <- ggplot() +
  geom_text(data = df_tabla, aes(x = 0.92, y = y, label = dominio), hjust = 1, fontface = "bold", size = 2.95) +
  geom_text(data = df_tabla, aes(x = 1.48, y = y, label = txt1), size = 3.0) +
  geom_text(data = df_tabla, aes(x = 2.48, y = y, label = txt2), size = 3.0) +
  annotate("text", x = 1.98, y = y_top_line + 0.88, label = "Alelos polimórficos n (%)", fontface = "bold", size = 3.2) +
  annotate("text", x = 1.48, y = y_top_line + 0.32, label = "No sinónimo", fontface = "bold", size = 2.95) +
  annotate("text", x = 2.48, y = y_top_line + 0.32, label = "Sinónimo",    fontface = "bold", size = 2.95) +
  annotate("text", x = 0.92, y = 0.12, label = "Total", hjust = 1, fontface = "bold", size = 3.0) +
  annotate("text", x = 1.48, y = 0.12, label = sprintf("%d (%d%%)", tot1, round(100 * tot1 / max(1, tot_global))), fontface = "bold", size = 3.0) +
  annotate("text", x = 2.48, y = 0.12, label = sprintf("%d (%d%%)", tot2, round(100 * tot2 / max(1, tot_global))), fontface = "bold", size = 3.0) +
  annotate("text", x = 1.98, y = -0.58, label = texto_p, fontface = "bold", color = "#440154", size = 3.0) +
  annotate("segment", x = 1.0, xend = 2.96, y = y_top_line, yend = y_top_line, linewidth = 0.65) +
  annotate("segment", x = 1.0, xend = 2.96, y = 0.5, yend = 0.5, linewidth = 0.65) +
  annotate("segment", x = 1.0,  xend = 1.0,  y = 0.5, yend = y_top_line, color = "grey82", linewidth = 0.35) +
  annotate("segment", x = 1.98, xend = 1.98, y = 0.5, yend = y_top_line, color = "grey82", linewidth = 0.35) +
  annotate("segment", x = 2.96, xend = 2.96, y = 0.5, yend = y_top_line, color = "grey82", linewidth = 0.35) +
  scale_x_continuous(limits = c(-0.95, 3.05), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.9, y_top_line + 1.25)) +
  labs(tag = "c") +
  theme_void(base_size = 10) +
  theme(plot.tag = element_text(face = "bold", size = 13), plot.margin = margin(8, 10, 8, 4))

if (n_rows_dom > 1) {
  p_c <- p_c + geom_segment(
    data = data.frame(y = seq(1.5, n_rows_dom - 0.5, by = 1)),
    aes(x = 1.0, xend = 2.96, y = y, yend = y), color = "grey82", linewidth = 0.35
  )
}

panel_bc <- (p_b | p_c) + plot_layout(widths = c(1.05, 1.15))
fig5 <- (p_top / p_mid / p_dom / panel_bc) +
  plot_layout(heights = c(1.12, 1.05, 0.34, 1.48)) +
  plot_annotation(
    title = sprintf("Perfil de Variantes Aminoacídicas y Conservación de %s (n = %d Petota vs. DM1-3)", gene_tag, n_total),
    theme = theme(plot.title = element_text(size = 12.2, face = "bold", hjust = 0.5, margin = margin(b = 6)))
  )

save_fig(opts$outdir, sprintf("Fig5_Lollipop_y_Dominios_%s", gene), fig5, 12.2, 10.6)

message(sprintf("[OK] Todas las figuras R para %s generadas exitosamente.", gene))
