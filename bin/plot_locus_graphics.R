#!/usr/bin/env Rscript
# ==============================================================================
#  phylodrop — Extended Locus Visualization (Promoter + Exons + Introns + 3' UTR/Flank)
#  Generates Fig6_Locus_Extendido_<GENE>.{pdf,png} using the viridis palette.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(viridisLite)
})

parse_args <- function(args) {
  opts <- list(
    gene_name   = "GENE",
    locus_label = "",
    summary_tsv = "",
    window_tsv  = "",
    regions_tsv = "",
    outdir      = "."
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

opts <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(opts$outdir, showWarnings = FALSE, recursive = TRUE)

df_sum <- read.delim(opts$summary_tsv, stringsAsFactors = FALSE)
df_win <- read.delim(opts$window_tsv, stringsAsFactors = FALSE)
df_reg <- read.delim(opts$regions_tsv, stringsAsFactors = FALSE)

gene <- opts$gene_name
gene_tag <- if (grepl("^St", gene, ignore.case = TRUE)) gene else paste0("St", gene)

vir5 <- viridisLite::viridis(5, option = "D", begin = 0.08, end = 0.90)
COHORT_COLS <- c(
  "Wild"              = vir5[1],
  "Cultivated_Andean" = vir5[2],
  "Cultivated_All"    = vir5[3],
  "Cultivated_Global" = vir5[4],
  "All_Petota"        = vir5[5]
)
COMP_COLS <- c(
  "Promoter"      = vir5[2],
  "Exon"          = vir5[1],
  "Intron"        = vir5[4],
  "Downstream_3p" = vir5[5]
)

x_min <- min(df_reg$rel_start_atg, df_win$rel_start_atg, na.rm = TRUE)
x_max <- max(df_reg$rel_end_atg, df_win$rel_end_atg, na.rm = TRUE)
exons_df <- df_reg %>% filter(region_type == "Exon")
atg_x <- 0
stop_x <- if (nrow(exons_df) > 0) max(exons_df$rel_end_atg) else NA_real_
n_exons <- nrow(exons_df)
n_introns <- sum(df_reg$region_type == "Intron")

theme_locus <- theme_bw(base_size = 10.5) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#ECEFF4", linewidth = 0.35),
    strip.background = element_rect(fill = "#F4F6F9", color = "#CBD5E1"),
    plot.title = element_text(face = "bold", size = 11.5),
    legend.position = "top",
    legend.title = element_blank()
  )

# Background shading rectangles for compartments
bg_rects <- df_reg %>%
  mutate(
    fill_col = COMP_COLS[region_type],
    fill_alpha = ifelse(region_type == "Exon", 0.14, ifelse(region_type == "Intron", 0.09, 0.05))
  )

add_comp_guides <- function(p) {
  if (nrow(exons_df) > 0) {
    p <- p + geom_rect(
      data = exons_df,
      aes(xmin = rel_start_atg, xmax = rel_end_atg, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE, fill = vir5[1], alpha = 0.08
    )
  }
  p <- p + geom_vline(xintercept = atg_x, linetype = "dashed", color = vir5[1], linewidth = 0.5)
  if (!is.na(stop_x)) {
    p <- p + geom_vline(xintercept = stop_x, linetype = "dashed", color = vir5[3], linewidth = 0.5)
  }
  p
}

# ------------------------------------------------------------------------------
# Panel A: Locus structural schematic relative to ATG (0 bp)
# ------------------------------------------------------------------------------
prom_df <- df_reg %>% filter(region_type == "Promoter")
intr_df <- df_reg %>% filter(region_type == "Intron")
down_df <- df_reg %>% filter(region_type == "Downstream_3p")

p_arch <- ggplot() +
  geom_segment(aes(x = x_min, xend = x_max, y = 0, yend = 0), color = "#64748B", linewidth = 0.8)

if (nrow(prom_df) > 0) {
  p_arch <- p_arch + geom_rect(
    data = prom_df,
    aes(xmin = rel_start_atg, xmax = rel_end_atg, ymin = -0.16, ymax = 0.16),
    fill = vir5[2], alpha = 0.35, color = vir5[2], linewidth = 0.4
  ) +
    geom_text(
      data = prom_df,
      aes(x = 0.5 * (rel_start_atg + rel_end_atg), y = 0.30, label = paste0("Promotor 5'\n(", length_bp, " bp)")),
      size = 3.0, color = vir5[2], fontface = "bold"
    )
}
if (nrow(intr_df) > 0) {
  p_arch <- p_arch + geom_rect(
    data = intr_df,
    aes(xmin = rel_start_atg, xmax = rel_end_atg, ymin = -0.12, ymax = 0.12),
    fill = vir5[4], alpha = 0.45, color = vir5[4], linewidth = 0.3
  )
}
if (nrow(exons_df) > 0) {
  p_arch <- p_arch + geom_rect(
    data = exons_df,
    aes(xmin = rel_start_atg, xmax = rel_end_atg, ymin = -0.32, ymax = 0.32),
    fill = vir5[1], color = "#111827", linewidth = 0.45
  )
  # Label exons concisely when spacing permits
  exons_lbl <- exons_df %>%
    mutate(
      mid_x = 0.5 * (rel_start_atg + rel_end_atg),
      lbl = if (n_exons <= 5L) feature_name else paste0("E", seq_len(n()))
    )
  p_arch <- p_arch + geom_text(
    data = exons_lbl,
    aes(x = mid_x, y = -0.52, label = lbl),
    size = 2.8, color = vir5[1], fontface = "bold"
  )
}
if (nrow(down_df) > 0) {
  p_arch <- p_arch + geom_rect(
    data = down_df,
    aes(xmin = rel_start_atg, xmax = rel_end_atg, ymin = -0.16, ymax = 0.16),
    fill = vir5[5], alpha = 0.40, color = vir5[4], linewidth = 0.4
  ) +
    geom_text(
      data = down_df,
      aes(x = 0.5 * (rel_start_atg + rel_end_atg), y = 0.30, label = paste0("3' Flanco\n(", length_bp, " bp)")),
      size = 3.0, color = vir5[3], fontface = "bold"
    )
}

p_arch <- p_arch +
  geom_vline(xintercept = atg_x, linetype = "dashed", color = vir5[1], linewidth = 0.6) +
  annotate("label", x = atg_x, y = 0.64, label = "ATG (0 bp)", size = 2.9, fill = vir5[1], color = "white", fontface = "bold", linewidth = 0) +
  coord_cartesian(xlim = c(x_min, x_max), ylim = c(-0.72, 0.80)) +
  labs(
    x = NULL, y = NULL,
    title = sprintf("A. Arquitectura del locus extendido de %s (%d exon%s, %d intron%s)",
                    gene_tag, n_exons, ifelse(n_exons == 1, "", "es"), n_introns, ifelse(n_introns == 1, "", "es"))
  ) +
  theme_locus +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank()
  )

if (!is.na(stop_x)) {
  p_arch <- p_arch +
    geom_vline(xintercept = stop_x, linetype = "dashed", color = vir5[3], linewidth = 0.6) +
    annotate("label", x = stop_x, y = 0.64, label = paste0("STOP (+", stop_x, " bp)"), size = 2.9, fill = vir5[3], color = "white", fontface = "bold", linewidth = 0)
}

# ------------------------------------------------------------------------------
# Panel B: Sliding-window nucleotide diversity (pi/kb)
# ------------------------------------------------------------------------------
pi_long <- df_win %>%
  select(rel_mid_atg, Wild = pi_wild_kb, Cultivated_All = pi_cult_kb,
         Cultivated_Andean = pi_andean_kb, Cultivated_Global = pi_global_kb, All_Petota = pi_all_kb) %>%
  pivot_longer(-rel_mid_atg, names_to = "Cohort", values_to = "pi_kb") %>%
  group_by(Cohort) %>%
  filter(any(pi_kb > 0, na.rm = TRUE)) %>%
  ungroup()

p_pi <- add_comp_guides(
  ggplot(pi_long, aes(x = rel_mid_atg, y = pi_kb, color = Cohort, linewidth = Cohort == "All_Petota")) +
    geom_line(alpha = 0.90) +
    scale_color_manual(values = COHORT_COLS) +
    scale_linewidth_manual(values = c("TRUE" = 0.55, "FALSE" = 0.95), guide = "none") +
    coord_cartesian(xlim = c(x_min, x_max)) +
    labs(x = NULL, y = expression(pi~"(por kb)"),
         title = expression("B. Diversidad nucleotídica ("*pi*"/kb) en promotor, cuerpo génico y flanco 3'")) +
    theme_locus
)

# ------------------------------------------------------------------------------
# Panel C: Hudson Fst vs Wild along locus
# ------------------------------------------------------------------------------
fst_long <- df_win %>%
  select(rel_mid_atg, Cultivated_All = fst_wild_cult,
         Cultivated_Andean = fst_wild_andean, Cultivated_Global = fst_wild_global) %>%
  pivot_longer(-rel_mid_atg, names_to = "Cohort", values_to = "fst") %>%
  group_by(Cohort) %>%
  filter(any(fst > 0, na.rm = TRUE)) %>%
  ungroup()

if (nrow(fst_long) == 0) {
  fst_long <- df_win %>% transmute(rel_mid_atg, Cohort = "Cultivated_All", fst = fst_wild_cult)
}

p_fst <- add_comp_guides(
  ggplot(fst_long, aes(x = rel_mid_atg, y = fst, color = Cohort)) +
    geom_line(linewidth = 0.90, alpha = 0.90) +
    scale_color_manual(values = COHORT_COLS) +
    coord_cartesian(xlim = c(x_min, x_max), ylim = c(0, NA)) +
    labs(x = NULL, y = expression(F[ST]~"(vs Wild)"),
         title = expression("C. Diferenciación genética (Hudson "*F[ST]*") entre poblaciones silvestres y cultivadas")) +
    theme_locus +
    theme(legend.position = "none")
)

# ------------------------------------------------------------------------------
# Panel D: Tajima's D along locus
# ------------------------------------------------------------------------------
td_long <- df_win %>%
  select(rel_mid_atg, Wild = tajima_d_wild, Cultivated_All = tajima_d_cult, All_Petota = tajima_d_all) %>%
  pivot_longer(-rel_mid_atg, names_to = "Cohort", values_to = "tajima_d") %>%
  group_by(Cohort) %>%
  filter(any(tajima_d != 0, na.rm = TRUE)) %>%
  ungroup()

if (nrow(td_long) == 0) {
  td_long <- df_win %>% transmute(rel_mid_atg, Cohort = "All_Petota", tajima_d = tajima_d_all)
}

p_td <- add_comp_guides(
  ggplot(td_long, aes(x = rel_mid_atg, y = tajima_d, color = Cohort)) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "#475569", linewidth = 0.6) +
    geom_line(linewidth = 0.85, alpha = 0.90) +
    scale_color_manual(values = COHORT_COLS) +
    coord_cartesian(xlim = c(x_min, x_max)) +
    labs(x = "Posición relativa al codón ATG (bp)", y = "D de Tajima",
         title = "D. Prueba de neutralidad (D de Tajima) a lo largo del locus") +
    theme_locus +
    theme(legend.position = "none")
)

# ------------------------------------------------------------------------------
# Panel E: Compartment summary bar chart (Promoter vs Exons vs Introns vs 3' Flank)
# ------------------------------------------------------------------------------
reg_order <- c("Promoter", "Exons_CDS", "Introns", "Downstream_3p")
reg_labels <- c(
  "Promoter" = "Promotor 5'",
  "Exons_CDS" = "Exones (CDS)",
  "Introns" = "Intrones",
  "Downstream_3p" = "Flanco 3'"
)
sub_keep <- intersect(c("Wild", "Cultivated_Andean", "Cultivated_Global", "Cultivated_All", "All_Petota"), unique(df_sum$subset))

df_bar <- df_sum %>%
  filter(region %in% reg_order, subset %in% sub_keep) %>%
  mutate(
    region_lbl = factor(reg_labels[region], levels = reg_labels[reg_order[reg_order %in% region]]),
    subset = factor(subset, levels = sub_keep)
  )

p_bar <- ggplot(df_bar, aes(x = region_lbl, y = pi_per_kb, fill = subset)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70, color = "#1E293B", linewidth = 0.25) +
  geom_text(
    aes(label = sprintf("%.1f\n(S=%d,In=%d)", pi_per_kb, segregating_sites_S, indel_cols)),
    position = position_dodge(width = 0.78),
    vjust = -0.25, size = 2.5, lineheight = 0.85, color = "#0F172A"
  ) +
  scale_fill_manual(values = COHORT_COLS) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.24))) +
  labs(
    x = NULL, y = expression(pi~"(por kb)"),
    title = expression("E. Comparación por compartimento genómico ("*pi*"/kb, SNPs S e indels)")
  ) +
  theme_locus

sub_txt <- if (nzchar(opts$locus_label)) {
  sprintf("Locus %s (%s) — Paleta viridis | Ventana deslizante 5'→3'", gene_tag, opts$locus_label)
} else {
  sprintf("Locus %s — Paleta viridis | Ventana deslizante 5'→3'", gene_tag)
}

fig6 <- (p_arch / p_pi / p_fst / p_td / p_bar) +
  plot_layout(heights = c(0.95, 1.35, 1.15, 1.15, 1.45)) +
  plot_annotation(
    title = sprintf("Análisis Poblacional del Locus Extendido — %s", gene_tag),
    subtitle = sub_txt,
    theme = theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10.5, color = "#475569")
    )
  )

save_fig(opts$outdir, paste0("Fig6_Locus_Extendido_", gene), fig6, width = 12, height = 14.5)
cat(sprintf("[LOCUS_PLOT] Saved Fig6_Locus_Extendido_%s.{pdf,png} in %s\n", gene, opts$outdir))
