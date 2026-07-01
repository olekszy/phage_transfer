###############################################################
# Panel 1 ABCD (Publication-ready) — FULL CORRECTED SCRIPT
#
# Fixes / features included:
#  - Panel A/B: NO titles
#  - Panel A x-axis: "Phage family"
#  - Panel D x-axis: "Phage family"
#  - "Not transcytosed" -> "Only gut presence"
#  - Unassigned/unknown/NA/"" collapsed to "Unknown"
#  - Panel D: NO legend (legend shown once for C/D only)
#  - C/D shared legend: readable + horizontal wrapping (no clipping)
#  - Panel B: always keeps "Unknown" host class (even if no transcytosed)
#  - Verrucomicrobiae color forced to a distinct non-grey (NOT like Unknown)
#  - Saves vector panels A/B/C/D (PDF+SVG) + final ABCD (PDF+SVG+PNG)
#
# IMPORTANT: Run TOP-TO-BOTTOM in a fresh R session.
###############################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(ggpubr)
  library(cowplot)
  library(grid)
  library(forcats)
  library(ggtree)
  library(ape)
  library(ggnewscale)
  library(scales)
  library(viridis)
  library(svglite)
})

# -----------------------------
# INPUTS (EDIT THESE PATHS)
# -----------------------------
nwk               <- "/Users/szymczaka/translokacja/vOTU/phylo_fasttree_mafft/vOTU_reps.fasttree.nwk"
meta_tsv          <- "/Users/szymczaka/translokacja/vOTU/tidy_all_sequences_with_translocated.tsv"
include_tips_file <- "/Users/szymczaka/translokacja/vOTU/phylo_fasttree_mafft/translocated_vOTUs_genomes.txt"

# Output root folder
out_root <- "/Users/szymczaka/translokacja/vOTU/FIG_TAXONOMY_PANEL_VECTORIZED"

# -----------------------------
# LEGEND / LAYOUT CONTROLS
# -----------------------------
host_legend_nrow <- 3     # increase to 4/5 if still too wide
tax_legend_nrow  <- 1
legend_key_mm    <- 4.5
legend_title_sz  <- 12
legend_text_sz   <- 10

# give more height to shared C/D legend to avoid clipping
bottom_legend_height <- 0.26  # 0.20–0.30 typical

# Labels
LABEL_ONLY_GUT <- "Only gut presence"
LABEL_TRANS    <- "Gut and serum"

# -----------------------------
# HELPERS
# -----------------------------
norm_unknown <- function(x) {
  x <- as.character(x)
  x_trim <- trimws(x)
  x_low  <- tolower(x_trim)
  ifelse(
    is.na(x) | x_trim == "" | x_low %in% c("unassigned", "unknown"),
    "Unknown",
    x_trim
  )
}

# Okabe-Ito WITHOUT grey (prevents "looks like Unknown")
okabe_ito <- c(
  "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7"
)

make_okabe_extended <- function(levels_chr) {
  cols <- grDevices::colorRampPalette(okabe_ito, space = "Lab", interpolate = "spline")(length(levels_chr))
  setNames(cols, levels_chr)
}

save_vec <- function(plot, outdir, stem, w, h) {
  ggsave(file.path(outdir, paste0(stem, ".pdf")),
         plot = plot, width = w, height = h, device = "pdf")
  ggsave(file.path(outdir, paste0(stem, ".svg")),
         plot = plot, width = w, height = h, device = svglite::svglite)
}

# Mark categories that actually have BOTH groups (for Wilcoxon labels only)
add_has_both <- function(df, xvar) {
  df %>%
    group_by(.data[[xvar]]) %>%
    mutate(has_both = n_distinct(transcytosed) == 2) %>%
    ungroup()
}

# Violin requires >=2 points per (x, group). Use a filtered df for violin only.
df_for_violin <- function(df, xvar) {
  df %>%
    group_by(.data[[xvar]], transcytosed) %>%
    filter(n() >= 2) %>%
    ungroup()
}

make_violin_box <- function(df, xvar, xlabel, show_legend = FALSE) {
  df_vio <- df_for_violin(df, xvar)
  
  ggplot(df, aes(x = .data[[xvar]], y = abundance, fill = transcytosed)) +
    geom_violin(
      data = df_vio,
      position = position_dodge(width = 0.8),
      trim = FALSE, alpha = 0.6, width = 0.9, color = NA
    ) +
    geom_boxplot(
      position = position_dodge(width = 0.8),
      width = 0.25, outlier.shape = NA, alpha = 0.9, color = "black"
    ) +
    geom_jitter(
      aes(color = transcytosed),
      position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
      size = 1.0, alpha = 0.5
    ) +
    scale_y_log10(labels = scales::comma) +
    labs(x = xlabel, y = NULL, title = NULL) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      panel.grid.minor = element_blank(),
      legend.position = if (show_legend) "right" else "none",
      legend.title = element_blank()
    ) +
    stat_compare_means(
      data = df %>% filter(has_both),
      aes(group = transcytosed),
      method = "wilcox.test",
      label = "p.signif",
      hide.ns = TRUE
    )
}

circular_tree_gapless <- function(
    nwk, meta_df,
    taxonomy_factor = "ictv_order",
    host_factor     = "host_class",
    include_ids     = NULL,
    bar_height = 0.5,
    bar_gap    = 0.1,
    tax_palette = NULL,
    host_palette = NULL
) {
  tr <- read.tree(nwk)
  
  if (!is.null(include_ids)) {
    keep <- intersect(tr$tip.label, include_ids)
    if (length(keep) == 0) stop("No matching tips in tree for include_ids.")
    tr <- keep.tip(tr, keep)
  }
  
  p_base <- ggtree(tr, layout = "circular") +
    geom_tree(size = 0.25, color = "gray30") +
    theme_void()
  
  leaves <- p_base$data %>% filter(isTip) %>% arrange(y) %>% select(label, x, y)
  r_tip <- max(p_base$data$x, na.rm = TRUE)
  
  ann <- leaves %>%
    left_join(meta_df, by = c("label" = "genome_id")) %>%
    mutate(
      tax  = norm_unknown(.data[[taxonomy_factor]]),
      host = norm_unknown(.data[[host_factor]])
    )
  
  r_tax_min  <- r_tip + bar_gap
  r_tax_max  <- r_tax_min + bar_height
  r_host_min <- r_tax_max + bar_gap
  r_host_max <- r_host_min + bar_height
  
  # ensure palettes cover observed levels and keep Unknown grey
  if (is.null(tax_palette)) {
    tax_lv <- sort(unique(ann$tax))
    tax_lv <- c(setdiff(tax_lv, "Unknown"), "Unknown")
    tax_palette <- c(
      setNames(viridis::magma(length(setdiff(tax_lv, "Unknown"))), setdiff(tax_lv, "Unknown")),
      "Unknown" = "#BDBDBD"
    )
  }
  if (is.null(host_palette)) {
    host_lv <- sort(unique(ann$host))
    host_lv <- c(setdiff(host_lv, "Unknown"), "Unknown")
    host_palette <- c(make_okabe_extended(setdiff(host_lv, "Unknown")), "Unknown" = "#BDBDBD")
  }
  
  ann <- ann %>%
    mutate(
      tax  = factor(tax,  levels = names(tax_palette)),
      host = factor(host, levels = names(host_palette))
    )
  
  p <- ggtree(tr, layout = "circular") +
    geom_tree(size = 0.25, color = "gray30") +
    theme_void()
  
  # Taxonomy ring
  p <- p +
    geom_rect(
      data = ann,
      aes(ymin = y - 0.5, ymax = y + 0.5,
          xmin = r_tax_min, xmax = r_tax_max, fill = tax),
      color = NA, inherit.aes = FALSE
    ) +
    scale_fill_manual(
      values = tax_palette,
      name   = "Taxonomy (ICTV order)",
      guide  = guide_legend(
        title.position = "top",
        nrow = tax_legend_nrow, byrow = TRUE,
        override.aes = list(alpha = 1)
      )
    )
  
  # Host ring (new fill scale)
  p <- p + ggnewscale::new_scale_fill() +
    geom_rect(
      data = ann,
      aes(ymin = y - 0.5, ymax = y + 0.5,
          xmin = r_host_min, xmax = r_host_max, fill = host),
      color = NA, inherit.aes = FALSE
    ) +
    scale_fill_manual(
      values = host_palette,
      name   = "Predicted host class",
      guide  = guide_legend(
        title.position = "top",
        nrow = host_legend_nrow, byrow = TRUE,
        override.aes = list(alpha = 1)
      )
    ) +
    theme(
      legend.position      = "bottom",
      legend.box           = "vertical",
      legend.direction     = "horizontal",
      legend.box.just      = "center",
      legend.justification = "center",
      legend.title         = element_text(size = legend_title_sz, face = "bold"),
      legend.text          = element_text(size = legend_text_sz),
      legend.key.size      = unit(legend_key_mm, "mm"),
      legend.spacing.x     = unit(2, "mm"),
      legend.spacing.y     = unit(2, "mm"),
      plot.margin          = margin(6, 6, 6, 6)
    )
  
  p
}

# ============================================================
# BUILD EVERYTHING (end-to-end, avoids stale objects)
# ============================================================
build_panel1_ABCD <- function() {
  
  # Output dirs
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
  out_panels <- file.path(out_root, "panels_vector")
  out_final  <- file.path(out_root, "final_ABCD")
  dir.create(out_panels, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_final,  recursive = TRUE, showWarnings = FALSE)
  
  out_stats  <- file.path(out_root, "stats_wilcox_transcytosed.tsv")
  
  # Load
  meta_all <- read_tsv(meta_tsv, show_col_types = FALSE)
  stopifnot("genome_id" %in% names(meta_all))
  
  include_ids <- unique(trimws(read_lines(include_tips_file)))
  include_ids <- include_ids[nzchar(include_ids)]
  
  # Meta subset for C/D + palettes
  meta_cd <- meta_all %>%
    filter(genome_id %in% include_ids) %>%
    mutate(
      ictv_order  = norm_unknown(ictv_order),
      host_class  = trimws(norm_unknown(host_class)),
      ictv_family = ifelse(is.na(ictv_family) | trimws(ictv_family) == "", "Unclassified", trimws(ictv_family))
    )
  
  # ---- Host palette (Unknown grey) + override Verrucomicrobiae
  host_levels <- sort(unique(meta_cd$host_class))
  host_levels <- c(setdiff(host_levels, "Unknown"), "Unknown")
  
  host_palette <- c(
    make_okabe_extended(setdiff(host_levels, "Unknown")),
    "Unknown" = "#BDBDBD"
  )
  
  # override any Verru* key to a distinct, non-grey color
  verru_key <- grep("^Verru", names(host_palette), value = TRUE)
  if (length(verru_key) == 1) {
    host_palette[verru_key] <- "#6A3D9A"   # purple (clearly not Unknown grey)
  }
  
  # ---- Tax palette (Unknown grey, keep "Unclassified" if present)
  tax_levels <- sort(unique(meta_cd$ictv_order))
  tax_levels <- c(setdiff(tax_levels, "Unknown"), "Unknown")
  tax_palette <- c(
    setNames(viridis::magma(length(setdiff(tax_levels, "Unknown"))), setdiff(tax_levels, "Unknown")),
    "Unknown" = "#BDBDBD"
  )
  
  # ============================================================
  # A/B data
  # ============================================================
  serum_cols     <- grep("_serum$", names(meta_all), value = TRUE)
  intestine_cols <- grep("_intestine$", names(meta_all), value = TRUE)
  
  df_long <- meta_all %>%
    select(genome_id, ictv_family, host_class, all_of(c(serum_cols, intestine_cols))) %>%
    pivot_longer(
      cols = all_of(c(serum_cols, intestine_cols)),
      names_to  = c("subject", "tissue"),
      names_pattern = "(\\d+)_(serum|intestine)",
      values_to = "abundance"
    ) %>%
    mutate(
      tissue      = factor(tissue, levels = c("intestine", "serum")),
      ictv_family = fct_explicit_na(ictv_family, na_level = "Unclassified"),
      host_class  = trimws(norm_unknown(host_class))
    )
  
  # Contig-level transcytosis flag (per subject)
  df_contig_status <- df_long %>%
    group_by(subject, genome_id, tissue) %>%
    summarise(total_abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = tissue, values_from = total_abundance, values_fill = 0) %>%
    mutate(
      transcytosed_flag = case_when(
        intestine > 0 & serum > 0  ~ TRUE,
        intestine > 0 & serum == 0 ~ FALSE,
        TRUE ~ NA
      )
    )
  
  df_intestine_flagged <- df_long %>%
    filter(tissue == "intestine") %>%
    left_join(df_contig_status %>% select(subject, genome_id, transcytosed_flag),
              by = c("subject", "genome_id")) %>%
    filter(!is.na(transcytosed_flag)) %>%
    mutate(
      transcytosed = factor(
        transcytosed_flag,
        levels = c(FALSE, TRUE),
        labels = c(LABEL_ONLY_GUT, LABEL_TRANS)
      )
    ) %>%
    filter(ictv_family != "Unclassified")
  
  # Keep families that have at least one transcytosed (your original rule)
  families_with_trans <- df_intestine_flagged %>%
    group_by(ictv_family) %>%
    summarise(any_trans = any(transcytosed == LABEL_TRANS), .groups = "drop") %>%
    filter(any_trans) %>% pull(ictv_family)
  
  # Keep host classes that have at least one transcytosed OR are Unknown (explicitly keep Unknown)
  classes_with_trans <- df_intestine_flagged %>%
    group_by(host_class) %>%
    summarise(any_trans = any(transcytosed == LABEL_TRANS), .groups = "drop") %>%
    filter(any_trans | host_class == "Unknown") %>% pull(host_class)
  
  df_family <- df_intestine_flagged %>% filter(ictv_family %in% families_with_trans)
  df_host   <- df_intestine_flagged %>% filter(host_class  %in% classes_with_trans)
  
  # add "has_both" for safe Wilcoxon labels
  df_family <- add_has_both(df_family, "ictv_family")
  df_host   <- add_has_both(df_host,   "host_class")
  
  # Order x by median abundance
  order_by_median <- function(df, xvar) {
    med <- df %>% group_by(.data[[xvar]]) %>%
      summarise(m = median(abundance, na.rm = TRUE), .groups = "drop")
    lvl <- med %>% arrange(desc(m)) %>% pull(.data[[xvar]])
    df %>% mutate("{xvar}" := factor(.data[[xvar]], levels = lvl))
  }
  df_family <- order_by_median(df_family, "ictv_family")
  df_host   <- order_by_median(df_host,   "host_class")
  
  # Wilcoxon stats (saved)
  get_wilcox_stats <- function(df, group_var) {
    group_sym <- rlang::sym(group_var)
    df %>%
      filter(!is.na(abundance)) %>%
      group_by(!!group_sym) %>%
      summarise(
        p_value = tryCatch(wilcox.test(abundance ~ transcytosed, data = dplyr::cur_data())$p.value,
                           error = function(e) NA_real_),
        n_trans = sum(transcytosed == LABEL_TRANS),
        n_not   = sum(transcytosed == LABEL_ONLY_GUT),
        med_trans = median(abundance[transcytosed == LABEL_TRANS], na.rm = TRUE),
        med_not   = median(abundance[transcytosed == LABEL_ONLY_GUT], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(FDR = p.adjust(p_value, method = "fdr"),
             category = as.character(!!group_sym))
  }
  
  stats_family <- get_wilcox_stats(df_family, "ictv_family") %>% mutate(level = "Phage_Family")
  stats_host   <- get_wilcox_stats(df_host,   "host_class")  %>% mutate(level = "Host_Class")
  write_tsv(bind_rows(stats_family, stats_host), out_stats)
  
  # ============================================================
  # Panel A / B plots (NO TITLES)
  # ============================================================
  pA <- make_violin_box(df_family, "ictv_family", "Phage family", show_legend = TRUE)
  pB <- make_violin_box(df_host,   "host_class",  "Predicted Host class",  show_legend = FALSE)
  
  # Guard against stale/missing families
  stopifnot(all(c("Herelleviridae","Straboviridae") %in% as.character(pA$data$ictv_family)))
  
  save_vec(pA, out_panels, "Panel_A_phage_family", 12, 5)
  save_vec(pB, out_panels, "Panel_B_hostclass",    12, 5)
  
  # ============================================================
  # Panel C (tree)
  # ============================================================
  pC <- circular_tree_gapless(
    nwk = nwk,
    meta_df = meta_cd,
    include_ids = include_ids,
    bar_height = 0.5,
    bar_gap    = 0.1,
    tax_palette  = tax_palette,
    host_palette = host_palette
  )
  save_vec(pC, out_panels, "Panel_C_tree", 10, 10)
  
  # ============================================================
  # Panel D (barplot) — NO LEGEND anywhere
  # ============================================================
  plot_dfD <- meta_cd %>%
    mutate(
      ictv_family = ifelse(is.na(ictv_family) | trimws(ictv_family) == "", "Unclassified", trimws(ictv_family)),
      host_class  = trimws(norm_unknown(host_class))
    ) %>%
    group_by(ictv_family, host_class) %>%
    summarise(n_vOTUs = n(), .groups = "drop") %>%
    group_by(ictv_family) %>%
    mutate(total_family = sum(n_vOTUs)) %>%
    ungroup() %>%
    mutate(ictv_family = fct_reorder(ictv_family, total_family, .desc = TRUE))
  
  label_dfD <- plot_dfD %>%
    group_by(ictv_family) %>%
    summarise(total_family = sum(n_vOTUs), .groups = "drop") %>%
    mutate(ictv_family = factor(ictv_family, levels = levels(plot_dfD$ictv_family)))
  
  bar_base <- ggplot(plot_dfD, aes(x = ictv_family, y = n_vOTUs, fill = host_class)) +
    geom_bar(stat = "identity", width = 0.8, color = "gray10") +
    scale_fill_manual(values = host_palette, guide = "none") +
    scale_y_continuous(
      limits = c(0, 1300),
      expand = expansion(mult = c(0, 0.05)),
      breaks = seq(0, 1300, 250),
      labels = scales::comma
    ) +
    geom_text(
      data = label_dfD,
      aes(x = ictv_family, y = total_family, label = total_family),
      vjust = -0.4, size = 3.2, fontface = "bold",
      inherit.aes = FALSE
    ) +
    labs(x = "Phage family", y = "Number of vOTUs", title = NULL) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      axis.ticks.y = element_blank(),
      legend.position = "none",
      panel.grid.major.y = element_line(color = "gray90", size = 0.3),
      panel.grid.minor.y = element_blank()
    )
  
  pD_top <- bar_base +
    coord_cartesian(ylim = c(1000, 1300)) +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.line.x  = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      legend.position = "none",
      plot.margin = margin(b = 0, t = 2, l = 5, r = 5)
    )
  
  pD_bottom <- bar_base +
    coord_cartesian(ylim = c(0, 30)) +
    theme(
      legend.position = "none",
      plot.margin = margin(t = 0, b = 5, l = 5, r = 5)
    )
  
  break_mark <- ggdraw() + theme(plot.margin = margin(0, 0, 0, 0))
  
  pD <- plot_grid(
    pD_top,
    break_mark,
    pD_bottom,
    ncol = 1,
    rel_heights = c(0.45, 0.04, 1.0),
    align = "v"
  )
  save_vec(pD, out_panels, "Panel_D_barplot", 10, 6)
  
  # ============================================================
  # FINAL assembly (C/D shared legend ONLY ONCE)
  # ============================================================
  
  # Top (A+B) with A legend
  legend_AB <- get_legend(pA)
  pA_noleg  <- pA + theme(legend.position = "none")
  
  pAB <- plot_grid(pA_noleg, pB, ncol = 1, align = "v", axis = "lr",
                   rel_heights = c(1, 0.8))
  y_label <- textGrob("Intestinal abundance (log10)", rot = 90, gp = gpar(fontsize = 12))
  pAB_with_legend <- plot_grid(y_label, pAB, legend_AB, ncol = 3, rel_widths = c(0.05, 1, 0.15))
  
  # Bottom (C|D) with shared legend extracted from C
  pC_leg    <- pC + theme(legend.position = "bottom")
  legend_CD <- get_legend(pC_leg)
  
  pC_noleg  <- pC_leg + theme(legend.position = "none")
  pD_noleg  <- pD + theme(legend.position = "none")
  
  bottom_row <- plot_grid(
    pC_noleg, pD_noleg,
    ncol = 2, rel_widths = c(1.1, 0.9), align = "h"
  )
  
  bottom_with_legend <- plot_grid(
    bottom_row, legend_CD,
    ncol = 1,
    rel_heights = c(1, bottom_legend_height)
  )
  
  combined_core <- plot_grid(
    pAB_with_legend,
    bottom_with_legend,
    ncol = 1,
    rel_heights = c(1.25, 1.05)
  )
  
  final_ABCD <- ggdraw() +
    draw_plot(combined_core, 0, 0, 1, 1) +
    draw_label("A", x = 0.02, y = 0.98, hjust = 0, vjust = 1, fontface = "bold", size = 20) +
    draw_label("B", x = 0.02, y = 0.62, hjust = 0, vjust = 1, fontface = "bold", size = 20) +
    draw_label("C", x = 0.02, y = 0.44, hjust = 0, vjust = 1, fontface = "bold", size = 20) +
    draw_label("D", x = 0.52, y = 0.44, hjust = 0, vjust = 1, fontface = "bold", size = 20)
  
  ggsave(file.path(out_final, "ABCD_sharedLegend_CDonly.pdf"),
         plot = final_ABCD, width = 14, height = 18, device = "pdf")
  ggsave(file.path(out_final, "ABCD_sharedLegend_CDonly.svg"),
         plot = final_ABCD, width = 14, height = 18, device = svglite::svglite)
  ggsave(file.path(out_final, "ABCD_sharedLegend_CDonly.png"),
         plot = final_ABCD, width = 14, height = 18, dpi = 300)
  
  message("DONE.")
  message("Vector panels: ", out_panels)
  message("Final figure:  ", out_final)
  message("Stats file:    ", out_stats)
  message("Verru color key matched: ", ifelse(length(verru_key)==1, verru_key, "NONE"))
  message("If host legend still clips: increase bottom_legend_height or host_legend_nrow.")
}

# -----------------------------
# RUN
# -----------------------------
build_panel1_ABCD()

