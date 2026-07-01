###############################################################
# Panel 1 ABC (Publication-ready) — TREE REMOVED VERSION
#
# FIX (this version):
#  - Flandersviridae / Casjensviridae: when "Gut and serum" has only 1 point,
#    box/jitter can appear centered instead of dodged.
#  - Solution: make dodging deterministic:
#      * enforce transcytosed factor order
#      * set explicit group = interaction(x, transcytosed)
#      * use position_dodge2(preserve="single")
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
  library(scales)
  library(viridis)
  library(svglite)
})

# -----------------------------
# INPUTS (EDIT THESE PATHS)
# -----------------------------
meta_tsv          <- "/Users/szymczaka/translokacja/vOTU/tidy_all_sequences_with_translocated.tsv"
include_tips_file <- "/Users/szymczaka/translokacja/vOTU/phylo_fasttree_mafft/translocated_vOTUs_genomes.txt"

# Output root folder for isolated font-revision renders
out_root <- "/Users/szymczaka/translokacja/vOTU/2026_manuskrypt/ISME_Paczuszka/figure_font_revision_scripts/rendered_font_revision/figure4"

# -----------------------------
# LEGEND / LAYOUT CONTROLS
# -----------------------------
host_legend_nrow <- 3
legend_key_mm    <- 5.2
legend_title_sz  <- 14
legend_text_sz   <- 12

bottom_legend_height <- 0.22

# Labels
LABEL_ONLY_GUT <- "Only gut presence"
LABEL_TRANS    <- "Gut and serum"

# Display relabeling
PANEL_A_FAMILY_LABELS <- c("Inoviridae" = "Tubulavirales")
PANEL_C_FAMILY_LABELS <- c("Inoviridae" = "Filamentous phages")

# New Panel C special styling
TARGET_FAMILY_C    <- "Inoviridae"
LIGHTEN_FACTOR_C   <- 0.28
HATCH_N_STRIPES_C  <- 7
HATCH_RISE_FRAC_C  <- 0.55
HATCH_LINEWIDTH_C  <- 0.45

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

okabe_ito <- c(
  "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7"
)

make_okabe_extended <- function(levels_chr) {
  cols <- grDevices::colorRampPalette(okabe_ito, space = "Lab", interpolate = "spline")(length(levels_chr))
  setNames(cols, levels_chr)
}

lighten_color <- function(col, factor = 0.25) {
  rgb_mat <- grDevices::col2rgb(col) / 255
  rgb_new <- rgb_mat + (1 - rgb_mat) * factor
  grDevices::rgb(rgb_new[1], rgb_new[2], rgb_new[3])
}

save_vec <- function(plot, outdir, stem, w, h) {
  ggsave(
    file.path(outdir, paste0(stem, ".pdf")),
    plot = plot, width = w, height = h, device = "pdf"
  )
  ggsave(
    file.path(outdir, paste0(stem, ".svg")),
    plot = plot, width = w, height = h, device = svglite::svglite
  )
}

add_has_both <- function(df, xvar) {
  df %>%
    group_by(.data[[xvar]]) %>%
    mutate(has_both = n_distinct(transcytosed) == 2) %>%
    ungroup()
}

df_for_violin <- function(df, xvar) {
  df %>%
    group_by(.data[[xvar]], transcytosed) %>%
    filter(n() >= 2) %>%
    ungroup()
}

# ============================================================
# FIXED make_violin_box (singleton groups still dodge correctly)
# ============================================================
make_violin_box <- function(df, xvar, xlabel, show_legend = FALSE, x_labels = NULL) {
  
  # enforce deterministic side assignment
  df <- df %>%
    mutate(transcytosed = factor(transcytosed, levels = c(LABEL_ONLY_GUT, LABEL_TRANS)))
  
  df_vio <- df_for_violin(df, xvar)
  
  # preserve="single" prevents centering when only one subgroup exists
  dodge_w <- 0.80
  pos_d   <- position_dodge2(width = dodge_w, preserve = "single", padding = 0.1)
  pos_jd  <- position_jitterdodge(jitter.width = 0.15, dodge.width = dodge_w)
  
  p <- ggplot(
    df,
    aes(
      x     = .data[[xvar]],
      y     = abundance,
      fill  = transcytosed,
      group = interaction(.data[[xvar]], transcytosed)  # <-- CRITICAL: stable dodge mapping
    )
  ) +
    geom_violin(
      data = df_vio,
      position = pos_d,
      trim = FALSE, alpha = 0.6, width = 0.9, color = NA
    ) +
    geom_boxplot(
      position = pos_d,
      width = 0.25, outlier.shape = NA, alpha = 0.9, color = "black"
    ) +
    geom_jitter(
      aes(color = transcytosed),
      position = pos_jd,
      size = 1.0, alpha = 0.5
    ) +
    scale_y_log10(labels = scales::comma) +
    labs(x = xlabel, y = NULL, title = NULL) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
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
  
  if (!is.null(x_labels)) {
    p <- p + scale_x_discrete(labels = x_labels)
  }
  
  p
}

# Backslash-style hatch segments for one selected bar only
make_stripe_df <- function(x_center, y_max, bar_width = 0.8, n_stripes = 7, rise_frac = 0.55) {
  if (length(y_max) != 1 || is.na(y_max) || y_max <= 0) {
    return(tibble(x = numeric(), xend = numeric(), y = numeric(), yend = numeric()))
  }
  
  x_left <- x_center - bar_width / 2
  rise   <- y_max * rise_frac
  step   <- y_max / n_stripes
  starts <- seq(-rise, y_max, by = step)
  
  purrr::map_dfr(starts, function(s) {
    t1 <- max(0, 1 - (y_max - s) / rise)
    t2 <- min(1, 1 + s / rise)
    
    if (t2 <= t1) {
      return(tibble())
    }
    
    tibble(
      x    = x_left + bar_width * t1,
      xend = x_left + bar_width * t2,
      y    = s + rise * (1 - t1),
      yend = s + rise * (1 - t2)
    )
  })
}

# -----------------------------
# BUILD EVERYTHING
# -----------------------------
build_panel1_ABC <- function() {
  
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
  out_panels <- file.path(out_root, "panels_vector")
  out_final  <- file.path(out_root, "final_ABC")
  dir.create(out_panels, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_final,  recursive = TRUE, showWarnings = FALSE)
  
  out_stats <- file.path(out_root, "stats_wilcox_transcytosed.tsv")
  
  # -----------------------------
  # Load
  # -----------------------------
  meta_all <- read_tsv(meta_tsv, show_col_types = FALSE)
  stopifnot("genome_id" %in% names(meta_all))
  
  include_ids <- unique(trimws(read_lines(include_tips_file)))
  include_ids <- include_ids[nzchar(include_ids)]
  
  # subset used for new Panel C
  meta_c <- meta_all %>%
    filter(genome_id %in% include_ids) %>%
    mutate(
      host_class  = trimws(norm_unknown(host_class)),
      ictv_family = ifelse(
        is.na(ictv_family) | trimws(ictv_family) == "",
        "Unclassified",
        trimws(ictv_family)
      )
    )
  
  # host palette
  host_levels <- sort(unique(meta_c$host_class))
  host_levels <- c(setdiff(host_levels, "Unknown"), "Unknown")
  
  host_palette <- c(
    make_okabe_extended(setdiff(host_levels, "Unknown")),
    "Unknown" = "#BDBDBD"
  )
  
  verru_key <- grep("^Verru", names(host_palette), value = TRUE)
  if (length(verru_key) == 1) {
    host_palette[verru_key] <- "#6A3D9A"
  }
  
  # -----------------------------
  # Prepare A/B data
  # -----------------------------
  serum_cols     <- grep("_serum$", names(meta_all), value = TRUE)
  intestine_cols <- grep("_intestine$", names(meta_all), value = TRUE)
  
  df_long <- meta_all %>%
    select(genome_id, ictv_family, host_class, all_of(c(serum_cols, intestine_cols))) %>%
    pivot_longer(
      cols = all_of(c(serum_cols, intestine_cols)),
      names_to = c("subject", "tissue"),
      names_pattern = "(\\d+)_(serum|intestine)",
      values_to = "abundance"
    ) %>%
    mutate(
      tissue      = factor(tissue, levels = c("intestine", "serum")),
      ictv_family = fct_explicit_na(ictv_family, na_level = "Unclassified"),
      host_class  = trimws(norm_unknown(host_class))
    )
  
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
    left_join(
      df_contig_status %>% select(subject, genome_id, transcytosed_flag),
      by = c("subject", "genome_id")
    ) %>%
    filter(!is.na(transcytosed_flag)) %>%
    mutate(
      transcytosed = factor(
        transcytosed_flag,
        levels = c(FALSE, TRUE),
        labels = c(LABEL_ONLY_GUT, LABEL_TRANS)
      )
    ) %>%
    filter(ictv_family != "Unclassified")
  
  families_with_trans <- df_intestine_flagged %>%
    group_by(ictv_family) %>%
    summarise(any_trans = any(transcytosed == LABEL_TRANS), .groups = "drop") %>%
    filter(any_trans) %>%
    pull(ictv_family)
  
  classes_with_trans <- df_intestine_flagged %>%
    group_by(host_class) %>%
    summarise(any_trans = any(transcytosed == LABEL_TRANS), .groups = "drop") %>%
    filter(any_trans | host_class == "Unknown") %>%
    pull(host_class)
  
  df_family <- df_intestine_flagged %>% filter(ictv_family %in% families_with_trans)
  df_host   <- df_intestine_flagged %>% filter(host_class %in% classes_with_trans)
  
  df_family <- add_has_both(df_family, "ictv_family")
  df_host   <- add_has_both(df_host,   "host_class")
  
  order_by_median <- function(df, xvar) {
    med <- df %>%
      group_by(.data[[xvar]]) %>%
      summarise(m = median(abundance, na.rm = TRUE), .groups = "drop")
    lvl <- med %>% arrange(desc(m)) %>% pull(.data[[xvar]])
    df %>% mutate("{xvar}" := factor(.data[[xvar]], levels = lvl))
  }
  
  df_family <- order_by_median(df_family, "ictv_family")
  df_host   <- order_by_median(df_host,   "host_class")
  
  get_wilcox_stats <- function(df, group_var) {
    group_sym <- rlang::sym(group_var)
    
    df %>%
      filter(!is.na(abundance)) %>%
      group_by(!!group_sym) %>%
      summarise(
        p_value = tryCatch(
          wilcox.test(abundance ~ transcytosed, data = dplyr::cur_data())$p.value,
          error = function(e) NA_real_
        ),
        n_trans = sum(transcytosed == LABEL_TRANS),
        n_not   = sum(transcytosed == LABEL_ONLY_GUT),
        med_trans = median(abundance[transcytosed == LABEL_TRANS], na.rm = TRUE),
        med_not   = median(abundance[transcytosed == LABEL_ONLY_GUT], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        FDR = p.adjust(p_value, method = "fdr"),
        category = as.character(!!group_sym)
      )
  }
  
  stats_family <- get_wilcox_stats(df_family, "ictv_family") %>% mutate(level = "Phage_Family")
  stats_host   <- get_wilcox_stats(df_host,   "host_class")  %>% mutate(level = "Host_Class")
  write_tsv(bind_rows(stats_family, stats_host), out_stats)
  
  # -----------------------------
  # Panel A / B
  # -----------------------------
  pA <- make_violin_box(
    df_family,
    "ictv_family",
    "Phage family",
    show_legend = TRUE,
    x_labels = PANEL_A_FAMILY_LABELS
  )
  
  pB <- make_violin_box(
    df_host,
    "host_class",
    "Predicted Host class",
    show_legend = FALSE
  )
  
  stopifnot(all(c("Herelleviridae", "Straboviridae") %in% as.character(pA$data$ictv_family)))
  
  save_vec(pA, out_panels, "Panel_A_phage_family", 12, 5)
  save_vec(pB, out_panels, "Panel_B_hostclass",    12, 5)
  
  # -----------------------------
  # New Panel C (old D)
  # -----------------------------
  plot_dfC <- meta_c %>%
    mutate(
      ictv_family = ifelse(
        is.na(ictv_family) | trimws(ictv_family) == "",
        "Unclassified",
        trimws(ictv_family)
      ),
      host_class = trimws(norm_unknown(host_class))
    ) %>%
    group_by(ictv_family, host_class) %>%
    summarise(n_vOTUs = n(), .groups = "drop") %>%
    group_by(ictv_family) %>%
    mutate(total_family = sum(n_vOTUs)) %>%
    ungroup() %>%
    mutate(
      ictv_family = fct_reorder(ictv_family, total_family, .desc = TRUE),
      fill_key = if_else(
        as.character(ictv_family) == TARGET_FAMILY_C,
        paste0(host_class, "__light"),
        host_class
      )
    )
  
  label_dfC <- plot_dfC %>%
    group_by(ictv_family) %>%
    summarise(total_family = sum(n_vOTUs), .groups = "drop") %>%
    mutate(ictv_family = factor(ictv_family, levels = levels(plot_dfC$ictv_family)))
  
  host_palette_light <- setNames(
    vapply(host_palette, lighten_color, character(1), factor = LIGHTEN_FACTOR_C),
    paste0(names(host_palette), "__light")
  )
  
  panelC_fill_palette <- c(host_palette, host_palette_light)
  
  target_x <- match(TARGET_FAMILY_C, levels(plot_dfC$ictv_family))
  
  target_total <- label_dfC %>%
    filter(as.character(ictv_family) == TARGET_FAMILY_C) %>%
    pull(total_family)
  
  stripe_dfC <- if (length(target_total) == 1 && !is.na(target_x)) {
    make_stripe_df(
      x_center   = target_x,
      y_max      = target_total,
      bar_width  = 0.8,
      n_stripes  = HATCH_N_STRIPES_C,
      rise_frac  = HATCH_RISE_FRAC_C
    )
  } else {
    tibble(x = numeric(), xend = numeric(), y = numeric(), yend = numeric())
  }
  
  bar_base <- ggplot(plot_dfC, aes(x = ictv_family, y = n_vOTUs, fill = fill_key)) +
    geom_bar(stat = "identity", width = 0.8, color = "gray10") +
    geom_segment(
      data = stripe_dfC,
      aes(x = x, xend = xend, y = y, yend = yend),
      inherit.aes = FALSE,
      color = "black",
      linewidth = HATCH_LINEWIDTH_C,
      lineend = "butt"
    ) +
    scale_fill_manual(values = panelC_fill_palette, guide = "none") +
    scale_x_discrete(labels = PANEL_C_FAMILY_LABELS) +
    scale_y_continuous(
      limits = c(0, 1300),
      expand = expansion(mult = c(0, 0.05)),
      breaks = seq(0, 1300, 250),
      labels = scales::comma
    ) +
    geom_text(
      data = label_dfC,
      aes(x = ictv_family, y = total_family, label = total_family),
      vjust = -0.4, size = 4.0, fontface = "bold",
      inherit.aes = FALSE
    ) +
    labs(x = "Phage family", y = "Number of vOTUs", title = NULL) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11),
      axis.text.y = element_text(size = 11),
      axis.ticks.y = element_blank(),
      legend.position = "none",
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor.y = element_blank()
    )
  
  pC_top <- bar_base +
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
  
  pC_bottom <- bar_base +
    coord_cartesian(ylim = c(0, 30)) +
    theme(
      legend.position = "none",
      plot.margin = margin(t = 0, b = 5, l = 5, r = 5)
    )
  
  break_mark <- ggdraw() + theme(plot.margin = margin(0, 0, 0, 0))
  
  pC <- plot_grid(
    pC_top,
    break_mark,
    pC_bottom,
    ncol = 1,
    rel_heights = c(0.45, 0.04, 1.0),
    align = "v"
  )
  
  save_vec(pC, out_panels, "Panel_C_barplot", 10, 6)
  
  # -----------------------------
  # Legend for new Panel C
  # -----------------------------
  legend_levels_C <- unique(as.character(plot_dfC$host_class))
  legend_levels_C <- c(setdiff(sort(legend_levels_C), "Unknown"), intersect("Unknown", legend_levels_C))
  
  legend_df_C <- tibble(
    host_class = factor(legend_levels_C, levels = legend_levels_C),
    n = 1
  )
  
  legend_plot_C <- ggplot(legend_df_C, aes(x = host_class, y = n, fill = host_class)) +
    geom_col() +
    scale_fill_manual(
      values = host_palette[legend_levels_C],
      name = "Predicted host class",
      guide = guide_legend(
        title.position = "top",
        nrow = host_legend_nrow,
        byrow = TRUE,
        override.aes = list(alpha = 1)
      )
    ) +
    theme_void() +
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
      plot.margin          = margin(4, 4, 4, 4)
    )
  
  legend_C <- get_legend(legend_plot_C)
  
  # -----------------------------
  # FINAL assembly
  # -----------------------------
  legend_AB <- get_legend(pA)
  pA_noleg  <- pA + theme(legend.position = "none")
  
  pAB <- plot_grid(
    pA_noleg, pB,
    ncol = 1, align = "v", axis = "lr",
    rel_heights = c(1, 0.8)
  )
  
  y_label <- textGrob(
    "Intestinal abundance (log10)",
    rot = 90,
    gp = gpar(fontsize = 14)
  )
  
  pAB_with_legend <- plot_grid(
    y_label, pAB, legend_AB,
    ncol = 3,
    rel_widths = c(0.05, 1, 0.15)
  )
  
  pC_with_legend <- plot_grid(
    pC, legend_C,
    ncol = 1,
    rel_heights = c(1, bottom_legend_height)
  )
  
  combined_core <- plot_grid(
    pAB_with_legend,
    pC_with_legend,
    ncol = 1,
    rel_heights = c(1.25, 0.95)
  )
  
  final_ABC <- ggdraw() +
    draw_plot(combined_core, 0, 0, 1, 1) +
    draw_label("A", x = 0.02, y = 0.98, hjust = 0, vjust = 1, fontface = "bold", size = 22) +
    draw_label("B", x = 0.02, y = 0.62, hjust = 0, vjust = 1, fontface = "bold", size = 22) +
    draw_label("C", x = 0.02, y = 0.48, hjust = 0, vjust = 1, fontface = "bold", size = 22)
  
  ggsave(
    file.path(out_final, "Figure_4_panel1_font_enlarged.pdf"),
    plot = final_ABC, width = 14, height = 15, device = "pdf", bg = "white"
  )
  ggsave(
    file.path(out_final, "Figure_4_panel1_font_enlarged.svg"),
    plot = final_ABC, width = 14, height = 15, device = svglite::svglite, bg = "white"
  )
  ggsave(
    file.path(out_final, "Figure_4_panel1_font_enlarged.png"),
    plot = final_ABC, width = 14, height = 15, dpi = 300, bg = "white"
  )
  
  message("DONE.")
  message("Vector panels: ", out_panels)
  message("Final figure:  ", out_final)
  message("Stats file:    ", out_stats)
  message("Verru color key matched: ", ifelse(length(verru_key) == 1, verru_key, "NONE"))
  message("If host legend still clips: increase bottom_legend_height or host_legend_nrow.")
}

# -----------------------------
# RUN
# -----------------------------
build_panel1_ABC()
