# =============================================================================
# Supplementary analysis script
#
# Growth, cell size, carbohydrate content and productivity of cultures grown
# in Control medium vs 1% AP medium, for the "Main" and "Validation"
# experiments.
#
# Input  : dataset_CHOAP_VLquat.csv (decimal mark = ",")
# Output : figures (.png) and the productivity/inhibition table (.tex) in
#            figs/         (Main experiment)
#            figs_supmat/  (Validation experiment)
#
# Requirements: R >= 4.1 (native pipe), dplyr >= 1.1.0,
#               tidyverse, ggh4x, vroom, gt
# Usage       : run from the folder containing the dataset,
#               e.g. Rscript analysis_CHOAP.R
# =============================================================================


# ============================== Packages =====================================

library(tidyverse)  # dplyr, tidyr, ggplot2, stringr...
library(ggh4x)      # facet_grid2 / facetted_pos_scales
library(vroom)      # fast csv reading
library(gt)         # formatted tables


# ============================== Configuration ================================

DATA_FILE <- "dataset_CHOAP_VLquat.csv"

# Experiment-specific parameters (all times in hours of culture)
#   t_N_depletion : onset of nitrogen depletion (start of productivity window)
#   t_end_prod    : end of the productivity window
#   t_CO2_switch  : time at which CO2 level was switched (NA = no switch)
#   t_plateau     : cell number is on a plateau after this time
#   t_composition : sampling times shown in the biomass composition graph
#   out_dir       : folder where figures and table are saved
EXPERIMENTS <- list(
  Main = list(
    t_N_depletion = 240, t_end_prod = 292, t_CO2_switch = 172,
    t_plateau = 300, t_composition = c(72, 240, 336, 384),
    out_dir = "figs"
  ),
  Validation = list(
    t_N_depletion = 147, t_end_prod = 243, t_CO2_switch = NA,
    t_plateau = 300, t_composition = c(75, 147, 243, 315),
    out_dir = "figs_supmat"
  )
)

# Figure dimensions (inches); width = A4 page width with ~2.5 cm margins
FIG_WIDTH  <- 6.3
FIG_HEIGHT <- 4
FIG_DPI    <- 300

# Medium colours (order = factor levels: Control, 1% AP)
MEDIA_COLORS <- c("#D55E00", "#0072B2")


# ============================== Graph settings ===============================

font_size <- 9

theme_VL <- theme_classic() +
  theme(
    text             = element_text(size = font_size),
    axis.title       = element_text(size = font_size + 3, face = "bold"),
    axis.text        = element_text(size = font_size + 2, color = "black"),
    legend.title     = element_text(size = font_size + 3, face = "bold"),
    legend.text      = element_text(size = font_size + 2),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text       = element_text(size = font_size, face = "bold")
  )

# Default thickness for lines and points
update_geom_defaults("line",  list(linewidth = 1))
update_geom_defaults("point", list(size = 2))


# ============================== Helper functions =============================

# Add dashed vertical lines marking N depletion (blue) and CO2 switch (red).
add_event_lines <- function(plot, params) {
  plot <- plot +
    geom_vline(xintercept = params$t_N_depletion, color = "blue",
               linetype = "dashed", linewidth = 1)
  if (!is.na(params$t_CO2_switch)) {
    plot <- plot +
      geom_vline(xintercept = params$t_CO2_switch, color = "red",
                 linetype = "dashed", linewidth = 1)
  }
  plot
}

# Mean and standard deviation of one variable per time point, strain and medium.
summarise_mean_sd <- function(data, var) {
  data |>
    filter(!is.na({{ var }})) |>
    group_by(dt, strain, Media) |>
    summarise(mean = mean({{ var }}, na.rm = TRUE),
              sd   = sd({{ var }},   na.rm = TRUE),
              .groups = "drop")
}

# Time course (mean +/- sd) of one variable, one panel per strain,
# with the event lines of the current experiment.
plot_time_course <- function(data, y_label, params) {
  p <- ggplot(data, aes(x = dt, y = mean, color = Media)) +
    geom_line() +
    geom_point() +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 6) +
    scale_color_manual(values = MEDIA_COLORS) +
    facet_wrap(strain ~ .) +
    labs(x = "Culture time [h]", y = y_label, color = "Media") +
    theme_VL
  add_event_lines(p, params)
}

# "mean ± sd" string
fmt_mean_sd <- function(m, s, digits) {
  paste0(round(m, digits), " \u00b1 ", round(s, digits))
}

save_plot <- function(plot, filename, out_dir, width, height) {
  ggsave(file.path(out_dir, filename), plot = plot,
         width = width, height = height, dpi = FIG_DPI)
}


# ============================== Data preparation =============================

# - creates the `strain` column from CultureID
# - renames replicates D/E/F -> A/B/C so that Control and AP replicates share
#   the same CultureID (needed to pair them for the inhibition calculation)
# - recodes the medium and sets it as a factor (Control first)
# - keeps only the rows of the requested experiment
prepare_data <- function(rawdata, experiment) {
  rawdata |>
    filter(!is.na(CultureID)) |>
    mutate(
      strain = case_when(
        grepl("924",  CultureID) ~ "CV 924",
        grepl("2152", CultureID) ~ "PK 2152",
        grepl("251",  CultureID) ~ "PK 251"
      ),
      CultureID = CultureID |>
        str_replace("D$", "A") |>
        str_replace("E$", "B") |>
        str_replace("F$", "C"),
      Media = case_when(Media == "AP"   ~ "1% AP",
                        Media == "CTRL" ~ "Control",
                        TRUE            ~ Media),
      Media = factor(Media, levels = c("Control", "1% AP"))
    ) |>
    filter(Experiment == experiment)
}


# ============================== Analysis of one experiment ===================

analyse_experiment <- function(data, params) {
  
  # ---------- Growth curves (cell concentration, dry weight, nitrate) --------
  growth_labels <- c(
    "Cell\n concentration" = "Cell concentration\n[cells/mL]",
    "Dry weight"           = "Dry weight\n[g/L]",
    "Nitrate"              = "Nitrate\n[mg/L]"
  )
  
  growth_data <- data |>
    select(dt, strain, Media, nv_cellpermL, dw_avg_gL, Nitrate_mgL) |>
    pivot_longer(c(nv_cellpermL, dw_avg_gL, Nitrate_mgL),
                 names_to = "type", values_to = "val") |>
    mutate(
      type = recode(type,
                    nv_cellpermL = "Cell\n concentration",
                    dw_avg_gL    = "Dry weight",
                    Nitrate_mgL  = "Nitrate"),
      type = factor(type, levels = names(growth_labels))
    ) |>
    group_by(dt, strain, type, Media) |>
    summarise(mean = mean(val, na.rm = TRUE),
              sd   = sd(val,   na.rm = TRUE),
              .groups = "drop") |>
    filter(mean > -0.1)
  
  growth_plot <- ggplot(growth_data, aes(x = dt, y = mean, color = Media)) +
    geom_point() +
    geom_errorbar(aes(ymin = pmax(mean - sd, 1e-6),  # avoids values <= 0 on log scale
                      ymax = mean + sd)) +
    geom_line() +
    facet_grid2(type ~ strain,
                scales = "free_y", switch = "y",
                labeller = labeller(type = growth_labels)) +
    facetted_pos_scales(
      y = list(
        scale_y_log10(),  # cell concentration: log scale
        NULL,             # dry weight: default scale
        NULL              # nitrate: default scale
      )
    ) +
    scale_color_manual(values = MEDIA_COLORS) +
    labs(x = "Culture time [h]", y = NULL) +
    theme_VL
  growth_plot <- add_event_lines(growth_plot, params)
  
  # ---------- Single-variable time courses -----------------------------------
  QY_plot <- data |>
    summarise_mean_sd(QY) |>
    plot_time_course("QY [-]", params)
  
  DW_plot <- data |>
    summarise_mean_sd(dw_avg_gL) |>
    plot_time_course("Dry weight [g/L]", params)
  
  diameter_plot <- data |>
    summarise_mean_sd(dmoy_um) |>
    plot_time_course("Cell diameter [\u00b5m]", params)
  
  sugars_plot <- data |>
    summarise_mean_sd(HPLC_gL) |>
    plot_time_course("Total sugars [g/L]", params)
  
  # ---------- Biomass composition (% of dry weight) --------------------------
  # Glucose, galactose + rhamnose, protein, and the remainder ("Others")
  composition <- data |>
    filter(!is.na(HPLC_gL), dt %in% params$t_composition) |>
    mutate(GalRha    = Gal_gL + Rha_gL,
           Others_gL = dw_avg_gL - (HPLC_gL + Prot_gL)) |>
    select(Experiment, CultureID, Media, dt, HPLC_gL, strain,
           Glu_gL, GalRha, Prot_gL, Others_gL, dw_avg_gL) |>
    pivot_longer(c(Glu_gL, GalRha, Prot_gL, Others_gL),
                 names_to = "Type", values_to = "VAL") |>
    mutate(percent_gpergDW = 100 * VAL / dw_avg_gL,
           Type = str_remove(Type, "_.*$"),
           dt   = factor(dt))
  
  composition_summary <- composition |>
    group_by(dt, strain, Type, Media) |>
    summarise(mean = mean(percent_gpergDW, na.rm = TRUE),
              sd   = sd(percent_gpergDW,   na.rm = TRUE),
              .groups = "drop")
  
  # Mean dry weight, displayed above each group of columns
  dw_labels <- composition |>
    group_by(dt, strain, Media) |>
    summarise(dw_mean = mean(dw_avg_gL, na.rm = TRUE), .groups = "drop") |>
    left_join(
      composition_summary |>
        group_by(dt, strain, Media) |>
        summarise(y_top = 0.9 * max(mean + sd, na.rm = TRUE), .groups = "drop"),
      by = c("dt", "strain", "Media")
    )
  
  composition_plot <- ggplot(composition_summary,
                             aes(x = dt, y = mean, fill = Type)) +
    geom_col(position = position_dodge(width = 0.9)) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                  position = position_dodge(width = 0.9),
                  width = 0.25, linewidth = 0.5) +
    geom_text(data = dw_labels, inherit.aes = FALSE,
              aes(x = dt, y = y_top,
                  label = paste0(round(dw_mean, 2), "\n gDW/L")),
              vjust = -0.5, size = 3) +
    facet_grid(strain ~ Media) +
    scale_fill_brewer(palette = "Dark2") +
    scale_y_continuous(
      breaks = scales::breaks_extended(n = 5),
      expand = expansion(mult = c(0.05, 0.30))  # room for the dry weight labels
    ) +
    labs(y = "%DW", x = "Culture time [h]") +
    theme_VL
  
  # ---------- Statistics at the cell number plateau --------------------------
  # One value per culture (mean over the plateau), then a Welch t-test of
  # Control vs 1% AP within each strain; Holm correction across strains.
  plateau_data <- data |>
    filter(dt > params$t_plateau, !is.na(nv_cellpermL)) |>
    group_by(strain, Media, CultureID) |>
    summarise(nv   = mean(nv_cellpermL, na.rm = TRUE),
              dmoy = mean(dmoy_um,      na.rm = TRUE),
              .groups = "drop")
  
  # Cell number: test on log(nv). t.test returns the difference Control - AP on
  # the log scale, hence the inversion to get the AP/Control fold change.
  stats_cell_number <- plateau_data |>
    group_by(strain) |>
    summarise(
      mean_ctrl   = mean(nv[Media == "Control"]),
      mean_AP     = mean(nv[Media == "1% AP"]),
      fold_change = mean_AP / mean_ctrl,
      tt          = list(t.test(log(nv) ~ Media)),
      p           = tt[[1]]$p.value,
      ci_low      = 1 / exp(tt[[1]]$conf.int[2]),
      ci_high     = 1 / exp(tt[[1]]$conf.int[1]),
      .groups = "drop"
    ) |>
    select(-tt) |>
    mutate(p_adj = p.adjust(p, method = "holm"))
  
  # Cell diameter: t.test returns the difference Control - AP, which divided by
  # the Control mean is the relative shrinking.
  stats_cell_diameter <- plateau_data |>
    group_by(strain) |>
    summarise(
      mean_ctrl         = mean(dmoy[Media == "Control"]),
      mean_AP           = mean(dmoy[Media == "1% AP"]),
      relativeshrinking = 1 - mean_AP / mean_ctrl,
      tt                = list(t.test(dmoy ~ Media)),
      p                 = tt[[1]]$p.value,
      ci_low            = tt[[1]]$conf.int[1] / mean_ctrl,
      ci_high           = tt[[1]]$conf.int[2] / mean_ctrl,
      .groups = "drop"
    ) |>
    select(-tt) |>
    mutate(p_adj = p.adjust(p, method = "holm"))
  
  # ---------- Carbohydrate productivity and inhibition -----------------------
  # "begin" and "end" = sampling times closest to t_N_depletion and t_end_prod
  # (determined per medium).
  productivity <- data |>
    filter(!is.na(HPLC_gL)) |>
    group_by(Media) |>
    filter((dt - params$t_N_depletion)^2 == min((dt - params$t_N_depletion)^2) |
             (dt - params$t_end_prod)^2    == min((dt - params$t_end_prod)^2)) |>
    ungroup() |>
    mutate(stage = if_else(
      (dt - params$t_N_depletion)^2 < (dt - params$t_end_prod)^2,
      "begin", "end"), .before = dt) |>
    select(Experiment, CultureID, stage, Media, dt, dw_avg_gL,
           CHODUB_gL_Culture, HPLC_gL, strain) |>
    pivot_wider(names_from  = stage,
                values_from = c(dt, dw_avg_gL, CHODUB_gL_Culture, HPLC_gL)) |>
    mutate(
      delta_t     = (dt_end - dt_begin) / 24,  # days
      prod_dw     = (dw_avg_gL_end - dw_avg_gL_begin) / delta_t,
      prod_CHODUB = (CHODUB_gL_Culture_end - CHODUB_gL_Culture_begin) / delta_t,
      prod_HPLC   = (HPLC_gL_end - HPLC_gL_begin) / delta_t   # gCHO/L/d
    )
  
  # Inhibition of carbohydrate productivity by AP, paired by CultureID (%)
  inhibition <- productivity |>
    select(CultureID, Media, prod_HPLC) |>
    pivot_wider(names_from = Media, values_from = prod_HPLC) |>
    mutate(inhib = 100 * (`1% AP` / Control - 1)) |>
    select(CultureID, inhib)
  
  # Mean ± sd per strain and medium
  table_data <- productivity |>
    left_join(inhibition, by = "CultureID") |>
    group_by(strain, Media) |>
    summarise(
      dw_begin_mean  = mean(dw_avg_gL_begin, na.rm = TRUE),
      dw_begin_sd    = sd(dw_avg_gL_begin,   na.rm = TRUE),
      dw_end_mean    = mean(dw_avg_gL_end,   na.rm = TRUE),
      dw_end_sd      = sd(dw_avg_gL_end,     na.rm = TRUE),
      cho_begin_mean = mean(100 * HPLC_gL_begin / dw_avg_gL_begin, na.rm = TRUE),
      cho_begin_sd   = sd(100 * HPLC_gL_begin / dw_avg_gL_begin,   na.rm = TRUE),
      cho_end_mean   = mean(100 * HPLC_gL_end / dw_avg_gL_end,     na.rm = TRUE),
      cho_end_sd     = sd(100 * HPLC_gL_end / dw_avg_gL_end,       na.rm = TRUE),
      prod_mean      = mean(prod_HPLC, na.rm = TRUE),
      prod_sd        = sd(prod_HPLC,   na.rm = TRUE),
      inhib_mean     = mean(inhib, na.rm = TRUE),
      inhib_sd       = sd(inhib,   na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      dw_begin  = fmt_mean_sd(dw_begin_mean,  dw_begin_sd,  1),
      dw_end    = fmt_mean_sd(dw_end_mean,    dw_end_sd,    1),
      cho_begin = fmt_mean_sd(cho_begin_mean, cho_begin_sd, 0),
      cho_end   = fmt_mean_sd(cho_end_mean,   cho_end_sd,   0),
      prod      = fmt_mean_sd(prod_mean,      prod_sd,      2),
      inhib     = fmt_mean_sd(inhib_mean,     inhib_sd,     0)
    )
  
  # One row per strain x timepoint (Begin / End); one column per medium x variable
  cell_values <- table_data |>
    select(strain, Media, dw_begin, dw_end, cho_begin, cho_end) |>
    pivot_longer(-c(strain, Media),
                 names_to = c("var", "timepoint"), names_sep = "_") |>
    mutate(timepoint = str_to_title(timepoint)) |>
    pivot_wider(names_from = c(Media, var), values_from = value,
                names_glue = "{Media}_{var}")
  
  # Productivity (per medium) and inhibition: one value per strain
  strain_values <- table_data |>
    group_by(strain) |>
    summarise(`prod_Control` = prod[Media == "Control"],
              `prod_1% AP`   = prod[Media == "1% AP"],
              inhib_label    = first(inhib),
              .groups = "drop")
  
  table_long <- cell_values |>
    left_join(strain_values, by = "strain") |>
    # productivity and inhibition are shown on the "End" row only
    mutate(across(c(`prod_Control`, `prod_1% AP`, inhib_label),
                  ~ if_else(timepoint == "Begin", NA_character_, .x))) |>
    arrange(strain, timepoint)  # Begin before End
  
  output_table <- table_long |>
    select(strain, timepoint,
           `1% AP_dw`, `1% AP_cho`,
           `Control_dw`, `Control_cho`,
           `prod_1% AP`, `prod_Control`,
           inhib_label) |>
    gt(rowname_col = "timepoint", groupname_col = "strain") |>
    cols_label(
      `1% AP_dw`     = "DW [g/L]",
      `Control_dw`   = "DW [g/L]",
      `1% AP_cho`    = "CHO [%]",
      `Control_cho`  = "CHO [%]",
      `prod_1% AP`   = "AP",
      `prod_Control` = "CTRL",
      inhib_label    = "Inhib. [%]"
    ) |>
    # Level 1 spanners
    tab_spanner(id = "ap_span",    label = "AP",
                columns = c(`1% AP_dw`, `1% AP_cho`)) |>
    tab_spanner(id = "ctrl_span",  label = "CTRL",
                columns = c(`Control_dw`, `Control_cho`)) |>
    tab_spanner(id = "prod_span",  label = "Productivity [gCHO/L/d]",
                columns = c(`prod_1% AP`, `prod_Control`)) |>
    tab_spanner(id = "inhib_span", label = "Inhibition",
                columns = inhib_label) |>
    # Level 2 spanner above AP and CTRL
    tab_spanner(id = "bio_span",   label = "Biomass [g/L]",
                spanners = c("ap_span", "ctrl_span")) |>
    # Strain group headers
    tab_style(
      style = list(cell_fill(color = "#2C3E50"),
                   cell_text(color = "white", weight = "bold", size = px(14))),
      locations = cells_row_groups()
    ) |>
    # "Begin" rows in light grey
    tab_style(
      style = cell_fill(color = "#F8F9FA"),
      locations = cells_body(rows = timepoint == "Begin")
    ) |>
    # Missing values on "Begin" rows in grey italics
    tab_style(
      style = cell_text(color = "grey80", style = "italic"),
      locations = cells_body(rows = timepoint == "Begin",
                             columns = c(`prod_1% AP`, `prod_Control`, inhib_label))
    ) |>
    # "End" values in bold
    tab_style(
      style = cell_text(weight = "bold"),
      locations = cells_body(rows = timepoint == "End")
    ) |>
    # Inhibition in red
    tab_style(
      style = cell_text(color = "#C0392B", weight = "bold"),
      locations = cells_body(rows = timepoint == "End", columns = inhib_label)
    ) |>
    tab_style(style = cell_text(weight = "bold"),
              locations = cells_column_spanners()) |>
    tab_style(style = cell_text(weight = "bold"),
              locations = cells_column_labels()) |>
    # Separator line between "Begin" and "End"
    tab_style(
      style = cell_borders(sides = "top", color = "#BDC3C7", weight = px(1)),
      locations = cells_body(rows = timepoint == "End")
    ) |>
    cols_align(align = "left", columns = everything()) |>
    tab_options(
      table.font.size                   = px(13),
      table.font.names                  = "Arial",
      column_labels.font.weight         = "bold",
      column_labels.border.top.width    = px(2),
      column_labels.border.top.color    = "black",
      column_labels.border.bottom.width = px(2),
      column_labels.border.bottom.color = "black",
      table_body.border.bottom.width    = px(2),
      table_body.border.bottom.color    = "black",
      row_group.border.top.width        = px(2),
      row_group.border.bottom.width     = px(1),
      data_row.padding                  = px(6),
      table.background.color            = "white",
      column_labels.background.color    = "white"
    ) |>
    sub_missing(missing_text = "\u2014")  # em dash
  
  list(
    figures = list(
      growth     = growth_plot,
      QY         = QY_plot,
      DW         = DW_plot,
      dm         = diameter_plot,
      acc_CHO    = sugars_plot,
      compo_time = composition_plot
    ),
    table = output_table,
    stats = list(cell_number   = stats_cell_number,
                 cell_diameter = stats_cell_diameter)
  )
}


# ============================== Main =========================================

rawdata <- vroom(DATA_FILE, skip_empty_rows = TRUE,
                 locale = locale(decimal_mark = ","),
                 show_col_types = FALSE)

for (experiment in names(EXPERIMENTS)) {
  
  params <- EXPERIMENTS[[experiment]]
  message("Running experiment: ", experiment)
  
  dir.create(params$out_dir, showWarnings = FALSE, recursive = TRUE)
  
  res <- analyse_experiment(prepare_data(rawdata, experiment), params)
  
  # ---- Display
  walk(res$figures, print)
  print(res$table)
  cat("\nWelch test, cell diameter at the plateau (", experiment, ")\n", sep = "")
  print(res$stats$cell_diameter)
  cat("\nWelch test, cell number at the plateau (", experiment, ")\n", sep = "")
  print(res$stats$cell_number)
  
  # ---- Save
  fig <- res$figures
  save_plot(fig$growth,     "growth.png",     params$out_dir,
            FIG_WIDTH, 0.8 * FIG_WIDTH)
  save_plot(fig$QY,         "QY.png",         params$out_dir,
            FIG_WIDTH, 0.66 * FIG_HEIGHT)
  save_plot(fig$DW,         "DW.png",         params$out_dir,
            FIG_WIDTH, 0.66 * FIG_HEIGHT)
  save_plot(fig$dm,         "dm.png",         params$out_dir,
            FIG_WIDTH, 0.66 * FIG_HEIGHT)
  save_plot(fig$acc_CHO,    "acc_CHO.png",    params$out_dir,
            FIG_WIDTH, 0.66 * FIG_HEIGHT)
  save_plot(fig$compo_time, "compo_time.png", params$out_dir,
            FIG_WIDTH, 1.3 * FIG_HEIGHT)
  gtsave(res$table, filename = "prodinhib.tex", path = params$out_dir)
}