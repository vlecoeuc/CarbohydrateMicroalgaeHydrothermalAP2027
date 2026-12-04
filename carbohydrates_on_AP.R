

#  ============================== Packages loading ============================== 
library("tidyverse")  # dplyr, purrr, ggplot2, readr, tidyr, stringr...
library(ggh4x) # graph facettes
library("vroom")
library(gt)          # tableaux gt (tab_spanner, tab_style, sub_missing...)



  
  
# ============================== Graph settings ============================== 

largeurfig = 6.3   # A4 page width including ~2.5cm margins
hauteurfig = 4      # ratio ~3:2

# Define the graph theme
font_size = 9
theme_VL = theme_classic()+
  theme(
    text = element_text(size = font_size),
    axis.title = element_text(size = font_size+3, face = "bold"),
    axis.text = element_text(size = font_size+2, color = "black"),
    legend.title = element_text(size = font_size+3, face = "bold"),
    legend.text = element_text(size = font_size+2),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(size = font_size, face = "bold"),
    #panel.spacing.x = unit(1.5, "lines")    # <- espace davantage les panneaux
  ) 

# Default thickness for lines and points
update_geom_defaults("line",  list(linewidth = 1))
update_geom_defaults("point", list(size = 2))







#  ============================== Graph drawing function ============================== 

# This function add two vertical line for N and CO2 signaling
add_annotations <- function(p, data, 
                            xN = taccI, xCO2 = tCO2) { # Default setting N depleted at 240 h ; CO2 switched at 172 h
  
  y_max <- max(data$mean + data$sd, na.rm = TRUE)
  
  p +
    geom_vline(xintercept = xN, color = "blue", 
               linetype = "dashed", linewidth = 1) + 
    geom_vline(xintercept = xCO2, color = "red", 
               linetype = "dashed", linewidth = 1) 
}

# This function draw one graph per strain for a given parameter (mean, sd) values from the data frame in input are used. 
draw3graph <- function(data){
  return(
    data |> 
      ggplot(mapping = aes(x = dt, y = mean, color = Media)) +
      geom_line() +
      geom_point() +
      scale_color_manual(values = c("#D55E00", "#0072B2"))+
      geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 6) +
      theme_VL +
      scale_shape_manual(values = c(16, 17)) + # Different shapes for readability
      labs(color = "Media")+
      facet_wrap(strain ~ .)
  )
}







  
  # ============================== Loop for data treatment of one experiment ============================================
  


exec <- function(globalDATA){
  
  
  
  #  ============================== Growth curve (NO3, nv, DW) ============================== 
  #data transformation prior drawing
  toplot <- globalDATA |> 
    select(dt, strain, Media, nv_cellpermL, dw_avg_gL, Nitrate_mgL) |> 
    pivot_longer(c(nv_cellpermL, dw_avg_gL, Nitrate_mgL), names_to = "type", values_to = "val") |> 
    mutate(
      type = recode(
        type,
        nv_cellpermL = "Cell\n concentration",
        dw_avg_gL = "Dry weight",
        Nitrate_mgL = "Nitrate"
      )
    ) |>
    group_by(dt, strain, type, Media) |> 
    summarise(
      mean = mean(val, na.rm= TRUE),
      sd = sd(val, na.rm = TRUE)
    ) |> 
    filter(mean > -0.1 ) 
  
  #drawing the graph
  growthgraph <- add_annotations(ggplot(toplot, aes(x = dt, y = mean, color = Media))+
                                   geom_point()+
                                   geom_errorbar(aes(
                                     ymin = pmax(mean - sd, 1e-6),   # <- évite les valeurs ≤ 0 en log
                                     ymax = mean + sd
                                   )) +
                                   geom_line()+
                                   facet_grid2(
                                     type ~ strain,
                                     scales = "free_y",
                                     switch = "y",
                                     labeller = labeller(
                                       type = c(
                                         "Cell\n concentration" = "Cell concentration\n[cells/mL]",
                                         "Dry weight" = "Dry weight\n[g/L]",
                                         "Nitrate" = "Nitrate\n[mg/L]"
                                       )
                                     )
                                   )+
                                   facetted_pos_scales(
                                     y = list(
                                       scale_y_log10(),        # Cell concentration -> log
                                       NULL,                   # Dry weight -> échelle par défaut
                                       NULL                    # Nitrate -> échelle par défaut
                                     )
                                   ) +
                                   theme(
                                     strip.text = element_text(size = 8)
                                   )+
                                   scale_color_manual(values = c("#D55E00", "#0072B2"))+
                                   labs(y = NULL)+
                                   theme_VL ,
                                 toplot)+ 
    labs(x = "Culture time")
  
  
  #  ============================== Simple Graphs (1 param ; 3 graphs) ============================== 
  #QY
  QY_data <- globalDATA |>
    filter(!is.na(QY)) |>
    group_by(dt, strain, Media) |>
    summarise(mean = mean(QY,  na.rm = TRUE),
              sd   = sd(QY,    na.rm = TRUE),
              .groups = "drop")
  
  gQY <- add_annotations(
    draw3graph(QY_data) + labs(x = "Culture time", y = "QY [-]"),
    QY_data
  )
  
  #DW
  DW_data <- globalDATA |>
    filter(!is.na(dw_avg_gL)) |>
    group_by(dt, strain, Media) |>
    summarise(mean = mean(dw_avg_gL,  na.rm = TRUE),
              sd   = sd(dw_avg_gL,    na.rm = TRUE),
              .groups = "drop")
  
  gDW <- add_annotations(
    draw3graph(DW_data) + labs(x = "Culture time", y = "Dry weight [g/L]"),
    DW_data
  )
  
  #dmoy
  dm_data <- globalDATA |>
    filter(!is.na(dmoy_um)) |>
    group_by(dt, strain, Media) |>
    summarise(mean = mean(dmoy_um,  na.rm = TRUE),
              sd   = sd(dmoy_um,    na.rm = TRUE),
              .groups = "drop")
  
  gdm <- add_annotations(
    draw3graph(dm_data) + 
      labs(x = "Culture time", y = "Cell diameter [cell/mL]"),
    dm_data
  )
  
  #Carbohydrates
  HPLCgL_data <- globalDATA |>
    filter(!is.na(HPLC_gL)) |>
    group_by(dt, strain, Media)  |> 
    summarise(mean = mean(HPLC_gL,  na.rm = TRUE),
              sd   = sd(HPLC_gL,    na.rm = TRUE),
              .groups = "drop")
  
  ghplcgl <- add_annotations(
    draw3graph(HPLCgL_data) + labs(x = "Culture time", y = "Total sugars [g/L]"),
    HPLCgL_data
  )
  
  
  
  #  ============================== Biomass composition graph ============================== 
  
  tabSUG <- list() # initialisation
  
  # Preparation of the data
  tabSUG <-  globalDATA |> 
    group_by(Media) |> 
    filter(!is.na(HPLC_gL)) |> 
    filter(dt %in% timeselected) |> 
    mutate(GalRha = Gal_gL + Rha_gL) |> 
    select(Experiment, CultureID, Media, dt, HPLC_gL, strain, Glu_gL, GalRha, Prot_gL, dw_avg_gL) |>
    mutate(Others_gL = dw_avg_gL - (HPLC_gL + Prot_gL)) |> 
    pivot_longer(c(Glu_gL, GalRha, Prot_gL, Others_gL), names_to = "Type", values_to = "VAL")
  
  refineSUG <- tabSUG |> 
    mutate(percent_totCHO = 100*VAL/HPLC_gL,
           percent_gpergDW = 100*VAL/dw_avg_gL,
           Type = str_remove(Type, "_.*$"),
           dt = as.factor(dt)) 
  
  compotime_data <- refineSUG |> 
    group_by(dt, strain, Type, Media) |> 
    summarise(
      mean = mean(percent_gpergDW, na.rm = TRUE),
      sd   = sd(percent_gpergDW,   na.rm = TRUE),
      .groups = "drop"
    ) |> 
    mutate(dt = factor(dt))
  
  # ----- Prepare DW annotation to be displayed on the graph
  # Store the dw values to be displayed on top of columns
  dw_labels <- refineSUG |> 
    mutate(dt = factor(dt)) |> 
    group_by(dt, strain, Media) |> 
    summarise(dw_mean = mean(dw_avg_gL, na.rm = TRUE), .groups = "drop")
  
  # Position of the label, above the columns
  label_ypos <- compotime_data |> 
    group_by(dt, strain, Media) |> 
    summarise(y_top = 0.9*max(mean + sd, na.rm = TRUE), .groups = "drop")
  
  #Merge the infos
  dw_labels <- dw_labels |> 
    left_join(label_ypos, by = c("dt", "strain", "Media"))
  
  
  # Draw 
  compotime <- ggplot(compotime_data, aes(x = dt, y = mean, fill = Type)) +
    geom_col(position = position_dodge(width = 0.9)) +
    geom_errorbar(
      aes(ymin = mean - sd, ymax = mean + sd),
      position = position_dodge(width = 0.9),
      width = 0.25,
      linewidth = 0.5
    ) +
    geom_text( # DW label gestion
      data = dw_labels, inherit.aes = FALSE,
      aes(x = dt, y = y_top, label = paste0(round(dw_mean, 2), "\n gDW/L")),
      vjust = -0.5, size = 3
    ) +
    facet_grid(strain ~ Media) +
    scale_fill_brewer(palette = "Dark2") +
    scale_y_continuous(
      breaks = scales::breaks_extended(n = 5),
      expand = expansion(mult = c(0.05, 0.30))  # add space on top for giving space to labels
    ) + 
    theme_VL + 
    labs(y = "%DW", x = "Culture time")
  
  
  #  ============================== Statistical Analysis ============================== 
  
  # Data preparation
  df_rep <- globalDATA |> # Select the data corresponding to the cell number plateau (> 300 h) order qualitative variables
    filter(dt > 300) |>
    filter(!is.na(nv_cellpermL)) |> 
    mutate(strain = factor(strain),
           Media  = factor(Media)) |>
    group_by(strain, Media, CultureID) |>
    summarise(nv = mean(nv_cellpermL, na.rm = TRUE), 
              dmoy = mean(dmoy_um, na.rm = TRUE), .groups = "drop") |>
    mutate(Media = factor(Media, levels = c("Control", "1% AP")))
  
  # Welch test on impact of the Media on average cell number at the plateau
  resNV <- df_rep |>
    group_by(strain) |>
    summarise(
      mean_ctrl = mean(nv[Media == "Control"]),
      mean_AP   = mean(nv[Media == "1% AP"]),
      fold_change = mean_AP / mean_ctrl,
      tt      = list(t.test(log(nv) ~ Media)),
      p       = tt[[1]]$p.value,
      # t.test donne Control - AP sur le log : on inverse pour obtenir AP/Control
      ci_low  = 1 / exp(tt[[1]]$conf.int[2]),
      ci_high = 1 / exp(tt[[1]]$conf.int[1]),
      .groups = "drop"
    ) |>
    select(-tt) |>
    mutate(p_adj = p.adjust(p, method = "holm"))
  
  
  
  
  # Welch test on impact of the Media on average cell diameter at the plateau
  resdmoy <- df_rep |>
    group_by(strain) |>
    summarise(
      mean_ctrl = mean(dmoy[Media == "Control"]),
      mean_AP   = mean(dmoy[Media == "1% AP"]),
      relativeshrinking = 1 - mean_AP / mean_ctrl,
      tt      = list(t.test(dmoy ~ Media)),
      p       = tt[[1]]$p.value,
      ci_low  = tt[[1]]$conf.int[2]/mean_ctrl,
      ci_high = tt[[1]]$conf.int[1]/mean_ctrl,
      .groups = "drop"
    ) |>
    select(-tt) |>
    mutate(p_adj = p.adjust(p, method = "holm"))
  
  
  #  ============================== Building the main table for carbohydrate content, dry weight productivity and inhibition  ============================== 
  
  # Prepare the data and compute productivities
  Mprod <-  globalDATA |> 
    group_by(Media) |> 
    filter(!is.na(HPLC_gL)) |> 
    filter((dt-taccI)**2 == min((dt-taccI)**2) | (dt-tendI)**2 == min((dt-tendI)**2)) |> 
    mutate(stade = case_when((dt-taccI)**2 < (dt-tendI)**2 ~ "begin",
                             .default = "end"), 
           .before = `dt`) |> 
    select(Experiment, CultureID, stade, Media, dt, dw_avg_gL, CHODUB_gL_Culture, HPLC_gL, strain) |> 
    pivot_wider(names_from = stade,
                values_from = c(dt, dw_avg_gL, CHODUB_gL_Culture, HPLC_gL)) |> 
    mutate(
      delta_t       = (dt_end - dt_begin)/24,         
      prod_dw       = (dw_avg_gL_end - dw_avg_gL_begin) / delta_t,
      prod_CHODUB   = (CHODUB_gL_Culture_end - CHODUB_gL_Culture_begin) / delta_t,
      prod_HPLC     = (HPLC_gL_end - HPLC_gL_begin) / delta_t
    )
  
  # Compute inhibition
  tinhib <- Mprod |> 
    select(CultureID, Media, prod_HPLC) |> 
    pivot_wider(names_from = Media, values_from = c(prod_HPLC)) |> 
    group_by(CultureID) |> 
    mutate(inhib = 100*(`1% AP`/`Control`-1))
  
  
  # -------------------Create the table
  
  # Prepare stats mean ± sd per strain, Media, timepoint
  tab_data <- merge(Mprod,tinhib)  |>
    group_by(strain, Media) |>
    summarise(
      dw_begin_mean   = mean(dw_avg_gL_begin,  na.rm = TRUE),
      dw_begin_sd     = sd(dw_avg_gL_begin,    na.rm = TRUE),
      dw_end_mean     = mean(dw_avg_gL_end,    na.rm = TRUE),
      dw_end_sd       = sd(dw_avg_gL_end,      na.rm = TRUE),
      cho_begin_mean  = mean(100 * HPLC_gL_begin / dw_avg_gL_begin, na.rm = TRUE),
      cho_begin_sd    = sd(100  * HPLC_gL_begin / dw_avg_gL_begin,  na.rm = TRUE),
      cho_end_mean    = mean(100 * HPLC_gL_end / dw_avg_gL_end,     na.rm = TRUE),
      cho_end_sd      = sd(100  * HPLC_gL_end / dw_avg_gL_end,      na.rm = TRUE),
      prod_mean       = mean(prod_HPLC, na.rm = TRUE),
      prod_sd         = sd(prod_HPLC,   na.rm = TRUE),
      inhib_mean       = mean(inhib, na.rm = TRUE),
      inhib_sd         = sd(inhib,   na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      dw_begin  = paste0(round(dw_begin_mean,  1), " ± ", round(dw_begin_sd,  1)),
      dw_end    = paste0(round(dw_end_mean,    1), " ± ", round(dw_end_sd,    1)),
      cho_begin = paste0(round(cho_begin_mean, 0), " ± ", round(cho_begin_sd, 0)),
      cho_end   = paste0(round(cho_end_mean,   0), " ± ", round(cho_end_sd,   0)),
      prod      = paste0(round(prod_mean,      2), " ± ", round(prod_sd,      2)),
      inhib     = paste0(round(inhib_mean,      0), " ± ", round(inhib_sd,      0))
    )
  
  # Formatting
  tab_long <- tab_data |>
    select(strain, Media, dw_begin, dw_end, cho_begin, cho_end, prod, inhib) |>
    pivot_longer(
      cols      = c(dw_begin, dw_end, cho_begin, cho_end),
      names_to  = c("var", "timepoint"),
      names_sep = "_(?=begin|end)"
    ) |>
    pivot_wider(
      names_from  = c(Media, var),
      values_from = value,
      names_glue  = "{Media}_{var}"
    ) |>
    # Prod et inhib : une seule valeur par strain (on met sur la ligne End)
    left_join(
      tab_data |>
        select(strain, Media, prod, inhib) |>
        pivot_wider(names_from = Media, values_from = prod, names_prefix = "prod_"),
      by = "strain"
    ) |> 
    mutate(inhib = inhib.y) |> 
    mutate(
      timepoint  = str_to_title(timepoint),
      # Masquer prod et inhib sur la ligne Begin
      prod_AP    = if_else(timepoint == "Begin", NA_character_, `prod_1% AP`),
      prod_CTRL  = if_else(timepoint == "Begin", NA_character_, `prod_Control`),
      inhib_label= if_else(timepoint == "Begin", NA_character_, inhib)
    ) |>
    arrange(strain, timepoint) |> # Begin avant End
    # Supprimer les colonnes dupliquées issues des joins successifs
    select(strain, timepoint,
           `1% AP_dw`, `1% AP_cho`,
           `Control_dw`, `Control_cho`,
           `prod_1% AP`, `prod_Control`,
           inhib_label) |>
    # Chaque ligne doit avoir AP ET CTRL — grouper par strain + timepoint
    group_by(strain, timepoint) |>
    summarise(across(everything(), ~ first(na.omit(.))), .groups = "drop") |>
    arrange(strain, timepoint)
  
  
  
  
  # Generating the table
  OUTPUT_table <- tab_long |>
    # Réordonner les colonnes : AP_dw, CTRL_dw, AP_cho, CTRL_cho
    select(strain, timepoint,
           `1% AP_dw`, `1% AP_cho`,
           `Control_dw`, `Control_cho`,
           `prod_1% AP`, `prod_Control`,
           inhib_label) |>
    gt(rowname_col = "timepoint", groupname_col = "strain") |>
    cols_label(
      `1% AP_dw`       = "DW [g/L]",
      `Control_dw`     = "DW [g/L]",
      `1% AP_cho`     = "CHO [%]",
      `Control_cho`    = "CHO [%]",
      `prod_1% AP`     = "AP",
      `prod_Control`   = "CTRL",
      inhib_label = "Inhib. [%]"
    ) |>
    # Niveau 1 — AP / CTRL / Productivity / Inhibition
    tab_spanner(id = "ap_span",   label = "AP",
                columns = c(`1% AP_dw`, `1% AP_cho`))             |>
    tab_spanner(id = "ctrl_span", label = "CTRL",
                columns = c(`Control_dw`, `Control_cho`))         |>
    tab_spanner(id = "prod_span", label = "Productivity [gCHO/L/d]",
                columns = c(`prod_1% AP`, `prod_Control`))        |>
    tab_spanner(id = "inhib_span", label = "Inhibition",
                columns = inhib_label)                  |>
    # Niveau 2 — Biomass / Carbohydrates par-dessus AP et CTRL
    tab_spanner(id = "bio_span",  label = "Biomass [g/L]",
                spanners = c("ap_span", "ctrl_span"))   |>
    # Style groupes strain — couleur selon strain
    tab_style(
      style     = list(cell_fill(color = "#2C3E50"),
                       cell_text(color = "white", weight = "bold", size = px(14))),
      locations = cells_row_groups()
    ) |>
    # Ligne Begin en gris clair
    tab_style(
      style     = cell_fill(color = "#F8F9FA"),
      locations = cells_body(rows = timepoint == "Begin")
    ) |>
    # NA en italique gris sur Begin
    tab_style(
      style     = cell_text(color = "grey80", style = "italic"),
      locations = cells_body(
        rows    = timepoint == "Begin",
        columns = c(`prod_1% AP`, `prod_Control`, inhib_label)
      )
    ) |>
    # Valeurs End en gras
    tab_style(
      style     = cell_text(weight = "bold"),
      locations = cells_body(rows = timepoint == "End")
    ) |>
    # Inhib en couleur selon signe (négatif = rouge, positif = vert)
    tab_style(
      style     = cell_text(color = "#C0392B", weight = "bold"),
      locations = cells_body(
        rows    = timepoint == "End",
        columns = inhib_label
      )
    ) |>
    tab_style(
      style     = cell_text(weight = "bold"),
      locations = cells_column_spanners()
    ) |>
    tab_style(
      style     = cell_text(weight = "bold"),
      locations = cells_column_labels()
    ) |>
    # Ligne séparatrice entre Begin et End
    tab_style(
      style     = cell_borders(sides = "top", color = "#BDC3C7", weight = px(1)),
      locations = cells_body(rows = timepoint == "End")
    ) |>
    cols_align(align = "center", columns = everything()) |>
    cols_align(align = "left",   columns = everything()) |>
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
      # Fond blanc propre pour PPT
      table.background.color            = "white",
      column_labels.background.color    = "white"
    ) |>
    # Remplacer NA par "—" pour lisibilité PPT
    sub_missing(missing_text = "—")
  
  
  #  ============================== Display ============================== 
  
  #Graphs
  
  print(growthgraph)
  print(gQY)
  print(gdm)
  print(ghplcgl)
  print(compotime)
  
  # Table
  
  print(OUTPUT_table)
  
  # Stats
  
  print("Summary of Welch test about cell diameter at the plateau")
  print(resdmoy) # Impact of media on cell diameter at the plateau ? 
  print("Summary of Welch test about cell number at the plateau")
  print(resNV) # Impact of media on cell number at the plateau ? 
  
  #  ============================== Save ============================== 
  
  ggsave(file.path(cheminacces_figures,"growth.png"), plot = growthgraph, width = 6.3, height = 0.8*6.3, dpi = 300) 
  ggsave(file.path(cheminacces_figures,"QY.png"), plot = gQY, width = largeurfig, height = 0.66*hauteurfig, dpi = 300)
  ggsave(file.path(cheminacces_figures,"DW.png"), plot = gDW, width = largeurfig, height = 0.66*hauteurfig, dpi = 300)
  ggsave(file.path(cheminacces_figures,"dm.png"), plot = gdm, width = largeurfig, height = 0.66*hauteurfig, dpi = 300)
  ggsave(file.path(cheminacces_figures,"acc_CHO.png"), plot = ghplcgl, width = largeurfig, height = 0.66*hauteurfig, dpi = 300)
  ggsave(file.path(cheminacces_figures,"compo_time.png"), plot = compotime, width = largeurfig, height = 1.3*hauteurfig, dpi = 300)
  gtsave(file.path(cheminacces_figures,"prodinhib.tex"), data = OUTPUT_table, width = largeurfig, height = hauteurfig, dpi = 300)
  
}
  




# ============================== Load Dataset ============================== 
#pathglobaldata<-choose.files(caption = "Select the global datafile", multi = FALSE)
pathglobaldata <- "dataset_CHOAP_VL.csv"
rawdata<-vroom(pathglobaldata, skip_empty_rows = TRUE, locale= locale(decimal_mark = ","))


# ============================== Loop for running twice the data treatment ============================== 

for (Expe in c("Main","Validation")) {
    
    if(Expe == "Main"){
      taccI = 240 #hours ; time of nitrogen depletion onset 
      tendI = 292 #hours ; time 2 for productivity calculation
      tCO2 = 172 #hours CO2 levels was switched at this time
      tPlateau = 300 #hours Cell number is on the plateau after this time
      timeselected = c(72,240, 336,384) # Select time in hours to be plot on the graph compotime
      cheminacces_figures <- "figs"
    }else{
      
      taccI = 147 #hours ; time of nitrogen depletion onset 
      tendI = 243 #hours ; time 2 for productivity calculation
      tCO2 = NA #hours CO2 levels was switched at this time
      tPlateau = 300 #hours Cell number is on the plateau after this time
      timeselected = c(75,147, 243,315) # Select time in hours to be plot on the graph compotime
      cheminacces_figures <- "figs_supmat"
    }
    
    # if needed create the folders for image saving
    if (!dir.exists(cheminacces_figures)) {
      dir.create(cheminacces_figures, recursive = TRUE)
    }
    
    # First data modification, create column for strain, rename replicates DEF -> ABC,
    # assign control and AP media to factors
  #Select the data sample corresponding to one experiment
    globalDATA <- rawdata |> 
      filter(!is.na(CultureID)) |> 
      mutate(strain = case_when(
        grepl("924", CultureID) ~ "CV 924",
        grepl("2152", CultureID) ~ "PK 2152",
        grepl("251", CultureID) ~ "PK 251"
      ),
      CultureID = CultureID |>        
        str_replace("D$", "A") |>               # D → A
        str_replace("E$", "B") |>               # E → B
        str_replace("F$", "C")                  # F → C
      ) |> 
      mutate(Media = case_when(Media == "AP" ~ "1% AP",
                               Media == "CTRL" ~ "Control",
                               TRUE ~ Media),
             Media = factor(Media, levels = c("Control","1% AP"))) |> 
      filter(Experiment == Expe) # Select the data from main or Validation experiment
    
    #Run the data treatment function
    tryCatch(exec(globalDATA),
             error = function(err) message("Erreur pour ", e, " : ", conditionMessage(err)))
}
  
  
  
  
  
  
  
  
  
  
  
