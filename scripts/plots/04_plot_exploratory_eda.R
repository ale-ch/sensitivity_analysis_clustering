fig_dir   <- if (exists("figures_path")) figures_path else file.path(output_path, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

area_code <- params$area
area_en   <- switch(area_code, "Lombardia" = "Lombardy", "Italia" = "Italy", area_code)

variabili_sei <- c(
  "Local_Units_Industry_Suspended", "Value_Added_Industry_Suspended",
  "Employed_Industry_Suspended",    "Local_Units_Services_Suspended",
  "Value_Added_Services_Suspended", "Employed_Services_Suspended"
)

etichette_sei <- c(
  "Industry: Local units suspended", "Industry: Value added suspended",
  "Industry: Employed persons suspended", "Services: Local units suspended",
  "Services: Value added suspended", "Services: Employed persons suspended"
)

seq_palette <- c("#EDF2F3", "#8FB4C1", "#365F7C")

if (area_code == "Lombardia") {
  lon_breaks <- 9:11; lat_breaks <- seq(45, 46.5, 0.5)
  draw_borders <- TRUE; fig_w <- 11; fig_h <- 7.2
} else {
  lon_breaks <- c(8, 12, 16); lat_breaks <- c(38, 42, 46)
  draw_borders <- FALSE; fig_w <- 9.5; fig_h <- 8.2
}

save_eda_figure <- function(p, name, width = fig_w, height = fig_h) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300, bg = "white")
}

eda_map_theme <- function() {
  theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          strip.text       = element_text(size = 10.5, face = "bold", colour = "#243746"),
          axis.text        = element_text(size = 9.5),
          axis.title       = element_text(size = 10.5),
          legend.position  = "bottom",
          legend.title     = element_text(size = 10.5, vjust = 0.8),
          legend.text      = element_text(size = 9.5),
          panel.spacing    = grid::unit(0.8, "lines"))
}

plot_norm_variables <- function(sf_data, filename) {
  dati_norm <- sf_data %>%
    dplyr::select(all_of(variabili_sei)) %>%
    mutate(across(where(is.numeric), ~ .x / max(.x, na.rm = TRUE))) %>%
    pivot_longer(cols = all_of(variabili_sei), names_to = "Vars", values_to = "Values") %>%
    mutate(Vars = factor(Vars, levels = variabili_sei, labels = etichette_sei, ordered = TRUE))
  
  p <- ggplot(dati_norm) +
    geom_sf(aes(fill = Values),
            linewidth = if (draw_borders) 0.035 else 0,
            colour    = if (draw_borders) "#F5F3EF" else NA) +
    facet_wrap(~ Vars, nrow = 2, ncol = 3) +
    scale_fill_gradientn(colours = seq_palette, limits = c(0, 1), name = "Normalized value [0, 1]") +
    scale_x_continuous(breaks = lon_breaks) +
    scale_y_continuous(breaks = lat_breaks) +
    labs(x = "Longitude", y = "Latitude") +
    eda_map_theme() +
    theme(legend.key.width = grid::unit(1.6, "cm"))
  
  save_eda_figure(p, filename)
}

plot_double_norm_variables <- function(sf_data, filename) {
  dati_double <- sf_data %>%
    dplyr::select(Area_km2, all_of(variabili_sei)) %>%
    mutate(across(all_of(variabili_sei), ~ .x / Area_km2)) %>%
    dplyr::select(-Area_km2) %>%
    mutate(across(
      all_of(variabili_sei),
      ~ (.x - median(.x, na.rm = TRUE)) /
        (quantile(.x, 0.75, na.rm = TRUE) - quantile(.x, 0.25, na.rm = TRUE))
    )) %>%
    pivot_longer(cols = all_of(variabili_sei), names_to = "Vars", values_to = "Values") %>%
    mutate(Vars = factor(Vars, levels = variabili_sei, labels = etichette_sei, ordered = TRUE))
  
  q_breaks <- unique(round(unname(quantile(dati_double$Values, probs = seq(0.1, 1, by = 0.03), na.rm = TRUE)), 2))
  q_limits <- c(min(q_breaks), max(q_breaks))
  
  p <- ggplot(dati_double) +
    geom_sf(aes(fill = Values),
            linewidth = if (draw_borders) 0.035 else 0,
            colour    = if (draw_borders) "#F5F3EF" else NA) +
    facet_wrap(~ Vars, nrow = 2, ncol = 3) +
    scale_fill_stepsn(
      colours = colorRampPalette(seq_palette)(length(q_breaks)),
      breaks  = q_breaks[seq(1, length(q_breaks), by = 4)],
      limits  = q_limits,
      values  = scales::rescale(q_breaks, from = q_limits),
      oob     = scales::squish,
      name    = "Double-normalized value (IQR scale)"
    ) +
    scale_x_continuous(breaks = lon_breaks) +
    scale_y_continuous(breaks = lat_breaks) +
    labs(x = "Longitude", y = "Latitude") +
    eda_map_theme() +
    theme(legend.key.width = grid::unit(1.8, "cm"))
  
  save_eda_figure(p, filename)
}

plot_norm_variables(DPCM_red2, paste0("NormVariablesD0_", area_en, "2"))
plot_double_norm_variables(DPCM_red2, paste0("DoubleNormVariablesD0_", area_en, "2"))

if (area_code == "Lombardia") {
  source(file.path(base_path,"resources",  "scripts", "revision_analyses_new", "revision_helpers.R"))
  sf_lombardy_milan <- prepare_area(base_path, "Lombardia", include_milan = TRUE)$sf
  plot_norm_variables(sf_lombardy_milan, "NormVariablesD0_Milano2")
}