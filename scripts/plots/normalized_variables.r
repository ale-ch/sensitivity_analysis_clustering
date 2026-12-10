library(sf)
library(tidyverse)
library(readxl)

# ==============================================================================
# 1. Configuration & Palette Setup
# ==============================================================================
base_path  <- "/Volumes/T7 Shield/FRES/repos/sensitivity_analysis_clustering"
output_dir <- file.path(base_path, "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

variabili_sei <- c(
  "Local_Units_Industry_Suspended", "Value_Added_Industry_Suspended",
  "Employed_Industry_Suspended", "Local_Units_Services_Suspended",
  "Value_Added_Services_Suspended", "Employed_Services_Suspended"
)

etichette_sei <- c(
  "Industry: Suspended Local Units", "Industry: Suspended Value Added",
  "Industry: Suspended Employment", "Services: Suspended Local Units",
  "Services: Suspended Value Added", "Services: Suspended Employment"
)

colori_continui <- c("#EDF2F3", "#8FB4C1", "#2D607A")

# ==============================================================================
# 2. Data Loading & Municipal Registry Harmonization
# ==============================================================================
DPCM <- read_excel(file.path(base_path, "data/DPCM/DPCM_cleaned.xlsx"))

ManualMatchLAUs <- read_excel(
  file.path(base_path, "data/anagrafica_comuni/Manually_matched_LAUs_Oct2023.xlsx"),
  sheet = "Modified"
) %>%
  dplyr::select(
    LAU_Code_old = `Codice Istat Comune`,
    LAU_Code_new = `Codice Istat Comune NEW`
  ) %>%
  distinct() %>%
  mutate(
    LAU_Code_old = str_pad(as.character(LAU_Code_old), width = 6, pad = "0"),
    LAU_Code_new = str_pad(as.character(LAU_Code_new), width = 6, pad = "0")
  )

load(file.path(base_path, "data/anagrafica_comuni/LAU2021_Eurostat_Italy.RData"))

DPCM_red <- DPCM %>%
  dplyr::rename(LAU_Code = ISTAT_Code_LAU) %>%
  dplyr::select(-Name_LAU) %>%
  mutate(LAU_Code = str_pad(as.character(LAU_Code), width = 6, pad = "0")) %>%
  left_join(ManualMatchLAUs, by = c("LAU_Code" = "LAU_Code_old")) %>%
  mutate(LAU_Code = coalesce(LAU_Code_new, LAU_Code)) %>%
  dplyr::select(-LAU_Code_new) %>%
  group_by(LAU_Code) %>%
  summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)), .groups = "drop")

DPCM_base <- left_join(LAU_IT_sf, DPCM_red, by = "LAU_Code") %>%
  filter(!is.na(Local_Units_Industry_Active))

# ==============================================================================
# 3. Plotting Functions
# ==============================================================================
plot_theme_map <- function() {
  theme_void(base_size = 11) +
    theme(
      legend.position   = "bottom",
      legend.key.height = unit(0.4, "cm"),
      strip.text        = element_text(face = "bold", colour = "#183746", size = 10, margin = margin(b = 4)),
      plot.title        = element_text(face = "bold", colour = "#183746", size = 14),
      plot.subtitle     = element_text(colour = "#4A5D68", margin = margin(b = 10)),
      plot.margin       = margin(12, 12, 12, 12)
    )
}

generate_norm_map <- function(sf_data, title_str, subtitle_str, filename, width, height) {
  dati_norm <- sf_data %>%
    dplyr::select(all_of(variabili_sei)) %>%
    mutate(across(where(is.numeric), ~ .x / max(.x, na.rm = TRUE))) %>%
    pivot_longer(cols = all_of(variabili_sei), names_to = "Vars", values_to = "Values") %>%
    mutate(Vars = factor(Vars, levels = variabili_sei, labels = etichette_sei, ordered = TRUE))
  
  p <- ggplot(dati_norm) +
    geom_sf(aes(fill = Values), colour = NA) +
    scale_fill_gradientn(colours = colori_continui, name = "Normalized Value [0, 1]", limits = c(0, 1)) +
    facet_wrap(~ Vars, nrow = 2, ncol = 3) +
    labs(title = title_str, subtitle = subtitle_str) +
    plot_theme_map() +
    theme(legend.key.width = unit(1.6, "cm"))
  
  ggsave(file.path(output_dir, filename), p, width = width, height = height, dpi = 300, bg = "white")
}

generate_double_norm_map <- function(sf_data, title_str, subtitle_str, filename, width, height) {
  dati_double <- sf_data %>%
    dplyr::select(Area_km2, all_of(variabili_sei)) %>%
    mutate(across(all_of(variabili_sei), ~ .x / Area_km2)) %>%
    dplyr::select(-Area_km2) %>%
    mutate(across(
      all_of(variabili_sei),
      ~ (.x - median(.x, na.rm = TRUE)) / (quantile(.x, 0.75, na.rm = TRUE) - quantile(.x, 0.25, na.rm = TRUE))
    )) %>%
    pivot_longer(cols = all_of(variabili_sei), names_to = "Vars", values_to = "Values") %>%
    mutate(Vars = factor(Vars, levels = variabili_sei, labels = etichette_sei, ordered = TRUE))
  
  q_breaks <- unique(round(unname(quantile(dati_double$Values, probs = seq(0.1, 1, by = 0.03), na.rm = TRUE)), 2))
  q_limits <- c(min(q_breaks), max(q_breaks))
  
  p <- ggplot(dati_double) +
    geom_sf(aes(fill = Values), colour = NA) +
    scale_fill_stepsn(
      colours = colorRampPalette(colori_continui)(length(q_breaks)),
      breaks  = q_breaks[seq(1, length(q_breaks), by = 4)],
      limits  = q_limits,
      values  = scales::rescale(q_breaks, from = q_limits),
      oob     = scales::squish,
      name    = "Robust Z-Score\n(Quantile Scale)"
    ) +
    facet_wrap(~ Vars, nrow = 2, ncol = 3) +
    labs(title = title_str, subtitle = subtitle_str) +
    plot_theme_map() +
    theme(legend.key.width = unit(1.8, "cm"))
  
  ggsave(file.path(output_dir, filename), p, width = width, height = height, dpi = 300, bg = "white")
}

# ==============================================================================
# 4. Generate Italy Maps (Normalized & Double-Normalized)
# ==============================================================================
sub_italy <- paste0("Italy estimation sample (n = ", format(nrow(DPCM_base), big.mark = ","), " municipalities)")

generate_norm_map(
  sf_data      = DPCM_base,
  title_str    = "Normalized Lockdown Fragility Indicators — Italy",
  subtitle_str = paste0("Rescaled by variable maximum  |  ", sub_italy),
  filename     = "NormVariablesD0_Italy.png",
  width = 11, height = 9.5
)

generate_double_norm_map(
  sf_data      = DPCM_base,
  title_str    = "Double-Normalized Lockdown Fragility Indicators — Italy",
  subtitle_str = paste0("Robust IQR standardization of municipal densities (per km\u00b2)  |  ", sub_italy),
  filename     = "DoubleNormVariablesD0_Italy.png",
  width = 11, height = 9.5
)

# ==============================================================================
# 5. Generate Lombardy Maps (Excluding Milan)
# ==============================================================================
DPCM_lombardy_no_milan <- DPCM_base %>%
  filter(NUTS2_Name == "Lombardia", LAU_Code != "015146")

sub_lombardy <- "Milan excluded from estimation sample (out-of-scale across all indicators)"

generate_norm_map(
  sf_data      = DPCM_lombardy_no_milan,
  title_str    = "Normalized Lockdown Fragility Indicators — Lombardy",
  subtitle_str = paste0("Rescaled by variable maximum  |  ", sub_lombardy),
  filename     = "NormVariablesD0_Lombardy.png",
  width = 12, height = 7.5
)

generate_double_norm_map(
  sf_data      = DPCM_lombardy_no_milan,
  title_str    = "Double-Normalized Lockdown Fragility Indicators — Lombardy",
  subtitle_str = paste0("Robust IQR standardization of municipal densities (per km\u00b2)  |  ", sub_lombardy),
  filename     = "DoubleNormVariablesD0_Lombardy.png",
  width = 12, height = 7.5
)

# ==============================================================================
# 6. Generate Lombardy Map (Including Milan, Normalized w.r.t. Milan)
# ==============================================================================
DPCM_lombardy_milan <- DPCM_base %>%
  filter(NUTS2_Name == "Lombardia")

generate_norm_map(
  sf_data      = DPCM_lombardy_milan,
  title_str    = "Normalized Lockdown Fragility Indicators — Lombardy (Including Milan)",
  subtitle_str = "Rescaled by regional maximum (Milan = 1.0 across all indicators)",
  filename     = "NormVariablesD0_Milano.png",
  width = 12, height = 7.5
)