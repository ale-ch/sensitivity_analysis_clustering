###############################################################################
# Helpers shared by the revision scripts (maps_revision.R, alpha_scale_diagnostics.R)
#
# prepare_area() reproduces the data preparation of
# scripts/replication_package/02_data_preparation.R:
#   - DPCM_cleaned.xlsx, with the municipal codes recoded through
#     Manually_matched_LAUs_Oct2023.xlsx (sheet "Modified") and summed by code;
#   - join with the LAU 2021 registry (LAU_IT_sf);
#   - Lombardy: NUTS-2 "Lombardia", Milan (015146) excluded unless include_milan = TRUE;
#     Italy: all municipalities, Milan included;
#   - variables divided by the municipal area and standardized with median and IQR;
#   - D0: Euclidean distances between the standardized profiles;
#     D1: geodesic distances (WGS84) between the municipal centroids;
#     both rescaled by their maximum; uniform weights 1/n.
###############################################################################

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(stringr)
  library(ClustGeo)
  library(mclust)
  library(geosphere)
  library(ggplot2)
})

clustering_variables <- c(
  "Local_Units_Industry_Suspended", "Local_Units_Services_Suspended",
  "Value_Added_Industry_Suspended", "Value_Added_Services_Suspended",
  "Employed_Industry_Suspended", "Employed_Services_Suspended",
  "Local_Units_Industry_Active", "Local_Units_Services_Active",
  "Value_Added_Industry_Active", "Value_Added_Services_Active",
  "Employed_Industry_Active", "Employed_Services_Active")

MILAN_CODE <- "015146"

prepare_area <- function(base_path, area = c("Lombardia", "Italia"),
                         include_milan = NULL, recode_codes = TRUE) {
  area <- match.arg(area)
  if (is.null(include_milan)) include_milan <- (area == "Italia")
  data_path <- file.path(base_path, "data")

  DPCM <- read_excel(file.path(data_path, "DPCM", "DPCM_cleaned.xlsx"))
  match_laus <- read_excel(file.path(data_path, "anagrafica_comuni",
                                     "Manually_matched_LAUs_Oct2023.xlsx"),
                           sheet = "Modified") %>%
    dplyr::select(LAU_Code_old = `Codice Istat Comune`,
                  LAU_Code_new = `Codice Istat Comune NEW`) %>%
    distinct()
  env <- new.env()
  load(file.path(data_path, "anagrafica_comuni", "LAU2021_Eurostat_Italy.RData"), envir = env)
  LAU_IT_sf <- env$LAU_IT_sf

  DPCM_red <- DPCM %>%
    dplyr::rename(LAU_Code = ISTAT_Code_LAU) %>%
    dplyr::select(-Name_LAU)
  if (recode_codes) {
    # Same result as the row-by-row loop of 02_data_preparation.R (first match).
    old <- str_pad(match_laus$LAU_Code_old, width = 6, pad = "0")
    new <- str_pad(match_laus$LAU_Code_new, width = 6, pad = "0")
    pos <- match(DPCM_red$LAU_Code, old)
    DPCM_red$LAU_Code[!is.na(pos)] <- new[pos[!is.na(pos)]]
  }
  DPCM_red <- DPCM_red %>%
    group_by(LAU_Code) %>%
    mutate(across(where(is.numeric), function(x) sum(x, na.rm = TRUE))) %>%
    ungroup()

  DPCM_red <- left_join(LAU_IT_sf, DPCM_red, by = "LAU_Code")
  if (area == "Lombardia") DPCM_red <- DPCM_red %>% filter(NUTS2_Name == "Lombardia")
  DPCM_red <- DPCM_red %>% ungroup() %>% filter(!duplicated(LAU_Code))
  if (area == "Lombardia" && !include_milan) DPCM_red <- DPCM_red %>% filter(LAU_Code != MILAN_CODE)
  DPCM_red2 <- DPCM_red %>% filter(!is.na(Local_Units_Industry_Active))

  CData <- sf::st_drop_geometry(DPCM_red2) %>%
    dplyr::select(Area_km2, LAU_Code, Lon_centr_LAU, Lat_centr_LAU, all_of(clustering_variables)) %>%
    mutate(across(all_of(clustering_variables), function(x) x / Area_km2)) %>%
    mutate(across(all_of(clustering_variables),
                  function(x) (x - median(x, na.rm = TRUE)) /
                    (quantile(x, 0.75, na.rm = TRUE) - quantile(x, 0.25, na.rm = TRUE))))
  X <- as.matrix(CData[, clustering_variables])
  coords <- as.matrix(CData[, c("Lon_centr_LAU", "Lat_centr_LAU")])
  n <- nrow(X)

  D0 <- dist(X)
  wgs84 <- function(p1, p2) geosphere::distGeo(p1, p2, a = 6378137, f = 1 / 298.257223563)
  D1 <- as.dist(geosphere::distm(coords, fun = wgs84))
  stopifnot(attr(D0, "Size") == n, attr(D1, "Size") == n, all(is.finite(D0)), all(is.finite(D1)))

  list(area = area, include_milan = include_milan, n = n, sf = DPCM_red2,
       codes = as.character(CData$LAU_Code), X = X, coords = coords,
       D0_raw = D0, D1_raw = D1,
       D0 = D0 / max(D0), D1 = D1 / max(D1), wt = rep(1 / n, n))
}

# Ward-like tree with ClustGeo, as in 03_params_optim.R.
tree_at <- function(dat, alpha) {
  if (alpha == 0) return(hclustgeo(dat$D0, wt = dat$wt))
  hclustgeo(dat$D0, dat$D1, alpha = alpha, wt = dat$wt)
}

# Normalized proportions of explained pseudo-inertia (Chavent et al., 2018).
q_norm <- function(dat, alpha, K) {
  cr <- choicealpha(dat$D0, dat$D1, range.alpha = sort(unique(c(0, alpha, 1))),
                    K = K, wt = dat$wt, graph = FALSE)
  row <- which(abs(cr$range.alpha - alpha) < 1e-12)
  c(Q0 = cr$Q[row, 1], Q1 = cr$Q[row, 2], Q0norm = cr$Qnorm[row, 1], Q1norm = cr$Qnorm[row, 2])
}

# Share of municipalities that keep their cluster after the best one-to-one
# matching of the labels of two partitions with the same K (Hungarian-free:
# exhaustive search, fine for K <= 8).
matched_share <- function(a, b) {
  K <- max(length(unique(a)), length(unique(b)))
  tab <- table(factor(a, levels = 1:K), factor(b, levels = 1:K))
  perms <- function(v) if (length(v) <= 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  best <- max(vapply(perms(1:K), function(p) sum(tab[cbind(1:K, p)]), numeric(1)))
  best / length(a)
}
