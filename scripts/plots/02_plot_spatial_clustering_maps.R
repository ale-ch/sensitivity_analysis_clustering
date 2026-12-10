fig_dir   <- if (exists("figures_path")) figures_path else file.path(output_path, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

area_code <- params$area
alpha_val <- if (exists("optimal_alpha")) optimal_alpha else if (exists("alpha_ottimo")) alpha_ottimo else params$manual_alpha
K_CUTS    <- c(3, 5, 8, 15)

if (!exists("palette_multik")) {
  palette_multik <- setNames(
    c("#3475AB", "#E18B3C", "#3E9378", "#A56DA5", "#B9474E",
      "#60A4AD", "#A28E3D", "#5F6572", "#7B899E", "#B2A181",
      "#7F8B62", "#977D87", "#759593", "#A37958", "#5F7992"),
    as.character(1:15)
  )
}

D0_use <- if (exists("D0_std")) D0_std else D0
D1_use <- if (exists("D1_std")) D1_std else D1
n_obs  <- attr(D0_use, "Size")
wt_vec <- rep(1 / n_obs, n_obs)

if (!exists("tree_D0"))  tree_D0  <- ClustGeo::hclustgeo(D0_use, wt = wt_vec)
if (!exists("treeD0D1")) treeD0D1 <- ClustGeo::hclustgeo(D0_use, D1_use, alpha = alpha_val, wt = wt_vec)

if (area_code == "Lombardia") {
  lon_breaks   <- 9:11
  lat_breaks   <- seq(45, 46.5, 0.5)
  draw_borders <- TRUE
  fig_w <- 9; fig_h <- 9.4
  names_fig <- c(alpha0 = "NonGeoInform", alpha_star = "GeoInform")
} else {
  lon_breaks   <- c(8, 12, 16)
  lat_breaks   <- c(38, 42, 46)
  draw_borders <- FALSE
  fig_w <- 6; fig_h <- 8.6
  names_fig <- c(alpha0 = "NonGeoInformITA", alpha_star = "GeoInformITA")
}

map_multik <- function(sfdata, partitions) {
  long <- do.call(rbind, lapply(K_CUTS, function(K) {
    x <- sfdata[, "LAU_Code"]
    x$Cut     <- paste("K =", K)
    x$Cluster <- partitions[[paste0("K", K)]]
    x
  }))
  long$Cut     <- factor(long$Cut, levels = paste("K =", K_CUTS))
  long$Cluster <- factor(long$Cluster, levels = 1:15)
  
  ggplot(long) +
    geom_sf(aes(fill = Cluster),
            linewidth = if (draw_borders) 0.035 else 0,
            colour    = if (draw_borders) "#F5F3EF" else NA) +
    facet_wrap(~ Cut, ncol = 2) +
    scale_fill_manual(values = palette_multik, name = "Cluster", drop = FALSE) +
    scale_x_continuous(breaks = lon_breaks) +
    scale_y_continuous(breaks = lat_breaks) +
    labs(x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          strip.text       = element_text(size = 12),
          axis.text        = element_text(size = 10),
          axis.title       = element_text(size = 11),
          legend.position  = "bottom",
          legend.title     = element_text(size = 11),
          legend.text      = element_text(size = 10),
          panel.spacing    = grid::unit(0.9, "lines")) +
    guides(fill = guide_legend(nrow = 2))
}

trees_list <- list(alpha0 = tree_D0, alpha_star = treeD0D1)

for (case in names(trees_list)) {
  parts <- setNames(lapply(K_CUTS, function(K) cutree(trees_list[[case]], K)), paste0("K", K_CUTS))
  p <- map_multik(DPCM_red2, parts)
  
  ggsave(file.path(fig_dir, paste0(names_fig[[case]], ".pdf")), p,
         width = fig_w, height = fig_h, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(names_fig[[case]], ".png")), p,
         width = fig_w, height = fig_h, dpi = 300, bg = "white")
  
  csv <- data.frame(
    LAU_Code   = as.character(DPCM_red2$LAU_Code),
    LAU_Name   = DPCM_red2$LAU_Name,
    NUTS2_Name = DPCM_red2$NUTS2_Name,
    NUTS3_Name = DPCM_red2$NUTS3_Name,
    setNames(parts, paste0("K", K_CUTS))
  )
  write.csv(csv, file.path(fig_dir, paste0("partitions_", area_code, "_", case, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}