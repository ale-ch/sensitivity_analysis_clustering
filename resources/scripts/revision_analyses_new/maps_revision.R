###############################################################################
# Cluster maps of the revised manuscript (Figures 5-8)
#
#   Figure 5  NonGeoInform     Lombardy, alpha = 0
#   Figure 6  GeoInform        Lombardy, alpha* = 0.067
#   Figure 7  NonGeoInformITA  Italy,    alpha = 0
#   Figure 8  GeoInformITA     Italy,    alpha* = 0.02
#
# Each figure shows the cuts K = 3, 5, 8, 15 of the same Ward-like tree, with
# the cluster numbers returned by cutree() and the "sobria" palette of the
# replication package, so that the colours named in the text do not change.
# Milan is excluded from the Lombardy clustering and left blank on those maps.
# No title or subtitle inside the images: alpha and K are given in the captions
# (the previous version of GeoInform.png reported alpha = 0.67 by mistake).
#
# The values of alpha* are those selected by the main pipeline
# (scripts/replication_package/03_params_optim.R, criterion min |Q0norm - Q1norm|
# at K0 = 4): 0.067 for Lombardy (step 0.001), 0.02 for Italy (step 0.005).
#
# Usage, from the root of the repository:
#   Rscript scripts/revision_analyses/maps_revision.R
# Output: output/revision_figures/*.pdf, *.png and the partitions as CSV.
# Running time: about 1 minute for Lombardy, 5-10 minutes for Italy
# (n = 7,900; about 4 GB of RAM).
###############################################################################

if (!exists("base_path")) base_path <- getwd()
source(file.path(base_path, "scripts", "revision_analyses", "revision_helpers.R"))
out_dir <- file.path(base_path, "output", "revision_figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ALPHA_STAR <- c(Lombardia = 0.067, Italia = 0.02)
K_CUTS <- c(3, 5, 8, 15)

palette_multik <- setNames(c("#3475AB", "#E18B3C", "#3E9378", "#A56DA5", "#B9474E",
                             "#60A4AD", "#A28E3D", "#5F6572", "#7B899E", "#B2A181",
                             "#7F8B62", "#977D87", "#759593", "#A37958", "#5F7992"),
                           as.character(1:15))

map_multik <- function(sfdata, partitions, lon_breaks, lat_breaks, borders = TRUE) {
  long <- do.call(rbind, lapply(K_CUTS, function(K) {
    x <- sfdata[, "LAU_Code"]
    x$Cut <- paste("K =", K)
    x$Cluster <- partitions[[paste0("K", K)]]
    x
  }))
  long$Cut <- factor(long$Cut, levels = paste("K =", K_CUTS))
  long$Cluster <- factor(long$Cluster, levels = 1:15)
  # Municipal borders only where they remain visible at print size (Lombardy);
  # with 7,900 municipalities they would cover the colours of the national maps.
  ggplot(long) +
    geom_sf(aes(fill = Cluster), linewidth = if (borders) 0.035 else 0,
            colour = if (borders) "#F5F3EF" else NA) +
    facet_wrap(~ Cut, ncol = 2) +
    scale_fill_manual(values = palette_multik, name = "Cluster", drop = FALSE) +
    scale_x_continuous(breaks = lon_breaks) +
    scale_y_continuous(breaks = lat_breaks) +
    labs(x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          strip.text = element_text(size = 12),
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 11),
          legend.position = "bottom",
          legend.title = element_text(size = 11),
          legend.text = element_text(size = 10),
          panel.spacing = grid::unit(0.9, "lines")) +
    guides(fill = guide_legend(nrow = 2))
}

save_figure <- function(p, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height,
         device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = width, height = height,
         dpi = 300, bg = "white")
}

run_area <- function(area, names_fig, lon_breaks, lat_breaks, width, height, borders = TRUE) {
  dat <- prepare_area(base_path, area)
  cat(area, ": n =", dat$n, "\n")
  for (case in c("alpha0", "alpha_star")) {
    alpha <- if (case == "alpha0") 0 else ALPHA_STAR[[area]]
    tree <- tree_at(dat, alpha)
    parts <- setNames(lapply(K_CUTS, function(K) cutree(tree, K)), paste0("K", K_CUTS))
    for (K in K_CUTS) cat(sprintf("  alpha = %.3f, K = %2d: sizes %s\n", alpha, K,
                                  paste(table(parts[[paste0("K", K)]]), collapse = " ")))
    p <- map_multik(dat$sf, parts, lon_breaks, lat_breaks, borders)
    save_figure(p, names_fig[[case]], width, height)
    csv <- data.frame(LAU_Code = dat$codes, LAU_Name = dat$sf$LAU_Name,
                      NUTS2_Name = dat$sf$NUTS2_Name, NUTS3_Name = dat$sf$NUTS3_Name,
                      setNames(parts, paste0("K", K_CUTS)))
    write.csv(csv, file.path(out_dir, paste0("partitions_", area, "_", case, ".csv")),
              row.names = FALSE, fileEncoding = "UTF-8")
  }
}

run_area("Lombardia", c(alpha0 = "NonGeoInform", alpha_star = "GeoInform"),
         lon_breaks = 9:11, lat_breaks = seq(45, 46.5, 0.5), width = 9, height = 9.4)
run_area("Italia", c(alpha0 = "NonGeoInformITA", alpha_star = "GeoInformITA"),
         lon_breaks = c(8, 12, 16), lat_breaks = c(38, 42, 46), width = 6, height = 8.6,
         borders = FALSE)
