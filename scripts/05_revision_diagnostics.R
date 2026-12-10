source(file.path(base_path,"resources",  "scripts", "revision_analyses_new", "revision_helpers.R"))

diag_dir <- if (exists("figures_path")) figures_path else file.path(output_path, "figures")
dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(diag_dir, paste0("revision_diagnostics_", params$area, ".txt"))

sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

# 1. Appendix A summary metrics (Lombardy)
if (params$area == "Lombardia" && exists("ari_nearby")) {
  cat("\n[1] ARI with the baseline (K = 5, alpha = 0.067):\n")
  print(round(xtabs(ARI ~ K + alpha, ari_nearby), 3))
  
  cat("\nShare of municipalities keeping their cluster at K = 5 (one-to-one matched):\n")
  for (a in c(0.04, 0.08, 0.10)) {
    alt <- cutree(trees_nearby[[as.character(a)]], K_STAR)
    cat(sprintf("  alpha = %.2f: ARI = %.3f, share = %.3f\n",
                a, mclust::adjustedRandIndex(baseline, alt), matched_share(baseline, alt)))
  }
  
  if (exists("ari_milan")) {
    cat("\n[2] ARI with vs without Milan:\n")
    print(round(xtabs(ARI ~ K + alpha, ari_milan), 3))
    mid <- subset(ari_milan, alpha > 0 & alpha < 1)
    cat(sprintf("\nIntermediate alpha (%d cells): %.0f%% with ARI in [0.45, 0.85]; cells below 0.45:\n",
                nrow(mid), 100 * mean(mid$ARI >= 0.45 & mid$ARI <= 0.85)))
    print(mid[mid$ARI < 0.45, ], row.names = FALSE)
  }
}

# 2. Section 6.3 cross-scale diagnostics (Lombardy vs. Italy)
if (isTRUE(params$run_scale_diagnostics)) {
  K0          <- 4
  ALPHA_STAR  <- c(Lombardia = 0.067, Italia = 0.02)
  SMALL_ALPHA <- c(Lombardia = 0.02,  Italia = 0.005)
  
  densities <- function(dat) {
    df <- sf::st_drop_geometry(dat$sf)
    sapply(clustering_variables, function(v) df[[v]] / df$Area_km2)
  }
  
  diagnose <- function(area) {
    dat     <- prepare_area(base_path, area)
    a_star  <- ALPHA_STAR[[area]]
    a_small <- SMALL_ALPHA[[area]]
    cr      <- ClustGeo::choicealpha(dat$D0, dat$D1, range.alpha = c(0, a_small, a_star, 1),
                                     K = K0, wt = dat$wt, graph = FALSE)
    row_idx <- function(a) which(abs(cr$range.alpha - a) < 1e-12)
    tree0   <- tree_at(dat, 0)
    T0      <- ClustGeo::inertdiss(dat$D0, wt = dat$wt)
    T1      <- ClustGeo::inertdiss(dat$D1, wt = dat$wt)
    stopifnot(dat$sf$LAU_Name[dat$codes == "015011"] == "Assago")
    
    list(
      n                    = dat$n,
      Qnorm_star           = cr$Qnorm[row_idx(a_star), ],
      Qnorm1_small         = cr$Qnorm[row_idx(a_small), 2],
      Q1_geo               = cr$Q[row_idx(1), 2],
      largest_share_alpha0 = max(table(cutree(tree0, K0))) / dat$n,
      max_D0               = max(dat$D0_raw),
      T0_share             = T0 / (T0 + T1),
      spearman             = cor(as.vector(dat$D0_raw), as.vector(dat$D1_raw), method = "spearman"),
      iqr                  = apply(densities(dat), 2, IQR),
      assago_norm          = sqrt(sum(dat$X[dat$codes == "015011", ]^2))
    )
  }
  
  res <- lapply(c(Lombardia = "Lombardia", Italia = "Italia"), diagnose)
  for (area in names(res)) {
    r <- res[[area]]
    cat(sprintf("\n%s (n = %d, alpha* = %s)\n", area, r$n, ALPHA_STAR[[area]]))
    cat(sprintf("  Normalized explained pseudo-inertia at alpha*, K0 = 4: Q0norm = %.2f, Q1norm = %.2f\n",
                r$Qnorm_star[1], r$Qnorm_star[2]))
    cat(sprintf("  Q1norm at alpha = %s: %.2f\n", SMALL_ALPHA[[area]], r$Qnorm1_small))
    cat(sprintf("  Share of D1 pseudo-inertia explained by alpha = 1 partition, K = 4: %.2f\n", r$Q1_geo))
    cat(sprintf("  Largest cluster of alpha = 0 partition, K = 4: %.0f%% of municipalities\n",
                100 * r$largest_share_alpha0))
    cat(sprintf("  Maximum socioeconomic dissimilarity (before normalization): %.1f\n", r$max_D0))
    cat(sprintf("  T0 / (T0 + T1): %.1f%%\n", 100 * r$T0_share))
    cat(sprintf("  Spearman correlation between D0 and D1: %.2f\n", r$spearman))
  }
  ratio <- res$Lombardia$iqr / res$Italia$iqr
  cat(sprintf("\nIQR of densities, Lombardy / Italy: from %.1f to %.1f\n", min(ratio), max(ratio)))
  print(round(ratio, 2))
  cat(sprintf("Norm of standardized profile of Assago, Italy / Lombardy: %.1f\n",
              res$Italia$assago_norm / res$Lombardia$assago_norm))
}