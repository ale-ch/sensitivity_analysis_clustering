###############################################################################
# Why the optimal mixing parameter is lower at the national scale
# (alpha* = 0.02 for Italy against 0.067 for Lombardy): the numbers quoted in
# Section 6.3 of the revised manuscript.
#
# For each area, on the specification of the main pipeline (prepare_area()):
#  - normalized proportions of explained pseudo-inertia at alpha*, K0 = 4;
#  - interquartile ranges of the densities (Lombardy / Italy);
#  - how much more extreme the standardized profile of Assago is nationally;
#  - maximum socioeconomic dissimilarity before the max-normalization;
#  - share of the largest cluster of the purely socioeconomic partition, K = 4;
#  - T0 / (T0 + T1), with T0 and T1 the total pseudo-inertia of normalized D0, D1;
#  - share of geographical pseudo-inertia explained by the purely geographical
#    partition into four clusters;
#  - normalized share of geographical pseudo-inertia at small alpha;
#  - rank (Spearman) correlation between socioeconomic and geographical
#    dissimilarities.
#
# Usage, from the root of the repository:
#   Rscript scripts/revision_analyses/alpha_scale_diagnostics.R
# Running time: 10-15 minutes (several trees on n = 7,900; about 5 GB of RAM).
###############################################################################

if (!exists("base_path")) base_path <- getwd()
source(file.path(base_path, "scripts", "revision_analyses", "revision_helpers.R"))

K0 <- 4
ALPHA_STAR <- c(Lombardia = 0.067, Italia = 0.02)
SMALL_ALPHA <- c(Lombardia = 0.02, Italia = 0.005)

densities <- function(dat) {
  df <- sf::st_drop_geometry(dat$sf)
  sapply(clustering_variables, function(v) df[[v]] / df$Area_km2)
}

diagnose <- function(area) {
  dat <- prepare_area(base_path, area)
  a_star <- ALPHA_STAR[[area]]
  a_small <- SMALL_ALPHA[[area]]
  cr <- choicealpha(dat$D0, dat$D1, range.alpha = c(0, a_small, a_star, 1),
                    K = K0, wt = dat$wt, graph = FALSE)
  row <- function(a) which(abs(cr$range.alpha - a) < 1e-12)
  tree0 <- tree_at(dat, 0)
  T0 <- inertdiss(dat$D0, wt = dat$wt)
  T1 <- inertdiss(dat$D1, wt = dat$wt)
  stopifnot(dat$sf$LAU_Name[dat$codes == "015011"] == "Assago")
  list(
    n = dat$n,
    Qnorm_star = cr$Qnorm[row(a_star), ],
    Qnorm1_small = cr$Qnorm[row(a_small), 2],
    Q1_geo = cr$Q[row(1), 2],
    largest_share_alpha0 = max(table(cutree(tree0, K0))) / dat$n,
    max_D0 = max(dat$D0_raw),
    T0_share = T0 / (T0 + T1),
    spearman = cor(as.vector(dat$D0_raw), as.vector(dat$D1_raw), method = "spearman"),
    iqr = apply(densities(dat), 2, IQR),
    assago_norm = sqrt(sum(dat$X[dat$codes == "015011", ]^2))
  )
}

res <- lapply(c(Lombardia = "Lombardia", Italia = "Italia"), diagnose)

for (area in names(res)) {
  r <- res[[area]]
  cat(sprintf("\n%s (n = %d, alpha* = %s)\n", area, r$n, ALPHA_STAR[[area]]))
  cat(sprintf("  Normalized explained pseudo-inertia at alpha*, K0 = 4: Q0norm = %.2f, Q1norm = %.2f\n",
              r$Qnorm_star[1], r$Qnorm_star[2]))
  cat(sprintf("  Q1norm at alpha = %s: %.2f\n", SMALL_ALPHA[[area]], r$Qnorm1_small))
  cat(sprintf("  Share of D1 pseudo-inertia explained by the alpha = 1 partition, K = 4: %.2f\n", r$Q1_geo))
  cat(sprintf("  Largest cluster of the alpha = 0 partition, K = 4: %.0f%% of the municipalities\n",
              100 * r$largest_share_alpha0))
  cat(sprintf("  Maximum socioeconomic dissimilarity (before normalization): %.1f\n", r$max_D0))
  cat(sprintf("  T0 / (T0 + T1): %.1f%%\n", 100 * r$T0_share))
  cat(sprintf("  Spearman correlation between D0 and D1: %.2f\n", r$spearman))
}
ratio <- res$Lombardia$iqr / res$Italia$iqr
cat(sprintf("\nIQR of the densities, Lombardy / Italy: from %.1f to %.1f\n", min(ratio), max(ratio)))
print(round(ratio, 2))
cat(sprintf("Norm of the standardized profile of Assago, Italy / Lombardy: %.1f\n",
            res$Italia$assago_norm / res$Lombardia$assago_norm))
