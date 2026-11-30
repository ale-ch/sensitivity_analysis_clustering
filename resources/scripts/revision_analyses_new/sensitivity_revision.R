###############################################################################
# Sensitivity of the Lombardy partition (Appendix A of the revised manuscript),
# computed on the specification of the paper: 12 variables, Milan excluded,
# municipal codes recoded, geodesic distances, n = 1,505.
#
# 1. ARI between the baseline partition (K = 5, alpha* = 0.067) and the
#    partitions at neighbouring values of K (3-7) and alpha (0.04-0.16)
#    -> ARI_compare_heatmap.pdf/.png
#    It replaces sensitivity_analysis/sensitivity_analysis.r, which relied on
#    scripts/utils/make_dataset.r: Milan included, 20 variables (also the
#    Revenues_* and Workers_* columns), Euclidean distances between coordinates
#    in degrees, n = 1,523. That configuration gives, e.g., ARI = 0.68 at
#    alpha = 0.10 and K = 5, against 0.570 on the specification of the paper
#    (the value reported in Section 5 and in Figure S2 of the Supplement).
# 2. ARI between the partitions obtained with and without Milan, K = 2-10,
#    alpha in {0, 0.067, 0.1, 0.2, ..., 1} -> ARI_milan.pdf/.png
#    It replaces milan_impact/milan_robustness_analysis.r, which did not recode
#    the municipal codes through Manually_matched_LAUs_Oct2023.xlsx (n = 1,494
#    instead of 1,505) and did not include alpha* in the grid.
# 3. The numbers quoted in Appendix A and in the reply to the referee.
#
# No title inside the images (the captions describe them).
# Usage, from the root of the repository:
#   Rscript scripts/revision_analyses/sensitivity_revision.R
# Running time: about 2 minutes.
###############################################################################

if (!exists("base_path")) base_path <- getwd()
source(file.path(base_path, "scripts", "revision_analyses", "revision_helpers.R"))
out_dir <- file.path(base_path, "output", "revision_figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ALPHA_STAR <- 0.067
K_STAR <- 5

heat_theme <- theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 11),
        legend.position = "bottom",
        legend.title = element_text(size = 11, vjust = 0.8),
        legend.text = element_text(size = 10),
        legend.key.width = grid::unit(1.6, "cm"))

ari_fill <- function(lower) {
  scale_fill_gradient2(low = "#B97572", mid = "#F3F2EF", high = "#365F7C",
                       midpoint = 0.5, limits = c(lower, 1), name = "ARI")
}

save_figure <- function(p, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height,
         device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = width, height = height,
         dpi = 300, bg = "white")
}

L  <- prepare_area(base_path, "Lombardia", include_milan = FALSE)
LM <- prepare_area(base_path, "Lombardia", include_milan = TRUE)
stopifnot(L$n == 1505, LM$n == 1506)

# ---------------------------------------------------------------- 1. nearby K and alpha
alphas_nearby <- c(0.04, 0.067, 0.08, 0.10, 0.12, 0.14, 0.16)
Ks_nearby <- K_STAR + (-2:2)
trees <- setNames(lapply(alphas_nearby, function(a) tree_at(L, a)), alphas_nearby)
baseline <- cutree(trees[[as.character(ALPHA_STAR)]], K_STAR)

ari_nearby <- expand.grid(alpha = alphas_nearby, K = Ks_nearby)
ari_nearby$ARI <- mapply(function(a, k) adjustedRandIndex(baseline, cutree(trees[[as.character(a)]], k)),
                         ari_nearby$alpha, ari_nearby$K)
write.csv(ari_nearby, file.path(out_dir, "ARI_compare_heatmap.csv"), row.names = FALSE)

p_nearby <- ggplot(ari_nearby, aes(x = factor(alpha), y = factor(K), fill = ARI)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_tile(data = subset(ari_nearby, alpha == ALPHA_STAR & K == K_STAR),
            fill = NA, colour = "black", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", ARI),
                colour = ifelse(ARI > 0.65, "white", "#243746"),
                fontface = ifelse(alpha == ALPHA_STAR & K == K_STAR, "bold", "plain")),
            size = 3.6) +
  scale_colour_identity() +
  ari_fill(0) +
  coord_equal() +
  labs(x = expression("Mixing parameter " * alpha), y = expression("Number of clusters " * italic(K))) +
  heat_theme
save_figure(p_nearby, "ARI_compare_heatmap", width = 8, height = 6.4)

# ---------------------------------------------------------------- 2. with vs without Milan
alphas_milan <- c(0, ALPHA_STAR, seq(0.1, 1, 0.1))
Ks_milan <- 2:10
ari_milan <- expand.grid(alpha = alphas_milan, K = Ks_milan)
ari_milan$ARI <- NA_real_
for (a in alphas_milan) {
  tw <- tree_at(LM, a)
  to <- tree_at(L, a)
  for (k in Ks_milan) {
    pw <- setNames(cutree(tw, k), LM$codes)
    po <- setNames(cutree(to, k), L$codes)
    ari_milan$ARI[ari_milan$alpha == a & ari_milan$K == k] <- adjustedRandIndex(pw[names(po)], po)
  }
}
write.csv(ari_milan, file.path(out_dir, "ARI_milan.csv"), row.names = FALSE)

alpha_labels <- function(x) sub("\\.$", "", sub("0+$", "", sprintf("%.3f", as.numeric(x))))
p_milan <- ggplot(ari_milan, aes(x = factor(alpha), y = factor(K, levels = rev(Ks_milan)), fill = ARI)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_tile(data = subset(ari_milan, abs(alpha - ALPHA_STAR) < 1e-9 & K == K_STAR),
            fill = NA, colour = "black", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.3f", ARI),
                colour = ifelse(ARI > 0.65 | ARI < -0.2, "white", "#243746")), size = 3) +
  scale_colour_identity() +
  scale_x_discrete(labels = alpha_labels) +
  ari_fill(min(0, ari_milan$ARI)) +
  coord_equal() +
  labs(x = expression("Mixing parameter " * alpha), y = expression("Number of clusters " * italic(K))) +
  heat_theme
save_figure(p_milan, "ARI_milan", width = 9, height = 7.6)

# ---------------------------------------------------------------- 3. numbers quoted in the text
cat("\n[1] ARI with the baseline (K = 5, alpha = 0.067):\n")
print(round(xtabs(ARI ~ K + alpha, ari_nearby), 3))
cat("\nShare of municipalities that keep their cluster at K = 5 (labels matched one to one):\n")
for (a in c(0.04, 0.08, 0.10)) {
  alt <- cutree(trees[[as.character(a)]], K_STAR)
  cat(sprintf("  alpha = %.2f: ARI = %.3f, share = %.3f\n", a, adjustedRandIndex(baseline, alt),
              matched_share(baseline, alt)))
}
cat("\n[2] ARI with vs without Milan:\n")
print(round(xtabs(ARI ~ K + alpha, ari_milan), 3))
mid <- subset(ari_milan, alpha > 0 & alpha < 1)
cat(sprintf("\nIntermediate alpha (%d cells): %.0f%% with ARI in [0.45, 0.85]; cells below 0.45:\n",
            nrow(mid), 100 * mean(mid$ARI >= 0.45 & mid$ARI <= 0.85)))
print(mid[mid$ARI < 0.45, ], row.names = FALSE)
