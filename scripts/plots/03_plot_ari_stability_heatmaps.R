if (params$area == "Lombardia") {
  source(file.path(base_path,"resources",  "scripts", "revision_analyses_new", "revision_helpers.R"))
  
  fig_dir <- if (exists("figures_path")) figures_path else file.path(output_path, "figures")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  ALPHA_STAR <- 0.067
  K_STAR     <- 5
  
  heat_theme <- theme_bw(base_size = 11) +
    theme(panel.grid       = element_blank(),
          axis.text        = element_text(size = 10),
          axis.title       = element_text(size = 11),
          legend.position  = "bottom",
          legend.title     = element_text(size = 11, vjust = 0.8),
          legend.text      = element_text(size = 10),
          legend.key.width = grid::unit(1.6, "cm"))
  
  ari_fill <- function(lower) {
    scale_fill_gradient2(low = "#B97572", mid = "#F3F2EF", high = "#365F7C",
                         midpoint = 0.5, limits = c(lower, 1), name = "ARI")
  }
  
  save_ari_fig <- function(p, name, width, height) {
    ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height, device = cairo_pdf)
    ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300, bg = "white")
  }
  
  L <- prepare_area(base_path, "Lombardia", include_milan = FALSE)
  
  # ---------------------------------------------------------------------------
  # 1. Local Sensitivity to K (3-7) and alpha (0.04-0.16)
  # ---------------------------------------------------------------------------
  alphas_nearby <- c(0.04, 0.067, 0.08, 0.10, 0.12, 0.14, 0.16)
  Ks_nearby     <- K_STAR + (-2:2)
  trees_nearby  <- setNames(lapply(alphas_nearby, function(a) tree_at(L, a)), alphas_nearby)
  baseline      <- cutree(trees_nearby[[as.character(ALPHA_STAR)]], K_STAR)
  
  ari_nearby <- expand.grid(alpha = alphas_nearby, K = Ks_nearby)
  ari_nearby$ARI <- mapply(
    function(a, k) mclust::adjustedRandIndex(baseline, cutree(trees_nearby[[as.character(a)]], k)),
    ari_nearby$alpha, ari_nearby$K
  )
  write.csv(ari_nearby, file.path(fig_dir, "ARI_compare_heatmap.csv"), row.names = FALSE)
  
  p_nearby <- ggplot(ari_nearby, aes(x = factor(alpha), y = factor(K), fill = ARI)) +
    geom_tile(colour = "white", linewidth = 0.35) +
    geom_tile(data = subset(ari_nearby, alpha == ALPHA_STAR & K == K_STAR),
              fill = NA, colour = "black", linewidth = 0.8) +
    geom_text(aes(label    = sprintf("%.2f", ARI),
                  colour   = ifelse(ARI > 0.65, "white", "#243746"),
                  fontface = ifelse(alpha == ALPHA_STAR & K == K_STAR, "bold", "plain")),
              size = 3.6) +
    scale_colour_identity() +
    ari_fill(0) +
    coord_equal() +
    labs(x = expression("Mixing parameter " * alpha),
         y = expression("Number of clusters " * italic(K))) +
    heat_theme
  
  save_ari_fig(p_nearby, "ARI_compare_heatmap", width = 8, height = 6.4)
  
  # ---------------------------------------------------------------------------
  # 2. Robustness With vs. Without Milan across K = 2-10 and alpha grid
  # ---------------------------------------------------------------------------
  if (isTRUE(params$run_milan_sensitivity)) {
    LM <- prepare_area(base_path, "Lombardia", include_milan = TRUE)
    alphas_milan <- c(0, ALPHA_STAR, seq(0.1, 1, 0.1))
    Ks_milan     <- 2:10
    ari_milan    <- expand.grid(alpha = alphas_milan, K = Ks_milan)
    ari_milan$ARI <- NA_real_
    
    for (a in alphas_milan) {
      tw <- tree_at(LM, a)
      to <- tree_at(L, a)
      for (k in Ks_milan) {
        pw <- setNames(cutree(tw, k), LM$codes)
        po <- setNames(cutree(to, k), L$codes)
        ari_milan$ARI[ari_milan$alpha == a & ari_milan$K == k] <- mclust::adjustedRandIndex(pw[names(po)], po)
      }
    }
    write.csv(ari_milan, file.path(fig_dir, "ARI_milan.csv"), row.names = FALSE)
    
    alpha_labels <- function(x) sub("\\.$", "", sub("0+$", "", sprintf("%.3f", as.numeric(x))))
    p_milan <- ggplot(ari_milan, aes(x = factor(alpha), y = factor(K, levels = rev(Ks_milan)), fill = ARI)) +
      geom_tile(colour = "white", linewidth = 0.35) +
      geom_tile(data = subset(ari_milan, abs(alpha - ALPHA_STAR) < 1e-9 & K == K_STAR),
                fill = NA, colour = "black", linewidth = 0.8) +
      geom_text(aes(label  = sprintf("%.3f", ARI),
                    colour = ifelse(ARI > 0.65 | ARI < -0.2, "white", "#243746")),
                size = 3) +
      scale_colour_identity() +
      scale_x_discrete(labels = alpha_labels) +
      ari_fill(min(0, ari_milan$ARI)) +
      coord_equal() +
      labs(x = expression("Mixing parameter " * alpha),
           y = expression("Number of clusters " * italic(K))) +
      heat_theme
    
    save_ari_fig(p_milan, "ARI_milan", width = 9, height = 7.6)
  }
}

