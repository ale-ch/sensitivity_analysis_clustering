fig_dir   <- if (exists("figures_path")) figures_path else file.path(output_path, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

area_code <- params$area
suffix    <- if (area_code == "Italia") "_ITA" else ""
alpha_val <- if (exists("optimal_alpha")) optimal_alpha else if (exists("alpha_ottimo")) alpha_ottimo else params$manual_alpha
k_final   <- if (exists("final_k")) final_k else if (exists("k_ottimo")) k_ottimo else params$manual_final_k

if (!exists("palette_multik")) {
  palette_multik <- setNames(
    c("#3475AB", "#E18B3C", "#3E9378", "#A56DA5", "#B9474E",
      "#60A4AD", "#A28E3D", "#5F6572", "#7B899E", "#B2A181",
      "#7F8B62", "#977D87", "#759593", "#A37958", "#5F7992"),
    as.character(1:15)
  )
}

# -----------------------------------------------------------------------------
# 1. Ward Dendrogram (combined D0 + D1 at optimal alpha)
# -----------------------------------------------------------------------------
if (!exists("treeD0D1")) {
  D0_use <- if (exists("D0_std")) D0_std else D0
  D1_use <- if (exists("D1_std")) D1_std else D1
  n_obs  <- attr(D0_use, "Size")
  treeD0D1 <- ClustGeo::hclustgeo(D0_use, D1_use, alpha = alpha_val, wt = rep(1 / n_obs, n_obs))
}

gruppi <- cutree(treeD0D1, k_final)
ordine <- unique(gruppi[treeD0D1$order])

plot_dendro <- function() {
  par(mar = c(3, 4, 1.5, 1))
  plot(treeD0D1, hang = -1, labels = FALSE, xlab = "", ylab = "Aggregation height", main = "", sub = "")
  rect.hclust(treeD0D1, k = k_final, border = unname(palette_multik[as.character(ordine)]))
  legend("topright",
         legend = paste0("C", seq_len(k_final)),
         fill   = unname(palette_multik[as.character(seq_len(k_final))]),
         border = NA, bty = "n", cex = 0.85)
}

png(file.path(fig_dir, paste0("dendrogram_plot", suffix, ".png")), width = 2400, height = 1800, res = 300)
plot_dendro()
dev.off()

cairo_pdf(file.path(fig_dir, paste0("dendrogram_plot", suffix, ".pdf")), width = 8, height = 6)
plot_dendro()
dev.off()

# -----------------------------------------------------------------------------
# 2. Elbow Plot (Step 1 K0 on D0 vs. Step 3 K* at optimal alpha)
# -----------------------------------------------------------------------------
if (exists("diagnostiche_K") && exists("tagli_selezionati")) {
  relabel_phase <- function(df) {
    df %>%
      mutate(fase = case_when(
        fase == "1. K0 su D0" ~ "Optimal K on socioeconomic distance matrix",
        fase == "3. K finale ad alpha scelto" ~ paste0("Optimal K at \u03b1 = ", alpha_val),
        TRUE ~ fase
      ))
  }
  
  diag_df <- relabel_phase(diagnostiche_K)
  cut_df  <- relabel_phase(tagli_selezionati)
  k_max_v <- max(diag_df$K, na.rm = TRUE)
  
  elbow_plot <- ggplot(diag_df, aes(K, W_norm)) +
    geom_segment(aes(x = 1, xend = k_max_v, y = 1, yend = 0),
                 data = cut_df, inherit.aes = FALSE,
                 linetype = 3, colour = "#9AA3A9") +
    geom_line(colour = "#365F7C", linewidth = 0.7) +
    geom_point(aes(shape = candidato), colour = "#365F7C", size = 1.8) +
    geom_vline(data = cut_df, aes(xintercept = K), colour = "#B46C45", linetype = 2) +
    facet_wrap(~ fase, ncol = 2) +
    scale_x_continuous(breaks = seq_len(k_max_v)) +
    scale_shape_manual(values = c(1, 16), guide = "none") +
    labs(x = "K", y = "Rescaled internal inertia") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold", size = 10.5))
  
  ggsave(file.path(fig_dir, paste0("elbow_plot", suffix, ".pdf")), elbow_plot,
         width = 10, height = 5.5, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0("elbow_plot", suffix, ".png")), elbow_plot,
         width = 10, height = 5.5, dpi = 300, bg = "white")
}

