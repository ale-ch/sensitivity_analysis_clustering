# Translate area parameter for English publication titles
area_en <- ifelse(params$area == "Lombardia", "Lombardy",
                  ifelse(params$area == "Italia", "Italy", params$area))

# Phase labels reflecting exact alpha
fase_K0_label <- "Step 1: Preliminary K0 (Socio-economic D0)"
fase_Kf_label <- paste0("Step 3: Final K* (Combined at \u03b1* = ", format(optimal_alpha, digits = 4), ")")

# 1. Preliminary K0 on D0
tree_D0 <- hclustgeo(D0 = D0, wt = rep(1/n, n))
diagnostica_K0 <- curva_gomito(tree_D0, alpha = 0, fase = fase_K0_label)
K0_automatico <- proponi_K(diagnostica_K0)
K0 <- if (params$k_selection_mode == "automatic") K0_automatico else as.integer(params$K0_manuale)
diagnostica_K0$selezionato <- diagnostica_K0$K == K0

# 2. Final K* at optimal alphas
tree_alpha_scelto <- hclustgeo(D0_std, D1_std, alpha = optimal_alpha, wt = wt)
diagnostica_K_finale <- curva_gomito(tree_alpha_scelto, alpha = optimal_alpha, fase = fase_Kf_label)
K_finale_automatico <- proponi_K(diagnostica_K_finale)
K <- kopt <- if (params$k_selection_mode == "automatic") {
  K_finale_automatico
} else as.integer(params$K_finale_manuale)
diagnostica_K_finale$selezionato <- diagnostica_K_finale$K == K

# Combine diagnostics and enforce left-to-right chronological facet order
diagnostiche_K <- dplyr::bind_rows(diagnostica_K0, diagnostica_K_finale) %>%
  mutate(fase = factor(fase, levels = c(fase_K0_label, fase_Kf_label)))

tagli_selezionati <- diagnostiche_K[diagnostiche_K$selezionato, c("fase", "K")]

# ==============================================================================
# Plot 1A: K Selection Elbow Curves
# ==============================================================================
p_selezione_K <- ggplot(diagnostiche_K, aes(K, W_norm)) +
  geom_segment(aes(x = 1, xend = max(K_candidati), y = 1, yend = 0),
               data = tagli_selezionati, inherit.aes = FALSE,
               linetype = 3, colour = "#9AA3A9", linewidth = 0.6) +
  geom_line(colour = "#365F7C", linewidth = 0.8) +
  geom_point(aes(shape = candidato), colour = "#365F7C", size = 2.2) +
  geom_vline(data = tagli_selezionati, aes(xintercept = K),
             colour = "#B46C45", linetype = 2, linewidth = 0.7) +
  facet_wrap(~ fase, ncol = 2) +
  scale_x_continuous(breaks = seq_len(max(K_candidati))) +
  scale_shape_manual(values = c(1, 16), guide = "none") +
  labs(
    title = paste("Choice of Optimal Number of Clusters (K) —", area_en),
    subtitle = "Vertical dashed line: selected K; Dotted chord: maximum-distance elbow reference",
    x = "Number of Clusters (K)",
    y = "Rescaled Within-Cluster Inertia"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", colour = "#183746", size = 11),
    plot.title = element_text(face = "bold", colour = "#183746"),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 10))
  )

ggsave(file.path(output_dir, "Selezione_K_gomiti.png"),
       p_selezione_K, width = 12, height = 5, dpi = 300, bg = "white")

# ==============================================================================
# Plot 1B: Alpha Selection Curves (Normalized Pseudo-Inertia)
# ==============================================================================
panel_qnorm_label <- "Normalized Explained Pseudo-Inertia"
panel_gap_label   <- "Absolute Difference (Criterion to Minimize)"

dati_alpha_plot <- curva_alpha_K0 %>%
  dplyr::select(alpha, Q0norm, Q1norm, gap_Qnorm) %>%
  pivot_longer(cols = -alpha, names_to = "statistica", values_to = "valore") %>%
  mutate(
    pannello = factor(
      if_else(statistica == "gap_Qnorm", panel_gap_label, panel_qnorm_label),
      levels = c(panel_qnorm_label, panel_gap_label)
    ),
    statistica = factor(statistica, levels = c("Q0norm", "Q1norm", "gap_Qnorm"))
  )

p_selezione_alpha <- ggplot(dati_alpha_plot, aes(alpha, valore, colour = statistica)) +
  geom_line(linewidth = 0.85) +
  facet_wrap(~ pannello, ncol = 2, scales = "free_y") +
  geom_vline(xintercept = optimal_alpha, colour = "#243746", linetype = 2, linewidth = 0.7) +
  scale_colour_manual(
    values = c(Q0norm = "#365F7C", Q1norm = "#B46C45", gap_Qnorm = "#527D67"),
    labels = c(
      Q0norm = expression(paste("Socio-economic (", tilde(Q)[D[0]], ")")),
      Q1norm = expression(paste("Spatial (", tilde(Q)[D[1]], ")")),
      gap_Qnorm = expression(paste("Absolute gap |", tilde(Q)[D[0]] - tilde(Q)[D[1]], "|"))
    )
  ) +
  labs(
    title = paste0("Selection of Spatial Mixing Parameter (\u03b1) at K0 = ", K0, " — ", area_en),
    subtitle = paste0("Grid search [0, 1] (step = ", params$alpha_step, ")  |  Selected \u03b1* = ", format(optimal_alpha, digits = 4)),
    x = expression(paste("Mixing Parameter (", alpha, ")")),
    y = "Normalized Pseudo-Inertia / Gap",
    colour = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 10.5),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", colour = "#183746", size = 11),
    plot.title = element_text(face = "bold", colour = "#183746"),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 10))
  )

ggsave(file.path(output_dir, "Selezione_alpha_Qnorm.png"),
       p_selezione_alpha, width = 12, height = 5, dpi = 300, bg = "white")

# ==============================================================================
# Plot 1C: Hierarchical Clustering Dendrograms
# ==============================================================================
disegna_dendrogrammi_selezione <- function() {
  op <- par(mfrow = c(1, 2), mar = c(2.5, 4.5, 3.5, 1.5), cex.main = 1.15, col.main = "#183746")
  on.exit(par(op))
  
  plot(tree_D0, labels = FALSE, hang = -1, xlab = "", ylab = "Aggregation Height",
       main = paste0(area_en, ": Socio-Economic D0 (K0 = ", K0, ")"))
  rect.hclust(tree_D0, k = K0, border = "#365F7C")
  
  plot(tree_alpha_scelto, labels = FALSE, hang = -1, xlab = "", ylab = "Aggregation Height",
       main = paste0(area_en, ": Combined (\u03b1* = ", format(optimal_alpha, digits = 4), ", K* = ", K, ")"))
  rect.hclust(tree_alpha_scelto, k = K, border = "#B46C45")
}

png(file.path(output_dir, "Selezione_K_dendrogrammi.png"), width = 3600, height = 1650, res = 300)
tryCatch(disegna_dendrogrammi_selezione(), finally = dev.off())