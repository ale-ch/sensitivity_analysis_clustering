k_chunks <- list(
  part1 = 2:8,
  part2 = 9:15
)

for (part_name in names(k_chunks)) {
  k_sub <- k_chunks[[part_name]]
  k_range_str <- paste0("K = ", min(k_sub), " to K = ", max(k_sub))
  
  #dati_sub <- dati_mappa %>%
  #  filter(K_riga %in% paste0("K = ", k_sub)) %>%
  #  droplevels()
  
  dati_sub <- dati_mappa %>%
    filter(K_riga %in% paste0("K = ", k_sub)) %>%
    mutate(K_riga = droplevels(K_riga))
  
  p_multik_part <- ggplot(dati_sub) +
    geom_sf(aes(fill = ramo), linewidth = 0.025, colour = "#F5F3EF") +
    facet_grid(K_riga ~ Alpha_colonna, switch = "y") +
    scale_fill_manual(values = colori, labels = legenda, drop = FALSE, name = "Reference Branches (K = 15)") +
    labs(
      title = paste0("Multi-Scale Hierarchical Partitions (", k_range_str, ") — ", area_en),
      subtitle = paste0("Comparison between \u03b1 = 0 and optimal \u03b1* = ", format(optimal_alpha, digits = 4)),
      caption = "Note: Colors map to the 15 main branches of the \u03b1* dendrogram; native cluster IDs are preserved in output tables."
    ) +
    theme_void(base_size = 10.5) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold", size = 10.5, colour = "#183746"),
      strip.text.y.left = element_text(angle = 0, margin = margin(r = 6)),
      strip.background = element_rect(fill = "#F0F2F3", colour = NA),
      plot.title = element_text(face = "bold", size = 14, colour = "#183746"),
      plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 8)),
      plot.caption = element_text(hjust = 0, colour = "#687580", size = 8.5, margin = margin(t = 6)),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE))
  
  # Height scaled proportionally: ~2.1 inches per row + margins
  fig_height <- length(k_sub) * 2.1 + 1.8
  
  ggsave(
    file.path(output_dir, paste0("Mappe_alpha0_alphaottimo_", part_name, ".png")),
    p_multik_part, width = 10.5, height = fig_height, dpi = 250, bg = "white"
  )
}