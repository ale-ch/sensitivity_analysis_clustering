# Translate area parameter for English publication titles
area_en <- ifelse(params$area == "Lombardia", "Lombardy",
                  ifelse(params$area == "Italia", "Italy", params$area))

# ==============================================================================
# Plot 4A: Pairwise Linear Correlation Matrix
# ==============================================================================
corr_df <- CData[, -c(1:6)] %>%
  sf::st_drop_geometry() %>%
  cor(use = "pairwise.complete.obs") %>%
  reshape2::melt(na.rm = TRUE) %>%
  rename(Var1 = Var1, Var2 = Var2, r = value) %>%
  mutate(
    Label1 = gsub("_", " ", as.character(Var1)),
    Label2 = gsub("_", " ", as.character(Var2)),
    Label1 = factor(Label1, levels = unique(Label1)),
    Label2 = factor(Label2, levels = unique(Label2))
  )

p_corr <- ggplot(corr_df, aes(x = Label2, y = Label1, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  coord_fixed() +
  geom_text(aes(label = sprintf("%.2f", r),
                colour = ifelse(abs(r) > 0.65, "white", "#243746")), size = 2.8) +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#B97572", mid = "#F3F2EF", high = "#365F7C",
                       midpoint = 0, limits = c(-1, 1), name = "Correlation (r)") +
  labs(
    title = paste("Linear Correlation Among Lockdown Fragility Variables —", area_en),
    subtitle = "Pairwise Pearson correlation coefficients across standardized clustering indicators",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, colour = "#183746"),
    axis.text.y = element_text(colour = "#183746"),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold", colour = "#183746", size = 13),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 10))
  )

ggsave(file.path(output_dir, "CorrMat.png"),
       p_corr, width = 11, height = 9.5, dpi = 300, bg = "white")

# ==============================================================================
# Plot 4B: Ordered Dissimilarity Matrix Heatmaps (D0 and D1)
# ==============================================================================
f1 <- factoextra::fviz_dist(
  DMat,
  gradient = list(low = "#EDF2F3", mid = "#8FB4C1", high = "#183746"),
  show_labels = FALSE
) +
  labs(
    title = paste("Socio-Economic Dissimilarity Matrix (D0) —", area_en),
    subtitle = "Ordered pairwise Euclidean distances across standardized variables",
    fill = "Euclidean\nDistance"
  ) +
  theme(
    plot.title = element_text(face = "bold", colour = "#183746", size = 13),
    plot.subtitle = element_text(colour = "#4A5D68")
  )

ggsave(file.path(output_dir, "D0_mat.png"),
       f1, width = 9, height = 8, dpi = 300, bg = "white")

f2 <- factoextra::fviz_dist(
  DMat_geo,
  gradient = list(low = "#EDF2F3", mid = "#8FB4C1", high = "#183746"),
  show_labels = FALSE
) +
  labs(
    title = paste("Spatial Dissimilarity Matrix (D1) —", area_en),
    subtitle = "Ordered pairwise WGS84 ellipsoidal geodesic distances between centroids",
    fill = "Geodesic\nDistance (m)"
  ) +
  theme(
    plot.title = element_text(face = "bold", colour = "#183746", size = 13),
    plot.subtitle = element_text(colour = "#4A5D68")
  )

ggsave(file.path(output_dir, "D1_mat.png"),
       f2, width = 9, height = 8, dpi = 300, bg = "white")

# ==============================================================================
# Plot 4C: Spatial Distribution of Average Municipal Distances
# ==============================================================================
colori_continui <- c("#EDF2F3", "#8FB4C1", "#2D607A")

p_avg0 <- ggplot(DPCM_red2) +
  geom_sf(aes(fill = AvgDist_D0), colour = NA) +
  scale_fill_gradientn(
    colours = colori_continui,
    name = "Mean Euclidean Distance",
    labels = scales::label_number(accuracy = 0.1)
  ) +
  labs(
    title = paste("Mean Socio-Economic Dissimilarity (D0) —", area_en),
    subtitle = "Average standardized Euclidean distance from each municipality to all others"
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.key.width = unit(1.5, "cm"),
    plot.title = element_text(face = "bold", colour = "#183746", size = 13.5),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 8)),
    plot.margin = margin(12, 12, 12, 12)
  )

ggsave(file.path(output_dir, "AvgDist_D0.png"),
       p_avg0, width = 10, height = 7.5, dpi = 300, bg = "white")

p_avg1 <- ggplot(DPCM_red2) +
  geom_sf(aes(fill = AvgDist_D1), colour = NA) +
  scale_fill_gradientn(
    colours = colori_continui,
    name = "Mean Geodesic Distance (m)",
    labels = scales::label_comma()
  ) +
  labs(
    title = paste("Mean Geographical Distance (D1) —", area_en),
    subtitle = "Average WGS84 ellipsoidal geodesic distance between municipal centroids"
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.key.width = unit(1.5, "cm"),
    plot.title = element_text(face = "bold", colour = "#183746", size = 13.5),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 8)),
    plot.margin = margin(12, 12, 12, 12)
  )

ggsave(file.path(output_dir, "AvgDist_D1.png"),
       p_avg1, width = 10, height = 7.5, dpi = 300, bg = "white")