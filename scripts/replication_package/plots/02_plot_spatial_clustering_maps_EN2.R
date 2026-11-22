# Translate area parameter for English publication titles
area_en <- ifelse(params$area == "Lombardia", "Lombardy",
                  ifelse(params$area == "Italia", "Italy", params$area))

# Exact assignment across K clusters (up to 15) using dynamic programming.
# Used solely to harmonize map colors without altering clustering assignments.
abbina_colori <- function(riferimento, altra, k = 8L) {
  tab <- table(factor(riferimento, levels = seq_len(k)),
               factor(altra, levels = seq_len(k)))
  ultimo <- 2^k - 1L
  score <- rep(-Inf, ultimo + 1L)
  score[1L] <- 0
  precedente <- scelto <- integer(ultimo + 1L)
  for (mask in 0:(ultimo - 1L)) {
    if (!is.finite(score[mask + 1L])) next
    usati <- as.integer(intToBits(mask))[seq_len(k)]
    riga <- sum(usati) + 1L
    for (col in which(usati == 0L)) {
      nuovo <- bitwOr(as.integer(mask), bitwShiftL(1L, col - 1L))
      valore <- score[mask + 1L] + tab[riga, col]
      if (valore > score[nuovo + 1L]) {
        score[nuovo + 1L] <- valore
        precedente[nuovo + 1L] <- mask
        scelto[nuovo + 1L] <- col
      }
    }
  }
  mappa <- integer(k)
  mask <- ultimo
  for (riga in k:1L) {
    mappa[scelto[mask + 1L]] <- riga
    mask <- precedente[mask + 1L]
  }
  list(etichette = unname(mappa[altra]), mappa = mappa)
}

# ==============================================================================
# 1. Define Reference Alpha Specifications & Trees
# ==============================================================================
casi <- data.frame(
  caso = c("alpha0", "optimal_alpha", "alpha010", "alpha1"),
  alpha = c(0, optimal_alpha, params$manual_alpha, 1),
  stringsAsFactors = FALSE
)
casi$pannello <- c(
  "\u03b1 = 0 (Socio-economic only)",
  paste0("\u03b1* = ", format(optimal_alpha, digits = 4), " (",
         ifelse(params$alpha_selection_mode == "automatic", "Optimal", "Selected"),
         " at K0 = ", K0, ")"),
  paste0("\u03b1 = ", format(params$manual_alpha, nsmall = 2), " (Reference)"),
  "\u03b1 = 1 (Spatial only)"
)
casi$K <- K
casi$K0_scelta_alpha <- K0
casi$criterio_alpha <- params$alpha_criterion

alberi <- vector("list", nrow(casi))
names(alberi) <- casi$caso
partizioni <- data.frame(id_osservazione = seq_len(n),
                         LAU_Code = as.character(DPCM_red2$LAU_Code))

for (i in seq_len(nrow(casi))) {
  alberi[[i]] <- if (abs(casi$alpha[i] - optimal_alpha) < 1e-15) {
    tree_alpha_scelto
  } else {
    hclustgeo(D0_std, D1_std, alpha = casi$alpha[i], wt = rep(1/n, n))
  }
  partizioni[[casi$caso[i]]] <- cutree(alberi[[i]], K)
  stopifnot(length(unique(partizioni[[casi$caso[i]]])) == K)
}

treeD0D1          <- alberi$optimal_alpha
treeD0D1_alpha010 <- alberi$alpha010
treeD0D1_alpha0   <- alberi$alpha0
treeD0D1_alpha1   <- alberi$alpha1

DPCM_red2$D0_P_Kfinale          <- partizioni$alpha0
DPCM_red2$D0D1_P_Kfinale        <- partizioni$optimal_alpha
DPCM_red2$D0D1_P_Kfinale_alpha010 <- partizioni$alpha010
DPCM_red2$D0_P8                 <- cutree(tree_D0, 8L)
DPCM_red2$D0D1_P8               <- cutree(treeD0D1, 8L)
DPCM_red2$D0D1_P8_alpha010      <- cutree(treeD0D1_alpha010, 8L)

# ==============================================================================
# 2. Harmonize Colors & Assemble Spatial Dataframe
# ==============================================================================
partizioni_colori <- partizioni[c("id_osservazione", "LAU_Code")]
abbinamenti <- list()

for (i in seq_len(nrow(casi))) {
  nm <- casi$caso[i]
  ab <- if (nm == "optimal_alpha") {
    list(etichette = partizioni[[nm]], mappa = seq_len(K))
  } else {
    abbina_colori(partizioni$optimal_alpha, partizioni[[nm]], K)
  }
  partizioni_colori[[nm]] <- ab$etichette
  abbinamenti[[nm]] <- data.frame(caso = nm,
                                  etichetta_originale = seq_len(K),
                                  etichetta_colore = ab$mappa)
  stopifnot(setequal(ab$mappa, seq_len(K)))
}
abbinamenti <- dplyr::bind_rows(abbinamenti)

Data_clusters <- DPCM_red2
for (nm in casi$caso) {
  Data_clusters[[paste0(nm, "_originale")]] <- partizioni[[nm]]
  Data_clusters[[nm]] <- partizioni_colori[[nm]]
}

milano_fuori_stima <- study_area == "Lombardia" && !include_milan
if (milano_fuori_stima) {
  Milano <- DPCM_prima_Milano %>% filter(LAU_Code == "015146")
  stopifnot(nrow(Milano) >= 1L)
  Milano$id_osservazione <- n + seq_len(nrow(Milano))
  for (nm in casi$caso) {
    Milano[[paste0(nm, "_originale")]] <- K + 1L
    Milano[[nm]] <- K + 1L
  }
  Milano$D0_P_Kfinale <- Milano$D0D1_P_Kfinale <- Milano$D0D1_P_Kfinale_alpha010 <- K + 1L
  Milano$D0_P8 <- Milano$D0D1_P8 <- Milano$D0D1_P8_alpha010 <- 9L
  Data_clusters <- dplyr::bind_rows(Data_clusters, Milano)
}

n_colori <- K + as.integer(milano_fuori_stima)
available_palettes <- list(
  sobria = c("#3475AB", "#E18B3C", "#3E9378", "#A56DA5",
             "#B9474E", "#60A4AD", "#A28E3D", "#5F6572",
             "#7B899E", "#B2A181", "#7F8B62", "#977D87", "#759593", "#A37958", "#5F7992"),
  pastello = c("#8BA9C4", "#D4AA84", "#9BB7A6", "#BAA7C4",
               "#C99196", "#94B9BC", "#C3B984", "#A6ABB3",
               "#A3B2C6", "#C8B99B", "#AFB995", "#C3A8B2", "#AAC5C2", "#C6AB91", "#94AFC4")
)

multi_k_palette <- setNames(available_palettes[[params$map_palette]], as.character(1:15))
cluster_palette <- unname(multi_k_palette[as.character(seq_len(K))])
if (milano_fuori_stima) cluster_palette <- c(cluster_palette, "#14212B")
cluster_palette <- setNames(cluster_palette, as.character(seq_len(n_colori)))

legenda_cluster <- paste0("C", seq_len(n_colori))
if (milano_fuori_stima) legenda_cluster[K + 1L] <- paste0("C", K + 1L, ": Milan (excluded)")
nomi_pannelli <- setNames(casi$pannello, casi$caso)

# ==============================================================================
# Plot 2A: Main 4-Panel Map (Alpha 0, Optimal, Reference, 1)
# ==============================================================================
Mappe <- Data_clusters %>%
  dplyr::select(id_osservazione, LAU_Code, all_of(casi$caso)) %>%
  tidyr::pivot_longer(cols = all_of(casi$caso), names_to = "caso", values_to = "Cluster") %>%
  mutate(Pannello = factor(unname(nomi_pannelli[caso]), levels = casi$pannello),
         Cluster = factor(Cluster, levels = seq_len(n_colori)))

subtitle_4panel <- if (milano_fuori_stima) {
  paste0("Partition size K* = ", K, " (Milan shown separately as C", K + 1L, ")")
} else {
  paste0("Partition size K* = ", K, " (all municipalities included in estimation)")
}

p_mappe <- ggplot(Mappe) +
  geom_sf(aes(fill = Cluster), linewidth = 0.045, colour = "#F5F3EF") +
  facet_wrap(~ Pannello, ncol = 2) +
  scale_fill_manual(values = cluster_palette, labels = legenda_cluster, drop = FALSE, name = "Cluster") +
  labs(
    title = paste("Spatially Constrained Ward Clustering —", area_en),
    subtitle = subtitle_4panel,
    caption = "Note: Cluster colors are harmonized to the optimal \u03b1* partition via maximum overlap; native labels are preserved."
  ) +
  theme_void(base_size = 11.5) +
  theme(
    legend.position = "bottom",
    legend.key.height = grid::unit(0.45, "cm"),
    strip.text = element_text(face = "bold", colour = "#183746", size = 11.5, margin = margin(b = 6)),
    plot.title = element_text(face = "bold", colour = "#183746", size = 15),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 10)),
    plot.caption = element_text(colour = "#687580", hjust = 0, size = 9, margin = margin(t = 8)),
    plot.margin = margin(12, 12, 12, 12)
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

ggsave(file.path(output_dir, "Mappe_quattro_alpha.png"),
       p_mappe, width = 12, height = 10.5, dpi = 300, bg = "white")

# ==============================================================================
# Plot 2B: 28-Panel Multi-K Map (K = 2 to K = 15)
# ==============================================================================
K_confronto <- 2:15
Casi_multik <- data.frame(
  K = rep(K_confronto, each = 2L),
  caso = rep(c("alpha0", "optimal_alpha"), length(K_confronto)),
  alpha = rep(c(0, optimal_alpha), length(K_confronto)),
  stringsAsFactors = FALSE
)
Casi_multik$campo <- paste0(Casi_multik$caso, "_K", Casi_multik$K)

Partizioni_multik_confronto <- partizioni[c("id_osservazione", "LAU_Code")]
Colori_multik_confronto <- Partizioni_multik_confronto
Abbinamento_colori_multik <- Dimensioni_multik_lista <- ARI_multik_lista <- list()
riferimento_15 <- cutree(treeD0D1, k = 15L)

for (kk in K_confronto) {
  g0 <- cutree(treeD0D1_alpha0, k = kk)
  gs <- cutree(treeD0D1, k = kk)
  rami <- vapply(seq_len(kk), function(gr) {
    as.integer(which.max(table(factor(riferimento_15[gs == gr], levels = 1:15))))
  }, integer(1))
  stopifnot(!anyDuplicated(rami))
  ab0 <- abbina_colori(gs, g0, kk)
  for (cc in c("alpha0", "optimal_alpha")) {
    campo <- paste0(cc, "_K", kk)
    gruppi <- if (cc == "alpha0") g0 else gs
    mappa_rami <- if (cc == "alpha0") rami[ab0$mappa] else rami
    Partizioni_multik_confronto[[campo]] <- gruppi
    Colori_multik_confronto[[campo]] <- unname(mappa_rami[gruppi])
    Abbinamento_colori_multik[[length(Abbinamento_colori_multik) + 1L]] <- data.frame(
      K = kk, caso = cc, cluster_nativo = seq_len(kk), ramo_colore = mappa_rami)
    Dimensioni_multik_lista[[length(Dimensioni_multik_lista) + 1L]] <- data.frame(
      caso = cc, alpha = if (cc == "alpha0") 0 else optimal_alpha, K = kk,
      cluster = seq_len(kk),
      n_comuni = as.integer(table(factor(gruppi, levels = seq_len(kk)))),
      ramo_colore = mappa_rami)
  }
  ARI_multik_lista[[length(ARI_multik_lista) + 1L]] <- data.frame(
    K = kk, alpha_0 = 0, optimal_alpha = optimal_alpha, n_comuni = n,
    ARI = mclust::adjustedRandIndex(g0, gs))
}

Abbinamento_colori_multik <- bind_rows(Abbinamento_colori_multik)
Abbinamento_colori_multik$colore_hex <- unname(multi_k_palette[as.character(Abbinamento_colori_multik$ramo_colore)])
Dimensioni_multik <- bind_rows(Dimensioni_multik_lista)
ARI_multik <- bind_rows(ARI_multik_lista)
stopifnot(nrow(Casi_multik) == 28L, all(Dimensioni_multik$n_comuni > 0))

dati_mappa <- Data_clusters %>% dplyr::select(id_osservazione, LAU_Code)
n_extra <- nrow(dati_mappa) - n
for (campo in Casi_multik$campo) {
  dati_mappa[[campo]] <- c(Colori_multik_confronto[[campo]], rep(16L, n_extra))
}

k_pannelli_multik     <- setNames(Casi_multik$K, Casi_multik$campo)
alpha_pannelli_multik <- setNames(Casi_multik$caso, Casi_multik$campo)
n_color <- 15L + as.integer(milano_fuori_stima)
colori <- unname(multi_k_palette[as.character(1:15)])
if (milano_fuori_stima) colori <- c(colori, "#14212B")
names(colori) <- as.character(seq_len(n_color))

legenda <- paste0("B", 1:15)
if (milano_fuori_stima) legenda <- c(legenda, "Milan (excluded)")

dati_mappa <- dati_mappa %>%
  pivot_longer(cols = all_of(Casi_multik$campo), names_to = "campo", values_to = "ramo") %>%
  mutate(
    K_riga = factor(unname(k_pannelli_multik[campo]), levels = K_confronto, labels = paste0("K = ", K_confronto)),
    Alpha_colonna = factor(
      unname(alpha_pannelli_multik[campo]),
      levels = c("alpha0", "optimal_alpha"),
      labels = c("\u03b1 = 0 (Socio-economic only)", paste0("\u03b1* = ", format(optimal_alpha, digits = 4), " (Spatially constrained)"))
    ),
    ramo = factor(ramo, levels = seq_len(n_color))
  )

p_multik <- ggplot(dati_mappa) +
  geom_sf(aes(fill = ramo), linewidth = 0.025, colour = "#F5F3EF") +
  facet_grid(K_riga ~ Alpha_colonna, switch = "y") +
  scale_fill_manual(values = colori, labels = legenda, drop = FALSE, name = "Reference Branches (K = 15)") +
  labs(
    title = paste("Multi-Scale Hierarchical Partitions (K = 2 to K = 15) —", area_en),
    subtitle = paste0("Comparison between \u03b1 = 0 and optimal \u03b1* = ", format(optimal_alpha, digits = 4)),
    caption = "Note: Colors map to the 15 main branches of the \u03b1* dendrogram; native cluster IDs are preserved in output tables."
  ) +
  theme_void(base_size = 10.5) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 10.5, colour = "#183746"),
    strip.text.y.left = element_text(angle = 0, margin = margin(r = 6)),
    strip.background = element_rect(fill = "#F0F2F3", colour = NA),
    plot.title = element_text(face = "bold", size = 15, colour = "#183746"),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 10)),
    plot.caption = element_text(hjust = 0, colour = "#687580", size = 9, margin = margin(t = 8)),
    plot.margin = margin(12, 12, 12, 12)
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

ggsave(file.path(output_dir, "Mappe_alpha0_alphaottimo_K2_K15.png"),
       p_multik, width = 11, height = 42, dpi = 200, bg = "white")

# ==============================================================================
# Plot 2C: Normalized Suspended Sector Variables Map
# ==============================================================================
variabili_sei <- c("Local_Units_Industry_Suspended", "Value_Added_Industry_Suspended",
                   "Employed_Industry_Suspended", "Local_Units_Services_Suspended",
                   "Value_Added_Services_Suspended", "Employed_Services_Suspended")
etichette_sei <- c("Industry: Suspended Local Units", "Industry: Suspended Value Added",
                   "Industry: Suspended Employment", "Services: Suspended Local Units",
                   "Services: Suspended Value Added", "Services: Suspended Employment")
colori_continui <- c("#EDF2F3", "#8FB4C1", "#2D607A")

dati_norm <- DPCM_red2 %>%
  dplyr::select(all_of(variabili_sei)) %>%
  mutate(across(where(is.numeric), function(x) x / max(x, na.rm = TRUE))) %>%
  pivot_longer(cols = all_of(variabili_sei), names_to = "Vars", values_to = "Values") %>%
  mutate(Vars = factor(Vars, levels = variabili_sei, labels = etichette_sei, ordered = TRUE))

p_norm <- ggplot(dati_norm) +
  geom_sf(aes(fill = Values), colour = NA) +
  scale_fill_gradientn(colours = colori_continui, name = "Normalized Value [0, 1]") +
  facet_wrap(~ Vars, nrow = 2, ncol = 3) +
  labs(
    title = paste("Spatial Distribution of Normalized Lockdown Fragility Indicators —", area_en),
    subtitle = "Suspended economic activities rescaled to [0, 1] by variable maximum for visualization"
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.key.width = unit(1.5, "cm"),
    strip.text = element_text(face = "bold", colour = "#183746", size = 10, margin = margin(b = 4)),
    plot.title = element_text(face = "bold", colour = "#183746", size = 14),
    plot.subtitle = element_text(colour = "#4A5D68", margin = margin(b = 10)),
    plot.margin = margin(12, 12, 12, 12)
  )

ggsave(file.path(output_dir, "NormVariablesD0.png"),
       p_norm, width = 12, height = 7.5, dpi = 300, bg = "white")