# Scripts for the analyses added in the revision

Run every script from the root of the repository, for example:

```
Rscript scripts/revision_analyses/maps_revision.R
```

All scripts read the raw data in `data/` and share the data preparation in
`revision_helpers.R`, which reproduces `scripts/replication_package/02_data_preparation.R`:
municipal codes recoded through `Manually_matched_LAUs_Oct2023.xlsx`, 12 clustering
variables (suspended and active local units, employees and value added, industry and
services), densities per km², median/IQR standardization, Euclidean $D_0$, geodesic $D_1$
(WGS84), both rescaled by their maximum, uniform weights. Lombardy: n = 1,505 (Milan
excluded); Italy: n = 7,900. The values of $\alpha^*$ (0.067 for Lombardy, 0.02 for Italy)
are those selected by `scripts/replication_package/03_params_optim.R`.

Output goes to `output/revision_figures/`.

| Script | What it produces | In the paper |
|---|---|---|
| `maps_revision.R` | Cluster maps for K = 3, 5, 8, 15, as PDF (cairo) and PNG, plus the partitions as CSV | Figures 5–8 (`NonGeoInform`, `GeoInform`, `NonGeoInformITA`, `GeoInformITA`) |
| `sensitivity_revision.R` | ARI with the baseline (K = 5, α = 0.067) at nearby K and α; ARI with vs without Milan, including α* = 0.067 in the grid; the numbers quoted in the text | Figures A6 (`ARI_compare_heatmap`) and A10 (`ARI_milan`), Appendix A, Section 5.1 |
| `alpha_scale_diagnostics.R` | Why α* is lower for Italy than for Lombardy: normalized pseudo-inertia at α*, IQR of the densities, maximum D0, share of socioeconomic pseudo-inertia, purely geographical partition, rank correlation D0–D1 | Section 6.3, paragraph on the two values of α |
| `NEW_PLOTS.r`, `NEWPLOTS_ITALY.r` | Previous plotting scripts (they need the RData of a pipeline run), patched: no title inside the maps, α labels taken from the loaded objects, Italian files no longer overwrite the Lombard ones | — |

Scripts superseded by `sensitivity_revision.R` (keep them only for the record):

- `sensitivity_analysis/sensitivity_analysis.r`, which used `scripts/utils/make_dataset.r`:
  Milan included, 20 variables (also the `Revenues_*` and `Workers_*` columns), Euclidean
  distances between coordinates in degrees, n = 1,523. It gave, for example, ARI = 0.68 at
  α = 0.10 and K = 5, against 0.570 on the specification of the paper.
- `milan_impact/milan_robustness_analysis.r`, which did not recode the municipal codes
  (n = 1,494 instead of 1,505) and did not include α* in the grid.

Running time on a laptop (R 4.6.1): `sensitivity_revision.R` about 2 minutes,
`maps_revision.R` about 4 minutes, `alpha_scale_diagnostics.R` about 4 minutes; the national
computations need about 5 GB of RAM.

Tested with R 4.6.1, ClustGeo 2.1, sf 1.1.3, ggplot2 4.0.3, dplyr 1.2.1, tidyr 1.3.2,
readxl 1.6.0, stringr 1.6.0, mclust 6.1.3, geosphere 1.6.8.
