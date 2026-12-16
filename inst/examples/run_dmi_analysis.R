library(readxl)
library(gpDMI)

# 1. Paket icindeki ham Excel verisini yukle
data_path <- system.file("extdata", "scan_msc_database_8_Oct_2026.xlsx", package = "gpDMI")
df <- read_excel(data_path, sheet = "Sheet1")

y <- df$dmi
groups <- df$refID

# ==============================================================================
# SENARYO A: Besi Basi / Proaktif Rasyon Planlama (Tum Modeller Esit Sartlarda)
# Besi sonunda bilinen fbw, meanbw, meanbw075 degiskenleri TUM modellerden cikarilir.
# ==============================================================================
feat_A <- c("ibw", "ibw075", "adg", "aged", "fattd", "con_level")
X_A <- as.matrix(df[, feat_A])

h_formulas_A <- list(
  CE1  = DMI ~ ibw,
  CE2  = DMI ~ ibw075,
  CE3  = DMI ~ ibw + adg,
  CE4  = DMI ~ ibw075 + adg,
  CE5  = DMI ~ ibw + adg + con_level,
  FMLR = DMI ~ .
)

cat("\n======================================================================\n")
cat("SENARYO A: Besi Basi Proaktif Tahmin (ibw, ibw075, adg, aged, fattd, con_level)\n")
cat("======================================================================\n")
bench_A <- benchmark_dmi_models(
  X = X_A, y = y, groups = groups, k = 5L, r = 30L, seed = 2026L,
  h_formulas = h_formulas_A,
  pop_size = 300L, n_gen = 100L, n_genes = 3L,
  max_depth = 2L, parsimony = 1.5, lambda = 10.0, n_threads = 8L
)
print(bench_A$summary)

png("dmi_cv_scenarioA_proactive.png", width = 2400, height = 900, res = 300)
plot_dmi_diagnostics(y, bench_A$oof_predictions[[bench_A$best_gp]],
                     main_prefix = "Scenario A: Proactive (5-Fold x 30-Rep)")
dev.off()

final_A <- gp_fit(
  X = X_A, y = y,
  pop_size = 500L, n_gen = 150L, n_genes = 3L,
  max_depth = 2L, parsimony = 2.0, lambda = 10.0,
  n_threads = 8L, seed = 2026L
)
cat("\n--- Final Sembolik Denklem (Senaryo A - Besi Basi) ---\n")
print(final_A)

# ==============================================================================
# SENARYO B: Esit Cekirdek Degiskenlerle Dogrusal vs. Dogrusal Olmayan Testi
# Tum modeller yalnizca H3-H5 cekirdek degiskenleri (meanbw, meanbw075, adg, con_level) ile yarisir.
# ==============================================================================
feat_B <- c("meanbw", "meanbw075", "adg", "con_level")
X_B <- as.matrix(df[, feat_B])

h_formulas_B <- list(
  CE1  = DMI ~ meanbw,
  CE2  = DMI ~ meanbw075,
  CE3  = DMI ~ meanbw + adg,
  CE4  = DMI ~ meanbw075 + adg,
  CE5  = DMI ~ meanbw + adg + con_level,
  FMLR = DMI ~ .
)

cat("\n======================================================================\n")
cat("SENARYO B: Esit Cekirdek Degiskenler (meanbw, meanbw075, adg, con_level)\n")
cat("======================================================================\n")
bench_B <- benchmark_dmi_models(
  X = X_B, y = y, groups = groups, k = 5L, r = 30L, seed = 2026L,
  h_formulas = h_formulas_B,
  pop_size = 300L, n_gen = 100L, n_genes = 3L,
  max_depth = 2L, parsimony = 1.5, lambda = 10.0, n_threads = 8L
)
print(bench_B$summary)

png("dmi_cv_scenarioB_core.png", width = 2400, height = 900, res = 300)
plot_dmi_diagnostics(y, bench_B$oof_predictions[[bench_B$best_gp]],
                     main_prefix = "Scenario B: Core Vars (5-Fold x 30-Rep)")
dev.off()

final_B <- gp_fit(
  X = X_B, y = y,
  pop_size = 500L, n_gen = 150L, n_genes = 3L,
  max_depth = 2L, parsimony = 2.0, lambda = 10.0,
  n_threads = 8L, seed = 2026L
)
cat("\n--- Final Sembolik Denklem (Senaryo B - Cekirdek Degiskenler) ---\n")
print(final_B)
