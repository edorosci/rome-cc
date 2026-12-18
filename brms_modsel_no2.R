# ============================================================
# modsel_bayes_loocompare_NO2.R
#
# Versione HPC di modsel_bayes_loocompare_ALL.R (quella in locale con
# cmdstanr ci metteva troppo: ~1h per 1000 iterazioni su N=53994 --
# stesso ordine di grandezza dei problemi di velocita' gia' visti in
# locale con i reference model, vedi modsel_bayes_NO2.R). Un pollutant
# per script/job invece di un loop, cosi' i tre girano in parallelo su
# HPC invece che in sequenza. Print aggiuntive ad ogni stadio (oltre ai
# saveRDS/write.csv) cosi' se qualcosa va storto il log dice fino a dove
# e' arrivato.
#
# Confronto: full reference model (8 covariate, gia' fittato, vedi
# modsel_bayes_NO2.R) vs modello ridotto (solo covariate lm/BIC, fittato
# qui) via PSIS-LOO (loo_compare) -- vedi modsel_bayes_NO2.R e la
# spiegazione del perche' LOO e non AIC/BIC in modsel_bayes_loocompare_ALL.R
# per il razionale completo.
# ============================================================

library(dplyr)
library(tidyr)
library(brms)
library(loo)

set.seed(42)

pollutant_sel <- "NO2"

infile_full        <- "RomaEpi_mean/modsel_bayes_NO2_refmodel.rds"
outfile_reduced     <- "RomaEpi_mean/modsel_bayes_NO2_reduced_refmodel.rds"
outfile_loocompare  <- "RomaEpi_mean/modsel_bayes_NO2_loocompare.csv"

n_chains <- 4
n_cores  <- 4
n_iter   <- 4000

stan_backend <- "rstan"

vars_reduced <- c("blh_12_std", "d2m_mean_std", "t2m_mean_std",
                   "sfcpress_std", "tp_mm_day_std", "day_we")

unrename_covars <- function(x) gsub("sfcpress_std", "sp_mean_std", x, fixed = TRUE)

# ---- Dati ---------------------------------------------------------------

cat("=== ", pollutant_sel, ": inizio script ===\n", sep = "")
cat(format(Sys.time()), "\n")

dati_working <- readRDS("RomaComuneEpi/dati_working.rds")

dati_working_mean <- dati_working %>%
  select(station, date, pollutant, daily_mean_trasf, day_type,
         blh_00_std, blh_12_std, d2m_mean_std, t2m_mean_std,
         tp_mm_day_std, sp_mean_std, wind_speed_std) %>%
  rename(sfcpress_std = sp_mean_std) %>%
  mutate(day_we = as.integer(day_type == "WE/Holiday")) %>%
  arrange(station, date) %>%
  group_by(station) %>%
  mutate(lag1_daily_mean_trasf = lag(daily_mean_trasf, 1)) %>%
  ungroup()

dati_poll <- dati_working_mean %>%
  filter(pollutant == pollutant_sel,
         !is.na(daily_mean_trasf),
         !is.na(lag1_daily_mean_trasf)) %>%
  mutate(station = factor(station))

cat("Righe dataset:", nrow(dati_poll), "| stazioni:", n_distinct(dati_poll$station), "\n")

# ---- Fit modello ridotto (lm/BIC) -----------------------------------------

f_reduced <- bf(as.formula(
  paste0("daily_mean_trasf ~ lag1_daily_mean_trasf + ",
         paste(vars_reduced, collapse = " + "),
         " + (1 | station)")
))

priors_reduced <- c(
  set_prior("normal(0, 1)",  class = "b", coef = vars_reduced),
  set_prior("normal(0, 10)", class = "b", coef = "lag1_daily_mean_trasf")
)

cat("\n--- Fit modello ridotto (lm/BIC) ---\n")
cat(format(Sys.time()), "\n")
t0 <- Sys.time()

fit_reduced <- brm(
  formula = f_reduced,
  data    = dati_poll,
  family  = gaussian(),
  prior   = priors_reduced,
  chains  = n_chains,
  cores   = n_cores,
  iter    = n_iter,
  seed    = 42,
  backend = stan_backend,
  init    = 0.5,
  refresh = 50,
  control = list(adapt_delta = 0.9, max_treedepth = 10)
)

cat("Tempo fit modello ridotto:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
cat("Max Rhat (ridotto):", round(max(brms::rhat(fit_reduced), na.rm = TRUE), 4), "\n")
tryCatch(
  rstan::check_hmc_diagnostics(fit_reduced$fit),
  error = function(e) cat("(diagnostica HMC non disponibile per questo backend)\n")
)

saveRDS(fit_reduced, outfile_reduced)
cat("Salvato:", outfile_reduced, "\n")

# ---- LOO: ridotto PRIMA (mentre e' ancora in memoria), poi full -----------
# NB (2026-07-10, fix post-OOM su PM2.5): loo() con la matrice log-lik
# completa (N x n_draws) puo' essere pesante in memoria per N grandi --
# usiamo pointwise=TRUE (calcolo osservazione per osservazione, piu' lento
# ma molto piu' leggero) e teniamo in memoria UN SOLO brmsfit alla volta
# (rm+gc tra ridotto e full) invece di avere entrambi i modelli + le
# rispettive matrici caricati insieme

cat("\n--- Calcolo PSIS-LOO (ridotto) ---\n")
cat(format(Sys.time()), "\n")
t0 <- Sys.time()
loo_reduced <- loo(fit_reduced, pointwise = TRUE)
cat("Tempo loo(ridotto):", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
print(loo_reduced)

rm(fit_reduced)
gc()

cat("\n--- Caricamento full model gia' fittato ---\n")
cat(format(Sys.time()), "\n")
fit_full <- readRDS(infile_full)
cat("Caricato:", infile_full, "\n")

cat("\n--- Calcolo PSIS-LOO (full) ---\n")
cat(format(Sys.time()), "\n")
t0 <- Sys.time()
loo_full <- loo(fit_full, pointwise = TRUE)
cat("Tempo loo(full):", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
print(loo_full)

rm(fit_full)
gc()

cat("\n--- loo_compare ---\n")
cmp <- loo_compare(list(full = loo_full, reduced = loo_reduced))
print(cmp)

# NB (2026-07-10, fix post-crash PM2.5): loo_compare() mette SEMPRE per
# prima la riga del modello con elpd_loo migliore (elpd_diff=0 li' per
# costruzione) -- non e' detto sia "full", puo' benissimo essere "reduced"
# se per rumore risulta leggermente migliore (come successo su PM2.5).
# Indicizzare per nome fisso ("reduced") era quindi sbagliato: qui si
# prende la riga con elpd_diff diverso da zero, chiunque sia il modello.
cmp_df <- as.data.frame(cmp)
cmp_df$model <- rownames(cmp)
print(cmp_df[, c("model", "elpd_diff", "se_diff")])

other_row <- cmp_df[!is.na(cmp_df$elpd_diff) & cmp_df$elpd_diff != 0, , drop = FALSE]

if (nrow(other_row) >= 1) {
  elpd_diff <- other_row$elpd_diff[1]
  se_diff   <- other_row$se_diff[1]
} else {
  elpd_diff <- 0
  se_diff   <- 0
}

verdict <- if (is.na(elpd_diff) || is.na(se_diff)) {
  "SE non calcolabile automaticamente -- controllare la tabella loo_compare sopra a mano"
} else if (abs(elpd_diff) < 2 * se_diff) {
  "praticamente indistinguibili (|elpd_diff| < 2*SE)"
} else {
  "differenza potenzialmente sostanziale (|elpd_diff| >= 2*SE)"
}
cat("\nelpd_diff:", round(elpd_diff, 3), "| se_diff:", round(se_diff, 3), "\n")
cat("Verdetto:", verdict, "\n")

# ---- Salvataggio riassunto -------------------------------------------------

loo_summary <- data.frame(
  pollutant        = pollutant_sel,
  vars_reduced     = paste(unrename_covars(vars_reduced), collapse = " + "),
  elpd_loo_full    = round(loo_full$estimates["elpd_loo", "Estimate"], 2),
  se_loo_full      = round(loo_full$estimates["elpd_loo", "SE"], 2),
  elpd_loo_reduced = round(loo_reduced$estimates["elpd_loo", "Estimate"], 2),
  se_loo_reduced   = round(loo_reduced$estimates["elpd_loo", "SE"], 2),
  elpd_diff        = round(elpd_diff, 3),
  se_diff          = round(se_diff, 3),
  verdict          = verdict
)

write.csv(loo_summary, outfile_loocompare, row.names = FALSE)

cat("\n=== ", pollutant_sel, ": completato ===\n", sep = "")
cat(format(Sys.time()), "\n")
cat("Salvato:\n -", outfile_reduced, "\n -", outfile_loocompare, "\n")
