#!/usr/bin/env Rscript
# ============================================================
# kriging_grid_spTm.R
# Predizione su griglia Roma — modello spTm best model
#
# Differenze chiave rispetto a kriging1_2_ts.R:
#   1. w_prev pre-allocato come vettore n_0 (vs scalare LOSO)
#   2. Formula AR(1) innovation kriging (come LOSO)
#   3. Continuità AR cross-anno via W_end[m, n_0]
#   4. Processing anno per anno: Y_year[mcmc_iter, 365, n_0]
#      (~3.8 GB/anno) → quantili → libera. Y_interp globale
#      500×12×365×1292 non viene mai allocato.
#
# Usage: Rscript kriging_grid_spTm.R <pollutant>
#   pollutant : "NO2" | "PM10" | "PM25"
# ============================================================


# 0. Argomenti -----------------------------------------------------------

args      <- commandArgs(trailingOnly = TRUE)
pollutant <- if (length(args) >= 1) args[1] else "NO2"
stopifnot(pollutant %in% c("NO2", "PM10", "PM25"))
cat("=== Kriging griglia:", pollutant, "===\n")


# 1. Librerie ------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(lubridate)
  library(tidyr)
  library(sf)
  library(fields)
  library(spTReg)
})


# 2. Configurazione per inquinante ---------------------------------------

config <- list(
  NO2 = list(
    pollutant_col         = "NO2",
    covars_temporal       = "day_we", 
    covars_spatiotemporal = c("d2m_mean_std", "tp_mm_day_std", "blh_00_std", "blh_12_std", "t2m_mean_std", "sp_mean_std"),
    model_file            = "RomaEpi_mean/per_EST/final_chain/no2_RomaEpiMean_EST_chain1_ts.rds", 
    backtransform         = function(x) pmax(x, 0)^2
  ),
  PM10 = list(
    pollutant_col         = "PM10",
    covars_temporal       = "day_we",  
    covars_spatiotemporal = c("blh_00_std", "blh_12_std", "d2m_mean_std", "t2m_mean_std",
                              "tp_mm_day_std", "sp_mean_std", "wind_speed_std"),
    model_file            = "RomaEpi_mean/per_EST/final_chain/pm10_RomaEpiMean_EST_chain1_ts.rds",
    backtransform         = function(x) expm1(x)
  ),
  PM25 = list(
    pollutant_col         = "PM2.5",
    covars_temporal       = "day_we",
    covars_spatiotemporal = c("blh_12_std", "d2m_mean_std", "t2m_mean_std",
                              "sp_mean_std", "wind_speed_std"),
    model_file            = "RomaEpi_mean/per_EST/final_chain/pm25_RomaEpiMean_EST_chain1_ts.rds",
    backtransform         = function(x) expm1(x)
  )
)

cfg         <- config[[pollutant]]
all_covars  <- c(cfg$covars_temporal, cfg$covars_spatiotemporal)

# Limiti del giro di prova, impostati da kriging_debug_locale.R.
# Su HPC non sono definiti e quindi non fanno nulla.
# Quante superfici estratte salvare, per il resampling nel modello di salute
# (multiple imputation). 0 = nessuna, solo i riassunti.
n_draws_save <- 200

# 3. Carica dati ---------------------------------------------------------

dati_working <- readRDS("RomaEpi_mean/dati_working.rds")
df_20112024_roma_std <- readRDS("df_20112024_roma_std.rds")
lazio_grid   <- st_read("Shapefile Lazio/GRID_LAZIO.shp", quiet = TRUE)
mod          <- readRDS(cfg$model_file)

mcmc_iter   <- nrow(mod$p.params.samples)
param_names <- colnames(mod$p.params.samples)
has_intercept <- "(Intercept)" %in% param_names

cat("MCMC samples:", mcmc_iter, "\n")
cat("Intercetta:", has_intercept, "\n")


# 4. Prepara dati inquinante ---------------------------------------------

dati_pol <- dati_working %>%
  filter(pollutant == cfg$pollutant_col) %>%
  group_by(station) %>%
  tidyr::fill(any_of("isa.dd.s_std"), .direction = "downup") %>%
  ungroup() %>%
  mutate(
    day_type = factor(day_type, levels = c("Working day", "WE/Holiday")),
    day_we   = as.integer(day_type == "WE/Holiday")
  )

data_pol <- dati_pol %>%
  filter(!(month(date) == 2 & mday(date) == 29)) %>%
  rename(station_old = station) %>%
  mutate(
    s_orig     = match(station_old, sort(unique(station_old))),
    year_model = year(date) - 2010,
    day_model  = yday(date) - if_else(
      leap_year(date) & month(date) > 2, 1L, 0L
    )
  ) %>%
  arrange(s_orig, date)

coords <- dati_pol %>%
  filter(!is.na(X)) %>%
  distinct(station_old = station, X, Y) %>%
  mutate(
    s_orig = match(station_old, sort(unique(station_old))),
    X_km   = X / 1000,
    Y_km   = Y / 1000
  ) %>%
  arrange(s_orig)

n_train <- nrow(coords)
cat("Stazioni training:", n_train, "\n")


# 5. Fix + standardizza griglia ERA5 ------------------------------------
# (identico a kriging1_2_ts.R)

df_grid <- df_20112024_roma_std %>%
  mutate(date = as.Date(date)) %>%
  group_by(idcellnew) %>%
  group_modify(~ {
    vars_std  <- names(.x)[str_detect(names(.x), "_std$")]
    first_days <- .x %>%
      filter(date >= as.Date("2011-01-02"), date <= as.Date("2011-01-07")) %>%
      mutate(day_num = as.numeric(date - as.Date("2011-01-01")))
    new_row <- .x %>% slice(1) %>% mutate(date = as.Date("2011-01-01"))
    for (v in vars_std) {
      new_row[[v]] <- first_days %>%
        filter(!is.na(.data[[v]])) %>%
        summarise(pred = if (n() >= 3)
          predict(lm(.data[[v]] ~ day_num), newdata = tibble(day_num = 0))
          else if (n() >= 1) first(.data[[v]]) else NA_real_,
          .groups = "drop") %>%
        pull(pred)
    }
    bind_rows(new_row, .x) %>% arrange(date)
  }) %>%
  ungroup()

sp_scaler <- df_20112024_roma_std %>%
  distinct(idcellnew, .keep_all = TRUE) %>%
  summarise(across(all_of(c("isa.dd.s", "length.tot.dd.s", "restot.dd.s")),
                   list(mu = ~mean(.x, na.rm = TRUE),
                        sd = ~sd(.x, na.rm = TRUE)))) %>%
  pivot_longer(everything(), names_to = c("var", "stat"),
               names_pattern = "^(.*)_(mu|sd)$", values_to = "value") %>%
  pivot_wider(names_from = stat, values_from = value)

mu_sp <- setNames(sp_scaler$mu, sp_scaler$var)
sd_sp <- setNames(sp_scaler$sd, sp_scaler$var)

df_grid <- df_grid %>%
  mutate(across(all_of(c("isa.dd.s", "length.tot.dd.s", "restot.dd.s")),
                ~ (.x - mu_sp[cur_column()]) / sd_sp[cur_column()],
                .names = "{.col}_std")) %>%
  mutate(day_we = as.integer(day_type == "WE/Holiday")) %>%
  filter(year(date) <= 2022)

rm(df_20112024_roma_std)


# 6. Coordinate griglia + distanze ----------------------------------------

celle_roma <- df_grid %>%
  distinct(idcellnew) %>%
  left_join(
    lazio_grid %>%
      as_tibble() %>%
      select(-Input_FID) %>%
      filter(IDCELL %in% unique(df_grid$idcellnew)) %>%
      mutate(POINT_X = POINT_X / 1000, POINT_Y = POINT_Y / 1000),
    by = c("idcellnew" = "IDCELL")
  ) %>%
  arrange(idcellnew)

newcoords <- celle_roma %>%
  select(idcellnew, POINT_X, POINT_Y) %>%
  as.matrix()

n0 <- nrow(newcoords)
cat("Celle griglia:", n0, "\n")

dist_oo <- fields::rdist(coords[, c("X_km", "Y_km")])
dist_op <- fields::rdist(coords[, c("X_km", "Y_km")], newcoords[, c("POINT_X", "POINT_Y")])
dist_pp <- fields::rdist(newcoords[, c("POINT_X", "POINT_Y")])


# 7. Pre-processa covariate temporali e spazio-temporali -----------------
# Costruisce look-up matrix per evitare filter() dentro i loop

years <- sort(unique(data_pol$year_model))   # 1:12
days  <- 1:365

# Temporali: matrice [n_years × n_days, n_cov_temp]
temporal_df <- data_pol %>%
  select(year_model, day_model, day_we) %>%
  distinct() %>%
  arrange(year_model, day_model)

# Spazio-temporali: array [n_years × n_days × n_cells, n_cov_st]
# Pre-caching: lista [[t]][[l]] → vettore n0 × n_cov_st
cat("Pre-caching covariate spazio-temporali...\n")

st_covars <- cfg$covars_spatiotemporal
st_array  <- array(
  NA_real_,
  dim      = c(length(years), 365, n0, length(st_covars)),
  dimnames = list(year = years, day = days,
                  cell = newcoords[, "idcellnew"],
                  cov  = st_covars)
)

df_grid_arr <- df_grid %>%
  filter(idcellnew %in% newcoords[, "idcellnew"]) %>%
  filter(!(month(date) == 2 & mday(date) == 29)) %>%
  mutate(
    year_model = year(date) - 2010,
    day_model  = yday(date) - if_else(
      leap_year(date) & month(date) > 2, 1L, 0L
    )
  ) %>%
  filter(year_model %in% years, day_model %in% days) %>%
  arrange(year_model, day_model, idcellnew)

for (t_idx in seq_along(years)) {
  t_val <- years[t_idx]
  for (l in days) {
    sub <- df_grid_arr %>%
      filter(year_model == t_val, day_model == l) %>%
      arrange(idcellnew)
    if (nrow(sub) == n0) {
      for (k in seq_along(st_covars)) {
        st_array[t_idx, l, , k] <- sub[[st_covars[k]]]
      }
    }
  }
  cat(sprintf("  anno %d pre-cached\n", t_val + 2010))
}

rm(df_grid_arr); gc()


# 8. Funzione ausiliaria -------------------------------------------------

rmvnorm_chol <- function(mu, chol_U) {
  # mu: vettore n0, chol_U: upper Cholesky n0×n0
  as.numeric(mu + rnorm(length(mu)) %*% chol_U)
}

jitter <- 1e-8


# 9. Pre-alloca output ------------------------------------------------------
# Array [anno x giorno x cella]: 12 x 365 x 1292 x 8 byte = ~45 MB ciascuno.
# Mediana e quantili su scala modello (back-transform a valle: i quantili
# passano per una trasformazione monotona). SD e media annua in ug/m3,
# perche' dopo non si possono piu' ricavare.

Y_med     <- array(NA_real_, dim = c(length(years), 365, n0),
                   dimnames = list(year = years, day = days, cell = newcoords[, "idcellnew"]))
Y_q025    <- array(NA_real_, dim = dim(Y_med), dimnames = dimnames(Y_med))
Y_q250    <- array(NA_real_, dim = dim(Y_med), dimnames = dimnames(Y_med))
Y_q750    <- array(NA_real_, dim = dim(Y_med), dimnames = dimnames(Y_med))
Y_q975    <- array(NA_real_, dim = dim(Y_med), dimnames = dimnames(Y_med))
Y_sd_ugm3 <- array(NA_real_, dim = dim(Y_med), dimnames = dimnames(Y_med))

# Media annua per cella (ug/m3) su tutte le iterazioni
annual_ugm3 <- array(NA_real_, dim = c(length(years), 3, n0),
                     dimnames = list(year = years, stat = c("q025", "median", "q975"),
                                     cell = newcoords[, "idcellnew"]))

# Superfici per l'uncertainty propagation: iterazioni equispaziate, le stesse
# in tutti gli anni. Contengono X*beta + K w_obs (media condizionata date le
# stazioni), senza la componente V.
draws_index <- unique(round(seq(1, mcmc_iter, length.out = min(n_draws_save, mcmc_iter))))

Y_draws <- array(NA_real_, dim = c(length(draws_index), length(years), 365, n0),
                 dimnames = list(draw = draws_index, year = years, day = days,
                                 cell = newcoords[, "idcellnew"]))


# 10. Loop principale: anno per anno -----------------------------------------
# In spTReg v29 l'AR(1) riparte a ogni anno (FFBS separato per blocco, primo
# giorno dalla stazionaria). w*_l = K w_obs_l + V_l, con V AR(1).

for (t_idx in seq_along(years)) {
  t_val   <- years[t_idx]
  t0_year <- Sys.time()
  
  Y_year       <- array(NA_real_, dim = c(mcmc_iter, 365, n0))   # ~3.8 GB
  annual_draws <- matrix(NA_real_, nrow = mcmc_iter, ncol = n0)
  
  for (m in seq_len(mcmc_iter)) {
    
    rho     <- as.numeric(mod$p.st.samples[m, "rho"])
    phi     <- as.numeric(mod$p.st.samples[m, "phi"])
    sigma_w <- as.numeric(mod$p.st.samples[m, "sigma"])
    
    intercept <- if (has_intercept) as.numeric(mod$p.params.samples[m, "(Intercept)"]) else 0
    beta_temp <- as.numeric(mod$p.params.samples[m, cfg$covars_temporal])
    beta_st   <- as.numeric(mod$p.params.samples[m, cfg$covars_spatiotemporal])
    
    R_oo <- exp(-phi * dist_oo)
    R_op <- exp(-phi * dist_op)
    R_pp <- exp(-phi * dist_pp)
    
    K_po       <- t(R_op) %*% solve(R_oo + diag(jitter, n_train))   # n0 x n_train
    Sigma_base <- R_pp - K_po %*% R_op                              # n0 x n0
    
    chol_day1  <- chol((sigma_w^2 / (1 - rho^2)) * Sigma_base + diag(jitter, n0))
    chol_innov <- chol(sigma_w^2 * Sigma_base + diag(jitter, n0))
    
    d <- match(m, draws_index)   # posizione in Y_draws, NA se m non si salva
    
    for (l in days) {
      
      temp_row <- temporal_df[temporal_df$year_model == t_val &
                                temporal_df$day_model == l, , drop = FALSE]
      X_temp   <- as.numeric(temp_row[1, cfg$covars_temporal, drop = FALSE])
      X_st     <- st_array[t_idx, l, , ]
      
      xbeta <- intercept +
        sum(X_temp * beta_temp) +
        if (is.matrix(X_st)) as.numeric(X_st %*% beta_st) else X_st * beta_st
      
      # Parte vista dalle stazioni: media condizionata
      cols_w <- paste0("t", t_val, "l", l, "s", seq_len(n_train))
      w_obs  <- as.numeric(mod$p.st.samples[m, cols_w])
      w_mean <- as.numeric(K_po %*% w_obs)
      
      # Parte non vista: AR(1) che riparte il primo giorno di ogni anno
      if (l == 1) {
        V <- as.numeric(rnorm(n0) %*% chol_day1)
      } else {
        V <- rho * V + as.numeric(rnorm(n0) %*% chol_innov)
      }
      
      Y_year[m, l, ] <- xbeta + w_mean + V
      if (!is.na(d)) Y_draws[d, t_idx, l, ] <- xbeta + w_mean
    }
    
    annual_draws[m, ] <- colMeans(cfg$backtransform(Y_year[m, , ]))
  }
  
  for (l in days) {
    q <- apply(Y_year[, l, ], 2, quantile, probs = c(0.025, 0.25, 0.5, 0.75, 0.975), na.rm = TRUE)
    Y_q025[t_idx, l, ] <- q[1, ]
    Y_q250[t_idx, l, ] <- q[2, ]
    Y_med[t_idx, l, ]  <- q[3, ]
    Y_q750[t_idx, l, ] <- q[4, ]
    Y_q975[t_idx, l, ] <- q[5, ]
    Y_sd_ugm3[t_idx, l, ] <- apply(cfg$backtransform(Y_year[, l, ]), 2, sd, na.rm = TRUE)
  }
  
  annual_ugm3[t_idx, , ] <- apply(annual_draws, 2, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE)
  
  rm(Y_year, annual_draws); gc()
  
  cat(sprintf("Anno %d completato in %.1f min\n", t_val + 2010,
              as.numeric(Sys.time() - t0_year, units = "mins")))
}


# 11. Salva output ------------------------------------------------------------

saveRDS(
  list(median = Y_med, q025 = Y_q025, q250 = Y_q250, q750 = Y_q750, q975 = Y_q975,
       sd_ugm3 = Y_sd_ugm3, annual_ugm3 = annual_ugm3),
  paste0("RomaEpi_mean/per_EST/", tolower(pollutant), "_grid_perEST_summary.rds")
)

# ~45 MB per draw: compress = FALSE perche' i numeri casuali si comprimono poco
saveRDS(
  list(draws = Y_draws, draws_index = draws_index),
  paste0("RomaEpi_mean/per_EST/", tolower(pollutant), "_grid_perEST_draws.rds"),
  compress = FALSE
)
