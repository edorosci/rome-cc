# 26 novembre 2026 - MAC
# rif. Claude/Roma_Epi (quantiles)/loso/loso_fold_spTm.R
# adattato a spTReg v29 per "mean" (modelli perEST)

# ============================================================================
# loso_fold_spTm_perEST.R
# LOSO-CV (leave-one-site-out) per i modelli spTm "mean" perEST.
# Un fold = (stazione tenuta fuori, catena). Fitta su n-1 stazioni, krige
# sulla stazione tenuta fuori (AR(1) innovation kriging, come loso_no2_ts.R e
# kriging_grid_spTm.R), calcola le metriche della versione media precedente
# (loso_no2_ts.R): RMSE, MAE, bias, coverage 95%, r, su scala modello e
# originale. Per la coverage si aggiunge l'errore N(0, sigma_eps^2) alle
# predizioni, draw per draw.
#
# Per un giro di debug in locale non lanciare questo file a mano: usa
# loso_debug_locale.R, che imposta la configurazione e ne fa il source()
# (stesso schema di kriging_debug_locale.R / kriging_grid_spTm.R -- vedi
# script_locali.md: il debug non riscrive il codice).
#
# Config da env (tutte con default, il .R non si tocca):
#   POLLUTANT      NO2 | PM10 | PM2.5             (default "NO2")
#                  -> va esportata nel .sh: gli --args non vengono letti
#   N_CHAINS       catene per fold                 (default 1)
#   N_SAMPLES / N_BURNIN / N_THIN   budget MCMC    (default 75000/37500/75,
#                  come i fit completi: 112.500 iterazioni, 1000 draw)
#   DATI_WORKING, OUT_DIR, RUN_TAG   path e naming
#   BETA_START_GRID / RHO_START_GRID / PHI_START_GRID   starting value per
#                  catena (stesso meccanismo del fit; con N_CHAINS=1 conta
#                  solo il primo valore)
#   SLURM_ARRAY_TASK_ID   indice del fold in expand.grid(chain, s_out),
#                  chain che varia piu' veloce. Array = N_CHAINS x n stazioni:
#                  con N_CHAINS=1 -> 1-13 NO2, 1-12 PM10, 1-8 PM2.5
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(lubridate)
  library(fields)
  library(spTReg)
  library(tibble)
})

cat("spTReg", as.character(packageVersion("spTReg")), "\n")


# 0. Config da env ------------------------------------------------------------

poll_col <- Sys.getenv("POLLUTANT", unset = "NO2")
poll_map <- c("NO2" = "no2", "PM10" = "pm10", "PM2.5" = "pm25")
if (!poll_col %in% names(poll_map)) {
  stop("POLLUTANT deve essere uno di: ", paste(names(poll_map), collapse = ", "),
       "; ricevuto '", poll_col, "'")
}
poll_tag <- unname(poll_map[poll_col])

n_chains <- as.integer(Sys.getenv("N_CHAINS", unset = "1"))

# Stesso budget dei fit completi perEST: 37.500 burn-in + 75.000 iterazioni,
# thin 75 -> 1000 draw.
n_samples <- as.integer(Sys.getenv("N_SAMPLES", unset = "75000"))
n_burnin  <- as.integer(Sys.getenv("N_BURNIN",  unset = "37500"))
n_thin    <- as.integer(Sys.getenv("N_THIN",    unset = "75"))

dati_working_file <- Sys.getenv("DATI_WORKING", unset = "RomaEpi_mean/dati_working.rds")
out_dir            <- Sys.getenv("OUT_DIR",       unset = "RomaEpi_mean_perEST_loso")
run_tag            <- Sys.getenv("RUN_TAG",       unset = paste0(poll_tag, "_loso"))

n_threads <- as.integer(Sys.getenv("OMP_NUM_THREADS", unset = "1"))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# 1. Formule e backtransform -----------------------------------------------------
# Formule dei modelli perEST: devono coincidere con le call dei fit completi.


formulas_tab <- tribble(
  ~pollutant, ~pollutant_tag, ~covariates,
  "NO2", "no2", "day_we + blh_00_std + blh_12_std + d2m_mean_std + t2m_mean_std + tp_mm_day_std + sp_mean_std",
  "PM10", "pm10", "day_we + blh_00_std + blh_12_std + d2m_mean_std + t2m_mean_std + tp_mm_day_std + sp_mean_std + wind_speed_std",
  "PM2.5", "pm25", "day_we + blh_12_std + d2m_mean_std + t2m_mean_std + sp_mean_std + wind_speed_std"
)

# Backtransform: inversa della trasformazione di daily_mean_trasf (vedi nota
# in Sezione 10 su cosa diventa la media predittiva in scala originale).
backtransform_map <- list(
  NO2     = function(x) pmax(x, 0)^2,
  PM10    = function(x) expm1(x),
  "PM2.5" = function(x) expm1(x)
)
backtransform <- backtransform_map[[poll_col]]


# 2. Dati -----------------------------------------------------------------------
# Stessa preparazione dello script della media (fill spaziali, day_we).

dati_working <- readRDS(dati_working_file)

dati_working_sel <- dati_working %>%
  select(name, station, date, pollutant, station_type, daily_mean_trasf, geometry, X, Y, idcellnew,
         day_type, is_holiday,
         blh_00_std, blh_12_std, lag1_blh_std,
         d2m_mean_std, t2m_mean_std, lag1_t2m_std,
         tp_mm_day_std, sp_mean_std, lag1_sp_std, wind_speed_std,
         isa.dd.s_std, restot.dd.s_std, length.tot.dd.s_std) %>%
  group_by(station) %>%
  fill(all_of(c("geometry", "X", "Y", "idcellnew", "isa.dd.s_std", "restot.dd.s_std", "length.tot.dd.s_std")),
       .direction = "downup") %>%
  ungroup() %>%
  mutate(day_we = as.integer(day_type == "WE/Holiday"))

dati_pol <- dati_working_sel %>%
  filter(pollutant == .env$poll_col)

if (nrow(dati_pol) == 0L) {
  stop("Nessuna riga per POLLUTANT = '", poll_col, "'. Valori presenti: ",
       paste(sort(unique(dati_working_sel$pollutant)), collapse = ", "))
}

data_pol <- dati_pol %>%
  filter(!(month(date) == 2 & mday(date) == 29)) %>%
  rename(station_old = station) %>%
  mutate(
    s_orig     = match(station_old, sort(unique(station_old))),
    year_model = year(date) - 2010,
    day_model  = yday(date) - if_else(leap_year(date) & month(date) > 2, 1L, 0L),
    date_model = as.Date("2000-01-01") + (year_model - 1L) * 400L + (day_model - 1L)
  ) %>%
  rename(y = daily_mean_trasf) %>%
  mutate(y = if_else(y == 0, NA_real_, y)) %>%
  arrange(s_orig, date)

coords_all <- dati_pol %>%
  filter(!is.na(X)) %>%
  distinct(station_old = station, X, Y) %>%
  mutate(
    s_orig = match(station_old, sort(unique(station_old))),
    X_km   = X / 1000,
    Y_km   = Y / 1000
  ) %>%
  arrange(s_orig)

n_stations <- nrow(coords_all)


# 3. Griglia dei fold -> task SLURM ---------------------------------------------
# Un fold = (catena, stazione tenuta fuori). Catena e' la dimensione piu'
# veloce (con N_CHAINS=1 il task SLURM coincide con s_out).

task_grid <- expand.grid(
  chain_id = seq_len(n_chains),
  s_out    = seq_len(n_stations),
  KEEP.OUT.ATTRS = FALSE
) %>%
  as_tibble() %>%
  mutate(
    task_id = row_number()
  )

slurm_task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))

this_task <- task_grid[slurm_task, ]
chain_id  <- this_task$chain_id
s_out     <- this_task$s_out

formula_row  <- formulas_tab |> 
  filter(pollutant_tag == poll_tag) |> 
  as.data.frame()
this_formula <- paste("y ~", formula_row$covariates[1])
covars       <- str_trim(str_split(formula_row$covariates[1], "\\+")[[1]])

cat(sprintf("=== %s | task %d/%d | fold stazione %d/%d (%s) | catena %d ===\n",
            poll_col, slurm_task, nrow(task_grid), s_out, n_stations,
            coords_all$station_old[s_out], chain_id))
cat("formula:", this_formula, "\n")

set.seed(10000 + 1000 * match(poll_col, names(poll_map)) +
           10 * chain_id + s_out)


# 4. Split training / test -------------------------------------------------------

coords_train <- coords_all %>%
  filter(s_orig != s_out) %>%
  mutate(s_train = row_number())

coords_test <- coords_all %>%
  filter(s_orig == s_out)

data_train <- data_pol %>%
  filter(s_orig != s_out) %>%
  left_join(coords_train %>% select(s_orig, s_train), by = "s_orig") %>%
  rename(s = s_train) %>%
  arrange(s, date)

data_test <- data_pol %>%
  filter(s_orig == s_out) %>%
  arrange(date)

n_train <- nrow(coords_train)


# 5. Starting value (dispersi se N_CHAINS > 1, stesso meccanismo del fit) -------

leggi_griglia <- function(nome_env, default_scalare) {
  testo <- Sys.getenv(nome_env, unset = "")
  if (!nzchar(testo)) return(rep(default_scalare, n_chains))
  valori <- as.numeric(strsplit(testo, ",")[[1]])
  if (length(valori) != n_chains || anyNA(valori)) {
    stop(sprintf("%s deve avere %d valori numerici (N_CHAINS), ricevuto '%s'",
                 nome_env, n_chains, testo))
  }
  valori
}

beta_start <- leggi_griglia("BETA_START_GRID", 0.01)[chain_id]
rho_start  <- leggi_griglia("RHO_START_GRID",  0.98)[chain_id]
phi_start  <- leggi_griglia("PHI_START_GRID",  0.091)[chain_id]


# 6. Fit su n-1 stazioni ----------------------------------------------------------

t0 <- Sys.time()

mod <- spTm(
  formula   = this_formula,
  na.action = na.pass,
  dates     = data_train$date_model,
  data      = data_train %>% as.data.frame(),
  w.bool    = TRUE,
  method    = "mean",
  parallel  = TRUE,
  cov.function = "exponential",
  coords = as.matrix(coords_train[, c("X_km", "Y_km")]),
  priors = list(
    beta  = c(0, 1 / 10^16),
    sigma = c(0.1, 0.1),
    tp = list(beta = c(0, 1 / 10^16), rho = c(0, 1 / 10^16), sigma = c(0.1, 0.1)),
    sp = list(beta = c(0, 1 / 10^16), sigma = c(0.1, 0.1), phi = c(2, 10.95)),
    st = list(rho = c(0, 1 / 10^16), sigma = c(0.1, 0.1), phi = c(2, 10.95))
  ),
  starting = list(
    beta  = beta_start,
    sigma = 1,
    tp = list(tp = 0, beta = 0, rho = rho_start, sigma = 1),
    sp = list(sp = 0, beta = 0, sigma = 1, phi = phi_start),
    st = list(st = 0, rho = rho_start, sigma = 1, phi = phi_start)
  ),
  n.samples = n_samples,
  n.burnin  = n_burnin,
  n.thin    = n_thin,
  verbose   = TRUE,
  n.report  = max(1L, n_samples %/% 5L)
)

elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("Fit completato in %.1f min\n", elapsed_min))

mcmc_iter     <- nrow(mod$p.params.samples)
param_names   <- colnames(mod$p.params.samples)
has_intercept <- "(Intercept)" %in% param_names

# sigma in p.params.samples = sigma_eps come SD (non varianza): serve per la
# banda predittiva della coverage in Sezione 9.
sigma_eps_samples <- as.numeric(mod$p.params.samples[, "sigma"])

# Il fit e' l'unico output pesante e serve solo a calcolare le metriche qui
# sotto: non lo si salva su disco. Per tenerne uno per debug, scommenta la
# riga sotto:
# saveRDS(mod, file.path(out_dir, sprintf("%s_s%02d_chain%d_fit.rds", poll_tag, s_out, chain_id)))


# 7. Distanze training -> held-out -------------------------------------------------

coords_mat_train <- as.matrix(coords_train[, c("X_km", "Y_km")])
coords_mat_test  <- matrix(c(coords_test$X_km, coords_test$Y_km),
                           nrow = 1, dimnames = list(NULL, c("X_km", "Y_km")))

dist_oo <- fields::rdist(coords_mat_train)
dist_op <- fields::rdist(coords_mat_train, coords_mat_test)

jitter <- 1e-8


# 8. Griglia temporale e predizioni sulla stazione tenuta fuori --------------------
# Identico al kriging AR(1) del progetto media / kriging_grid_spTm.R: per ogni
# draw MCMC, kriging marginale al primo giorno osservato, innovation kriging
# AR(1) dopo. Y_pred = Xbeta + w* (senza errore): sigma_eps si aggiunge solo
# in Sezione 9, per la banda della coverage.

years <- sort(unique(data_train$year_model))
days  <- 1:365

data_test_grid <- data_test %>%
  select(date, station_old, year_model, day_model, y, all_of(covars)) %>%
  arrange(year_model, day_model)

Y_pred <- array(NA_real_, dim = c(mcmc_iter, length(years), length(days)),
                dimnames = list(mcmc = 1:mcmc_iter, year = years, day = days))

# Lookup (anno, giorno) -> covariate della stazione test, precalcolato una
# volta sola. Prima il doppio loop sotto filtrava data_test_grid a ogni
# (draw, anno, giorno): con ~4000 combinazioni e mcmc_iter grande e' il
# collo di bottiglia misurato nel debug locale (~9 s/draw). Indicizzazione
# diretta invece del filtro ripetuto, stesso principio di st_array in
# kriging_grid_spTm.R.
X_test_arr <- array(NA_real_, dim = c(length(years), length(days), length(covars)),
                    dimnames = list(year = years, day = days, cov = covars))
# Separato dal contenuto delle covariate: dice solo se per (anno, giorno)
# esiste una riga per la stazione test, a prescindere da eventuali NA dentro
# le covariate di quella riga (vedi sotto perche' conta la distinzione).
test_has_row <- matrix(FALSE, nrow = length(years), ncol = length(days))
for (i in seq_len(nrow(data_test_grid))) {
  t_idx_i <- match(data_test_grid$year_model[i], years)
  l_i     <- data_test_grid$day_model[i]
  if (!is.na(t_idx_i) && l_i >= 1 && l_i <= length(days)) {
    X_test_arr[t_idx_i, l_i, ] <- as.numeric(data_test_grid[i, covars])
    test_has_row[t_idx_i, l_i] <- TRUE
  }
}

# Indici di colonna (interi) per w_obs, invece del lookup per nome
# (paste0() + match implicito di [.matrix) dentro il loop dei draw: con
# ~[n_train x anni x 365] nomi di colonna (per NO2 circa 66 mila) e due
# lookup per giorno, e' risultato il vero collo di bottiglia rimasto dopo il
# fix sopra (misurato: ~5-6 s/draw, non i <1 s attesi). Si costruisce una
# volta sola per (anno, giorno) -- non dipende dal draw m -- e si riusa; per
# il giorno precedente (l-1) e' lo stesso array, indicizzato un giorno indietro.
w_idx_arr <- array(NA_integer_, dim = c(length(years), length(days), n_train),
                   dimnames = list(year = years, day = days, s = seq_len(n_train)))
for (t_idx in seq_along(years)) {
  for (l in days) {
    w_idx_arr[t_idx, l, ] <- match(paste0("t", years[t_idx], "l", l, "s", seq_len(n_train)),
                                   colnames(mod$p.st.samples))
  }
}
# Con indici interi un nome non trovato da' NA silenziosi nelle predizioni
# (il lookup per nome della versione precedente dava errore): meglio fermarsi.
stopifnot(!anyNA(w_idx_arr))

cat("Inizio kriging sulla stazione tenuta fuori...\n")
t0_krig <- Sys.time()

for (m in seq_len(mcmc_iter)) {
  
  beta_vec  <- as.numeric(mod$p.params.samples[m, covars])
  intercept <- if (has_intercept) as.numeric(mod$p.params.samples[m, "(Intercept)"]) else 0
  
  rho     <- as.numeric(mod$p.st.samples[m, "rho"])
  phi     <- as.numeric(mod$p.st.samples[m, "phi"])
  sigma_w <- as.numeric(mod$p.st.samples[m, "sigma"])
  
  R_oo <- exp(-phi * dist_oo)
  R_op <- exp(-phi * dist_op)
  R_po <- t(R_op)
  
  R_oo_inv <- solve(R_oo + diag(jitter, n_train))
  K_po     <- R_po %*% R_oo_inv
  
  krig_frac     <- as.numeric(K_po %*% R_op)
  sigma2_marg   <- sigma_w^2 / (1 - rho^2)
  sigma2_cond_1 <- max(sigma2_marg * (1 - krig_frac), 0)
  sigma2_innov  <- max(sigma_w^2 * (1 - krig_frac), 0)
  
  w_prev <- NA_real_
  
  for (t_idx in seq_along(years)) {
    t_val <- years[t_idx]
    for (l in days) {
      
      # Nessuna riga per la stazione test in questo (anno, giorno): salta il
      # giorno e riparte con kriging marginale al prossimo (w_prev NA).
      # Se la riga c'e' ma una covariata e' NA, invece, il kriging di w
      # prosegue comunque (w_prev resta valido per il giorno dopo): solo la
      # predizione xbeta di QUESTO giorno diventa NA, propagata da sum().
      if (!test_has_row[t_idx, l]) {
        Y_pred[m, t_idx, l] <- NA_real_
        w_prev <- NA_real_
        next
      }
      
      X_tl  <- X_test_arr[t_idx, l, ]
      xbeta <- intercept + sum(X_tl * beta_vec)
      
      w_obs <- mod$p.st.samples[m, w_idx_arr[t_idx, l, ]]
      
      if (l == 1 || is.na(w_prev)) {
        mu_cond <- as.numeric(K_po %*% w_obs)
        w_star  <- rnorm(1, mu_cond, sqrt(sigma2_cond_1 + jitter))
      } else {
        w_obs_l1  <- mod$p.st.samples[m, w_idx_arr[t_idx, l - 1, ]]
        innov_obs <- w_obs - rho * w_obs_l1
        mu_2      <- rho * w_prev + as.numeric(K_po %*% innov_obs)
        w_star    <- rnorm(1, mu_2, sqrt(sigma2_innov + jitter))
      }
      
      Y_pred[m, t_idx, l] <- xbeta + w_star
      w_prev <- w_star
    }
  }
  
  if (m %% 100 == 0) {
    cat(sprintf("  draw %d/%d (%.1f min)\n", m, mcmc_iter,
                as.numeric(Sys.time() - t0_krig, units = "mins")))
  }
}

cat(sprintf("Kriging completato in %.1f min\n",
            as.numeric(Sys.time() - t0_krig, units = "mins")))


# 9. Predizioni sulla stazione tenuta fuori ----------------------------------------
# Puntuale: media a posteriori di Xbeta + w*. Banda 95% per la coverage:
# quantili 2.5/97.5 di Xbeta + w* + eps, con eps ~ N(0, sigma_eps^2) per draw.

obs_rows <- data_test_grid %>%
  filter(!is.na(y), year_model %in% years)
n_obs <- nrow(obs_rows)
cat("Osservazioni valide per la stazione tenuta fuori:", n_obs, "\n")

pred_samples_mat <- matrix(NA_real_, nrow = mcmc_iter, ncol = n_obs)
for (i in seq_len(n_obs)) {
  t_idx <- which(years == obs_rows$year_model[i])
  pred_samples_mat[, i] <- Y_pred[, t_idx, obs_rows$day_model[i]]
}

y_obs_mod  <- obs_rows$y
y_pred_mod <- colMeans(pred_samples_mat, na.rm = TRUE)

y_pred_full_lo <- y_pred_full_hi <- numeric(n_obs)
for (i in seq_len(n_obs)) {
  y_full_i <- pred_samples_mat[, i] +
    rnorm(mcmc_iter, mean = 0, sd = sigma_eps_samples)
  y_pred_full_lo[i] <- quantile(y_full_i, 0.025, na.rm = TRUE)
  y_pred_full_hi[i] <- quantile(y_full_i, 0.975, na.rm = TRUE)
}


# 10. Metriche ---------------------------------------------------------------------
# Scala originale: backtransform(media su scala modello) non e' la media in
# scala originale (Jensen) ma circa la mediana predittiva. Stessa scelta di
# loso_no2_ts.R, quindi metriche confrontabili con la LOSO precedente. Gli
# estremi della banda invece si retrotrasformano esattamente (i quantili sono
# equivarianti per trasformazioni monotone crescenti).

compute_metrics <- function(obs, pred, ci_lo, ci_hi) {
  valid <- !is.na(obs) & !is.na(pred)
  list(
    n        = sum(valid),
    RMSE     = sqrt(mean((pred[valid] - obs[valid])^2)),
    MAE      = mean(abs(pred[valid] - obs[valid])),
    bias     = mean(pred[valid] - obs[valid]),
    coverage = mean(obs[valid] >= ci_lo[valid] & obs[valid] <= ci_hi[valid]),
    r        = cor(pred[valid], obs[valid], use = "complete.obs")
  )
}

metrics_mod <- compute_metrics(
  obs   = y_obs_mod,
  pred  = y_pred_mod,
  ci_lo = y_pred_full_lo,
  ci_hi = y_pred_full_hi
)

y_obs_orig  <- backtransform(y_obs_mod)
y_pred_orig <- backtransform(y_pred_mod)
ci_lo_orig  <- backtransform(y_pred_full_lo)
ci_hi_orig  <- backtransform(y_pred_full_hi)

metrics_orig <- compute_metrics(
  obs   = y_obs_orig,
  pred  = y_pred_orig,
  ci_lo = ci_lo_orig,
  ci_hi = ci_hi_orig
)

cat("\n--- Metriche scala modello ---\n")
print(as.data.frame(metrics_mod))

cat("\n--- Metriche scala originale (µg/m³) ---\n")
print(as.data.frame(metrics_orig))


# 11. Salva risultati ----------------------------------------------------------------

out <- list(
  pollutant    = poll_col,
  s_out        = s_out,
  chain_id     = chain_id,
  station_name = coords_test$station_old,
  formula      = this_formula,
  n_samples = n_samples, n_burnin = n_burnin, n_thin = n_thin, mcmc_iter = mcmc_iter,
  
  data_test    = obs_rows %>% select(date, year_model, day_model, y_mod = y),
  y_pred_mod   = y_pred_mod,
  y_pred_orig  = y_pred_orig,
  ci_lo_mod    = y_pred_full_lo,
  ci_hi_mod    = y_pred_full_hi,
  ci_lo_orig   = ci_lo_orig,
  ci_hi_orig   = ci_hi_orig,
  
  metrics_mod  = metrics_mod,
  metrics_orig = metrics_orig
)

out_file <- file.path(out_dir, sprintf("%s_s%02d_chain%d_results.rds", poll_tag, s_out, chain_id))
saveRDS(out, out_file)

tibble(
  run_tag = run_tag, pollutant = poll_col,
  s_out = s_out, station_name = coords_test$station_old, chain_id = chain_id,
  n_stations = n_stations,
  n_samples = n_samples, n_burnin = n_burnin, n_thin = n_thin,
  elapsed_min = round(elapsed_min, 2),
  min_per_1k_it = round(elapsed_min / (n_samples + n_burnin) * 1000, 3),
  n_threads = n_threads, formula = this_formula,
  rmse_orig = metrics_orig$RMSE, bias_orig = metrics_orig$bias,
  coverage = metrics_orig$coverage, r_orig = metrics_orig$r,
  out_file = out_file
) %>%
  write.csv(file.path(out_dir, sprintf("%s_s%02d_chain%d_timing.csv", poll_tag, s_out, chain_id)),
            row.names = FALSE)

cat("\nSalvato:", out_file, "\n")
