# 23 novembre 2026 - TS
# rif. RomaEpi_Mean/no2_RomaEpi_2_parallel_ts.R e Claude/RomaEpi (quantiles)/RomaEpi_parallel_2.ts
# 75k, 37.5k, 3 chains


library(dplyr) ; library(lubridate) ; library(purrr) ; library(stringr) ; library(spTReg) ; library(sf) ; library(tidyr) ; library(tibble)
# dati_stazioni_puliti_std_postPM25 <- readRDS("dati_stazioni_20112022_joinato_mean_postJona_std_TS_covdagrid_std_postPM25.rds")
# dati_stazioni_puliti_std_postPM25 <- dati_stazioni_puliti_std_postPM25 %>% as_tibble()
dati_working <- readRDS("RomaComuneEpi/dati_working.rds")

print(packageVersion("spTReg"))

# Fix dati_working --------------------------------------------------------

# Seleziona colonne che ci servono
dati_working_mean <- dati_working %>% 
  select(name, station, date, pollutant, station_type, daily_mean_trasf, geometry, X, Y, idcellnew, 
         day_type, is_holiday,
         blh_00_std, blh_12_std, lag1_blh_std, 
         d2m_mean_std, t2m_mean_std, lag1_t2m_std,
         tp_mm_day_std, sp_mean_std, lag1_sp_std, wind_speed_std,
         isa.dd.s_std, restot.dd.s_std, length.tot.dd.s_std)

# Fix NA variabili spaziali
dati_working_mean %>% 
  summarise(across(all_of(everything()), ~mean(is.na(.))*100)) %>% 
  pivot_longer(
    cols = everything(),
    values_to = "mean_na",
    names_to = "col"
  ) %>% 
  arrange(desc(mean_na))

dati_working_mean <- dati_working_mean %>% 
  group_by(station) %>%
  fill(all_of(c("geometry", "X", "Y", "idcellnew", "isa.dd.s_std", "restot.dd.s_std", "length.tot.dd.s_std")), 
       .direction = "downup") %>%
  ungroup()

# day_we
dati_working_mean <- dati_working_mean %>%
  mutate(day_we = as.integer(day_type == "WE/Holiday"))


# Dati NO2 -------------------------------------------------------------------------


dati_working_NO2 <- dati_working_mean %>% 
  filter(pollutant == "NO2") 

data_NO2 <- dati_working_NO2 %>% 
  rename(station_old = station) %>% 
  mutate(
    station = match(station_old, sort(unique(station_old))),
    year = year(date),
    day = yday(date)
  ) %>% 
  rename(
    s = station,
    t = year,
    l = day,
    y = daily_mean_trasf
  ) %>% 
  mutate(
    y = if_else(y == 0, NA_real_, y)
  ) %>% 
  mutate(
    year_model = year(date) - 2010,
    day_model = yday(date) - if_else(
      leap_year(date) & month(date) > 2,
      1L,
      0L
    ),
    date_model = as.Date("2000-01-01") +
      (year_model - 1L) * 400L +
      (day_model - 1L),
    isa_cen = isa.dd.s_std - -4.388308e-13
  ) %>% 
  arrange(s, date)

# Coordinate stazioni -------------------------------------------------------------------------

coords <- dati_working_NO2 %>% 
  filter(!is.na(X)) %>%
  distinct(station_old = station, X, Y) %>% 
  mutate(
    s = match(station_old, sort(unique(station_old))),
    X_km = X / 1000,
    Y_km = Y / 1000
  ) %>% 
  arrange(s)

lookup <- data_NO2 %>% 
  distinct(s, station_old, idcellnew) %>% 
  arrange(s)



# Run chain ----------------------------------------------------------------

chain_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))

if (!chain_id %in% c(1, 2, 3, 4, 5)) {
  stop("chain_id deve essere 1 oppure 2 oppure 3")
}

set.seed(1000 + chain_id)

n_samples_chain <- case_when(
  chain_id == 1 ~ 100000,
  chain_id == 2 ~ 100000,
  chain_id == 3 ~ 100000
)

out_file <- paste0("no2_RomaEpiMean_EST_chain", chain_id, "_ts.rds")

t0 <- Sys.time()

fit_chain <- spTm(
  formula = "y ~ day_we + blh_00_std + blh_12_std + d2m_mean_std + t2m_mean_std + tp_mm_day_std + sp_mean_std",
  na.action = na.pass,
  dates = data_NO2$date_model,
  data = data_NO2 %>% as.data.frame(),
  w.bool = TRUE,
  method = "mean",
  parallel = TRUE,
  coords = as.matrix(coords %>% select(X_km, Y_km)),
  priors = list(
    beta  = c(0, 1 / 10^16),
    sigma = c(0.1, 0.1),
    tp = list(
      beta  = c(0, 1 / 10^16),
      rho   = c(0, 1 / 10^16),
      sigma = c(0.1, 0.1)
    ),
    sp = list(
      beta  = c(0, 1 / 10^16),
      sigma = c(0.1, 0.1),
      phi   = c(2, 10.95)
    ),
    st = list(
      rho   = c(0, 1 / 10^16),
      sigma = c(0.1, 0.1),
      phi   = c(2, 10.95)
    )
  ),
  starting = list(
    beta  = 0.01,
    sigma = 1,
    tp = list(
      tp    = 0,
      beta  = 0,
      rho   = 0.98,
      sigma = 1
    ),
    sp = list(
      sp    = 0,
      beta  = 0,
      sigma = 1,
      phi   = 0.091
    ),
    st = list(
      st    = 0,
      rho   = 0.98,
      sigma = 1,
      phi   = 0.091
    )
  ),
  n.samples = 75000,
  n.burnin  = 37500,
  n.thin    = 75,
  verbose   = TRUE,
  n.report  = 15000
)

print(Sys.time() - t0)

saveRDS(fit_chain, out_file)
