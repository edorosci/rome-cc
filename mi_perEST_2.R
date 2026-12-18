# 4 dicembre 2026 - MAC/TS
# multiple imputation, v2 (itera prima sugli array) + aggiustato per TeraStat

library(dplyr) ; library(stringr) ; library(mitools)

# TS
# path_dir <- "RomaEpi_mean/"
# path_cc  <- "RomaEpi_mean/"
# path_mi  <- "RomaEpi_mean/mi/"

# MAC
path_dir <- "~/Library/CloudStorage/GoogleDrive-edoardo.rosci@uniroma1.it/Drive condivisi/Me medesimo/Inquinanti Lazio/RomaComuneEpi/RomaEpi_mean/per_EST/kriging/"
path_cc <- "~/Library/CloudStorage/GoogleDrive-edoardo.rosci@uniroma1.it/Drive condivisi/Me medesimo/Inquinanti Lazio/RomaComuneEpi/RomaEpi_mean/per_EST/casecrossover/build_dataset/"
path_mi <- "~/Library/CloudStorage/GoogleDrive-edoardo.rosci@uniroma1.it/Drive condivisi/Me medesimo/Inquinanti Lazio/RomaComuneEpi/RomaEpi_mean/per_EST/casecrossover/mi/"

files <- list.files(path = path_dir,
                    pattern = "_draws.rds")
cause_list <- c("nat", "cvd", "resp")

dates <- tibble(date = seq(as.Date("2011-01-01"), as.Date("2022-12-31"), by = "day")) %>%
  filter(format(date, "%m-%d") != "02-29") %>%
  pull(date)

# dataset case-crossover delle tre cause, letti una volta sola
df_cc_list <- list()
for (cause in cause_list) {
  df_cc_list[[cause]] <- readRDS(paste0(path_cc, "df_mort_", cause, "_REpiMean_perEST.rds")) |>
    select(id, idcellnew = IDCELL, date, status, contains("cb"))
}


# Cycle over pollutants, iterations and causes ----------------------------

res_cause <- list(nat = list(), cvd = list(), resp = list())
t2 <- Sys.time()
for (file in files) { # ciclo sugli inquinanti
  
  arr       <- readRDS(paste0(path_dir, file))
  arr_draws <- arr$draws
  cells     <- dimnames(arr$draws)[[4]]
  poll      <- if_else(str_detect(file, "no2"), "no2", if_else(str_detect(file, "pm25"), "pm25", "pm10"))
  cat(paste0("Pollutant selected: ", poll, "\n"))
  
  betas_poll <- list(nat = list(), cvd = list(), resp = list())
  vcovs_poll <- list(nat = list(), cvd = list(), resp = list())
  
  t1 <- Sys.time()
  for (k in seq_len(dim(arr$draws)[1])) { # ciclo sulle iterazioni
    
    # 1) esposizione dell'iterazione k, costruita una volta sola per tutte le cause
    df_exp_k <- tibble(
      idcellnew = as.double(rep(cells, each  = length(dates))),
      date      = rep(dates, times = length(cells)),
      "{poll}_est" := if (poll == "no2") pmax(0, as.vector(aperm(arr_draws[k, , , ], c(2, 1, 3))))^2
      else expm1(as.vector(aperm(arr_draws[k, , , ], c(2, 1, 3))))   # ordinato per (giorno, anno, cella)
    ) %>%
      group_by(idcellnew) %>%
      mutate(
        "{poll}_est_mean_lag05" := (.data[[paste0(poll, "_est")]] + lag(.data[[paste0(poll, "_est")]], 1) + lag(.data[[paste0(poll, "_est")]], 2) + lag(.data[[paste0(poll, "_est")]], 3) + lag(.data[[paste0(poll, "_est")]], 4) + lag(.data[[paste0(poll, "_est")]], 5)) / 6
      ) %>%
      ungroup()
    
    for (cause in cause_list) { # ciclo sulle cause
      
      # 2) join con il case-crossover della causa
      df_cc_k <- df_exp_k %>%
        inner_join(df_cc_list[[cause]], by = c("idcellnew", "date"))
      
      # 3) fit clogit
      rhs <- c(colnames(df_cc_k)[str_detect(colnames(df_cc_k), "lag05")],
               colnames(df_cc_k)[str_detect(colnames(df_cc_k), "cb")],
               "strata(id)") %>%
        paste(collapse = " + ")
      fml <- as.formula(paste("status ~", rhs))
      
      fit_k <- survival::clogit(fml, data = df_cc_k)
      
      # 4) save res
      betas_poll[[cause]][[k]] <- coef(fit_k)[str_detect(names(coef(fit_k)), "lag05")]
      vcovs_poll[[cause]][[k]] <- vcov(fit_k)[str_detect(rownames(vcov(fit_k)), "lag05"), str_detect(colnames(vcov(fit_k)), "lag05")]
    }
  }
  cat(paste0("Time elapsed: ", format(Sys.time() - t1), "\n"))
  
  # 5) Rubin e backup, per ogni causa
  for (cause in cause_list) {
    res_cause[[cause]][[poll]] <- mitools::MIcombine(results = betas_poll[[cause]], variances = vcovs_poll[[cause]])
    saveRDS(
      list(rubin = res_cause[[cause]][[poll]],
           betas = betas_poll[[cause]], vcovs = vcovs_poll[[cause]]),
      paste0(path_mi, poll, "_", cause, "_rubinres.rds"))
  }
  rm(arr, arr_draws) ; gc()
}
saveRDS(res_cause, paste0(path_mi, "final_res_mi_v2.rds"))
print(format(Sys.time() - t2))
# MAC: 14h (circa 5 no2, 4.6 pm10 e 4.3 pm25)


# Read res_cause to tibble ------------------------------------------------

res_cause |> 
  enframe(
    name = "cause",
    value = "value"
  ) |> 
  unnest_longer(
    col = value,
    indices_to = "pollutant",
    values_to = "mi_res"
  ) |> 
  mutate(
    beta = map_dbl(mi_res, ~ coef(.x)),
    se   = map_dbl(mi_res, ~ sqrt(diag(vcov(.x)))),
    df   = map_dbl(mi_res, ~ .x$df),
    ir_10      = 100 * (exp(10 * beta) - 1),
    ir_10_low  = 100 * (exp(10 * (beta - qt(0.975, df) * se)) - 1),
    ir_10_high = 100 * (exp(10 * (beta + qt(0.975, df) * se)) - 1),
    lambda = map_dbl(mi_res, ~ 100 * sqrt((.x$nimp - 1) / .x$df))
  ) |>
  select(-mi_res)
# cause pollutant    beta       se      df ir_10 ir_10_low ir_10_high lambda
# <chr> <chr>       <dbl>    <dbl>   <dbl> <dbl>     <dbl>      <dbl>  <dbl>
# 1 nat   no2       0.00208 0.000395 165562.  2.10     1.31        2.89   3.47
# 2 nat   pm10      0.00127 0.000354 547504.  1.28     0.576       1.98   1.91
# 3 nat   pm25      0.00228 0.000479 446132.  2.31     1.35        3.28   2.11
# 4 cvd   no2       0.00337 0.000656 299364.  3.43     2.11        4.76   2.58
# 5 cvd   pm10      0.00157 0.000592 566298.  1.58     0.409       2.77   1.87
# 6 cvd   pm25      0.00304 0.000799 368000.  3.08     1.48        4.71   2.33
# 7 resp  no2       0.00210 0.00141  276164.  2.12    -0.662       4.98   2.68
# 8 resp  pm10      0.00143 0.00126  650589.  1.44    -1.04        3.98   1.75
# 9 resp  pm25      0.00238 0.00171  518245.  2.41    -0.963       5.90   1.96
