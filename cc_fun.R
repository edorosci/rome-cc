# 3 luglio - MAC
# funzioni per case_crossover
# rif RomaComuneEpi/case_crossover_fun_2.R
# sono un po' aggiustate, levando ad esempio i riferimenti ai tau etc

# per inquinante devono girare:
# 6 modelli lag singoli (0, 1, ..., 5)
# 3 modelli lag medi (01, 25, 05)
# 1 modello lag distribuiti non vincolati (0 + 1 + ... + 5)
# 1 modello lag distribuiti vincolati (crossbasis con lag da 0 a 5 dell'exp_var)

# only for local debug
# df_mort_nat <- readRDS("~/Library/CloudStorage/GoogleDrive-edoardo.rosci@uniroma1.it/Drive condivisi/Me medesimo/Inquinanti Lazio/RomaComuneEpi/RomaEpi_mean/casecrossover/build_dataset/df_mort_nat_REpiMean.rds")

###########################################
############ PRE-PROCESSING ###############
###########################################

# Compute mean lag ---------------------------------------------------
# calcola lag medi 01, 25 e 05
# prende data, per ciascun elemento di exp_vars calcola (partendo dalle variabili del tipo exp_var_lag1, ..., exp_var_lag5)
# le colonne "..._lag01"  "..._lag25"  "...n_lag05", etc

compute_mean_lag <- function(data, exp_vars) {
  
  data %>% 
    mutate(
      across(
        all_of(exp_vars),
        list(
          mean_lag01 = ~ (.x + get(paste0(cur_column(), "_lag1"))) / 2,
          
          mean_lag25 = ~ (
            get(paste0(cur_column(), "_lag2")) +
              get(paste0(cur_column(), "_lag3")) +
              get(paste0(cur_column(), "_lag4")) +
              get(paste0(cur_column(), "_lag5"))
          ) / 4,
          
          mean_lag05 = ~ (
            .x +
              get(paste0(cur_column(), "_lag1")) +
              get(paste0(cur_column(), "_lag2")) +
              get(paste0(cur_column(), "_lag3")) +
              get(paste0(cur_column(), "_lag4")) +
              get(paste0(cur_column(), "_lag5"))
          ) / 6
        ),
        .names = "{.col}_{.fn}"
      )
    )
}

# es. 
# df_mort_nat %>% compute_mean_lag(c("no2_obs")) %>% select(contains("no2_obs")) %>% View()







# Compute iqr_delta -------------------------------------------------------
# calcola per la variabile exp_var l'iqr del vettore differenza 
# tra valore nei casi e valore nei controlli

compute_delta_iqr <- function(data, exp_var){
  
  if (!is.character(exp_var) || length(exp_var) != 1) {
    stop("exp_var must be a dimension 1 string.")
  }
  
  if (!exp_var %in% names(data)) {
    stop("In data, exp_var is missing: ", exp_var)
  }
  
  data %>% 
    select(
      all_of(c("id", "status", exp_var))
    ) %>% 
    pivot_longer(
      cols = all_of(exp_var),
      names_to = c("pollutant"),
      values_to = "value"
    ) %>% 
    group_by(id, pollutant) %>% 
    summarise(
      case = value[status == 1][1],
      control = mean(value[status == 0], na.rm = TRUE),
      .groups = "drop"
    ) %>% 
    mutate(
      delta = case - control
    ) %>% 
    summarise(
      iqr_delta = quantile(delta, 0.75, na.rm = TRUE) -
        quantile(delta, 0.25, na.rm = TRUE)
    ) %>% 
    pull(iqr_delta)
  
}

# es.
# df_mort_nat %>% compute_delta_iqr("no2_est")


###########################################
######## clogit (NO crossbasis) ###########
###########################################

# Run clogit (NO crossbasis) --------------------------------------------------------------
# funziona per far girare
# lag singoli (0, 1, ...5) -> "single" with lag = 0, lag = 1 etc
# lag medi (01, 25, 05) -> "mean_lag01", "mean_lag25", "mean_lag05"
# lag distribuiti non vincolati (0 + 1 + ... + 5) -> "distributed" with lag = 5
# fa anche girare modelli con lag05 lineare vs ns = "2", aggiunto argomento exp_form = c("linear", "ns")
# per avere i risultati come nella versione 1 usare sempre "linear", altrimenti userà ns(..., df = 2)

fit_clogit <- function(exp_var, 
                       lag = 0, 
                       agg = "single", 
                       data, cb_vars, exp_form = "linear", ns_df = 2) {
  
  exp_form <- match.arg(exp_form, choices = c("linear", "ns"))
  if (!is.numeric(ns_df) || length(ns_df) != 1 || ns_df < 1) {
    
    stop("ns_df must be a positive number.")
    
  }
  
  if (!is.character(exp_var) || length(exp_var) != 1) {
    stop("exp_var must be a dimension 1 string")
  }
  
  if (!is.numeric(lag) || length(lag) != 1 || lag < 0 || lag != as.integer(lag)) {
    stop("lag must be integer >= 0.")
  }
  
  if (agg == "distributed" && lag != 5) {
    stop("Per agg = 'distributed' lag deve essere 5 (range fisso 0-5 del disegno).")
  }
  
  if(!agg %in% c("single", "mean_lag01", "mean_lag25", "mean_lag05", "distributed"))
    stop("agg must be 'single', 'mean_lag01', 'mean_lag25', 'mean_lag05', or 'distributed'")
  
  lag_vars <- if (lag == 0) {
    exp_var
  } else {
    c(exp_var, paste0(exp_var, "_lag", 1:lag))
  }
  
  exp_var_model <- dplyr::case_when(
    
    # single lags
    agg == "single" & lag == 0 ~ exp_var,
    agg == "single" & lag > 0 ~ paste0(exp_var, "_lag", lag),
    
    # mean lags
    agg == "mean_lag01" ~ paste0(exp_var, "_mean_lag01"),
    agg == "mean_lag25" ~ paste0(exp_var, "_mean_lag25"),
    agg == "mean_lag05" ~ paste0(exp_var, "_mean_lag05"),
    
    # distributed (unconstrained)
    agg == "distributed" ~ paste(lag_vars, collapse = " + ")
    
    # per distributed (constrained) con crossbasis -> altra funzione, altra estrazione
  )
  
  vars_to_check <- if (agg == "distributed") {
    lag_vars
  } else {
    exp_var_model
  }
  
  if (!all(vars_to_check %in% names(data))) {
    missing_vars <- vars_to_check[!vars_to_check %in% names(data)]
    stop("In data, following variables are missing: ", paste(missing_vars, collapse = ", "))
  }
  
  exp_term <- dplyr::case_when(
    exp_form == "linear" ~ exp_var_model,
    exp_form == "ns" & agg != "distributed" ~ paste0("splines::ns(", exp_var_model, ", df = ", ns_df, ")"),
    exp_form == "ns" & agg == "distributed" ~ NA_character_
  )
  
  if (is.na(exp_term)) {
    stop("exp_form = 'ns' is not currently implemented for agg = 'distributed'.")
  }
  
  rhs <- c(exp_term, cb_vars, "strata(id)") %>% 
    paste(collapse = " + ")
  
  fml <- as.formula(paste("status ~", rhs))
  
  mod <- survival::clogit(fml, data = data)
  mod
}

# es.
# fit_clogit("q50_no2", 
#            lag = 0, 
#            agg = "mean_lag01", 
#            df_mort_nat %>% 
#              compute_mean_lag("q50_no2"), 
#            cb_vars)
# fa girare modello: y ~ q50_no2_lag01 + cb_temp + strata(id)
# fit_clogit("q50_no2", 
#             lag = 5, 
#             agg = "distributed", 
#             df_mort_nat, 
#             cb_vars)
# fa girare modello: y ~ q50_no2 + q50_no2_lag1 + ... + q50_no2_lag5 + cb_temp + strata(id)

# es. con confronto linear vs splines
# fit_clogit("q50_no2",
#            lag = 0,
#            agg = "mean_lag01",
#            df_mort_nat %>%
#              compute_mean_lag("q50_no2"),
#            cb_vars,
#            exp_form = "linear",
#            ns_df = 2)
# fitta: y ~ q50_no2_mean_lag01 + cb_temp + strata(id)
# fit_clogit("q50_no2",
#            lag = 0,
#            agg = "mean_lag01",
#            df_mort_nat %>%
#              compute_mean_lag("q50_no2"),
#            cb_vars,
#            exp_form = "ns",
#            ns_df = 2)
# fitta: y ~ splines::ns(q50_no2_mean_lag01, df=2) + cb_temp + strata(id)


# Check vari per correttezza clogit output --------------------------------

validate_clogit_args <- function(exp_var, lag, agg) {
  if (!is.character(exp_var) || length(exp_var) != 1) {
    stop("exp_var must be a dimension 1 string")
  }
  if (!is.numeric(lag) || length(lag) != 1 || lag < 0 || lag != as.integer(lag)) {
    stop("lag must be integer >= 0.")
  }
  if (!agg %in% c("single", "mean_lag01", "mean_lag25", "mean_lag05", "distributed")) {
    stop("agg must be 'single', 'mean_lag01', 'mean_lag25', 'mean_lag05', or 'distributed'")
  }
  if (agg == "distributed" && lag != 5) {
    stop("Per agg = 'distributed' lag deve essere 5 (range fisso 0-5 del disegno).")
  }
  invisible(TRUE)
}

get_terms_to_extract <- function(exp_var, lag = 0, agg = "single") {
  validate_clogit_args(exp_var, lag, agg)
  
  if (agg == "distributed") {
    # a questo punto lag == 5 è garantito da validate_clogit_args
    return(c(exp_var, paste0(exp_var, "_lag", 1:lag)))
  }
  
  dplyr::case_when(
    agg == "single" & lag == 0 ~ exp_var,
    agg == "single" & lag > 0  ~ paste0(exp_var, "_lag", lag),
    agg == "mean_lag01"        ~ paste0(exp_var, "_mean_lag01"),
    agg == "mean_lag25"        ~ paste0(exp_var, "_mean_lag25"),
    agg == "mean_lag05"        ~ paste0(exp_var, "_mean_lag05")
  )
}

get_lag_metadata <- function(term, exp_var, lag = 0, agg = "single") {
  validate_clogit_args(exp_var, lag, agg)
  
  tibble::tibble(
    lag_type = dplyr::case_when(
      agg == "single" ~ "single",
      agg %in% c("mean_lag01", "mean_lag25", "mean_lag05") ~ "mean",
      agg == "distributed" ~ "distributed"
    ),
    lag_label = dplyr::case_when(
      agg == "single" ~ paste0("lag", lag),
      agg == "mean_lag01" ~ "mean_lag01",
      agg == "mean_lag25" ~ "mean_lag25",
      agg == "mean_lag05" ~ "mean_lag05",
      agg == "distributed" ~ paste0("distributed_0_", lag)
    ),
    lag = dplyr::case_when(
      agg %in% c("mean_lag01", "mean_lag25", "mean_lag05") ~ NA_integer_,
      term == exp_var ~ 0L,
      stringr::str_detect(term, "_lag\\d+$") ~
        as.integer(stringr::str_extract(term, "\\d+$")),
      TRUE ~ NA_integer_
    )
  )
}


# Extract clogit results (NO crossbasis) --------------------------------------------------


extract_clogit <- function(mod, exp_var, lag = 0, agg = "single", data) {
  validate_clogit_args(exp_var, lag, agg)
  if (!exp_var %in% names(data)) {
    stop("exp_var '", exp_var, "' non presente in data.")
  }
  
  terms_to_extract <- get_terms_to_extract(exp_var = exp_var, lag = lag, agg = agg)
  
  # IQR della variabile originale
  ## ATTENZIONE! Per lag0 stai usando iqr di quella variabile
  ## per tutti gli altri lag stai usando iqr del lag0, quindi non proprio di quel modello
  ## per omogeneità per ora faccio così, altrimenti andrebbe calcolata sulla base del modello girato etc
  ## visto che per ora mi interessa calcolare modelli diversi (per uno stesso inquinante, tau) accetto scala unica
  ## MAGARI una volta scelto il best model si possono usare iqr diversi
  iqr_exp <- data %>%
    summarise(
      iqr_exp = quantile(.data[[exp_var]], 0.75, na.rm = TRUE) -
        quantile(.data[[exp_var]], 0.25, na.rm = TRUE)
    ) %>%
    pull(iqr_exp)
  
  iqr_delta <- compute_delta_iqr(data, exp_var)
  
  out <- broom::tidy(mod, conf.int = TRUE) %>%
    filter(term %in% terms_to_extract) %>%
    mutate(
      exposure = exp_var,
      pollutant = stringr::str_extract(exp_var, "no2|pm10|pm25"),
      iqr_exp = iqr_exp,
      iqr_delta = iqr_delta
    ) %>%
    rowwise() %>%
    mutate(lag_meta = list(get_lag_metadata(term, exp_var, lag, agg))) %>%
    ungroup() %>%
    tidyr::unnest(lag_meta) %>%
    transmute(
      exposure, pollutant, lag_type, lag_label, lag, term,
      beta = estimate, se = std.error, p = p.value,
      
      RR_10 = exp(beta * 10),
      inf_RR_10 = exp(conf.low * 10),
      sup_RR_10 = exp(conf.high * 10),
      IR_10 = (RR_10 - 1) * 100,
      inf_IR_10 = (inf_RR_10 - 1) * 100,
      sup_IR_10 = (sup_RR_10 - 1) * 100,
      
      RR_IQR = exp(beta * iqr_exp),
      inf_RR_IQR = exp(conf.low * iqr_exp),
      sup_RR_IQR = exp(conf.high * iqr_exp),
      IR_IQR = (RR_IQR - 1) * 100,
      inf_IR_IQR = (inf_RR_IQR - 1) * 100,
      sup_IR_IQR = (sup_RR_IQR - 1) * 100,
      
      RR_IQR_delta = exp(beta * iqr_delta),
      inf_RR_IQR_delta = exp(conf.low * iqr_delta),
      sup_RR_IQR_delta = exp(conf.high * iqr_delta),
      IR_IQR_delta = (RR_IQR_delta - 1) * 100,
      inf_IR_IQR_delta = (inf_RR_IQR_delta - 1) * 100,
      sup_IR_IQR_delta = (sup_RR_IQR_delta - 1) * 100
    )
  
  if (nrow(out) != length(terms_to_extract)) {
    warning(
      "Attesi ", length(terms_to_extract), " termini (",
      paste(terms_to_extract, collapse = ", "),
      "), trovati ", nrow(out), " in mod. Controlla che exp_var/lag/agg corrispondano a come è stato fittato il modello."
    )
  }
  
  out
}


###################################
######## clogit crossbasis ########
###################################

# Run clogit w crossbasis -------------------------------------------------
# a me serve con colonne da 0 a 5
# come output non mi basta avere mod, servono anche altri termini aggiuntivi per fare l'estrazione dei risultati (crosspred!)

fit_clogit_cb <- function(exp_var, lag = 5, agg = "crossbasis", data, cb_vars,
                          argvar = list(fun = "lin"),
                          arglag = list(fun = "ns", df = 2)) {
  
  if (!is.character(exp_var) || length(exp_var) != 1) {
    stop("exp_var must be a dimension 1 string")
  }
  
  if (!is.numeric(lag) || length(lag) != 1 || lag < 0 || lag != as.integer(lag)) {
    stop("lag must be integer >= 0.")
  }
  
  if (agg != "crossbasis") {
    stop("agg must be 'crossbasis'. Use fit_clogit_lag() for non-crossbasis models.")
  }
  
  lag_vars <- if (lag == 0) {
    exp_var
  } else {
    c(exp_var, paste0(exp_var, "_lag", 1:lag))
  }
  
  if (!all(lag_vars %in% names(data))) {
    missing_vars <- lag_vars[!lag_vars %in% names(data)]
    stop("In data, following variables are missing: ", paste(missing_vars, collapse = ", "))
  }
  
  cb_poll <- dlnm::crossbasis(
    as.matrix(data[, lag_vars]),
    lag = lag,
    argvar = argvar,
    arglag = arglag
  )
  
  rhs <- c("cb_poll", cb_vars, "strata(id)") %>% 
    paste(collapse = " + ")
  
  fml <- as.formula(paste("status ~", rhs))
  
  mod <- survival::clogit(fml, data = data)
  # mod
  list(
    model = mod,
    cb = cb_poll,
    exp_var = exp_var,
    lag = lag,
    agg = agg,
    lag_vars = lag_vars,
    argvar = argvar,
    arglag = arglag
  )
}

# fit_cb <- fit_clogit_cb("q50_no2", lag = 5, agg = "crossbasis", data = df_mort_nat, cb_vars)
# mod_cb <- fit_clogit_cb("q50_no2", lag = 5, agg = "crossbasis", data = df_mort_nat, cb_vars)$model

# Extract clogit results w crossbasis -------------------------------------

extract_clogit_cb <- function(fit_cb, data, type = c("overall", "lag_specific", "both")) {
  
  type <- match.arg(type)
  
  mod <- fit_cb$model
  cb_poll <- fit_cb$cb
  exp_var <- fit_cb$exp_var
  max_lag <- fit_cb$lag
  
  iqr_exp <- data %>% 
    summarise(
      iqr_exp = quantile(.data[[exp_var]], 0.75, na.rm = TRUE) -
        quantile(.data[[exp_var]], 0.25, na.rm = TRUE)
    ) %>% 
    pull(iqr_exp)
  
  iqr_delta <- compute_delta_iqr(data, exp_var)
  
  at_values <- c(10, iqr_exp, iqr_delta)
  
  pred <- dlnm::crosspred(
    cb_poll,
    mod,
    at = at_values,
    cen = 0,
    cumul = TRUE,
    model.link = "log"
  )
  
  exposure_meta <- tibble::tibble(
    exposure = exp_var,
    pollutant = stringr::str_extract(exp_var, "no2|pm10|pm25"),
    lag_type = "distributed_cb",
    lag_label = paste0("cb_0_", max_lag)
  )
  
  # effetto cumulativo overall lag 0-lag
  res_overall <- tibble(
    effect_type = "overall",
    lag = NA_integer_,
    term = "crossbasis_overall",
    
    RR_10 = pred$allRRfit[1],
    inf_RR_10 = pred$allRRlow[1],
    sup_RR_10 = pred$allRRhigh[1],
    
    RR_IQR = pred$allRRfit[2],
    inf_RR_IQR = pred$allRRlow[2],
    sup_RR_IQR = pred$allRRhigh[2],
    
    RR_IQR_delta = pred$allRRfit[3],
    inf_RR_IQR_delta = pred$allRRlow[3],
    sup_RR_IQR_delta = pred$allRRhigh[3]
  )
  
  
  
  # effetti lag-specifici vincolati
  res_lag_specific <- tibble(
    effect_type = "lag_specific",
    lag = seq(0, max_lag),
    term = paste0("crossbasis_lag", seq(0, max_lag)),
    
    RR_10 = as.numeric(pred$matRRfit[1, ]),
    inf_RR_10 = as.numeric(pred$matRRlow[1, ]),
    sup_RR_10 = as.numeric(pred$matRRhigh[1, ]),
    
    RR_IQR = as.numeric(pred$matRRfit[2, ]),
    inf_RR_IQR = as.numeric(pred$matRRlow[2, ]),
    sup_RR_IQR = as.numeric(pred$matRRhigh[2, ]),
    
    RR_IQR_delta = as.numeric(pred$matRRfit[3, ]),
    inf_RR_IQR_delta = as.numeric(pred$matRRlow[3, ]),
    sup_RR_IQR_delta = as.numeric(pred$matRRhigh[3, ])
  )
  
  res <- case_when(
    type == "overall" ~ "overall",
    type == "lag_specific" ~ "lag_specific",
    type == "both" ~ "both"
  )
  
  if (type == "overall") {
    out <- res_overall
  }
  if (type == "lag_specific") {
    out <- res_lag_specific
  }
  if (type == "both") {
    out <- bind_rows(res_overall, res_lag_specific)
  }
  
  out %>% 
    mutate(
      exposure = exp_var,
      pollutant = stringr::str_extract(exp_var, "no2|pm10|pm25"),
      lag_type = "crossbasis",
      lag_label = paste0("crossbasis_0_", fit_cb$lag),
      
      beta = NA_real_, se = NA_real_, p = NA_real_, # li fisso NA perchè qui non hanno senso
      # ci sono solo per fare bind_rows con output degli altri clogit!
      
      IR_10 = (RR_10 - 1) * 100,
      inf_IR_10 = (inf_RR_10 - 1) * 100,
      sup_IR_10 = (sup_RR_10 - 1) * 100,
      
      IR_IQR = (RR_IQR - 1) * 100,
      inf_IR_IQR = (inf_RR_IQR - 1) * 100,
      sup_IR_IQR = (sup_RR_IQR - 1) * 100,
      
      IR_IQR_delta = (RR_IQR_delta - 1) * 100,
      inf_IR_IQR_delta = (inf_RR_IQR_delta - 1) * 100,
      sup_IR_IQR_delta = (sup_RR_IQR_delta - 1) * 100
    ) %>% 
    select(
      exposure, pollutant,
      lag_type, lag_label, effect_type, lag, term, beta, se, p,
      RR_10, inf_RR_10, sup_RR_10,
      IR_10, inf_IR_10, sup_IR_10,
      RR_IQR, inf_RR_IQR, sup_RR_IQR,
      IR_IQR, inf_IR_IQR, sup_IR_IQR,
      RR_IQR_delta, inf_RR_IQR_delta, sup_RR_IQR_delta,
      IR_IQR_delta, inf_IR_IQR_delta, sup_IR_IQR_delta
    )
}

# extract_clogit_cb(fit_cb, data = df_mort_nat, type = "both")


###################################
######## Run all CC models ########
###################################

# Run all case-crossover models for one exposure variable ------------------
# per un singolo exp_var (es. "no2_obs" o "no2_est") fa girare:
#   - 6 modelli a lag singolo (0-5)
#   - 3 modelli a lag medio (01, 25, 05)
#   - 1 modello a lag distribuito non vincolato (0+1+...+5)
#   - 1 modello a lag distribuito vincolato (crossbasis 0-5)
# ritorna un'unica tibble con tutti i risultati bind_rows-ati; le colonne
# lag_type/lag_label (gia' presenti negli extract_*) permettono di
# distinguere i modelli dopo il bind. Aggiunge anche "source", derivato da
# un pattern sul suffisso di exp_var:
#   _obs -> osservati
#   _est -> stime modelli bayesiani
#   _rf  -> stime random forest esterne, per confronto
#
# IMPORTANTE: data deve gia' avere le colonne "<exp_var>_mean_lag01" etc.
# (vedi compute_mean_lag) prima di chiamare questa funzione.

run_all_cc_models <- function(exp_var, data, cb_vars,
                              argvar = list(fun = "lin"),
                              arglag = list(fun = "ns", df = 2),
                              verbose = TRUE) {

  if (!is.character(exp_var) || length(exp_var) != 1) {
    stop("exp_var must be a dimension 1 string.")
  }

  needed_mean_cols <- paste0(exp_var, c("_mean_lag01", "_mean_lag25", "_mean_lag05"))
  if (!all(needed_mean_cols %in% names(data))) {
    stop(
      "Mancano le colonne mean_lag per '", exp_var, "'. ",
      "Esegui prima data <- data %>% compute_mean_lag('", exp_var, "')."
    )
  }

  results <- list()

  # 1. lag singoli 0-5 -------------------------------------------------------
  for (l in 0:5) {
    mod <- fit_clogit(exp_var, lag = l, agg = "single", data = data, cb_vars = cb_vars)
    results[[paste0("single_lag", l)]] <- extract_clogit(mod, exp_var, lag = l, agg = "single", data = data)
  }

  # 2. lag medi 01 / 25 / 05 --------------------------------------------------
  for (a in c("mean_lag01", "mean_lag25", "mean_lag05")) {
    mod <- fit_clogit(exp_var, lag = 0, agg = a, data = data, cb_vars = cb_vars)
    results[[a]] <- extract_clogit(mod, exp_var, lag = 0, agg = a, data = data)
  }

  # 3. distribuito non vincolato (0-5) ---------------------------------------
  mod <- fit_clogit(exp_var, lag = 5, agg = "distributed", data = data, cb_vars = cb_vars)
  results[["distributed"]] <- extract_clogit(mod, exp_var, lag = 5, agg = "distributed", data = data)

  # 4. distribuito vincolato con crossbasis (0-5) -----------------------------
  fit_cb <- fit_clogit_cb(exp_var, lag = 5, agg = "crossbasis", data = data, cb_vars = cb_vars,
                          argvar = argvar, arglag = arglag)
  results[["crossbasis"]] <- extract_clogit_cb(fit_cb, data = data, type = "both")

  if (verbose) {
    message(sprintf("[%s] %d gruppi di modelli fittati (%d righe totali).",
                    exp_var, length(results), sum(vapply(results, nrow, integer(1)))))
  }

  dplyr::bind_rows(results) %>%
    dplyr::mutate(source = stringr::str_extract(exp_var, "obs|est|rf"), .after = pollutant)
}

# es.
# cb_vars <- grep("^cb_t2m_v[0-9]+\\.l[0-9]+$", names(df_mort_nat), value = TRUE)
# df_no2_obs <- df_mort_nat %>% compute_mean_lag("no2_obs")
# res_no2_obs <- run_all_cc_models("no2_obs", df_no2_obs, cb_vars)
