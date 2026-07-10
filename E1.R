# E1: 5-fold CV comparison of three fitting strategies for a piecewise-exponential
#     antibody-kinetics NLME model.
#   M1 : separate fit per vaccine regimen (M1-AZ, M1-PF)
#   M2 : pooled fit, no covariate
#   M3 : pooled fit, vaccine-regimen covariate on all parameters
# Evaluation: population prediction (eta = 0), log10-scale sRMSE / MAPE per subject.
#
# Input CSV (one row per subject) must contain:
#   Vaccine (e.g. "AZ"/"PF"), 1stVaccine, 2ndVaccine, 3rdVaccine, BI  (dates; BI NA if none),
#   Sab1Val..Sab9Val (antibody values), Sab1Date..Sab9Date (measurement dates).
# Outputs (CSV): fold_assignment, parameter_estimates, individual_metrics, predictions.

suppressPackageStartupMessages({
  library(nlmixr2); library(rxode2)
  library(dplyr); library(tidyr); library(readr)
})

CONFIG <- list(
  input_csv  = "data.csv",
  out_dir    = "results",
  n_folds    = 5,
  seed       = 20260429,
  t_max      = 600,        # follow-up cap (days)
  tb_no_bi   = 9999,       # sentinel time for subjects without BI (>> t_max)
  saem_niter = c(1000, 500),
  saem_print = 100
)

log_msg <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)); flush.console()
}
ensure_dir <- function(path) if (!dir.exists(path)) dir.create(path, recursive = TRUE)

# ---- Data: wide -> long, compute event times relative to 1st dose ----
prepare_data <- function(csv_path) {
  df <- read_csv(csv_path, show_col_types = FALSE)

  df <- df %>%
    group_by(Vaccine) %>%
    mutate(subject_id = sprintf("%s-%03d", Vaccine, row_number())) %>%
    ungroup() %>%
    mutate(bi_status = ifelse(is.na(BI), 0L, 1L)) %>%
    mutate(across(c(`1stVaccine`, `2ndVaccine`, `3rdVaccine`, BI), ~ as.Date(.))) %>%
    mutate(t2 = as.numeric(`2ndVaccine` - `1stVaccine`),
           t3 = as.numeric(`3rdVaccine` - `1stVaccine`),
           tb_obs = as.numeric(BI - `1stVaccine`),
           tb = ifelse(is.na(tb_obs), CONFIG$tb_no_bi, tb_obs))

  long_val <- df %>%
    select(subject_id, Vaccine, bi_status, t2, t3, tb, starts_with("Sab"), `1stVaccine`) %>%
    pivot_longer(matches("^Sab[1-9]Val$"), names_to = "obs_label", values_to = "sab_raw") %>%
    mutate(obs_idx = as.integer(gsub("Sab|Val", "", obs_label)))

  long_dt <- df %>%
    select(subject_id, `1stVaccine`, starts_with("Sab")) %>%
    pivot_longer(matches("^Sab[1-9]Date$"), names_to = "date_label", values_to = "sab_date") %>%
    mutate(obs_idx = as.integer(gsub("Sab|Date", "", date_label)), sab_date = as.Date(sab_date))

  long <- long_val %>%
    select(subject_id, Vaccine, bi_status, t2, t3, tb, obs_idx, sab_raw, `1stVaccine`) %>%
    left_join(long_dt %>% select(subject_id, obs_idx, sab_date), by = c("subject_id", "obs_idx")) %>%
    mutate(time = as.numeric(sab_date - `1stVaccine`)) %>%
    filter(!is.na(sab_raw), time <= CONFIG$t_max) %>%
    mutate(is_PF = ifelse(Vaccine == "PF", 1L, 0L),
           dv_log = log(sab_raw)) %>%     # natural log for nlmixr2 add() residual
    arrange(subject_id, time) %>%
    select(subject_id, Vaccine, is_PF, bi_status, t2, t3, tb, time, sab_raw, dv_log, obs_idx)

  id_map <- data.frame(subject_id = unique(long$subject_id), ID = seq_along(unique(long$subject_id)))
  long <- long %>% left_join(id_map, by = "subject_id")
  log_msg(sprintf("  -> %d subjects, %d observations", length(unique(long$subject_id)), nrow(long)))
  list(long = long, id_map = id_map)
}

# ---- Stratified 5-fold split (Vaccine x BI, subject-level) ----
make_folds <- function(long, n_folds, seed) {
  set.seed(seed)
  long %>%
    distinct(subject_id, Vaccine, bi_status) %>%
    group_by(Vaccine, bi_status) %>%
    mutate(fold = ((sample.int(n()) - 1) %% n_folds) + 1L) %>%
    ungroup() %>%
    select(subject_id, Vaccine, bi_status, fold)
}

# ---- Models: 7-segment piecewise exponential; independent random effects ----
sab_model_base <- function() {   # M1 / M2 (no covariate)
  ini({
    log_A0 <- log(10); log_k1 <- log(0.025); log_k2 <- log(0.20); log_k3 <- log(0.008)
    log_k4 <- log(0.33); log_k5 <- log(0.011); log_k6 <- log(0.22); log_k7 <- log(0.005)
    log_tau2 <- log(12); log_tau3 <- log(12); log_taub <- log(9)
    eta_A0 ~ 0.5; eta_k1 ~ 0.3; eta_k2 ~ 0.3; eta_k3 ~ 0.2; eta_k4 ~ 0.2; eta_k5 ~ 0.2
    eta_k6 ~ 0.2; eta_k7 ~ 0.2; eta_tau2 ~ 0.1; eta_tau3 ~ 0.1; eta_taub ~ 0.1
    add.sd <- 0.3
  })
  model({
    A0 <- exp(log_A0 + eta_A0); k1 <- exp(log_k1 + eta_k1); k2 <- exp(log_k2 + eta_k2)
    k3 <- exp(log_k3 + eta_k3); k4 <- exp(log_k4 + eta_k4); k5 <- exp(log_k5 + eta_k5)
    k6 <- exp(log_k6 + eta_k6); k7 <- exp(log_k7 + eta_k7)
    tau2 <- exp(log_tau2 + eta_tau2); tau3 <- exp(log_tau3 + eta_tau3); taub <- exp(log_taub + eta_taub)
    rate_t <- ifelse(t <= t2, k1, ifelse(t <= t2 + tau2, k2, ifelse(t <= t3, -k3,
              ifelse(t <= t3 + tau3, k4, ifelse(t <= tb, -k5, ifelse(t <= tb + taub, k6, -k7))))))
    A(0) = A0
    d/dt(A) = rate_t * A
    log_dv = log(A)
    log_dv ~ add(add.sd)
  })
}

sab_model_cov <- function() {    # M3 (PF-vs-AZ covariate b_* on all params)
  ini({
    log_A0 <- log(10); log_k1 <- log(0.025); log_k2 <- log(0.20); log_k3 <- log(0.008)
    log_k4 <- log(0.33); log_k5 <- log(0.011); log_k6 <- log(0.22); log_k7 <- log(0.005)
    log_tau2 <- log(12); log_tau3 <- log(12); log_taub <- log(9)
    b_A0 <- 0; b_k1 <- 0; b_k2 <- 0; b_k3 <- 0; b_k4 <- 0; b_k5 <- 0; b_k6 <- 0; b_k7 <- 0
    b_tau2 <- 0; b_tau3 <- 0; b_taub <- 0
    eta_A0 ~ 0.5; eta_k1 ~ 0.3; eta_k2 ~ 0.3; eta_k3 ~ 0.2; eta_k4 ~ 0.2; eta_k5 ~ 0.2
    eta_k6 ~ 0.2; eta_k7 ~ 0.2; eta_tau2 ~ 0.1; eta_tau3 ~ 0.1; eta_taub ~ 0.1
    add.sd <- 0.3
  })
  model({
    A0 <- exp(log_A0 + b_A0*is_PF + eta_A0); k1 <- exp(log_k1 + b_k1*is_PF + eta_k1)
    k2 <- exp(log_k2 + b_k2*is_PF + eta_k2); k3 <- exp(log_k3 + b_k3*is_PF + eta_k3)
    k4 <- exp(log_k4 + b_k4*is_PF + eta_k4); k5 <- exp(log_k5 + b_k5*is_PF + eta_k5)
    k6 <- exp(log_k6 + b_k6*is_PF + eta_k6); k7 <- exp(log_k7 + b_k7*is_PF + eta_k7)
    tau2 <- exp(log_tau2 + b_tau2*is_PF + eta_tau2); tau3 <- exp(log_tau3 + b_tau3*is_PF + eta_tau3)
    taub <- exp(log_taub + b_taub*is_PF + eta_taub)
    rate_t <- ifelse(t <= t2, k1, ifelse(t <= t2 + tau2, k2, ifelse(t <= t3, -k3,
              ifelse(t <= t3 + tau3, k4, ifelse(t <= tb, -k5, ifelse(t <= tb + taub, k6, -k7))))))
    A(0) = A0
    d/dt(A) = rate_t * A
    log_dv = log(A)
    log_dv ~ add(add.sd)
  })
}

# ---- Analytical population trajectory (eta = 0), closed-form piecewise exponential ----
predict_pop_traj <- function(t_obs, p) {
  A_t2 <- p$A0 * exp(p$k1 * pmax(p$t2, 0))
  A_peak2 <- A_t2 * exp(p$k2 * p$tau2)
  A_t3 <- A_peak2 * exp(-p$k3 * pmax(p$t3 - p$t2 - p$tau2, 0))
  A_peak3 <- A_t3 * exp(p$k4 * p$tau3)
  A_tb <- A_peak3 * exp(-p$k5 * pmax(p$tb - p$t3 - p$tau3, 0))
  A_peakb <- A_tb * exp(p$k6 * p$taub)
  ifelse(t_obs <= p$t2,          p$A0    * exp(p$k1 * t_obs),
  ifelse(t_obs <= p$t2 + p$tau2, A_t2    * exp(p$k2 * (t_obs - p$t2)),
  ifelse(t_obs <= p$t3,          A_peak2 * exp(-p$k3 * (t_obs - p$t2 - p$tau2)),
  ifelse(t_obs <= p$t3 + p$tau3, A_t3    * exp(p$k4 * (t_obs - p$t3)),
  ifelse(t_obs <= p$tb,          A_peak3 * exp(-p$k5 * (t_obs - p$t3 - p$tau3)),
  ifelse(t_obs <= p$tb + p$taub, A_tb    * exp(p$k6 * (t_obs - p$tb)),
                                 A_peakb * exp(-p$k7 * (t_obs - p$tb - p$taub))))))))
}

compute_pop_predictions <- function(fit, data_slice, model_id) {
  fe <- fixef(fit); is_cov <- model_id == "M3"
  preds <- numeric(nrow(data_slice))
  for (i in seq_len(nrow(data_slice))) {
    row <- data_slice[i, ]; pf <- as.integer(row$is_PF)
    typ <- function(name) {
      base <- exp(fe[[paste0("log_", name)]])
      if (is_cov) base <- base * exp(fe[[paste0("b_", name)]] * pf)
      base
    }
    p <- list(A0 = typ("A0"), k1 = typ("k1"), k2 = typ("k2"), k3 = typ("k3"), k4 = typ("k4"),
              k5 = typ("k5"), k6 = typ("k6"), k7 = typ("k7"),
              tau2 = typ("tau2"), tau3 = typ("tau3"), taub = typ("taub"),
              t2 = row$t2, t3 = row$t3, tb = row$tb)
    preds[i] <- predict_pop_traj(row$time, p)
  }
  preds
}

# ---- Per-subject log10 metrics ----
per_subject_metrics <- function(df_pred) {
  df_pred %>%
    mutate(obs_log10 = log10(sab_raw), pred_log10 = log10(pmax(pred_raw, 1e-12))) %>%
    group_by(subject_id, Vaccine, bi_status, fold, model, split) %>%
    summarise(n_obs = n(),
              srmse = sqrt(mean((obs_log10 - pred_log10)^2)),
              mape  = mean(abs((obs_log10 - pred_log10) / obs_log10)) * 100,
              .groups = "drop")
}

extract_params <- function(fit, model_id, fold_id) {
  pf <- as.data.frame(fit$parFixedDf); pf$parameter <- rownames(pf); rownames(pf) <- NULL
  est_col <- if ("Estimate" %in% names(pf)) "Estimate" else "est"
  se_col  <- if ("SE" %in% names(pf)) "SE" else "se"
  out <- data.frame(model = model_id, fold = fold_id, parameter = pf$parameter,
                    estimate = pf[[est_col]], se = pf[[se_col]], stringsAsFactors = FALSE)
  out$rse_pct <- ifelse(is.na(out$se) | abs(out$estimate) < 1e-12, NA_real_, 100 * abs(out$se / out$estimate))
  out$param_type <- ifelse(grepl("^b_", out$parameter), "covariate_effect",
                    ifelse(grepl("^log_", out$parameter), "pop_typical",
                    ifelse(grepl("^add", out$parameter), "residual_sd", "other")))
  out
}

# ---- One (model x fold) run ----
run_one <- function(model_id, fold_id, data_long, folds) {
  test_ids  <- folds %>% filter(fold == fold_id) %>% pull(subject_id)
  train_ids <- folds %>% filter(fold != fold_id) %>% pull(subject_id)
  if (model_id == "M1-AZ") {
    az <- folds %>% filter(Vaccine == "AZ") %>% pull(subject_id)
    train_ids <- intersect(train_ids, az); test_ids <- intersect(test_ids, az)
  } else if (model_id == "M1-PF") {
    pf <- folds %>% filter(Vaccine == "PF") %>% pull(subject_id)
    train_ids <- intersect(train_ids, pf); test_ids <- intersect(test_ids, pf)
  }
  train_dt <- data_long %>% filter(subject_id %in% train_ids)
  test_dt  <- data_long %>% filter(subject_id %in% test_ids)

  build_input <- function(d) d %>% mutate(TIME = time, DV = dv_log, EVID = 0L) %>%
    select(ID, TIME, DV, EVID, t2, t3, tb, is_PF)
  model_obj <- if (model_id == "M3") sab_model_cov() else sab_model_base()

  log_msg(sprintf("  Fold %d | %s -- fitting (n_train=%d)", fold_id, model_id, length(unique(train_dt$ID))))
  fit <- tryCatch(
    nlmixr2(model_obj, build_input(train_dt), est = "saem",
            control = saemControl(nBurn = CONFIG$saem_niter[1], nEm = CONFIG$saem_niter[2],
                                  print = CONFIG$saem_print)),
    error = function(e) { log_msg(paste("    !! fit error:", e$message)); NULL })
  if (is.null(fit)) return(list(success = FALSE))

  train_dt$pred_raw <- compute_pop_predictions(fit, train_dt, model_id)
  train_dt$model <- model_id; train_dt$fold <- fold_id; train_dt$split <- "train"
  test_dt$pred_raw  <- compute_pop_predictions(fit, test_dt, model_id)
  test_dt$model <- model_id; test_dt$fold <- fold_id; test_dt$split <- "test"

  preds_all <- bind_rows(train_dt, test_dt) %>%
    mutate(obs_log10 = log10(sab_raw), pred_log10 = log10(pmax(pred_raw, 1e-12))) %>%
    select(subject_id, Vaccine, bi_status, fold, model, split, time, sab_raw, pred_raw, obs_log10, pred_log10)

  list(success = TRUE, params = extract_params(fit, model_id, fold_id),
       metrics = per_subject_metrics(preds_all), preds = preds_all)
}

main <- function() {
  ensure_dir(CONFIG$out_dir)
  prep <- prepare_data(CONFIG$input_csv)
  folds <- make_folds(prep$long, CONFIG$n_folds, CONFIG$seed)
  write_csv(folds, file.path(CONFIG$out_dir, "fold_assignment.csv"))

  all_params <- list(); all_metrics <- list(); all_preds <- list()
  models <- c("M1-AZ", "M1-PF", "M2", "M3")
  for (fold_id in seq_len(CONFIG$n_folds)) for (model_id in models) {
    log_msg(sprintf(">>> Fold=%d Model=%s", fold_id, model_id))
    res <- run_one(model_id, fold_id, prep$long, folds)
    if (isTRUE(res$success)) {
      all_params[[length(all_params) + 1]]  <- res$params
      all_metrics[[length(all_metrics) + 1]] <- res$metrics
      all_preds[[length(all_preds) + 1]]    <- res$preds
      write_csv(bind_rows(all_params),  file.path(CONFIG$out_dir, "parameter_estimates.csv"))
      write_csv(bind_rows(all_metrics), file.path(CONFIG$out_dir, "individual_metrics.csv"))
      write_csv(bind_rows(all_preds),   file.path(CONFIG$out_dir, "predictions.csv"))
    }
  }
  log_msg("Done.")
}

main()
