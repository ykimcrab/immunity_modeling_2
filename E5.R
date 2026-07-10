# E5: Sparse forward prediction, post-booster -> subsequent (non-breakthrough cohort).
#   Anchor (training/EBE): AZ Sab1-6, PF Sab1-5.
#   Target (prediction):   AZ Sab7-9, PF Sab6-8.
#   Reduced 5-segment model (k1,k2,-k3,k4,-k5) with vaccine-regimen covariate.
#   Same within-subject scheme as E4: fit population on k folds' anchor data, then
#   individual EBEs predict each subject's target window.
#   5-fold (regimen-stratified); k = 1..5, all C(5,k) combinations -> 31 fits.
#
# Input CSV columns: Vaccine, 1stVaccine, 2ndVaccine, 3rdVaccine, BI (NA if none),
#   Sab1Val..Sab9Val, Sab1Date..Sab9Date  (see E1.R). Non-BI subjects only are used.

suppressPackageStartupMessages({
  library(nlmixr2); library(rxode2)
  library(dplyr); library(tidyr); library(readr)
})

CONFIG <- list(
  input_csv = "data.csv", out_dir = "results_E5",
  n_folds = 5, k_levels = 1:5, seed = 20260701,
  saem_niter = c(1500, 1000), saem_print = 100,
  anchor_idx_AZ = c(1, 2, 3, 4, 5, 6), anchor_idx_PF = c(1, 2, 3, 4, 5),
  target_idx_AZ = c(7, 8, 9),          target_idx_PF = c(6, 7, 8)
)

log_msg <- function(msg) { cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)); flush.console() }
ensure_dir <- function(path) if (!dir.exists(path)) dir.create(path, recursive = TRUE)

prepare_data <- function(csv_path) {   # non-BI subjects only
  df <- read_csv(csv_path, show_col_types = FALSE) %>%
    group_by(Vaccine) %>% mutate(subject_id = sprintf("%s-%03d", Vaccine, row_number())) %>% ungroup() %>%
    mutate(bi_status = ifelse(is.na(BI), 0L, 1L)) %>% filter(bi_status == 0L) %>%
    mutate(across(c(`1stVaccine`, `2ndVaccine`, `3rdVaccine`), ~ as.Date(.))) %>%
    mutate(t2 = as.numeric(`2ndVaccine` - `1stVaccine`), t3 = as.numeric(`3rdVaccine` - `1stVaccine`),
           is_PF = ifelse(Vaccine == "PF", 1L, 0L))
  long_val <- df %>% select(subject_id, Vaccine, is_PF, t2, t3, starts_with("Sab"), `1stVaccine`) %>%
    pivot_longer(matches("^Sab[1-9]Val$"), names_to = "obs_label", values_to = "sab_raw") %>%
    mutate(obs_idx = as.integer(gsub("Sab|Val", "", obs_label)))
  long_dt <- df %>% select(subject_id, `1stVaccine`, starts_with("Sab")) %>%
    pivot_longer(matches("^Sab[1-9]Date$"), names_to = "date_label", values_to = "sab_date") %>%
    mutate(obs_idx = as.integer(gsub("Sab|Date", "", date_label)), sab_date = as.Date(sab_date))
  long <- long_val %>% select(subject_id, Vaccine, is_PF, t2, t3, obs_idx, sab_raw, `1stVaccine`) %>%
    left_join(long_dt %>% select(subject_id, obs_idx, sab_date), by = c("subject_id", "obs_idx")) %>%
    mutate(time = as.numeric(sab_date - `1stVaccine`)) %>%
    filter(!is.na(sab_raw)) %>% mutate(dv_log = log(sab_raw)) %>%
    arrange(subject_id, obs_idx) %>%
    select(subject_id, Vaccine, is_PF, t2, t3, obs_idx, time, sab_raw, dv_log) %>%
    mutate(in_anchor = (Vaccine == "AZ" & obs_idx %in% CONFIG$anchor_idx_AZ) |
                      (Vaccine == "PF" & obs_idx %in% CONFIG$anchor_idx_PF),
           in_target = (Vaccine == "AZ" & obs_idx %in% CONFIG$target_idx_AZ) |
                      (Vaccine == "PF" & obs_idx %in% CONFIG$target_idx_PF))
  id_map <- data.frame(subject_id = unique(long$subject_id), ID = seq_along(unique(long$subject_id)))
  long %>% left_join(id_map, by = "subject_id")
}

make_folds <- function(long, n_folds, seed) {   # regimen-stratified
  set.seed(seed)
  long %>% distinct(subject_id, Vaccine) %>%
    group_by(Vaccine) %>% mutate(fold = ((sample.int(n()) - 1) %% n_folds) + 1L) %>%
    ungroup() %>% select(subject_id, Vaccine, fold)
}

# Reduced 5-segment model (post-boost phase, no BI)
sab_model_e5 <- function() {
  ini({
    log_A0 <- log(10); log_k1 <- log(0.025); log_k2 <- log(0.20); log_k3 <- log(0.008)
    log_k4 <- log(0.33); log_k5 <- log(0.011); log_tau2 <- log(12); log_tau3 <- log(12)
    b_A0 <- 0; b_k1 <- 0; b_k2 <- 0; b_k3 <- 0; b_k4 <- 0; b_k5 <- 0; b_tau2 <- 0; b_tau3 <- 0
    eta_A0 ~ 0.5; eta_k1 ~ 0.3; eta_k2 ~ 0.3; eta_k3 ~ 0.2; eta_k4 ~ 0.2; eta_k5 ~ 0.2
    eta_tau2 ~ 0.1; eta_tau3 ~ 0.1
    add.sd <- 0.3
  })
  model({
    A0 <- exp(log_A0 + b_A0*is_PF + eta_A0); k1 <- exp(log_k1 + b_k1*is_PF + eta_k1)
    k2 <- exp(log_k2 + b_k2*is_PF + eta_k2); k3 <- exp(log_k3 + b_k3*is_PF + eta_k3)
    k4 <- exp(log_k4 + b_k4*is_PF + eta_k4); k5 <- exp(log_k5 + b_k5*is_PF + eta_k5)
    tau2 <- exp(log_tau2 + b_tau2*is_PF + eta_tau2); tau3 <- exp(log_tau3 + b_tau3*is_PF + eta_tau3)
    rate_t <- ifelse(t <= t2, k1, ifelse(t <= t2 + tau2, k2, ifelse(t <= t3, -k3,
              ifelse(t <= t3 + tau3, k4, -k5))))
    A(0) = A0
    d/dt(A) = rate_t * A
    log_dv = log(A)
    log_dv ~ add(add.sd)
  })
}

predict_traj_5piece <- function(t_obs, p) {
  A_t2 <- p$A0 * exp(p$k1 * pmax(p$t2, 0)); A_peak2 <- A_t2 * exp(p$k2 * p$tau2)
  A_t3 <- A_peak2 * exp(-p$k3 * pmax(p$t3 - p$t2 - p$tau2, 0)); A_peak3 <- A_t3 * exp(p$k4 * p$tau3)
  ifelse(t_obs <= p$t2,          p$A0    * exp(p$k1 * t_obs),
  ifelse(t_obs <= p$t2 + p$tau2, A_t2    * exp(p$k2 * (t_obs - p$t2)),
  ifelse(t_obs <= p$t3,          A_peak2 * exp(-p$k3 * (t_obs - p$t2 - p$tau2)),
  ifelse(t_obs <= p$t3 + p$tau3, A_t3    * exp(p$k4 * (t_obs - p$t3)),
                                 A_peak3 * exp(-p$k5 * (t_obs - p$t3 - p$tau3))))))
}

extract_individual_etas <- function(fit) {
  fdf <- as.data.frame(fit)
  eta_cols <- grep("^eta_", names(fdf), value = TRUE)
  out <- unique(fdf[, c("ID", eta_cols)])
  out$ID <- as.integer(as.character(out$ID))
  out
}

compute_individual_predictions <- function(fit, data_slice, eta_df) {
  fe <- fixef(fit); rownames(eta_df) <- as.character(eta_df$ID)
  preds <- numeric(nrow(data_slice))
  for (i in seq_len(nrow(data_slice))) {
    row <- data_slice[i, ]; pf <- as.integer(row$is_PF); sid <- as.character(row$ID)
    if (!sid %in% rownames(eta_df)) { preds[i] <- NA_real_; next }
    se <- eta_df[sid, ]
    typ <- function(name) exp(fe[[paste0("log_", name)]] + fe[[paste0("b_", name)]] * pf + se[[paste0("eta_", name)]])
    p <- list(A0 = typ("A0"), k1 = typ("k1"), k2 = typ("k2"), k3 = typ("k3"), k4 = typ("k4"),
              k5 = typ("k5"), tau2 = typ("tau2"), tau3 = typ("tau3"), t2 = row$t2, t3 = row$t3)
    preds[i] <- predict_traj_5piece(row$time, p)
  }
  preds
}

per_subject_metrics <- function(df_pred) {
  df_pred %>% group_by(run_id, k_train_folds, train_fold_combo, subject_id, Vaccine) %>%
    summarise(n_target = n(), RMSE = sqrt(mean((obs_log10 - pred_log10)^2)), mean_obs = mean(obs_log10),
              sRMSE = RMSE / mean_obs, MAPE = mean(abs((obs_log10 - pred_log10) / obs_log10)) * 100, .groups = "drop")
}

extract_params <- function(fit, run_id) {
  pf <- as.data.frame(fit$parFixedDf); pf$parameter <- rownames(pf); rownames(pf) <- NULL
  est_col <- if ("Estimate" %in% names(pf)) "Estimate" else "est"; se_col <- if ("SE" %in% names(pf)) "SE" else "se"
  out <- data.frame(run_id = run_id, parameter = pf$parameter, estimate = pf[[est_col]], se = pf[[se_col]], stringsAsFactors = FALSE)
  out$rse_pct <- ifelse(is.na(out$se) | abs(out$estimate) < 1e-12, NA_real_, 100 * abs(out$se / out$estimate))
  out
}

run_one <- function(run_id, k, combo, data_long, fold_assign) {
  combo_str <- paste(sort(combo), collapse = ",")
  train_ids <- fold_assign %>% filter(fold %in% combo) %>% pull(subject_id)
  train_anchor <- data_long %>% filter(subject_id %in% train_ids, in_anchor)
  train_target <- data_long %>% filter(subject_id %in% train_ids, in_target)

  fit_input <- train_anchor %>% mutate(TIME = time, DV = dv_log, EVID = 0L) %>% select(ID, TIME, DV, EVID, t2, t3, is_PF)
  fit <- tryCatch(nlmixr2(sab_model_e5(), fit_input, est = "saem",
            control = saemControl(nBurn = CONFIG$saem_niter[1], nEm = CONFIG$saem_niter[2], print = CONFIG$saem_print),
            covMethod = ""),
    error = function(e) { log_msg(paste("    !! fit error:", e$message)); NULL })
  if (is.null(fit)) return(list(success = FALSE))
  eta_df <- tryCatch(extract_individual_etas(fit), error = function(e) NULL)
  if (is.null(eta_df)) return(list(success = FALSE, params = extract_params(fit, run_id)))

  preds <- train_target
  preds$pred_raw <- compute_individual_predictions(fit, train_target, eta_df)
  last_anchor <- train_anchor %>% group_by(subject_id) %>% summarise(last_anchor_time = max(time), .groups = "drop")
  preds <- preds %>% left_join(last_anchor, by = "subject_id") %>%
    mutate(run_id = run_id, k_train_folds = k, train_fold_combo = combo_str,
           obs_log10 = log10(sab_raw), pred_log10 = log10(pmax(pred_raw, 1e-12)),
           horizon_days = time - last_anchor_time) %>%
    select(run_id, k_train_folds, train_fold_combo, subject_id, Vaccine, obs_idx, time,
           last_anchor_time, horizon_days, sab_raw, pred_raw, obs_log10, pred_log10) %>%
    filter(!is.na(pred_raw), !is.na(obs_log10))

  eta_out <- eta_df %>% mutate(run_id = run_id, k_train_folds = k, train_fold_combo = combo_str) %>%
    left_join(data_long %>% distinct(ID, subject_id, Vaccine), by = "ID")
  list(success = TRUE, metrics = per_subject_metrics(preds), preds = preds, etas = eta_out,
       params = extract_params(fit, run_id) %>% mutate(k_train_folds = k, train_fold_combo = combo_str))
}

build_run_plan <- function() {
  runs <- list(); rid <- 0L
  for (k in CONFIG$k_levels) for (combo in combn(seq_len(CONFIG$n_folds), k, simplify = FALSE)) {
    rid <- rid + 1L
    runs[[rid]] <- list(run_id = sprintf("R%03d", rid), k = k, combo = combo)
  }
  runs
}

main <- function() {
  ensure_dir(CONFIG$out_dir)
  data_long <- prepare_data(CONFIG$input_csv)
  fold_assign <- make_folds(data_long, CONFIG$n_folds, CONFIG$seed)
  write_csv(fold_assign, file.path(CONFIG$out_dir, "fold_assignment.csv"))
  runs <- build_run_plan()

  all_params <- list(); all_etas <- list(); all_metrics <- list(); all_preds <- list()
  for (i in seq_along(runs)) {
    r <- runs[[i]]
    log_msg(sprintf(">>> [%d/%d] %s k=%d", i, length(runs), r$run_id, r$k))
    res <- run_one(r$run_id, r$k, r$combo, data_long, fold_assign)
    if (isTRUE(res$success)) {
      all_params[[length(all_params) + 1]]  <- res$params
      all_etas[[length(all_etas) + 1]]      <- res$etas
      all_metrics[[length(all_metrics) + 1]] <- res$metrics
      all_preds[[length(all_preds) + 1]]    <- res$preds
      write_csv(bind_rows(all_params),  file.path(CONFIG$out_dir, "parameter_estimates.csv"))
      write_csv(bind_rows(all_etas),    file.path(CONFIG$out_dir, "eta_estimates.csv"))
      write_csv(bind_rows(all_metrics), file.path(CONFIG$out_dir, "subject_metrics.csv"))
      write_csv(bind_rows(all_preds),   file.path(CONFIG$out_dir, "predictions.csv"))
    }
  }
  log_msg("Done.")
}

main()
