# E3: Measurement-thinning experiment (non-breakthrough cohort).
#   Simplified 5-segment model (BI parameters removed), vaccine-regimen covariate.
#   Position-based selection (same relative timing across regimens):
#     pre-2nd always kept; post-2nd has 3 positions; post-booster has 4 positions.
#   Level 0: 1 per event  -> C(3,1)*C(4,1) = 12 combinations
#   Level 1: 2 per event  -> C(3,2)*C(4,2) = 18 combinations
#   Level 2: all (reference) -> 1 ; total 31 fits.
#   For each combination the model is fit on the retained (in_sample) measurements
#   only; predictions are made for all measurements. No cross-validation.
#
# Input CSV columns: Vaccine, 1stVaccine, 2ndVaccine, 3rdVaccine, BI,
#   Sab1Val..Sab9Val, Sab1Date..Sab9Date  (see E1.R).

suppressPackageStartupMessages({
  library(nlmixr2); library(rxode2)
  library(dplyr); library(tidyr); library(readr)
})

CONFIG <- list(input_csv = "data.csv", out_dir = "results_thinning",
               seed = 20260430, t_max = 600, saem_niter = c(1000, 500), saem_print = 100)

# Sab index for each window position, per regimen (matched by relative position)
POSITION_MAP <- list(
  AZ = list(pre = c(1, 2), post2nd = c(3, 4, 5), postboost = c(6, 7, 8, 9)),
  PF = list(pre = c(1),    post2nd = c(2, 3, 4), postboost = c(5, 6, 7, 8))
)

log_msg <- function(msg) { cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)); flush.console() }
ensure_dir <- function(path) if (!dir.exists(path)) dir.create(path, recursive = TRUE)

generate_combinations <- function() {
  combos <- list()
  for (p in 1:3) for (b in 1:4) {
    id <- sprintf("L0_p%d_b%d", p, b)
    combos[[id]] <- list(combo_id = id, level = "L0", post2nd_pos = p, postboost_pos = b)
  }
  post2nd_pairs   <- list(c(1, 2), c(1, 3), c(2, 3))
  postboost_pairs <- list(c(1, 2), c(1, 3), c(1, 4), c(2, 3), c(2, 4), c(3, 4))
  for (pp in post2nd_pairs) for (bp in postboost_pairs) {
    id <- sprintf("L1_p%s_b%s", paste(pp, collapse = ""), paste(bp, collapse = ""))
    combos[[id]] <- list(combo_id = id, level = "L1", post2nd_pos = pp, postboost_pos = bp)
  }
  combos[["L2_full"]] <- list(combo_id = "L2_full", level = "L2", post2nd_pos = 1:3, postboost_pos = 1:4)
  combos
}

positions_to_sab <- function(vaccine, post2nd_pos, postboost_pos) {
  m <- POSITION_MAP[[vaccine]]
  c(m$pre, m$post2nd[post2nd_pos], m$postboost[postboost_pos])
}

prepare_data <- function(csv_path) {   # non-BI subjects only
  df <- read_csv(csv_path, show_col_types = FALSE) %>%
    group_by(Vaccine) %>% mutate(subject_id = sprintf("%s-%03d", Vaccine, row_number())) %>% ungroup() %>%
    mutate(bi_status = ifelse(is.na(BI), 0L, 1L)) %>%
    mutate(across(c(`1stVaccine`, `2ndVaccine`, `3rdVaccine`, BI), ~ as.Date(.))) %>%
    mutate(t2 = as.numeric(`2ndVaccine` - `1stVaccine`), t3 = as.numeric(`3rdVaccine` - `1stVaccine`))
  long_val <- df %>% select(subject_id, Vaccine, bi_status, t2, t3, starts_with("Sab"), `1stVaccine`) %>%
    pivot_longer(matches("^Sab[1-9]Val$"), names_to = "obs_label", values_to = "sab_raw") %>%
    mutate(obs_idx = as.integer(gsub("Sab|Val", "", obs_label)))
  long_dt <- df %>% select(subject_id, `1stVaccine`, starts_with("Sab")) %>%
    pivot_longer(matches("^Sab[1-9]Date$"), names_to = "date_label", values_to = "sab_date") %>%
    mutate(obs_idx = as.integer(gsub("Sab|Date", "", date_label)), sab_date = as.Date(sab_date))
  long <- long_val %>% select(subject_id, Vaccine, bi_status, t2, t3, obs_idx, sab_raw, `1stVaccine`) %>%
    left_join(long_dt %>% select(subject_id, obs_idx, sab_date), by = c("subject_id", "obs_idx")) %>%
    mutate(time = as.numeric(sab_date - `1stVaccine`)) %>%
    filter(!is.na(sab_raw), time <= CONFIG$t_max) %>%
    mutate(is_PF = ifelse(Vaccine == "PF", 1L, 0L), dv_log = log(sab_raw)) %>%
    arrange(subject_id, time) %>%
    select(subject_id, Vaccine, is_PF, bi_status, t2, t3, time, sab_raw, dv_log, obs_idx) %>%
    filter(bi_status == 0L)
  id_map <- data.frame(subject_id = unique(long$subject_id), ID = seq_along(unique(long$subject_id)))
  long %>% left_join(id_map, by = "subject_id")
}

apply_combination <- function(data_long, combo) {
  data_long %>% rowwise() %>%
    mutate(in_sample = obs_idx %in% positions_to_sab(Vaccine, combo$post2nd_pos, combo$postboost_pos)) %>%
    ungroup()
}

# Simplified 5-segment model (k1,k2,-k3,k4,-k5), no BI segment
sab_model_simplified <- function() {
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

predict_pop_traj_simplified <- function(t_obs, p) {
  A_t2 <- p$A0 * exp(p$k1 * pmax(p$t2, 0)); A_peak2 <- A_t2 * exp(p$k2 * p$tau2)
  A_t3 <- A_peak2 * exp(-p$k3 * pmax(p$t3 - p$t2 - p$tau2, 0)); A_peak3 <- A_t3 * exp(p$k4 * p$tau3)
  ifelse(t_obs <= p$t2,          p$A0    * exp(p$k1 * t_obs),
  ifelse(t_obs <= p$t2 + p$tau2, A_t2    * exp(p$k2 * (t_obs - p$t2)),
  ifelse(t_obs <= p$t3,          A_peak2 * exp(-p$k3 * (t_obs - p$t2 - p$tau2)),
  ifelse(t_obs <= p$t3 + p$tau3, A_t3    * exp(p$k4 * (t_obs - p$t3)),
                                 A_peak3 * exp(-p$k5 * (t_obs - p$t3 - p$tau3))))))
}

compute_pop_predictions <- function(fit, data_slice) {
  fe <- fixef(fit); preds <- numeric(nrow(data_slice))
  for (i in seq_len(nrow(data_slice))) {
    row <- data_slice[i, ]; pf <- as.integer(row$is_PF)
    typ <- function(name) exp(fe[[paste0("log_", name)]]) * exp(fe[[paste0("b_", name)]] * pf)
    p <- list(A0 = typ("A0"), k1 = typ("k1"), k2 = typ("k2"), k3 = typ("k3"), k4 = typ("k4"),
              k5 = typ("k5"), tau2 = typ("tau2"), tau3 = typ("tau3"), t2 = row$t2, t3 = row$t3)
    preds[i] <- predict_pop_traj_simplified(row$time, p)
  }
  preds
}

per_subject_metrics <- function(df_pred) {   # all measurements pooled
  df_pred %>% mutate(obs_log10 = log10(sab_raw), pred_log10 = log10(pmax(pred_raw, 1e-12))) %>%
    group_by(subject_id, Vaccine, combo_id, level) %>%
    summarise(n_obs = n(), n_in_sample = sum(in_sample), n_held_out = sum(!in_sample),
              srmse = sqrt(mean((obs_log10 - pred_log10)^2)),
              mape = mean(abs((obs_log10 - pred_log10) / obs_log10)) * 100, .groups = "drop")
}

extract_params <- function(fit, combo_id, level_label) {
  pf <- as.data.frame(fit$parFixedDf); pf$parameter <- rownames(pf); rownames(pf) <- NULL
  est_col <- if ("Estimate" %in% names(pf)) "Estimate" else "est"; se_col <- if ("SE" %in% names(pf)) "SE" else "se"
  out <- data.frame(combo_id = combo_id, level = level_label, parameter = pf$parameter,
                    estimate = pf[[est_col]], se = pf[[se_col]], stringsAsFactors = FALSE)
  out$rse_pct <- ifelse(is.na(out$se) | abs(out$estimate) < 1e-12, NA_real_, 100 * abs(out$se / out$estimate))
  out
}

run_one_combo <- function(combo, data_long) {
  marked <- apply_combination(data_long, combo)
  train_dt <- marked %>% filter(in_sample)
  build_input <- function(d) d %>% mutate(TIME = time, DV = dv_log, EVID = 0L) %>% select(ID, TIME, DV, EVID, t2, t3, is_PF)
  fit <- tryCatch(nlmixr2(sab_model_simplified(), build_input(train_dt), est = "saem",
            control = saemControl(nBurn = CONFIG$saem_niter[1], nEm = CONFIG$saem_niter[2], print = CONFIG$saem_print)),
    error = function(e) { log_msg(paste("    !! fit error:", e$message)); NULL })
  if (is.null(fit)) return(list(success = FALSE))

  preds_all <- marked
  preds_all$pred_raw <- compute_pop_predictions(fit, preds_all)
  preds_all$combo_id <- combo$combo_id; preds_all$level <- combo$level
  preds_all <- preds_all %>% mutate(obs_log10 = log10(sab_raw), pred_log10 = log10(pmax(pred_raw, 1e-12))) %>%
    select(subject_id, Vaccine, combo_id, level, time, obs_idx, in_sample, sab_raw, pred_raw, obs_log10, pred_log10)
  list(success = TRUE, params = extract_params(fit, combo$combo_id, combo$level),
       metrics = per_subject_metrics(preds_all), preds = preds_all)
}

main <- function() {
  ensure_dir(CONFIG$out_dir)
  data_long <- prepare_data(CONFIG$input_csv)
  combos <- generate_combinations()

  combo_def <- bind_rows(lapply(combos, function(c) data.frame(
    combo_id = c$combo_id, level = c$level,
    post2nd_positions = paste(c$post2nd_pos, collapse = ","),
    postboost_positions = paste(c$postboost_pos, collapse = ","),
    AZ_sab_indices = paste(positions_to_sab("AZ", c$post2nd_pos, c$postboost_pos), collapse = ","),
    PF_sab_indices = paste(positions_to_sab("PF", c$post2nd_pos, c$postboost_pos), collapse = ","))))
  write_csv(combo_def, file.path(CONFIG$out_dir, "thinning_combination_definition.csv"))

  all_params <- list(); all_metrics <- list(); all_preds <- list()
  for (id in names(combos)) {
    log_msg(sprintf(">>> %s", id))
    res <- run_one_combo(combos[[id]], data_long)
    if (isTRUE(res$success)) {
      all_params[[length(all_params) + 1]]  <- res$params
      all_metrics[[length(all_metrics) + 1]] <- res$metrics
      all_preds[[length(all_preds) + 1]]    <- res$preds
      write_csv(bind_rows(all_params),  file.path(CONFIG$out_dir, "thinning_parameter_estimates.csv"))
      write_csv(bind_rows(all_metrics), file.path(CONFIG$out_dir, "thinning_individual_metrics.csv"))
      write_csv(bind_rows(all_preds),   file.path(CONFIG$out_dir, "thinning_predictions.csv"))
    }
  }
  log_msg("Done.")
}

main()
