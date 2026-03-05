#!/usr/bin/env Rscript

# Example driver for running run_jjm_estimation.R from R with:
# 1) multiple initial-condition candidates
# 2) automatic run summaries
# 3) restart from best run
# 4) optional jittered restarts around best

format_cli_value <- function(x) {
  if (length(x) > 1) {
    return(paste(as.character(x), collapse = ","))
  }
  if (is.logical(x)) {
    return(tolower(as.character(x)))
  }
  as.character(x)
}

safe_read_rds <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(readRDS(path), error = function(e) NULL)
}

as_year_series <- function(x, n_years) {
  if (is.null(x)) {
    return(rep(NA_real_, n_years))
  }
  if (is.null(dim(x))) {
    vals <- as.numeric(x)
    if (length(vals) == n_years) return(vals)
    return(rep(NA_real_, n_years))
  }
  dims <- dim(x)
  if (length(dims) >= 2 && dims[2] == n_years) {
    return(as.numeric(apply(x, 2, sum, na.rm = TRUE)))
  }
  if (dims[1] == n_years) {
    return(as.numeric(apply(x, 1, sum, na.rm = TRUE)))
  }
  vals <- as.numeric(x)
  if (length(vals) == n_years) return(vals)
  rep(NA_real_, n_years)
}

extract_run_metrics <- function(outdir) {
  out <- list(
    ssb_first = NA_real_,
    ssb_second = NA_real_,
    ssb_first_second_ratio = NA_real_,
    catch_obs_first = NA_real_,
    catch_pred_first = NA_real_,
    catch_first_pred_obs_ratio = NA_real_
  )

  mi <- safe_read_rds(file.path(outdir, "model_input.rds"))
  rep <- safe_read_rds(file.path(outdir, "report.rds"))
  if (is.null(mi) || is.null(rep) || is.null(mi$data) || is.null(mi$data$years)) {
    return(out)
  }

  n_years <- length(mi$data$years)
  if (n_years < 1) {
    return(out)
  }

  ssb <- as_year_series(rep$SSB, n_years)
  obs_catch <- as_year_series(mi$data$ObsCatch, n_years)
  pred_catch <- as_year_series(rep$PredCatch, n_years)

  out$ssb_first <- ssb[1]
  out$ssb_second <- if (n_years >= 2) ssb[2] else NA_real_
  if (is.finite(out$ssb_first) && is.finite(out$ssb_second) && abs(out$ssb_second) > 0) {
    out$ssb_first_second_ratio <- out$ssb_first / out$ssb_second
  }

  out$catch_obs_first <- obs_catch[1]
  out$catch_pred_first <- pred_catch[1]
  if (is.finite(out$catch_obs_first) && is.finite(out$catch_pred_first) && abs(out$catch_obs_first) > 0) {
    out$catch_first_pred_obs_ratio <- out$catch_pred_first / out$catch_obs_first
  }
  out
}

run_estimation <- function(
    outdir,
    args = list(),
    script_path = "run_jjm_estimation.R",
    stop_on_error = FALSE,
    fallback_disable_stage = TRUE) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  build_cmd <- function(arg_list) {
    kv <- c(list(outdir = outdir), arg_list)
    cli_flags <- vapply(
      names(kv),
      function(k) paste0("--", k, "=", format_cli_value(kv[[k]])),
      FUN.VALUE = character(1)
    )
    c(script_path, cli_flags)
  }

  run_once <- function(arg_list, command_file, log_file) {
    cmd_args <- build_cmd(arg_list)
    cmd_line <- paste(c("Rscript", shQuote(cmd_args)), collapse = " ")
    message("Running: ", cmd_line)
    log_txt <- suppressWarnings(system2("Rscript", args = cmd_args, stdout = TRUE, stderr = TRUE))
    status <- attr(log_txt, "status")
    if (is.null(status)) status <- 0L
    writeLines(cmd_line, command_file)
    writeLines(log_txt, log_file)
    list(status = status, log = log_txt, cmd = cmd_line)
  }

  first <- run_once(
    arg_list = args,
    command_file = file.path(outdir, "run_command.txt"),
    log_file = file.path(outdir, "run_log.txt")
  )
  status <- first$status
  fallback_used <- FALSE
  fallback_note <- NA_character_

  has_stage <- isTRUE(args$stage_devs) ||
    (is.character(args$stage_devs) && tolower(args$stage_devs) %in% c("true", "t", "1", "yes", "y"))

  if (status != 0L && fallback_disable_stage && has_stage) {
    message("Stage run failed for ", outdir, "; retrying with stage_devs=false.")
    file.copy(file.path(outdir, "run_command.txt"), file.path(outdir, "run_command_stage_failed.txt"), overwrite = TRUE)
    file.copy(file.path(outdir, "run_log.txt"), file.path(outdir, "run_log_stage_failed.txt"), overwrite = TRUE)

    args_retry <- args
    args_retry$stage_devs <- FALSE
    retry <- run_once(
      arg_list = args_retry,
      command_file = file.path(outdir, "run_command.txt"),
      log_file = file.path(outdir, "run_log.txt")
    )
    status <- retry$status
    fallback_used <- TRUE
    fallback_note <- "retried_with_stage_devs_false"
  }

  fit <- safe_read_rds(file.path(outdir, "fit_summary.rds"))
  grad <- safe_read_rds(file.path(outdir, "gradient_diagnostics.rds"))
  metrics <- extract_run_metrics(outdir)

  if (status != 0L && stop_on_error) {
    stop("Run failed for ", outdir, " (status=", status, "). See run_log.txt")
  }

  list(
    outdir = outdir,
    status = status,
    fallback_used = fallback_used,
    fallback_note = fallback_note,
    fit = fit,
    grad = grad,
    metrics = metrics
  )
}

summarize_result <- function(res, label = NA_character_) {
  fit <- res$fit
  grad <- res$grad
  met <- res$metrics
  top_block <- NA_character_
  top_block_grad <- NA_real_
  if (!is.null(grad) && !is.null(grad$block_summary) && nrow(grad$block_summary) > 0) {
    top_block <- grad$block_summary$block[1]
    top_block_grad <- grad$block_summary$max_abs_gradient[1]
  }

  data.frame(
    label = label,
    outdir = res$outdir,
    status = res$status,
    fallback_used = isTRUE(res$fallback_used),
    fallback_note = if (!is.null(res$fallback_note)) res$fallback_note else NA_character_,
    start_obj = if (!is.null(fit)) fit$start_objective else NA_real_,
    final_obj = if (!is.null(fit)) fit$final_objective else NA_real_,
    max_abs_grad = if (!is.null(fit)) fit$max_abs_gradient else NA_real_,
    stage1_max_abs_grad = if (!is.null(fit) && !is.null(fit$stage1)) fit$stage1$max_abs_gradient else NA_real_,
    top_grad_block = top_block,
    top_grad_block_max = top_block_grad,
    ssb_first = if (!is.null(met)) met$ssb_first else NA_real_,
    ssb_second = if (!is.null(met)) met$ssb_second else NA_real_,
    ssb_first_second_ratio = if (!is.null(met)) met$ssb_first_second_ratio else NA_real_,
    catch_obs_first = if (!is.null(met)) met$catch_obs_first else NA_real_,
    catch_pred_first = if (!is.null(met)) met$catch_pred_first else NA_real_,
    catch_first_pred_obs_ratio = if (!is.null(met)) met$catch_first_pred_obs_ratio else NA_real_,
    stringsAsFactors = FALSE
  )
}

pick_best <- function(summary_df, max_ssb_ratio = Inf, max_catch_ratio = Inf) {
  ok <- is.finite(summary_df$final_obj) & is.finite(summary_df$max_abs_grad) & summary_df$status == 0
  if (!any(ok)) return(NA_integer_)
  cand <- summary_df[ok, , drop = FALSE]

  plausible <- rep(TRUE, nrow(cand))
  if (is.finite(max_ssb_ratio) && "ssb_first_second_ratio" %in% names(cand)) {
    plausible <- plausible & (is.na(cand$ssb_first_second_ratio) | abs(cand$ssb_first_second_ratio) <= max_ssb_ratio)
  }
  if (is.finite(max_catch_ratio) && "catch_first_pred_obs_ratio" %in% names(cand)) {
    plausible <- plausible & (is.na(cand$catch_first_pred_obs_ratio) | abs(cand$catch_first_pred_obs_ratio) <= max_catch_ratio)
  }
  if (any(plausible)) {
    cand <- cand[plausible, , drop = FALSE]
  }

  ord <- order(cand$final_obj, cand$max_abs_grad, abs(cand$ssb_first_second_ratio))
  as.integer(rownames(cand)[ord[1]])
}

main <- function() {
  # ------------------------------------------------------------------------
  # User-edited section
  # ------------------------------------------------------------------------
  script_path <- "run_jjm_estimation.R"
  root_outdir <- file.path("output", "multistart_demo")
  default_srv_q <- c(
    2.03595,
    0.118099,
    8.8694e-05,
    1.05181,
    0.00434112,
    0.000454919,
    0.236377
  )
  default_ln_srv_q <- log(default_srv_q)

  common_args <- list(
    treat_fleets_as_regions = FALSE,
    est_all_regional_F = FALSE,
    balance_srv_idx_weights = TRUE,
    fish_sel_time_varying = TRUE,
    fish_sel_tv_type = "rw",
    fish_fixed_sel_pars_spec = "auto",
    fishsel_pe_pars_spec = "auto",
    fish_sel_devs_spec = "auto",
    fix_fdev_years = 0,
    init_age_strc = 0,
    equil_init_age_strc = TRUE,
    init_devs_spec = "est_shared_r",
    fix_ln_M = TRUE,
    fixed_ln_M = log(0.28),
    init_ln_srv_q = default_ln_srv_q,
    init_ln_srv_q_consistent = FALSE,
    do_optim = TRUE,
    stage_devs = TRUE,
    stage_devs_blocks = "ln_F_devs,ln_InitDevs,ln_RecDevs",
    stage_max_iter = 10000,
    stage_max_eval = 20000,
    max_iter = 10000,
    max_eval = 20000,
    rel_tol = 1e-12
  )

  # Try several initial-condition sets.
  # Keep survey-q starts on the requested per-index scale; do not pool across indices.
  init_candidates <- list(
    ic01 = list(init_ln_global_R0 = 2.2, init_ln_F_mean = -2.6, init_ln_sigmaR = -0.2),
    ic02 = list(init_ln_global_R0 = 2.8, init_ln_F_mean = -2.2, init_ln_sigmaR = 0.0),
    ic03 = list(init_ln_global_R0 = 3.2, init_ln_F_mean = -1.8, init_ln_sigmaR = 0.2)
  )

  # Restart settings from best run:
  n_jitter_restarts <- 3
  jitter_sd <- 0.08
  max_ssb_first_second_ratio <- 100
  max_catch_first_pred_obs_ratio <- 100
  # ------------------------------------------------------------------------

  dir.create(root_outdir, recursive = TRUE, showWarnings = FALSE)

  phase1_results <- list()
  phase1_summary <- list()

  message("\nPhase 1: initial-condition grid")
  for (nm in names(init_candidates)) {
    outdir <- file.path(root_outdir, nm)
    args <- c(common_args, init_candidates[[nm]])
    res <- run_estimation(outdir = outdir, args = args, script_path = script_path)
    phase1_results[[nm]] <- res
    phase1_summary[[nm]] <- summarize_result(res, label = nm)
  }

  phase1_df <- do.call(rbind, phase1_summary)
  rownames(phase1_df) <- NULL
  print(phase1_df)
  write.csv(phase1_df, file.path(root_outdir, "phase1_summary.csv"), row.names = FALSE)

  best_idx <- pick_best(
    phase1_df,
    max_ssb_ratio = max_ssb_first_second_ratio,
    max_catch_ratio = max_catch_first_pred_obs_ratio
  )
  if (is.na(best_idx)) {
    stop("No successful Phase-1 runs found. Check logs under ", root_outdir)
  }

  best_outdir <- phase1_df$outdir[best_idx]
  best_par_path <- file.path(best_outdir, "best_par.rds")
  message("\nBest phase-1 run: ", phase1_df$label[best_idx], " (", best_outdir, ")")

  message("\nPhase 2: restart from best")
  phase2_results <- list()
  phase2_summary <- list()

  restart_clean <- run_estimation(
    outdir = file.path(root_outdir, "restart_clean"),
    args = c(common_args, list(start_par_rds = best_par_path)),
    script_path = script_path
  )
  phase2_results[["restart_clean"]] <- restart_clean
  phase2_summary[["restart_clean"]] <- summarize_result(restart_clean, label = "restart_clean")

  for (i in seq_len(n_jitter_restarts)) {
    nm <- sprintf("restart_jitter_%02d", i)
    res <- run_estimation(
      outdir = file.path(root_outdir, nm),
      args = c(
        common_args,
        list(
          start_par_rds = best_par_path,
          start_par_jitter_sd = jitter_sd
        )
      ),
      script_path = script_path
    )
    phase2_results[[nm]] <- res
    phase2_summary[[nm]] <- summarize_result(res, label = nm)
  }

  phase2_df <- do.call(rbind, phase2_summary)
  rownames(phase2_df) <- NULL
  print(phase2_df)
  write.csv(phase2_df, file.path(root_outdir, "phase2_summary.csv"), row.names = FALSE)

  all_df <- rbind(phase1_df, phase2_df)
  all_idx <- pick_best(
    all_df,
    max_ssb_ratio = max_ssb_first_second_ratio,
    max_catch_ratio = max_catch_first_pred_obs_ratio
  )
  if (!is.na(all_idx)) {
    message("\nOverall best run: ", all_df$label[all_idx], " (", all_df$outdir[all_idx], ")")
  }
  write.csv(all_df, file.path(root_outdir, "all_runs_summary.csv"), row.names = FALSE)
}

if (sys.nframe() == 0) {
  main()
}
