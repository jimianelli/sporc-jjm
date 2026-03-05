#!/usr/bin/env Rscript

# Interactive mapping playground for run_jjm_estimation.R.
# Typical use from an R console:
#   source("map_playground.R")
#   pg <- new_map_playground()
#   run_trial(pg, "baseline")
#   run_trial(pg, "fix_sel", overrides = list(
#     map_fix_blocks = "ln_fish_fixed_sel_pars",
#     start_par_rds = best_par_path(pg, "baseline")
#   ))
#   show_history(pg)

# Convert R values to CLI-safe scalar strings used in --key=value flags.
format_cli_value <- function(x) {
  if (length(x) > 1) {
    return(paste(as.character(x), collapse = ","))
  }
  if (is.logical(x)) {
    return(tolower(as.character(x)))
  }
  as.character(x)
}

# Read an RDS file defensively; return NULL if missing or unreadable.
safe_read_rds <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(readRDS(path), error = function(e) NULL)
}

# Read a CSV defensively; return NULL if missing or unreadable.
safe_read_csv <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
}

# Resolve a starting parameter source from either a direct path or prior run label.
resolve_start_par <- function(pg, start_from) {
  if (is.null(start_from) || !nzchar(trimws(as.character(start_from)))) {
    return(NULL)
  }
  txt <- trimws(as.character(start_from))
  if (file.exists(txt)) {
    return(txt)
  }
  by_label <- file.path(pg$root_outdir, txt, "best_par.rds")
  if (file.exists(by_label)) {
    return(by_label)
  }
  stop("Could not resolve start_from: ", txt, ". Provide a label or an existing best_par.rds path.")
}

# Build the expected best_par.rds path for a run label under the playground root.
best_par_path <- function(pg, label) {
  file.path(pg$root_outdir, label, "best_par.rds")
}

# Execute one estimation run, capture logs, and load key output artifacts.
run_estimation_once <- function(script_path, outdir, args) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  kv <- c(list(outdir = outdir), args)
  cli_flags <- vapply(
    names(kv),
    function(k) paste0("--", k, "=", format_cli_value(kv[[k]])),
    FUN.VALUE = character(1)
  )
  cmd_args <- c(script_path, cli_flags)
  cmd_line <- paste(c("Rscript", shQuote(cmd_args)), collapse = " ")
  message("\nRunning: ", cmd_line)

  log_txt <- suppressWarnings(
    system2("Rscript", args = cmd_args, stdout = TRUE, stderr = TRUE)
  )
  status <- attr(log_txt, "status")
  if (is.null(status)) status <- 0L

  writeLines(cmd_line, file.path(outdir, "run_command.txt"))
  writeLines(log_txt, file.path(outdir, "run_log.txt"))

  list(
    outdir = outdir,
    status = status,
    command = cmd_line,
    fit = safe_read_rds(file.path(outdir, "fit_summary.rds")),
    grad = safe_read_rds(file.path(outdir, "gradient_diagnostics.rds")),
    map = safe_read_csv(file.path(outdir, "parameter_map_summary.csv"))
  )
}

# Print and return the highest-activity parameter-map blocks (n_free > 0).
print_map_snapshot <- function(map_df, n = 15L) {
  if (is.null(map_df) || nrow(map_df) == 0) {
    message("No parameter_map_summary.csv found (set --map_report=true).")
    return(invisible(NULL))
  }
  df <- map_df
  df$n_free <- suppressWarnings(as.numeric(df$n_free))
  df$n_estimated <- suppressWarnings(as.numeric(df$n_estimated))
  df$n_fixed <- suppressWarnings(as.numeric(df$n_fixed))
  active <- df[df$n_free > 0, c("block", "n_free", "n_estimated", "n_fixed"), drop = FALSE]
  active <- active[order(active$n_free, decreasing = TRUE), , drop = FALSE]

  message("\nActive map blocks (n_free > 0): ", nrow(active), " of ", nrow(df))
  if (nrow(active) > 0) {
    print(utils::head(active, n))
  }
  invisible(active)
}

# Print and return gradient diagnostics summaries for quick convergence checks.
print_gradient_snapshot <- function(grad_obj, n_blocks = 10L, n_params = 15L) {
  if (is.null(grad_obj)) {
    message("No gradient_diagnostics.rds found.")
    return(invisible(NULL))
  }
  message("\nMax |gradient|: ", format(grad_obj$max_abs_gradient, scientific = TRUE))
  if (!is.null(grad_obj$block_summary)) {
    message("Top gradient blocks:")
    print(utils::head(grad_obj$block_summary, n_blocks))
  }
  if (!is.null(grad_obj$top_parameters)) {
    message("Top gradient parameters:")
    print(utils::head(grad_obj$top_parameters, n_params))
  }
  invisible(grad_obj)
}

# Construct one history-row summary from run outputs and mapping arguments.
build_history_row <- function(label, run_res, args) {
  fit <- run_res$fit
  grad <- run_res$grad
  map_df <- run_res$map

  top_block <- NA_character_
  top_block_max <- NA_real_
  if (!is.null(grad) && !is.null(grad$block_summary) && nrow(grad$block_summary) > 0) {
    top_block <- grad$block_summary$block[1]
    top_block_max <- grad$block_summary$max_abs_gradient[1]
  }

  n_active_blocks <- NA_integer_
  n_active_params <- NA_integer_
  if (!is.null(map_df) && nrow(map_df) > 0 && "n_free" %in% names(map_df)) {
    n_free <- suppressWarnings(as.numeric(map_df$n_free))
    n_active_blocks <- sum(n_free > 0, na.rm = TRUE)
    n_active_params <- sum(n_free, na.rm = TRUE)
  }

  data.frame(
    label = label,
    outdir = run_res$outdir,
    status = as.integer(run_res$status),
    final_obj = if (!is.null(fit)) fit$final_objective else NA_real_,
    max_abs_grad = if (!is.null(fit)) fit$max_abs_gradient else NA_real_,
    top_grad_block = top_block,
    top_grad_block_max = top_block_max,
    n_active_blocks = n_active_blocks,
    n_active_params = n_active_params,
    map_estimate_only_blocks = as.character(args$map_estimate_only_blocks %||% ""),
    map_fix_blocks = as.character(args$map_fix_blocks %||% ""),
    stringsAsFactors = FALSE
  )
}

# Null/empty fallback helper: return y when x is NULL or length 0.
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

# Create and initialize a map_playground object with defaults and empty history.
new_map_playground <- function(
    script_path = "run_jjm_estimation.R",
    root_outdir = file.path("output", "map_playground"),
    base_args = list(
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
      do_optim = TRUE,
      max_iter = 10000,
      max_eval = 20000,
      rel_tol = 1e-12,
      map_report = TRUE
    )) {
  if (!file.exists(script_path)) {
    stop("Could not find script_path: ", script_path)
  }
  dir.create(root_outdir, recursive = TRUE, showWarnings = FALSE)

  pg <- new.env(parent = emptyenv())
  pg$script_path <- script_path
  pg$root_outdir <- root_outdir
  pg$base_args <- base_args
  pg$history <- data.frame(
    label = character(0),
    outdir = character(0),
    status = integer(0),
    final_obj = numeric(0),
    max_abs_grad = numeric(0),
    top_grad_block = character(0),
    top_grad_block_max = numeric(0),
    n_active_blocks = integer(0),
    n_active_params = integer(0),
    map_estimate_only_blocks = character(0),
    map_fix_blocks = character(0),
    stringsAsFactors = FALSE
  )
  class(pg) <- "map_playground"
  pg
}

# Run one labeled trial with optional overrides, then store and display diagnostics.
run_trial <- function(
    pg,
    label,
    overrides = list(),
    start_from = NULL,
    start_par_jitter_sd = NULL,
    n_map = 15L,
    n_grad_blocks = 10L,
    n_grad_params = 15L) {
  if (!inherits(pg, "map_playground")) {
    stop("pg must be created by new_map_playground().")
  }
  if (!nzchar(trimws(label))) {
    stop("label must be a non-empty string.")
  }

  outdir <- file.path(pg$root_outdir, label)
  args <- utils::modifyList(pg$base_args, overrides)

  start_par <- resolve_start_par(pg, start_from)
  if (!is.null(start_par)) {
    args$start_par_rds <- start_par
  }
  if (!is.null(start_par_jitter_sd)) {
    args$start_par_jitter_sd <- start_par_jitter_sd
  }

  res <- run_estimation_once(
    script_path = pg$script_path,
    outdir = outdir,
    args = args
  )

  row <- build_history_row(label = label, run_res = res, args = args)
  pg$history <- rbind(pg$history[pg$history$label != label, , drop = FALSE], row)
  rownames(pg$history) <- NULL

  message("\nRun status: ", res$status, " (0 means success)")
  if (!is.null(res$fit)) {
    message(
      "Objective: ",
      format(res$fit$start_objective, scientific = TRUE),
      " -> ",
      format(res$fit$final_objective, scientific = TRUE),
      " ; max |grad|: ",
      format(res$fit$max_abs_gradient, scientific = TRUE)
    )
  }
  print_map_snapshot(res$map, n = n_map)
  print_gradient_snapshot(res$grad, n_blocks = n_grad_blocks, n_params = n_grad_params)

  invisible(res)
}

# Display the trial history ordered by status, objective, and gradient quality.
show_history <- function(pg) {
  if (!inherits(pg, "map_playground")) {
    stop("pg must be created by new_map_playground().")
  }
  if (nrow(pg$history) == 0) {
    message("No trials yet.")
    return(invisible(pg$history))
  }
  h <- pg$history[order(pg$history$status, pg$history$final_obj, pg$history$max_abs_grad), , drop = FALSE]
  print(h, row.names = FALSE)
  invisible(h)
}

# Reload and print diagnostics for an already completed labeled run.
show_run <- function(pg, label, n_map = 20L, n_grad_blocks = 15L, n_grad_params = 20L) {
  if (!inherits(pg, "map_playground")) {
    stop("pg must be created by new_map_playground().")
  }
  outdir <- file.path(pg$root_outdir, label)
  fit <- safe_read_rds(file.path(outdir, "fit_summary.rds"))
  grad <- safe_read_rds(file.path(outdir, "gradient_diagnostics.rds"))
  map_df <- safe_read_csv(file.path(outdir, "parameter_map_summary.csv"))
  if (is.null(fit) && is.null(grad) && is.null(map_df)) {
    stop("No run outputs found for label: ", label)
  }
  if (!is.null(fit)) {
    message(
      "Objective: ",
      format(fit$start_objective, scientific = TRUE),
      " -> ",
      format(fit$final_objective, scientific = TRUE),
      " ; max |grad|: ",
      format(fit$max_abs_gradient, scientific = TRUE)
    )
  }
  print_map_snapshot(map_df, n = n_map)
  print_gradient_snapshot(grad, n_blocks = n_grad_blocks, n_params = n_grad_params)
  invisible(list(outdir = outdir, fit = fit, grad = grad, map = map_df))
}

if (sys.nframe() == 0) {
  cat(
    paste(
      "This file defines an interactive mapping playground.",
      "Use from R console:",
      "  source('map_playground.R')",
      "  pg <- new_map_playground()",
      "  run_trial(pg, 'baseline')",
      "  show_history(pg)",
      sep = "\n"
    ),
    "\n"
  )
}

source('map_playground.R')
pg <- new_map_playground()
run_trial(pg, 'baseline')
show_history(pg) 
names(pg)
names(pg$base_args)
(pg$root_outdir)
(pg$base_args)
str(pg)
