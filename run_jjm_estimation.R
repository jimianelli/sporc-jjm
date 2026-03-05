#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(SPoRC)
})

source(file.path("R", "convert.R"))

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

FIXED_NATURAL_M <- 0.28
FIXED_LN_M <- log(FIXED_NATURAL_M)
FIXED_SIGMA_C <- 0.05
FIXED_LN_SIGMA_C <- log(FIXED_SIGMA_C)
FIXED_SIGMA_F <- 2.0
FIXED_LN_SIGMA_F <- log(FIXED_SIGMA_F)
FIXED_STEEPNESS_H <- 0.8
# SPoRC stores steepness as an unconstrained parameter mapped to [0.2, 1]:
# h = 0.2 + 0.8 * plogis(steepness_h)
FIXED_STEEPNESS_H_PAR <- qlogis((FIXED_STEEPNESS_H - 0.2) / 0.8)
DEFAULT_EXCLUDE_SRV_IDX_BEFORE <- "2:1992"
DEFAULT_SRV_TO_FISH_IDX_MAP <- "3:2,6:3,7:4"
DEFAULT_SRV_Q_START <- c(
  2.03595,
  0.118099,
  1.05181,
  0.00434112
)

parse_bool <- function(x) {
  val <- tolower(trimws(as.character(x)))
  if (val %in% c("1", "true", "t", "yes", "y")) return(TRUE)
  if (val %in% c("0", "false", "f", "no", "n")) return(FALSE)
  stop("Cannot parse logical value: ", x)
}

parse_num_vec <- function(x) {
  bits <- strsplit(as.character(x), ",", fixed = TRUE)[[1]]
  vals <- as.numeric(trimws(bits))
  if (anyNA(vals)) {
    stop("Could not parse numeric vector from: ", x)
  }
  vals
}

parse_optional_num <- function(x, default = NA_real_, label = "value") {
  txt <- trimws(as.character(x))
  if (length(txt) == 0 || !nzchar(txt)) {
    return(default)
  }
  val <- suppressWarnings(as.numeric(txt))
  if (!is.finite(val)) {
    stop("Could not parse numeric ", label, " from: ", x)
  }
  val
}

parse_args <- function(args) {
  out <- list()
  for (arg in args) {
    if (!startsWith(arg, "--")) {
      next
    }
    kv <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    key <- kv[1]
    val <- if (length(kv) > 1) paste(kv[-1], collapse = "=") else "true"
    out[[key]] <- val
  }
  out
}

arg_get <- function(args, key, default = NULL) {
  if (!key %in% names(args)) {
    return(default)
  }
  val <- args[[key]]
  if (is.null(val) || length(val) == 0) {
    return(default)
  }
  val
}

usage <- function() {
  txt <- c(
    "Usage: Rscript run_jjm_estimation.R [--key=value]",
    "",
    "Core options:",
    "  --data=inst/jurel.dat",
    "  --outdir=output/jjm_estimation",
    "  --treat_fleets_as_regions=false",
    "  --est_all_regional_F=false                         # FALSE fits fleet-specific F trajectories",
    "  --balance_srv_idx_weights=true                     # TRUE balances total survey-index weight across fleets",
    "  --srv_to_fish_idx_map=3:2,6:3,7:4                  # move survey indices to fishery index slots (survey:fishery CSV)",
    "  --catch_scale=1                                   # fixed; non-1 values are rejected",
    "  --sigmaC is fixed at 0.05 in this workflow",
    "  --sigmaF is fixed at 2.0 in this workflow",
    "  --drop_fish_idx_fleets=<csv>                      # zero fish index observations for listed fleets (e.g., 1,3)",
    "  --drop_srv_idx_fleets=<csv>                       # zero survey index observations for listed fleets (e.g., 2)",
    "  --exclude_fish_idx_before=<csv fleet:year>        # zero fish index obs before year threshold (e.g., 2:1992)",
    "  --exclude_srv_idx_before=<csv fleet:year>         # default 2:1992 (Survey 2 kept from 1992 onward)",
    "  --fix_fdev_years=0",
    "  --do_optim=true",
    "  --fit_lengths=false",
    "  --size_age_trans_rds=/abs/path/size_age_trans.rds",
    "",
    "Fishery selectivity options:",
    "  --fish_sel_time_varying=false",
    "  --fish_sel_tv_type=none                            # none,iid,rw,3dmarg,3dcond,2dar1 (single or CSV by fleet)",
    "                                                     # Note: TV fish selectivity currently requires treat_fleets_as_regions=false",
    "  --fish_fixed_sel_pars_spec=auto                    # auto or CSV by fleet",
    "  --fishsel_pe_pars_spec=auto                        # auto or CSV by fleet",
    "  --fish_sel_devs_spec=auto                          # auto or CSV by fleet",
    "",
    "Initial value options:",
    "  --init_par_list_rds=/abs/path/init_par_list.rds    # named list keyed by input$par fields",
    "  --start_par_rds=/abs/path/best_par.rds             # flat parameter vector/list (e.g. previous best_par.rds)",
    "  --start_par_jitter_sd=0",
    "  --init_ln_global_R0=2.5",
    "  --init_ln_M=-0.7                                  # optional start only; ln_M is forced to log(0.28)",
    "  --fix_ln_M=true                                   # accepted for backward compatibility; always treated as true",
    "  --fixed_ln_M=<num>                                # accepted for backward compatibility; always treated as log(0.28)",
    "  --init_steepness_h=0.0                            # accepted for backward compatibility; steepness is fixed at h=0.8",
    "  --init_ln_sigmaR=0.0",
    "  --init_ln_F_mean=-2.3",
    "  --init_ln_InitDevs=0.0",
    "  --init_ln_RecDevs=0.0",
    "  --init_ln_fish_q=0.0",
    "  --init_ln_srv_q=<csv>                            # defaults to ln(c(2.03595,0.118099,1.05181,0.00434112)); recycled to n_srv_fleets if needed",
    "  --init_ln_srv_q_consistent=false",
    "  --stage_devs=false",
    "  --stage_devs_blocks=ln_F_devs,ln_InitDevs,ln_RecDevs",
    "  --stage_max_iter=10000",
    "  --stage_max_eval=20000",
    "  --init_age_strc=0",
    "  --equil_init_age_strc=true",
    "  --init_devs_spec=est_shared_r                      # valid explicit: est_shared_r, fix",
    "",
    "Optimizer options:",
    "  --max_iter=10000",
    "  --max_eval=20000",
    "  --rel_tol=1e-12",
    "  --lower_ln_global_R0=<num>                       # optional lower bound",
    "  --upper_ln_global_R0=<num>                       # optional upper bound",
    "  --lower_ln_F_devs=<num>                          # optional lower bound for ln_F_devs*",
    "  --upper_ln_F_devs=<num>                          # optional upper bound for ln_F_devs*",
    "  --newton_loops=0",
    "",
    "Diagnostics options:",
    "  --run_sdreport=true",
    "  --map_estimate_only_blocks=<csv>                  # estimate only these input$par blocks; fix all others",
    "  --map_fix_blocks=<csv>                            # additional input$par blocks to fully fix",
    "  --map_fix_blocks_regex=<csv>                      # regex patterns over block names to fully fix",
    "  --map_report=true                                 # write map summary tables to output dir"
  )
  cat(paste(txt, collapse = "\n"), "\n")
}

set_par_field <- function(par, name, values) {
  if (is.null(par[[name]])) {
    stop("Unknown parameter field in override: ", name)
  }
  target <- par[[name]]
  vals <- as.numeric(values)
  if (anyNA(vals)) {
    stop("Override for ", name, " contains NA values.")
  }
  n_target <- length(target)
  if (length(vals) == 1) {
    vals <- rep(vals, n_target)
  }
  if (length(vals) != n_target) {
    stop(
      "Override length mismatch for ", name, ": got ", length(vals),
      ", expected ", n_target, "."
    )
  }
  tgt_dim <- dim(target)
  if (is.null(tgt_dim)) {
    par[[name]] <- vals
  } else {
    par[[name]] <- array(vals, dim = tgt_dim)
  }
  par
}

apply_initial_parameter_settings <- function(input, cfg) {
  override_fields <- list(
    ln_global_R0 = cfg$init_ln_global_R0,
    ln_M = cfg$init_ln_M,
    ln_sigmaR = cfg$init_ln_sigmaR,
    ln_F_mean = cfg$init_ln_F_mean,
    ln_InitDevs = cfg$init_ln_InitDevs,
    ln_RecDevs = cfg$init_ln_RecDevs,
    ln_fish_q = cfg$init_ln_fish_q,
    ln_srv_q = cfg$init_ln_srv_q
  )

  for (nm in names(override_fields)) {
    raw <- override_fields[[nm]]
    if (is.character(raw) && nzchar(raw)) {
      vals <- parse_num_vec(raw)
      if (nm == "ln_srv_q" && isTRUE(cfg$init_ln_srv_q_consistent) && length(vals) > 1) {
        pooled <- median(vals)
        vals <- rep(pooled, length(input$par[[nm]]))
        cat("Pooled init ln_srv_q values to shared median: ", format(pooled, scientific = TRUE), "\n", sep = "")
      } else if (nm == "ln_srv_q") {
        n_target <- length(input$par[[nm]])
        if (length(vals) > 1 && length(vals) != n_target && (n_target %% length(vals) == 0)) {
          old_n <- length(vals)
          vals <- rep(vals, length.out = n_target)
          cat(
            "Expanded init ln_srv_q values from ", old_n, " to ", n_target,
            " by recycling across regions/sexes.\n",
            sep = ""
          )
        }
      }
      input$par <- set_par_field(input$par, nm, vals)
      cat("Applied init override for ", nm, " (", length(vals), " value(s)).\n", sep = "")
    }
  }

  if (nzchar(cfg$init_par_list_rds)) {
    cat("Applying init parameter list from: ", cfg$init_par_list_rds, "\n", sep = "")
    init_list <- readRDS(cfg$init_par_list_rds)
    if (!is.list(init_list)) {
      stop("init_par_list_rds must contain a named list keyed by input$par field names.")
    }
    if (is.null(names(init_list)) || any(!nzchar(names(init_list)))) {
      stop("init_par_list_rds must have non-empty names for all list elements.")
    }
    matched <- intersect(names(init_list), names(input$par))
    if (length(matched) == 0) {
      stop("init_par_list_rds has no names matching input$par fields.")
    }
    for (nm in matched) {
      input$par <- set_par_field(input$par, nm, init_list[[nm]])
    }
    ignored <- setdiff(names(init_list), names(input$par))
    if (length(ignored) > 0) {
      warning(
        "Ignored init_par_list_rds fields not present in input$par: ",
        paste(ignored, collapse = ", ")
      )
    }
    cat("Applied ", length(matched), " field-level initial overrides from init_par_list_rds.\n", sep = "")
  }

  input
}

parse_csv_tokens <- function(x) {
  bits <- strsplit(as.character(x), ",", fixed = TRUE)[[1]]
  trimws(bits[nzchar(trimws(bits))])
}

parse_index_fleet_ids <- function(spec, n_fleets, label) {
  toks <- parse_csv_tokens(spec)
  if (length(toks) == 0) {
    return(integer(0))
  }
  ids <- suppressWarnings(as.integer(toks))
  if (any(!is.finite(ids))) {
    stop(label, " contains non-integer fleet id(s): ", paste(toks[!is.finite(ids)], collapse = ", "))
  }
  if (any(ids < 1 | ids > n_fleets)) {
    bad <- unique(ids[ids < 1 | ids > n_fleets])
    stop(label, " fleet id(s) out of bounds 1:", n_fleets, " -> ", paste(bad, collapse = ", "))
  }
  unique(ids)
}

parse_index_before_rules <- function(spec, n_fleets, label) {
  toks <- parse_csv_tokens(spec)
  if (length(toks) == 0) {
    return(data.frame(fleet = integer(0), year = integer(0), stringsAsFactors = FALSE))
  }
  rows <- lapply(toks, function(tk) {
    bits <- strsplit(tk, ":", fixed = TRUE)[[1]]
    if (length(bits) != 2) {
      stop(label, " token '", tk, "' is invalid; expected fleet:year.")
    }
    fleet <- suppressWarnings(as.integer(trimws(bits[1])))
    year <- suppressWarnings(as.integer(trimws(bits[2])))
    if (!is.finite(fleet) || !is.finite(year)) {
      stop(label, " token '", tk, "' has non-integer fleet/year.")
    }
    if (fleet < 1 || fleet > n_fleets) {
      stop(label, " token '", tk, "' fleet out of bounds 1:", n_fleets, ".")
    }
    data.frame(fleet = fleet, year = year, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out[!duplicated(out), , drop = FALSE]
}

apply_index_exclusions <- function(d, cfg) {
  apply_one <- function(
      kind_label,
      use_name,
      obs_name,
      se_name,
      n_fleets,
      drop_spec,
      before_spec) {
    if (n_fleets <= 0) {
      return(invisible(NULL))
    }
    drop_ids <- parse_index_fleet_ids(drop_spec, n_fleets, paste0("drop_", kind_label, "_idx_fleets"))
    before_rules <- parse_index_before_rules(before_spec, n_fleets, paste0("exclude_", kind_label, "_idx_before"))

    use_arr <- d[[use_name]]
    obs_arr <- d[[obs_name]]
    se_arr <- d[[se_name]]

    for (f in drop_ids) {
      n_used <- sum(use_arr[, , f] > 0, na.rm = TRUE)
      use_arr[, , f] <- 0
      obs_arr[, , f] <- 0
      se_arr[, , f] <- 0
      cat(
        "Excluded ", kind_label, " index fleet ", f,
        " entirely (removed ", n_used, " used cell(s)).\n",
        sep = ""
      )
    }

    if (nrow(before_rules) > 0) {
      for (i in seq_len(nrow(before_rules))) {
        f <- before_rules$fleet[i]
        y_cut <- before_rules$year[i]
        y_idx <- which(d$years < y_cut)
        if (length(y_idx) == 0) {
          warning(
            "No years in model domain are < ", y_cut,
            " for ", kind_label, " fleet ", f, "."
          )
          next
        }
        n_used <- sum(use_arr[, y_idx, f] > 0, na.rm = TRUE)
        use_arr[, y_idx, f] <- 0
        obs_arr[, y_idx, f] <- 0
        se_arr[, y_idx, f] <- 0
        cat(
          "Excluded ", kind_label, " index fleet ", f,
          " for years <", y_cut, " (removed ", n_used, " used cell(s)).\n",
          sep = ""
        )
      }
    }

    d[[use_name]] <<- use_arr
    d[[obs_name]] <<- obs_arr
    d[[se_name]] <<- se_arr
    invisible(NULL)
  }

  apply_one(
    kind_label = "fish",
    use_name = "UseFishIdx",
    obs_name = "ObsFishIdx",
    se_name = "ObsFishIdx_SE",
    n_fleets = d$n_fish_fleets,
    drop_spec = cfg$drop_fish_idx_fleets,
    before_spec = cfg$exclude_fish_idx_before
  )
  apply_one(
    kind_label = "survey",
    use_name = "UseSrvIdx",
    obs_name = "ObsSrvIdx",
    se_name = "ObsSrvIdx_SE",
    n_fleets = d$n_srv_fleets,
    drop_spec = cfg$drop_srv_idx_fleets,
    before_spec = cfg$exclude_srv_idx_before
  )
  d
}

expand_to_fleets <- function(spec, n_fleets, label, default = NULL) {
  txt <- trimws(as.character(spec %||% ""))
  if (!nzchar(txt) && !is.null(default)) {
    txt <- default
  }
  vals <- parse_csv_tokens(txt)
  if (length(vals) == 0 && !is.null(default)) {
    vals <- rep(default, n_fleets)
  }
  if (length(vals) == 1) {
    vals <- rep(vals, n_fleets)
  }
  if (length(vals) != n_fleets) {
    stop(label, " must have length 1 or n_fish_fleets (", n_fleets, ").")
  }
  vals
}

validate_sel_mapping_spec <- function(spec_vec, allowed, n_fleets, label) {
  ok <- spec_vec %in% allowed | grepl("^est_shared_f_[0-9]+$", spec_vec)
  if (any(!ok)) {
    bad <- unique(spec_vec[!ok])
    stop(
      label, " has invalid value(s): ", paste(bad, collapse = ", "),
      ". Allowed: ", paste(allowed, collapse = ", "), ", est_shared_f_#"
    )
  }

  shared_idx <- grepl("^est_shared_f_[0-9]+$", spec_vec)
  if (any(shared_idx)) {
    ids <- as.integer(sub("^est_shared_f_", "", spec_vec[shared_idx]))
    if (any(!is.finite(ids) | ids < 1 | ids > n_fleets)) {
      stop(label, " contains est_shared_f_# outside fleet range 1:", n_fleets, ".")
    }
  }
}

resolve_fish_sel_settings <- function(
    d,
    fish_has_comp,
    fish_has_idx,
    fish_sel_time_varying = FALSE,
    fish_sel_tv_type = "none",
    fish_fixed_sel_pars_spec = "auto",
    fishsel_pe_pars_spec = "auto",
    fish_sel_devs_spec = "auto") {
  n_fleets <- d$n_fish_fleets
  valid_tv <- c("none", "iid", "rw", "3dmarg", "3dcond", "2dar1")

  tv_type <- expand_to_fleets(
    fish_sel_tv_type,
    n_fleets = n_fleets,
    label = "fish_sel_tv_type",
    default = "none"
  )
  if (isTRUE(fish_sel_time_varying) && all(tv_type == "none")) {
    tv_type[] <- "rw"
  }
  if (!all(tv_type %in% valid_tv)) {
    bad <- unique(tv_type[!tv_type %in% valid_tv])
    stop(
      "fish_sel_tv_type has invalid value(s): ", paste(bad, collapse = ", "),
      ". Allowed: ", paste(valid_tv, collapse = ", ")
    )
  }
  tv_active <- tv_type != "none"

  fish_fixed_sel <- if (identical(trimws(as.character(fish_fixed_sel_pars_spec)), "auto")) {
    ifelse(fish_has_comp, "est_all", "fix")
  } else {
    expand_to_fleets(fish_fixed_sel_pars_spec, n_fleets, "fish_fixed_sel_pars_spec")
  }
  validate_sel_mapping_spec(
    fish_fixed_sel,
    allowed = c("est_all", "est_shared_r", "est_shared_r_s", "est_shared_s", "fix"),
    n_fleets = n_fleets,
    label = "fish_fixed_sel_pars_spec"
  )

  fishsel_pe <- if (identical(trimws(as.character(fishsel_pe_pars_spec)), "auto")) {
    # Conservative default: keep semi-parametric PE terms off unless explicitly requested.
    # This avoids known runtime failures for some TV selectivity combinations.
    ifelse(tv_active, "none", "none")
  } else {
    expand_to_fleets(fishsel_pe_pars_spec, n_fleets, "fishsel_pe_pars_spec")
  }
  validate_sel_mapping_spec(
    fishsel_pe,
    allowed = c("fix", "none", "est_all", "est_shared_r", "est_shared_s", "est_shared_r_s"),
    n_fleets = n_fleets,
    label = "fishsel_pe_pars_spec"
  )

  fish_sel_devs <- if (identical(trimws(as.character(fish_sel_devs_spec)), "auto")) {
    ifelse(tv_active, "est_shared_r", ifelse(fish_has_comp, "none", "fix"))
  } else {
    expand_to_fleets(fish_sel_devs_spec, n_fleets, "fish_sel_devs_spec")
  }

  # Operational default for this JJM workflow:
  # fleet 3 has catch but no composition data, so align it with fleet 1 selectivity.
  if (n_fleets >= 3 && isTRUE(!fish_has_comp[3]) && isTRUE(fish_has_comp[1])) {
    fish_fixed_sel[3] <- "est_shared_f_1"
    if (isTRUE(tv_active[3])) {
      fish_sel_devs[3] <- "est_shared_f_1"
    }
  }

  validate_sel_mapping_spec(
    fish_sel_devs,
    allowed = c("fix", "none", "est_all", "est_shared_r", "est_shared_s", "est_shared_r_s"),
    n_fleets = n_fleets,
    label = "fish_sel_devs_spec"
  )

  fish_sel_model_type <- rep("logist1", n_fleets)
  if (n_fleets >= 1) fish_sel_model_type[1] <- "dbnrml"
  if (n_fleets >= 2) fish_sel_model_type[2] <- "dbnrml"

  list(
    cont_tv_fish_sel = paste0(tv_type, "_Fleet_", seq_len(n_fleets)),
    fish_sel_blocks = paste0("none_Fleet_", seq_len(n_fleets)),
    fish_sel_model = paste0(fish_sel_model_type, "_Fleet_", seq_len(n_fleets)),
    fish_q_blocks = paste0("none_Fleet_", seq_len(n_fleets)),
    fish_fixed_sel_pars_spec = fish_fixed_sel,
    fish_q_spec = ifelse(fish_has_idx, "est_all", "fix"),
    fishsel_pe_pars_spec = fishsel_pe,
    fish_sel_devs_spec = fish_sel_devs,
    fish_sel_model_type = fish_sel_model_type,
    tv_type = tv_type
  )
}

make_all_na_factor_like <- function(x) {
  out <- factor(rep(NA, length(x)))
  dim(out) <- dim(x)
  out
}

build_stage_map <- function(map, par, block_names) {
  out <- map
  for (nm in block_names) {
    if (is.null(par[[nm]])) {
      warning("Skipping unknown stage_devs block: ", nm)
      next
    }
    out[[nm]] <- make_all_na_factor_like(par[[nm]])
  }
  out
}

gradient_diagnostics <- function(grad, par_names, top_n = 25) {
  g <- as.numeric(grad)
  if (is.null(par_names)) {
    par_names <- paste0("par_", seq_along(g))
  }
  ord <- order(abs(g), decreasing = TRUE)
  top_idx <- head(ord, top_n)
  top_table <- data.frame(
    rank = seq_along(top_idx),
    index = top_idx,
    parameter = par_names[top_idx],
    gradient = g[top_idx],
    abs_gradient = abs(g[top_idx]),
    stringsAsFactors = FALSE
  )
  block <- sub("[.].*$", "", par_names)
  block_split <- split(abs(g), block)
  block_table <- data.frame(
    block = names(block_split),
    max_abs_gradient = vapply(block_split, max, numeric(1)),
    mean_abs_gradient = vapply(block_split, mean, numeric(1)),
    n = vapply(block_split, length, integer(1)),
    stringsAsFactors = FALSE
  )
  block_table <- block_table[order(block_table$max_abs_gradient, decreasing = TRUE), ]
  list(
    max_abs_gradient = max(abs(g)),
    top_parameters = top_table,
    block_summary = block_table
  )
}

build_optim_bounds <- function(par_names, cfg) {
  lower <- rep(-Inf, length(par_names))
  upper <- rep(Inf, length(par_names))

  apply_rule <- function(pattern, lo, hi) {
    if (!is.finite(lo) && !is.finite(hi)) {
      return(0L)
    }
    idx <- grepl(pattern, par_names)
    if (!any(idx)) {
      return(0L)
    }
    if (is.finite(lo)) {
      lower[idx] <<- lo
    }
    if (is.finite(hi)) {
      upper[idx] <<- hi
    }
    sum(idx)
  }

  n_r0 <- apply_rule("^ln_global_R0$", cfg$lower_ln_global_R0, cfg$upper_ln_global_R0)
  n_fdev <- apply_rule("^ln_F_devs", cfg$lower_ln_F_devs, cfg$upper_ln_F_devs)

  list(
    lower = lower,
    upper = upper,
    n_bounded = sum(is.finite(lower) | is.finite(upper)),
    n_r0 = n_r0,
    n_fdev = n_fdev
  )
}

fix_initial_fdevs <- function(input, n_years = 1L) {
  n_years <- as.integer(n_years)
  if (!is.finite(n_years) || n_years <= 0) {
    return(input)
  }
  if (is.null(input$par$ln_F_devs) || is.null(dim(input$par$ln_F_devs))) {
    return(input)
  }

  par_dim <- dim(input$par$ln_F_devs)
  y_max <- min(n_years, par_dim[2])
  yr_idx <- seq_len(y_max)
  mask <- array(FALSE, dim = par_dim)
  mask[, yr_idx, ] <- TRUE
  input$par$ln_F_devs[mask] <- 0

  if (!is.null(input$map$ln_F_devs)) {
    map_arr <- input$map$ln_F_devs
    if (length(map_arr) == length(mask)) {
      map_arr[as.vector(mask)] <- NA
    }
    input$map$ln_F_devs <- map_arr
  }

  # If aggregated catch deviations are present, apply the same rule.
  if (!is.null(input$par$ln_F_devs_AggCatch) && !is.null(dim(input$par$ln_F_devs_AggCatch))) {
    y_max_agg <- min(n_years, dim(input$par$ln_F_devs_AggCatch)[1])
    if (y_max_agg > 0) {
      idx_agg <- seq_len(y_max_agg)
      input$par$ln_F_devs_AggCatch[idx_agg, ] <- 0
      if (!is.null(input$map$ln_F_devs_AggCatch)) {
        map_agg <- input$map$ln_F_devs_AggCatch
        if (length(map_agg) == length(input$par$ln_F_devs_AggCatch)) {
          mask_agg <- array(FALSE, dim = dim(input$par$ln_F_devs_AggCatch))
          mask_agg[idx_agg, ] <- TRUE
          map_agg[as.vector(mask_agg)] <- NA
          input$map$ln_F_devs_AggCatch <- map_agg
        }
      }
    }
  }

  cat("Fixed ln_F_devs to 0 for first ", y_max, " year(s).\n", sep = "")
  input
}

sanitize_map_to_par <- function(input) {
  shared <- intersect(names(input$map), names(input$par))
  for (nm in shared) {
    m <- input$map[[nm]]
    p <- input$par[[nm]]
    if (is.null(m)) next
    p_len <- length(p)
    if (p_len == 0L) {
      input$map[[nm]] <- NULL
      next
    }
    if (length(m) != p_len) {
      warning(
        "Dropping map for ", nm,
        " due length mismatch (map=", length(m),
        ", par=", p_len, ")."
      )
      input$map[[nm]] <- NULL
    }
  }
  input
}

count_mapped_parameters <- function(map_field, par_field) {
  n_total <- length(par_field)
  if (n_total == 0L) {
    return(list(n_total = 0L, n_free = 0L, n_fixed = 0L, n_estimated = 0L))
  }
  if (is.null(map_field)) {
    return(list(
      n_total = n_total,
      n_free = n_total,
      n_fixed = 0L,
      n_estimated = n_total
    ))
  }
  free_idx <- !is.na(map_field)
  n_free <- sum(free_idx)
  n_estimated <- if (n_free == 0L) {
    0L
  } else {
    length(unique(as.character(map_field[free_idx])))
  }
  list(
    n_total = n_total,
    n_free = n_free,
    n_fixed = n_total - n_free,
    n_estimated = n_estimated
  )
}

summarize_parameter_map <- function(input) {
  shared <- intersect(names(input$par), names(input$map))
  par_only <- setdiff(names(input$par), names(input$map))
  map_only <- setdiff(names(input$map), names(input$par))
  all_blocks <- c(shared, par_only, map_only)
  if (length(all_blocks) == 0) {
    return(data.frame(
      block = character(0),
      n_total = integer(0),
      n_free = integer(0),
      n_fixed = integer(0),
      n_estimated = integer(0),
      source = character(0),
      stringsAsFactors = FALSE
    ))
  }

  out <- lapply(all_blocks, function(nm) {
    par_field <- input$par[[nm]]
    map_field <- input$map[[nm]]
    if (is.null(par_field)) {
      data.frame(
        block = nm,
        n_total = NA_integer_,
        n_free = NA_integer_,
        n_fixed = NA_integer_,
        n_estimated = NA_integer_,
        source = "map_only",
        stringsAsFactors = FALSE
      )
    } else {
      cnt <- count_mapped_parameters(map_field, par_field)
      data.frame(
        block = nm,
        n_total = cnt$n_total,
        n_free = cnt$n_free,
        n_fixed = cnt$n_fixed,
        n_estimated = cnt$n_estimated,
        source = if (nm %in% shared) "par+map" else "par_only",
        stringsAsFactors = FALSE
      )
    }
  })
  do.call(rbind, out)
}

fix_map_blocks <- function(input, blocks) {
  if (length(blocks) == 0) {
    return(input)
  }
  blocks <- unique(blocks)
  unknown <- setdiff(blocks, names(input$par))
  if (length(unknown) > 0) {
    warning("Requested map-fix blocks not found in input$par: ", paste(unknown, collapse = ", "))
  }
  for (nm in intersect(blocks, names(input$par))) {
    input$map[[nm]] <- make_all_na_factor_like(input$par[[nm]])
  }
  input
}

blocks_matching_regex <- function(block_names, patterns) {
  if (length(patterns) == 0) {
    return(character(0))
  }
  matched <- character(0)
  for (pat in patterns) {
    hit <- grep(pat, block_names, value = TRUE)
    if (length(hit) == 0) {
      warning("No parameter blocks matched regex: ", pat)
    }
    matched <- c(matched, hit)
  }
  unique(matched)
}

apply_parameter_map_controls <- function(
    input,
    estimate_only_blocks = character(0),
    fix_blocks = character(0),
    fix_blocks_regex = character(0)) {
  estimate_only_blocks <- unique(estimate_only_blocks)
  fix_blocks <- unique(fix_blocks)
  fix_blocks_regex <- unique(fix_blocks_regex)

  if (length(estimate_only_blocks) > 0) {
    unknown_keep <- setdiff(estimate_only_blocks, names(input$par))
    if (length(unknown_keep) > 0) {
      warning("Requested estimate-only blocks not found in input$par: ", paste(unknown_keep, collapse = ", "))
    }
    keep <- intersect(estimate_only_blocks, names(input$par))
    blocks_to_fix <- setdiff(names(input$par), keep)
    input <- fix_map_blocks(input, blocks_to_fix)
  }

  if (length(fix_blocks_regex) > 0) {
    regex_hits <- blocks_matching_regex(names(input$par), fix_blocks_regex)
    fix_blocks <- unique(c(fix_blocks, regex_hits))
  }
  input <- fix_map_blocks(input, fix_blocks)
  input
}

fix_natural_mortality <- function(input, fixed_M = FIXED_NATURAL_M) {
  if (is.null(input$par$ln_M)) {
    warning("Requested fixed natural mortality but input$par$ln_M is missing.")
    return(input)
  }
  fixed_ln_M <- log(fixed_M)
  input$par <- set_par_field(input$par, "ln_M", fixed_ln_M)
  input$map$ln_M <- make_all_na_factor_like(input$par$ln_M)
  cat(
    "Fixed natural mortality at M=",
    format(fixed_M, scientific = FALSE),
    " (ln_M=",
    paste(format(as.numeric(input$par$ln_M), scientific = TRUE), collapse = ","),
    ")",
    "\n",
    sep = ""
  )
  input
}

fix_steepness <- function(input, fixed_h = FIXED_STEEPNESS_H) {
  if (is.null(input$par$steepness_h)) {
    warning("Requested fixed steepness but input$par$steepness_h is missing.")
    return(input)
  }
  if (!is.finite(fixed_h) || fixed_h <= 0.2 || fixed_h >= 1.0) {
    stop("fixed_h must be finite and strictly between 0.2 and 1.0.")
  }
  fixed_par <- qlogis((fixed_h - 0.2) / 0.8)
  input$par <- set_par_field(input$par, "steepness_h", fixed_par)
  input$map$steepness_h <- make_all_na_factor_like(input$par$steepness_h)
  cat(
    "Fixed steepness at h=",
    format(fixed_h, scientific = FALSE),
    " (steepness_h=",
    paste(format(as.numeric(input$par$steepness_h), scientific = TRUE), collapse = ","),
    ")",
    "\n",
    sep = ""
  )
  input
}

expand_weights <- function(use_array, n_sexes) {
  dims <- dim(use_array)
  out <- array(0, dim = c(dims[1], dims[2], n_sexes, dims[3]))
  for (s in seq_len(n_sexes)) {
    out[, , s, ] <- use_array
  }
  out
}

make_balanced_index_weights <- function(use_array) {
  # use_array dims: [region, year, fleet]
  d <- dim(use_array)
  out <- array(0, dim = d)
  if (length(d) != 3 || d[3] == 0) {
    return(out)
  }
  for (f in seq_len(d[3])) {
    used <- use_array[, , f, drop = FALSE] > 0
    n_used <- sum(used, na.rm = TRUE)
    if (n_used > 0) {
      out[, , f][used[, , 1]] <- 1 / n_used
    }
  }
  out
}

disable_length_data <- function(d) {
  d$UseFishLenComps[] <- 0
  d$UseSrvLenComps[] <- 0
  d$ObsFishLenComps[] <- 0
  d$ObsSrvLenComps[] <- 0
  d$ISS_FishLenComps[] <- 0
  d$ISS_SrvLenComps[] <- 0
  d$FishLenComps_LikeType[] <- "none"
  d$SrvLenComps_LikeType[] <- "none"
  d$FishLenComps_Type <- paste0("none_Year_1-terminal_Fleet_", seq_len(d$n_fish_fleets))
  d$SrvLenComps_Type <- paste0("none_Year_1-terminal_Fleet_", seq_len(d$n_srv_fleets))
  d
}

make_identity_movement <- function(n_regions, n_years, n_ages, n_sexes) {
  out <- array(0, dim = c(n_regions, n_regions, n_years, n_ages, n_sexes))
  for (r in seq_len(n_regions)) {
    out[r, r, , , ] <- 1
  }
  out
}

make_input_list <- function(
    d,
    fit_lengths,
    size_age_trans,
    init_age_strc = 0L,
    equil_init_age_strc = TRUE,
    est_all_regional_F = FALSE,
    balance_srv_idx_weights = TRUE,
    init_devs_spec = "est_shared_r",
    fish_sel_time_varying = FALSE,
    fish_sel_tv_type = "none",
    fish_fixed_sel_pars_spec = "auto",
    fishsel_pe_pars_spec = "auto",
    fish_sel_devs_spec = "auto") {
  n_years <- length(d$years)
  n_ages <- length(d$ages)

  fish_has_comp <- apply(d$UseFishAgeComps + d$UseFishLenComps, 3, sum) > 0
  fish_has_idx <- apply(d$UseFishIdx, 3, sum) > 0
  srv_has_comp <- if (d$n_srv_fleets > 0) apply(d$UseSrvAgeComps + d$UseSrvLenComps, 3, sum) > 0 else logical(0)
  srv_has_idx <- if (d$n_srv_fleets > 0) apply(d$UseSrvIdx, 3, sum) > 0 else logical(0)

  fish_sel_cfg <- resolve_fish_sel_settings(
    d = d,
    fish_has_comp = fish_has_comp,
    fish_has_idx = fish_has_idx,
    fish_sel_time_varying = fish_sel_time_varying,
    fish_sel_tv_type = fish_sel_tv_type,
    fish_fixed_sel_pars_spec = fish_fixed_sel_pars_spec,
    fishsel_pe_pars_spec = fishsel_pe_pars_spec,
    fish_sel_devs_spec = fish_sel_devs_spec
  )

  srv_fixed_sel_pars_spec <- if (d$n_srv_fleets > 0) ifelse(srv_has_comp, "est_all", "fix") else character(0)
  srv_q_spec <- if (d$n_srv_fleets > 0) ifelse(srv_has_idx, "est_all", "fix") else character(0)
  srvsel_pe_pars_spec <- rep("none", d$n_srv_fleets)
  srv_sel_devs_spec <- if (d$n_srv_fleets > 0) ifelse(srv_has_comp, "none", "fix") else character(0)
  srv_tv_type <- rep("none", d$n_srv_fleets)
  srv_sel_model_type <- rep("logist1", d$n_srv_fleets)

  input <- Setup_Mod_Dim(
    years = d$years,
    ages = d$ages,
    lens = d$lens,
    n_regions = d$n_regions,
    n_sexes = d$n_sexes,
    n_fish_fleets = d$n_fish_fleets,
    n_srv_fleets = d$n_srv_fleets,
    verbose = FALSE
  )

  input <- Setup_Mod_Biologicals(
    input,
    WAA = d$WAA,
    WAA_fish = d$WAA_fish,
    WAA_srv = d$WAA_srv,
    MatAA = d$MatAA,
    AgeingError = d$AgeingError,
    fit_lengths = as.integer(fit_lengths),
    SizeAgeTrans = if (fit_lengths) size_age_trans else NA,
    Selex_Type = "age"
  )

  input <- Setup_Mod_Catch_and_F(
    input,
    ObsCatch = d$ObsCatch,
    Catch_Type = d$Catch_Type,
    UseCatch = d$UseCatch,
    est_all_regional_F = as.integer(est_all_regional_F),
    ln_sigmaC = array(FIXED_LN_SIGMA_C, dim = c(d$n_regions, d$n_fish_fleets)),
    ln_sigmaC_agg = rep(FIXED_LN_SIGMA_C, d$n_fish_fleets),
    ln_sigmaF = array(FIXED_LN_SIGMA_F, dim = c(d$n_regions, d$n_fish_fleets)),
    sigmaC_spec = "fix",
    sigmaC_agg_spec = "fix",
    sigmaF_spec = "fix",
    sigmaF_agg_spec = "fix"
  )
  if (!is.null(input$par$ln_sigmaF_agg)) {
    input$par <- set_par_field(input$par, "ln_sigmaF_agg", FIXED_LN_SIGMA_F)
    input$map$ln_sigmaF_agg <- make_all_na_factor_like(input$par$ln_sigmaF_agg)
  }

  input <- Setup_Mod_FishIdx_and_Comps(
    input,
    ObsFishIdx = d$ObsFishIdx,
    ObsFishIdx_SE = d$ObsFishIdx_SE,
    fish_idx_type = d$fish_idx_type,
    UseFishIdx = d$UseFishIdx,
    ObsFishAgeComps = d$ObsFishAgeComps,
    UseFishAgeComps = d$UseFishAgeComps,
    ISS_FishAgeComps = d$ISS_FishAgeComps,
    ObsFishLenComps = d$ObsFishLenComps,
    UseFishLenComps = d$UseFishLenComps,
    ISS_FishLenComps = d$ISS_FishLenComps,
    FishAgeComps_LikeType = d$FishAgeComps_LikeType,
    FishLenComps_LikeType = d$FishLenComps_LikeType,
    FishAgeComps_Type = d$FishAgeComps_Type,
    FishLenComps_Type = d$FishLenComps_Type,
    FishAge_comp_agg_type = rep(0, d$n_fish_fleets),
    FishLen_comp_agg_type = rep(0, d$n_fish_fleets)
  )

  input <- Setup_Mod_SrvIdx_and_Comps(
    input,
    ObsSrvIdx = d$ObsSrvIdx,
    ObsSrvIdx_SE = d$ObsSrvIdx_SE,
    UseSrvIdx = d$UseSrvIdx,
    srv_idx_type = d$srv_idx_type,
    ObsSrvAgeComps = d$ObsSrvAgeComps,
    UseSrvAgeComps = d$UseSrvAgeComps,
    ObsSrvLenComps = d$ObsSrvLenComps,
    UseSrvLenComps = d$UseSrvLenComps,
    ISS_SrvAgeComps = d$ISS_SrvAgeComps,
    ISS_SrvLenComps = d$ISS_SrvLenComps,
    SrvAgeComps_LikeType = d$SrvAgeComps_LikeType,
    SrvLenComps_LikeType = d$SrvLenComps_LikeType,
    SrvAgeComps_Type = d$SrvAgeComps_Type,
    SrvLenComps_Type = d$SrvLenComps_Type,
    SrvAge_comp_agg_type = rep(0, d$n_srv_fleets),
    SrvLen_comp_agg_type = rep(0, d$n_srv_fleets)
  )

  input <- Setup_Mod_Fishsel_and_Q(
    input,
    cont_tv_fish_sel = fish_sel_cfg$cont_tv_fish_sel,
    fish_sel_blocks = fish_sel_cfg$fish_sel_blocks,
    fish_sel_model = fish_sel_cfg$fish_sel_model,
    fish_q_blocks = fish_sel_cfg$fish_q_blocks,
    fish_fixed_sel_pars_spec = fish_sel_cfg$fish_fixed_sel_pars_spec,
    fish_q_spec = fish_sel_cfg$fish_q_spec,
    fishsel_pe_pars_spec = fish_sel_cfg$fishsel_pe_pars_spec,
    fish_sel_devs_spec = fish_sel_cfg$fish_sel_devs_spec
  )

  input <- Setup_Mod_Srvsel_and_Q(
    input,
    cont_tv_srv_sel = paste0(srv_tv_type, "_Fleet_", seq_len(d$n_srv_fleets)),
    srv_sel_blocks = paste0("none_Fleet_", seq_len(d$n_srv_fleets)),
    srv_sel_model = paste0(srv_sel_model_type, "_Fleet_", seq_len(d$n_srv_fleets)),
    srv_q_blocks = paste0("none_Fleet_", seq_len(d$n_srv_fleets)),
    srv_fixed_sel_pars_spec = srv_fixed_sel_pars_spec,
    srv_q_spec = srv_q_spec,
    srvsel_pe_pars_spec = srvsel_pe_pars_spec,
    srv_sel_devs_spec = srv_sel_devs_spec
  )

  input <- Setup_Mod_Movement(
    input,
    do_recruits_move = 0,
    use_fixed_movement = 1,
    Fixed_Movement = make_identity_movement(d$n_regions, n_years, n_ages, d$n_sexes),
    cont_vary_movement = "none",
    Movement_cont_pe_pars_spec = "none"
  )

  input <- Setup_Mod_Rec(
    input,
    rec_model = "bh_rec",
    rec_dd = "global",
    rec_lag = 1,
    init_age_strc = as.integer(init_age_strc),
    equil_init_age_strc = as.integer(equil_init_age_strc),
    sigmaR_spec = "est_shared",
    InitDevs_spec = init_devs_spec,
    RecDevs_spec = "est_shared_r",
    h_spec = "fix",
    t_spawn = 0
  )

  input <- Setup_Mod_Tagging(input, UseTagging = 0)

  Wt_FishAgeComps <- expand_weights(d$UseFishAgeComps, d$n_sexes)
  Wt_SrvAgeComps <- expand_weights(d$UseSrvAgeComps, d$n_sexes)
  Wt_FishLenComps <- expand_weights(d$UseFishLenComps, d$n_sexes)
  Wt_SrvLenComps <- expand_weights(d$UseSrvLenComps, d$n_sexes)
  Wt_SrvIdx <- if (isTRUE(balance_srv_idx_weights) && d$n_srv_fleets > 0) {
    make_balanced_index_weights(d$UseSrvIdx)
  } else {
    1
  }

  input <- Setup_Mod_Weighting(
    input,
    likelihoods = 1,
    Wt_Catch = 1,
    Wt_FishIdx = 1,
    Wt_SrvIdx = Wt_SrvIdx,
    Wt_Rec = 1,
    Wt_F = 1,
    Wt_Tagging = 1,
    Wt_FishAgeComps = Wt_FishAgeComps,
    Wt_SrvAgeComps = Wt_SrvAgeComps,
    Wt_FishLenComps = Wt_FishLenComps,
    Wt_SrvLenComps = Wt_SrvLenComps
  )

  input
}

main <- function() {
  args <- parse_args(commandArgs(trailingOnly = TRUE))
  if (parse_bool(arg_get(args, "help", FALSE))) {
    usage()
    quit(status = 0)
  }
  deprecated_cpue_mirror_args <- c(
    "cpue_mirror_srv_sel",
    "cpue_mirror_map",
    "cpue_mirror_stage_max_iter",
    "cpue_mirror_stage_max_eval"
  )
  used_deprecated_cpue <- intersect(names(args), deprecated_cpue_mirror_args)
  if (length(used_deprecated_cpue) > 0) {
    stop(
      "Deprecated arguments are no longer supported: ",
      paste(paste0("--", used_deprecated_cpue), collapse = ", "),
      ". Remove these options (two-stage CPUE selectivity mirroring was removed)."
    )
  }

  cfg <- list(
    data = arg_get(args, "data", file.path("inst", "jurel.dat")),
    outdir = arg_get(args, "outdir", file.path("output", "jjm_estimation")),
    treat_fleets_as_regions = parse_bool(arg_get(args, "treat_fleets_as_regions", FALSE)),
    est_all_regional_F = parse_bool(arg_get(args, "est_all_regional_F", FALSE)),
    balance_srv_idx_weights = parse_bool(arg_get(args, "balance_srv_idx_weights", TRUE)),
    srv_to_fish_idx_map = arg_get(args, "srv_to_fish_idx_map", DEFAULT_SRV_TO_FISH_IDX_MAP),
    fish_sel_time_varying = parse_bool(arg_get(args, "fish_sel_time_varying", FALSE)),
    fish_sel_tv_type = arg_get(args, "fish_sel_tv_type", "none"),
    fish_fixed_sel_pars_spec = arg_get(args, "fish_fixed_sel_pars_spec", "auto"),
    fishsel_pe_pars_spec = arg_get(args, "fishsel_pe_pars_spec", "auto"),
    fish_sel_devs_spec = arg_get(args, "fish_sel_devs_spec", "auto"),
    drop_fish_idx_fleets = arg_get(args, "drop_fish_idx_fleets", ""),
    drop_srv_idx_fleets = arg_get(args, "drop_srv_idx_fleets", ""),
    exclude_fish_idx_before = arg_get(args, "exclude_fish_idx_before", ""),
    exclude_srv_idx_before = arg_get(args, "exclude_srv_idx_before", DEFAULT_EXCLUDE_SRV_IDX_BEFORE),
    catch_scale = as.numeric(arg_get(args, "catch_scale", 1)),
    fix_fdev_years = as.integer(arg_get(args, "fix_fdev_years", 0)),
    do_optim = parse_bool(arg_get(args, "do_optim", TRUE)),
    fit_lengths = parse_bool(arg_get(args, "fit_lengths", FALSE)),
    size_age_trans_rds = arg_get(args, "size_age_trans_rds", ""),
    init_par_list_rds = arg_get(args, "init_par_list_rds", ""),
    start_par_rds = arg_get(args, "start_par_rds", ""),
    start_par_jitter_sd = as.numeric(arg_get(args, "start_par_jitter_sd", 0)),
    init_ln_global_R0 = arg_get(args, "init_ln_global_R0", ""),
    init_ln_M = arg_get(args, "init_ln_M", ""),
    fix_ln_M = TRUE,
    fixed_M = FIXED_NATURAL_M,
    fixed_ln_M = FIXED_LN_M,
    init_steepness_h = arg_get(args, "init_steepness_h", ""),
    init_ln_sigmaR = arg_get(args, "init_ln_sigmaR", ""),
    init_ln_F_mean = arg_get(args, "init_ln_F_mean", ""),
    init_ln_InitDevs = arg_get(args, "init_ln_InitDevs", ""),
    init_ln_RecDevs = arg_get(args, "init_ln_RecDevs", ""),
    init_ln_fish_q = arg_get(args, "init_ln_fish_q", ""),
    init_ln_srv_q = arg_get(args, "init_ln_srv_q", ""),
    init_ln_srv_q_consistent = parse_bool(arg_get(args, "init_ln_srv_q_consistent", FALSE)),
    stage_devs = parse_bool(arg_get(args, "stage_devs", FALSE)),
    stage_devs_blocks = arg_get(args, "stage_devs_blocks", "ln_F_devs,ln_InitDevs,ln_RecDevs"),
    stage_max_iter = as.integer(arg_get(args, "stage_max_iter", 10000)),
    stage_max_eval = as.integer(arg_get(args, "stage_max_eval", 20000)),
    init_age_strc = as.integer(arg_get(args, "init_age_strc", 0)),
    equil_init_age_strc = parse_bool(arg_get(args, "equil_init_age_strc", TRUE)),
    init_devs_spec = arg_get(args, "init_devs_spec", "est_shared_r"),
    max_iter = as.integer(arg_get(args, "max_iter", 10000)),
    max_eval = as.integer(arg_get(args, "max_eval", 20000)),
    rel_tol = as.numeric(arg_get(args, "rel_tol", 1e-12)),
    lower_ln_global_R0 = parse_optional_num(arg_get(args, "lower_ln_global_R0", ""), default = -Inf, label = "lower_ln_global_R0"),
    upper_ln_global_R0 = parse_optional_num(arg_get(args, "upper_ln_global_R0", ""), default = Inf, label = "upper_ln_global_R0"),
    lower_ln_F_devs = parse_optional_num(arg_get(args, "lower_ln_F_devs", ""), default = -Inf, label = "lower_ln_F_devs"),
    upper_ln_F_devs = parse_optional_num(arg_get(args, "upper_ln_F_devs", ""), default = Inf, label = "upper_ln_F_devs"),
    newton_loops = as.integer(arg_get(args, "newton_loops", 0)),
    run_sdreport = parse_bool(arg_get(args, "run_sdreport", FALSE)),
    map_estimate_only_blocks = arg_get(args, "map_estimate_only_blocks", ""),
    map_fix_blocks = arg_get(args, "map_fix_blocks", ""),
    map_fix_blocks_regex = arg_get(args, "map_fix_blocks_regex", ""),
    map_report = parse_bool(arg_get(args, "map_report", TRUE))
  )

  dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)

  requested_fix_ln_M <- parse_bool(arg_get(args, "fix_ln_M", TRUE))
  requested_fixed_ln_M <- parse_optional_num(arg_get(args, "fixed_ln_M", ""), default = NA_real_, label = "fixed_ln_M")
  if (!isTRUE(requested_fix_ln_M)) {
    warning("--fix_ln_M=false ignored: natural mortality is always fixed at M=0.28.")
  }
  if (is.finite(requested_fixed_ln_M) && abs(requested_fixed_ln_M - FIXED_LN_M) > 1e-10) {
    warning(
      "--fixed_ln_M=", format(requested_fixed_ln_M, scientific = TRUE),
      " ignored: natural mortality is always fixed at ln(0.28)=",
      format(FIXED_LN_M, scientific = TRUE),
      "."
    )
  }
  requested_init_steepness_h <- trimws(as.character(arg_get(args, "init_steepness_h", "")))
  if (nzchar(requested_init_steepness_h)) {
    warning(
      "--init_steepness_h=", requested_init_steepness_h,
      " ignored: steepness is always fixed at h=",
      format(FIXED_STEEPNESS_H, scientific = FALSE),
      " (steepness_h=",
      format(FIXED_STEEPNESS_H_PAR, scientific = TRUE),
      ")."
    )
  }

  writeLines(capture.output(str(cfg)), file.path(cfg$outdir, "config.txt"))
  saveRDS(cfg, file.path(cfg$outdir, "config.rds"))

  cat("Loading and converting JJM data...\n")
  d <- convert_jjm_to_sporc(
    file_path = cfg$data,
    treat_fleets_as_regions = cfg$treat_fleets_as_regions,
    srv_to_fish_idx_map = cfg$srv_to_fish_idx_map
  )
  d <- apply_index_exclusions(d, cfg)

  if (!is.finite(cfg$catch_scale) || cfg$catch_scale <= 0) {
    stop("--catch_scale must be a positive finite number.")
  }
  if (abs(cfg$catch_scale - 1) > .Machine$double.eps^0.5) {
    stop("--catch_scale is disabled in this workflow; use --catch_scale=1.")
  }
  if (!cfg$init_age_strc %in% c(0L, 1L)) {
    stop("--init_age_strc must be 0 or 1.")
  }
  valid_initdev_specs <- c("fix", "est_shared_r")
  if (!(cfg$init_devs_spec %in% valid_initdev_specs)) {
    stop(
      "--init_devs_spec must be one of: ",
      paste(valid_initdev_specs, collapse = ", "),
      "."
    )
  }
  if (cfg$lower_ln_global_R0 > cfg$upper_ln_global_R0) {
    stop("lower_ln_global_R0 cannot exceed upper_ln_global_R0.")
  }
  if (cfg$lower_ln_F_devs > cfg$upper_ln_F_devs) {
    stop("lower_ln_F_devs cannot exceed upper_ln_F_devs.")
  }
  if (isTRUE(cfg$treat_fleets_as_regions) && isTRUE(cfg$fish_sel_time_varying)) {
    stop(
      "fish_sel_time_varying=true is currently incompatible with ",
      "treat_fleets_as_regions=true in this setup (SPoRC Get_sel_PE_loglik ",
      "subscript error). Use one region (treat_fleets_as_regions=false) or ",
      "turn off time-varying fish selectivity."
    )
  }
  if (!nzchar(trimws(cfg$init_ln_srv_q)) && d$n_srv_fleets > 0) {
    ln_q_defaults <- rep_len(log(DEFAULT_SRV_Q_START), d$n_srv_fleets)
    cfg$init_ln_srv_q <- paste(
      format(ln_q_defaults, scientific = FALSE, digits = 16, trim = TRUE),
      collapse = ","
    )
    cat(
      "Using default survey-q starts on requested scale for ",
      d$n_srv_fleets,
      " index fleet(s).\n",
      sep = ""
    )
    writeLines(capture.output(str(cfg)), file.path(cfg$outdir, "config.txt"))
    saveRDS(cfg, file.path(cfg$outdir, "config.rds"))
  }

  size_age_trans <- NA
  if (cfg$fit_lengths) {
    if (!nzchar(cfg$size_age_trans_rds)) {
      stop("fit_lengths=true requires --size_age_trans_rds=... path.")
    }
    cat("Reading SizeAgeTrans from: ", cfg$size_age_trans_rds, "\n", sep = "")
    size_age_trans <- readRDS(cfg$size_age_trans_rds)
    check_data_dimensions(
      size_age_trans,
      n_regions = d$n_regions,
      n_years = length(d$years),
      n_lens = length(d$lens),
      n_ages = length(d$ages),
      n_sexes = d$n_sexes,
      what = "SizeAgeTrans"
    )
  } else {
    d <- disable_length_data(d)
  }

  cat("Building SPoRC input list...\n")
  input <- make_input_list(
    d,
    fit_lengths = cfg$fit_lengths,
    size_age_trans = size_age_trans,
    init_age_strc = cfg$init_age_strc,
    equil_init_age_strc = cfg$equil_init_age_strc,
    est_all_regional_F = cfg$est_all_regional_F,
    balance_srv_idx_weights = cfg$balance_srv_idx_weights,
    init_devs_spec = cfg$init_devs_spec,
    fish_sel_time_varying = cfg$fish_sel_time_varying,
    fish_sel_tv_type = cfg$fish_sel_tv_type,
    fish_fixed_sel_pars_spec = cfg$fish_fixed_sel_pars_spec,
    fishsel_pe_pars_spec = cfg$fishsel_pe_pars_spec,
    fish_sel_devs_spec = cfg$fish_sel_devs_spec
  )
  input <- apply_initial_parameter_settings(input, cfg)
  input <- fix_natural_mortality(input, fixed_M = cfg$fixed_M)
  input <- fix_steepness(input, fixed_h = FIXED_STEEPNESS_H)
  input <- fix_initial_fdevs(input, n_years = cfg$fix_fdev_years)
  input <- sanitize_map_to_par(input)
  input <- apply_parameter_map_controls(
    input,
    estimate_only_blocks = parse_csv_tokens(cfg$map_estimate_only_blocks),
    fix_blocks = parse_csv_tokens(cfg$map_fix_blocks),
    fix_blocks_regex = parse_csv_tokens(cfg$map_fix_blocks_regex)
  )
  map_summary <- summarize_parameter_map(input)
  if (cfg$map_report) {
    cat("Parameter map summary (first 20 blocks):\n")
    print(utils::head(map_summary, 20))
    utils::write.csv(map_summary, file.path(cfg$outdir, "parameter_map_summary.csv"), row.names = FALSE)
    saveRDS(map_summary, file.path(cfg$outdir, "parameter_map_summary.rds"))
  }

  stage_info <- NULL
  if (cfg$stage_devs && cfg$do_optim) {
    stage_blocks <- parse_csv_tokens(cfg$stage_devs_blocks)
    if (length(stage_blocks) == 0) {
      stop("stage_devs=true requires non-empty --stage_devs_blocks.")
    }
    cat("Running stage-1 optimization with fixed blocks: ", paste(stage_blocks, collapse = ", "), "\n", sep = "")
    stage_map <- build_stage_map(input$map, input$par, stage_blocks)
    stage_obj <- fit_model(
      data = input$data,
      parameters = input$par,
      mapping = stage_map,
      do_optim = FALSE,
      silent = FALSE
    )
    stage_start_par <- stage_obj$par
    stage_start_obj <- as.numeric(stage_obj$fn(stage_start_par))
    stage_bounds <- build_optim_bounds(names(stage_start_par), cfg)
    if (stage_bounds$n_bounded > 0) {
      cat(
        "Applying bounds in stage-1: ",
        "n_bounded=", stage_bounds$n_bounded,
        " (ln_global_R0=", stage_bounds$n_r0,
        ", ln_F_devs=", stage_bounds$n_fdev, ")\n",
        sep = ""
      )
    }
    stage_opt <- nlminb(
      start = stage_start_par,
      objective = stage_obj$fn,
      gradient = stage_obj$gr,
      lower = stage_bounds$lower,
      upper = stage_bounds$upper,
      control = list(
        iter.max = cfg$stage_max_iter,
        eval.max = cfg$stage_max_eval,
        rel.tol = cfg$rel_tol
      )
    )
    stage_best_par <- stage_opt$par
    stage_final_obj <- as.numeric(stage_obj$fn(stage_best_par))
    stage_grad_vec <- as.numeric(stage_obj$gr(stage_best_par))
    stage_grad_diag <- gradient_diagnostics(stage_grad_vec, names(stage_best_par), top_n = 20)
    stage_par_list <- stage_obj$env$parList(stage_best_par)
    input$par <- stage_par_list
    stage_info <- list(
      blocks_fixed = stage_blocks,
      start_objective = stage_start_obj,
      final_objective = stage_final_obj,
      max_abs_gradient = stage_grad_diag$max_abs_gradient,
      optim = stage_opt
    )
    saveRDS(stage_info, file.path(cfg$outdir, "stage1_summary.rds"))
    saveRDS(stage_par_list, file.path(cfg$outdir, "stage1_par_list.rds"))
    cat("Stage-1 complete. Objective: ", format(stage_start_obj, scientific = TRUE), " -> ",
        format(stage_final_obj, scientific = TRUE), "; max |grad|: ",
        format(stage_grad_diag$max_abs_gradient, scientific = TRUE), "\n", sep = "")
  } else if (cfg$stage_devs && !cfg$do_optim) {
    warning("stage_devs=true ignored because do_optim=false.")
  }

  saveRDS(input, file.path(cfg$outdir, "model_input.rds"))

  cat("Creating RTMB objective...\n")
  obj <- fit_model(
    data = input$data,
    parameters = input$par,
    mapping = input$map,
    do_optim = FALSE,
    silent = FALSE
  )

  start_par <- obj$par
  if (nzchar(cfg$start_par_rds)) {
    if (!is.null(stage_info)) {
      cat("Note: --start_par_rds overrides the stage-1 derived start vector.\n")
    }
    cat("Loading optimizer start vector from: ", cfg$start_par_rds, "\n", sep = "")
    loaded_start <- as.numeric(unlist(readRDS(cfg$start_par_rds), use.names = FALSE))
    if (length(loaded_start) != length(start_par)) {
      stop(
        "start_par_rds length mismatch: got ", length(loaded_start),
        ", expected ", length(start_par), "."
      )
    }
    names(loaded_start) <- names(start_par)
    start_par <- loaded_start
  }
  if (is.finite(cfg$start_par_jitter_sd) && cfg$start_par_jitter_sd > 0) {
    cat("Applying Gaussian jitter to optimizer start: sd=", cfg$start_par_jitter_sd, "\n", sep = "")
    start_par <- start_par + rnorm(length(start_par), mean = 0, sd = cfg$start_par_jitter_sd)
  }

  start_obj <- as.numeric(obj$fn(start_par))
  best_par <- start_par
  opt <- NULL

  if (cfg$do_optim) {
    main_bounds <- build_optim_bounds(names(start_par), cfg)
    if (main_bounds$n_bounded > 0) {
      cat(
        "Applying bounds in full optimization: ",
        "n_bounded=", main_bounds$n_bounded,
        " (ln_global_R0=", main_bounds$n_r0,
        ", ln_F_devs=", main_bounds$n_fdev, ")\n",
        sep = ""
      )
    }
    cat("Running nlminb optimization...\n")
    opt <- nlminb(
      start = start_par,
      objective = obj$fn,
      gradient = obj$gr,
      lower = main_bounds$lower,
      upper = main_bounds$upper,
      control = list(
        iter.max = cfg$max_iter,
        eval.max = cfg$max_eval,
        rel.tol = cfg$rel_tol
      )
    )
    best_par <- opt$par

    if (cfg$newton_loops > 0) {
      cat("Applying Newton refinement loops: ", cfg$newton_loops, "\n", sep = "")
      for (i in seq_len(cfg$newton_loops)) {
        g <- as.numeric(obj$gr(best_par))
        h <- optimHess(best_par, fn = obj$fn, gr = obj$gr)
        step <- tryCatch(solve(h, g), error = function(e) NULL)
        if (is.null(step)) {
          warning("Newton loop ", i, " failed: Hessian solve error.")
          break
        }
        best_par <- best_par - step
      }
    }
  }

  obj$env$last.par.best <- best_par
  obj$rep <- obj$report(best_par)
  final_obj <- as.numeric(obj$fn(best_par))
  final_grad_vec <- as.numeric(obj$gr(best_par))
  grad_diag <- gradient_diagnostics(final_grad_vec, names(best_par), top_n = 25)
  max_abs_grad <- grad_diag$max_abs_gradient

  fit_summary <- list(
    start_objective = start_obj,
    final_objective = final_obj,
    max_abs_gradient = max_abs_grad,
    do_optim = cfg$do_optim,
    optim = opt,
    stage1 = stage_info
  )

  saveRDS(fit_summary, file.path(cfg$outdir, "fit_summary.rds"))
  saveRDS(grad_diag, file.path(cfg$outdir, "gradient_diagnostics.rds"))
  saveRDS(obj$rep, file.path(cfg$outdir, "report.rds"))
  saveRDS(as.list(best_par), file.path(cfg$outdir, "best_par.rds"))

  if (cfg$run_sdreport) {
    cat("Running sdreport diagnostics...\n")
    sd_out <- tryCatch(
      TMB::sdreport(obj, getJointPrecision = FALSE),
      error = function(e) e
    )
    saveRDS(sd_out, file.path(cfg$outdir, "sdreport.rds"))
    if (!inherits(sd_out, "error")) {
      sanity <- tryCatch(
        post_optim_sanity_checks(sd_out, obj$rep),
        error = function(e) e
      )
      saveRDS(sanity, file.path(cfg$outdir, "sanity_checks.rds"))
    }
  }

  cat("Run complete.\n")
  cat("Start objective: ", format(start_obj, scientific = TRUE), "\n", sep = "")
  cat("Final objective: ", format(final_obj, scientific = TRUE), "\n", sep = "")
  cat("Max |gradient|: ", format(max_abs_grad, scientific = TRUE), "\n", sep = "")
  cat("Outputs saved in: ", cfg$outdir, "\n", sep = "")
}

main()
