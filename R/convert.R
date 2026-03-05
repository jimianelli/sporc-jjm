library(SPoRC)

.tokenize_numeric <- function(x) {
  x <- trimws(x)
  if (length(x) == 0 || all(x == "")) {
    return(numeric(0))
  }
  tokens <- unlist(strsplit(paste(x, collapse = " "), "[[:space:]]+"))
  tokens <- tokens[nzchar(tokens)]
  vals <- suppressWarnings(as.numeric(tokens))
  if (any(is.na(vals))) {
    stop("Encountered non-numeric value while parsing numeric block.")
  }
  vals
}

.tokenize_chr <- function(x) {
  x <- trimws(x)
  if (length(x) == 0 || all(x == "")) {
    return(character(0))
  }
  tokens <- unlist(strsplit(paste(x, collapse = " "), "[[:space:]]+"))
  tokens[nzchar(tokens)]
}

.split_tagged_blocks <- function(lines) {
  lines <- gsub("\r", "", lines)
  tags <- grep("^\\s*#", lines)
  if (length(tags) == 0) {
    stop("No tagged sections found in JJM file.")
  }

  blocks <- list()
  for (i in seq_along(tags)) {
    tag <- trimws(lines[tags[i]])
    start <- tags[i] + 1
    end <- if (i < length(tags)) tags[i + 1] - 1 else length(lines)
    content <- if (start <= end) trimws(lines[start:end]) else character(0)
    content <- content[nzchar(content)]
    blocks[[tag]] <- content
  }
  blocks
}

.get_block <- function(blocks, tag, required = TRUE) {
  if (!is.null(blocks[[tag]])) {
    return(blocks[[tag]])
  }
  if (required) {
    stop("Required section not found: ", tag)
  }
  character(0)
}

.expect_length <- function(x, n, label) {
  if (length(x) < n) {
    stop(label, " expected at least ", n, " values, found ", length(x), ".")
  }
  x[seq_len(n)]
}

.parse_dense_lines <- function(lines, n_rows, n_cols, tag) {
  if (n_rows == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = n_cols))
  }
  if (length(lines) != n_rows) {
    stop(tag, " expected ", n_rows, " rows, found ", length(lines), ".")
  }
  out <- matrix(0, nrow = n_rows, ncol = n_cols)
  for (i in seq_len(n_rows)) {
    vals <- .tokenize_numeric(lines[i])
    out[i, ] <- .expect_length(vals, n_cols, paste0(tag, " row ", i))
  }
  out
}

.parse_sparse_vectors <- function(lines, counts, tag) {
  n_entities <- length(counts)
  expected <- sum(counts > 0)
  if (length(lines) != expected) {
    stop(tag, " expected ", expected, " rows, found ", length(lines), ".")
  }

  out <- vector("list", n_entities)
  cursor <- 1
  for (i in seq_len(n_entities)) {
    n_i <- counts[i]
    if (n_i > 0) {
      vals <- .tokenize_numeric(lines[cursor])
      out[[i]] <- .expect_length(vals, n_i, paste0(tag, " entity ", i))
      cursor <- cursor + 1
    } else {
      out[[i]] <- numeric(0)
    }
  }
  out
}

.parse_sparse_matrices <- function(lines, counts, n_cols, tag) {
  n_entities <- length(counts)
  expected_rows <- sum(counts)
  if (length(lines) != expected_rows) {
    stop(tag, " expected ", expected_rows, " rows, found ", length(lines), ".")
  }

  out <- vector("list", n_entities)
  cursor <- 1
  for (i in seq_len(n_entities)) {
    n_i <- counts[i]
    if (n_i == 0) {
      out[[i]] <- matrix(numeric(0), nrow = 0, ncol = n_cols)
    } else {
      mat <- matrix(0, nrow = n_i, ncol = n_cols)
      for (r in seq_len(n_i)) {
        vals <- .tokenize_numeric(lines[cursor])
        mat[r, ] <- .expect_length(vals, n_cols, paste0(tag, " entity ", i, " row ", r))
        cursor <- cursor + 1
      }
      out[[i]] <- mat
    }
  }
  out
}

.parse_weight_block <- function(lines, n_entities, n_years, n_ages, tag) {
  n_expected <- n_entities * n_years

  if (length(lines) == n_years) {
    base <- .parse_dense_lines(lines, n_years, n_ages, tag)
    arr <- array(0, dim = c(n_entities, n_years, n_ages))
    for (i in seq_len(n_entities)) {
      arr[i, , ] <- base
    }
    return(arr)
  }

  if (length(lines) != n_expected) {
    stop(
      tag, " expected either ", n_expected, " rows (entity-year) or ",
      n_years, " rows (shared by entity), found ", length(lines), "."
    )
  }

  raw_mat <- .parse_dense_lines(lines, n_expected, n_ages, tag)
  arr <- array(0, dim = c(n_entities, n_years, n_ages))
  cursor <- 1
  for (i in seq_len(n_entities)) {
    for (y in seq_len(n_years)) {
      arr[i, y, ] <- raw_mat[cursor, ]
      cursor <- cursor + 1
    }
  }
  arr
}

#' Parse a JJM data file into a structured list
#' @param file_path Path to JJM data file
#' @return Parsed JJM data list with fishery and index components
parse_jjm_data <- function(file_path) {
  blocks <- .split_tagged_blocks(readLines(file_path, warn = FALSE))

  years_range <- .tokenize_numeric(.get_block(blocks, "#years"))
  years_range <- .expect_length(years_range, 2, "#years")
  years <- seq.int(as.integer(years_range[1]), as.integer(years_range[2]))
  n_years <- length(years)

  ages_range <- .tokenize_numeric(.get_block(blocks, "#ages"))
  ages_range <- .expect_length(ages_range, 2, "#ages")
  ages <- seq.int(as.integer(ages_range[1]), as.integer(ages_range[2]))
  n_ages <- length(ages)

  n_length_bins <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#nbins")), 1, "#nbins")[1])
  length_bins <- .tokenize_numeric(.get_block(blocks, "#lengthbin"))
  length_bins <- .expect_length(length_bins, n_length_bins, "#lengthbin")

  n_fleets <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#Fnum")), 1, "#Fnum")[1])
  fleet_names <- unlist(strsplit(trimws(.get_block(blocks, "#Fnames")[1]), "%", fixed = TRUE))
  fleet_names <- trimws(fleet_names)
  if (length(fleet_names) != n_fleets) {
    stop("#Fnames expected ", n_fleets, " names, found ", length(fleet_names), ".")
  }

  fish_catch <- t(.parse_dense_lines(.get_block(blocks, "#Fcaton"), n_fleets, n_years, "#Fcaton"))
  fish_catch_cv <- t(.parse_dense_lines(.get_block(blocks, "#Fcatonerr"), n_fleets, n_years, "#Fcatonerr"))

  n_fish_age_years <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#FnumyearsA")), n_fleets, "#FnumyearsA"))
  n_fish_length_years <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#FnumyearsL")), n_fleets, "#FnumyearsL"))

  fish_age_years <- .parse_sparse_vectors(.get_block(blocks, "#Fageyears", required = FALSE), n_fish_age_years, "#Fageyears")
  fish_length_years <- .parse_sparse_vectors(.get_block(blocks, "#Flengthyears", required = FALSE), n_fish_length_years, "#Flengthyears")

  fish_age_sample <- .parse_sparse_vectors(.get_block(blocks, "#Fagesample", required = FALSE), n_fish_age_years, "#Fagesample")
  fish_length_sample <- .parse_sparse_vectors(.get_block(blocks, "#Flengthsample", required = FALSE), n_fish_length_years, "#Flengthsample")

  fish_age_comp <- .parse_sparse_matrices(.get_block(blocks, "#Fagecomp", required = FALSE), n_fish_age_years, n_ages, "#Fagecomp")
  fish_length_comp <- .parse_sparse_matrices(.get_block(blocks, "#Flengthcomp", required = FALSE), n_fish_length_years, n_length_bins, "#Flengthcomp")

  fish_weight_at_age <- .parse_weight_block(.get_block(blocks, "#Fwtatage"), n_fleets, n_years, n_ages, "#Fwtatage")

  n_indices <- 0L
  index_names <- character(0)
  n_index_years <- integer(0)
  index_years <- list()
  index_months <- numeric(0)
  index_values <- list()
  index_se <- list()
  n_index_age_years <- integer(0)
  n_index_length_years <- integer(0)
  index_age_years <- list()
  index_length_years <- list()
  index_age_sample <- list()
  index_length_sample <- list()
  index_age_comp <- list()
  index_length_comp <- list()
  index_weight_at_age <- array(numeric(0), dim = c(0, n_years, n_ages))

  if (!is.null(blocks[["#Inum"]])) {
    n_indices <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#Inum")), 1, "#Inum")[1])
    index_names <- unlist(strsplit(trimws(.get_block(blocks, "#Inames")[1]), "%", fixed = TRUE))
    index_names <- trimws(index_names)
    if (length(index_names) != n_indices) {
      stop("#Inames expected ", n_indices, " names, found ", length(index_names), ".")
    }

    n_index_years <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#Inumyears")), n_indices, "#Inumyears"))
    iyear_lines <- .get_block(blocks, "#Iyears")
    if (length(iyear_lines) != n_indices) {
      stop("#Iyears expected ", n_indices, " rows, found ", length(iyear_lines), ".")
    }
    index_years <- vector("list", n_indices)
    for (i in seq_len(n_indices)) {
      vals <- .tokenize_numeric(iyear_lines[i])
      index_years[[i]] <- as.integer(.expect_length(vals, n_index_years[i], paste0("#Iyears index ", i)))
    }

    index_months <- .expect_length(.tokenize_numeric(.get_block(blocks, "#Imonths")), n_indices, "#Imonths")

    index_lines <- .get_block(blocks, "#Index")
    index_se_lines <- .get_block(blocks, "#Indexerr")
    if (length(index_lines) != n_indices) {
      stop("#Index expected ", n_indices, " rows, found ", length(index_lines), ".")
    }
    if (length(index_se_lines) != n_indices) {
      stop("#Indexerr expected ", n_indices, " rows, found ", length(index_se_lines), ".")
    }
    index_values <- vector("list", n_indices)
    index_se <- vector("list", n_indices)
    for (i in seq_len(n_indices)) {
      index_values[[i]] <- .expect_length(.tokenize_numeric(index_lines[i]), n_index_years[i], paste0("#Index index ", i))
      index_se[[i]] <- .expect_length(.tokenize_numeric(index_se_lines[i]), n_index_years[i], paste0("#Indexerr index ", i))
    }

    n_index_age_years <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#Inumageyears")), n_indices, "#Inumageyears"))
    n_index_length_years <- as.integer(.expect_length(.tokenize_numeric(.get_block(blocks, "#Inumlengthyears")), n_indices, "#Inumlengthyears"))

    index_age_years <- .parse_sparse_vectors(.get_block(blocks, "#Iyearsage", required = FALSE), n_index_age_years, "#Iyearsage")
    index_length_years <- .parse_sparse_vectors(.get_block(blocks, "#Iyearslength", required = FALSE), n_index_length_years, "#Iyearslength")

    index_age_sample <- .parse_sparse_vectors(.get_block(blocks, "#Iagesample", required = FALSE), n_index_age_years, "#Iagesample")
    index_length_sample <- .parse_sparse_vectors(.get_block(blocks, "#Ilengthsample", required = FALSE), n_index_length_years, "#Ilengthsample")

    index_age_comp <- .parse_sparse_matrices(.get_block(blocks, "#Ipropage", required = FALSE), n_index_age_years, n_ages, "#Ipropage")
    index_length_comp <- .parse_sparse_matrices(.get_block(blocks, "#Iproplength", required = FALSE), n_index_length_years, n_length_bins, "#Iproplength")

    index_weight_at_age <- .parse_weight_block(.get_block(blocks, "#Iwtatage"), n_indices, n_years, n_ages, "#Iwtatage")
  }

  spawn_month <- NA_real_
  if (!is.null(blocks[["#Pspwn"]])) {
    spawn_month <- suppressWarnings(
      as.numeric(.expect_length(.tokenize_numeric(.get_block(blocks, "#Pspwn")), 1, "#Pspwn")[1])
    )
    if (is.na(spawn_month)) {
      spawn_month <- NA_real_
    }
  }

  ageing_error <- NULL
  if (!is.null(blocks[["#Pageerr"]])) {
    age_err_lines <- .get_block(blocks, "#Pageerr")
    ageing_error <- .parse_dense_lines(age_err_lines, length(age_err_lines), n_ages, "#Pageerr")
  }

  fleet_meta <- NULL
  if (!is.null(blocks[["#fleet_names"]])) {
    raw_fleet_meta <- .get_block(blocks, "#fleet_names")
    if (length(raw_fleet_meta) >= 3) {
      fleet_meta <- list(
        types = .tokenize_chr(raw_fleet_meta[1]),
        names = .tokenize_chr(raw_fleet_meta[2]),
        ids = .tokenize_numeric(raw_fleet_meta[3])
      )
    }
  }

  list(
    years = years,
    ages = ages,
    length_bins = length_bins,
    n_years = n_years,
    n_ages = n_ages,
    n_length_bins = n_length_bins,
    fish = list(
      n_fleets = n_fleets,
      fleet_names = fleet_names,
      catch = fish_catch,
      catch_cv = fish_catch_cv,
      n_age_years = n_fish_age_years,
      n_length_years = n_fish_length_years,
      age_years = fish_age_years,
      length_years = fish_length_years,
      age_sample_sizes = fish_age_sample,
      length_sample_sizes = fish_length_sample,
      age_comps = fish_age_comp,
      length_comps = fish_length_comp,
      weight_at_age = fish_weight_at_age
    ),
    indices = list(
      n_indices = n_indices,
      index_names = index_names,
      n_years = n_index_years,
      years = index_years,
      months = index_months,
      values = index_values,
      se = index_se,
      n_age_years = n_index_age_years,
      n_length_years = n_index_length_years,
      age_years = index_age_years,
      length_years = index_length_years,
      age_sample_sizes = index_age_sample,
      length_sample_sizes = index_length_sample,
      age_comps = index_age_comp,
      length_comps = index_length_comp,
      weight_at_age = index_weight_at_age
    ),
    spawning = list(
      month = spawn_month,
      ageing_error = ageing_error
    ),
    metadata = list(
      fleet_meta = fleet_meta
    )
  )
}

.resolve_year_idx <- function(obs_years, model_years, context) {
  idx <- match(obs_years, model_years)
  if (anyNA(idx)) {
    bad <- obs_years[is.na(idx)]
    stop(context, " includes years not in model year range: ", paste(bad, collapse = ", "))
  }
  idx
}

.infer_index_type <- function(index_names) {
  if (length(index_names) == 0) {
    return(character(0))
  }
  out <- rep("biom", length(index_names))
  out[grepl("cpue", tolower(index_names), fixed = TRUE)] <- "abd"
  out
}

.parse_srv_to_fish_idx_map <- function(spec, n_srv, n_fish) {
  out <- rep(0L, n_srv)
  txt <- if (is.null(spec) || length(spec) == 0) "" else trimws(as.character(spec))
  if (!nzchar(txt) || tolower(txt) %in% c("off", "none", "false", "0")) {
    return(out)
  }
  toks <- unlist(strsplit(txt, ",", fixed = TRUE))
  toks <- trimws(toks[nzchar(trimws(toks))])
  if (length(toks) == 0) {
    return(out)
  }
  for (tk in toks) {
    bits <- strsplit(tk, ":", fixed = TRUE)[[1]]
    if (length(bits) != 2) {
      stop("srv_to_fish_idx_map token '", tk, "' is invalid. Use survey_index:fish_fleet.")
    }
    i <- suppressWarnings(as.integer(trimws(bits[1])))
    f <- suppressWarnings(as.integer(trimws(bits[2])))
    if (!is.finite(i) || !is.finite(f) || i < 1 || i > n_srv || f < 1 || f > n_fish) {
      stop(
        "srv_to_fish_idx_map token '", tk, "' is out of bounds. ",
        "survey_index must be 1:", n_srv, ", fish_fleet must be 1:", n_fish, "."
      )
    }
    out[i] <- f
  }
  out
}

#' Map parsed JJM data into SPoRC-style arrays and dimensions
#' @param parsed Parsed object from parse_jjm_data()
#' @param treat_fleets_as_regions Logical; if TRUE each fish fleet is mapped to a unique region
#' @param fleet_region_map Optional integer vector of length n_fleets for fleet-to-region mapping
#' @param index_region_map Optional integer vector of length n_indices for index-to-region mapping
#' @param n_sexes Number of sexes for SPoRC arrays (currently supports 1)
#' @return SPoRC-style data list with dimensions and observation arrays
map_jjm_to_sporc <- function(
  parsed,
  treat_fleets_as_regions = FALSE,
  fleet_region_map = NULL,
  index_region_map = NULL,
  srv_to_fish_idx_map = "",
  n_sexes = 1
) {
  if (n_sexes != 1) {
    stop("Current mapper supports n_sexes = 1 only.")
  }

  n_fish_fleets <- parsed$fish$n_fleets
  n_srv_fleets <- parsed$indices$n_indices
  years <- parsed$years
  ages <- parsed$ages
  lens <- parsed$length_bins
  n_years <- length(years)
  n_ages <- length(ages)
  n_lens <- length(lens)

  if (is.null(fleet_region_map)) {
    if (treat_fleets_as_regions) {
      fleet_region_map <- seq_len(n_fish_fleets)
    } else {
      fleet_region_map <- rep(1L, n_fish_fleets)
    }
  }
  if (length(fleet_region_map) != n_fish_fleets) {
    stop("fleet_region_map must have length n_fish_fleets (", n_fish_fleets, ").")
  }
  fleet_region_map <- as.integer(fleet_region_map)

  n_regions <- if (treat_fleets_as_regions) {
    n_fish_fleets
  } else {
    max(fleet_region_map)
  }
  if (any(fleet_region_map < 1 | fleet_region_map > n_regions)) {
    stop("fleet_region_map contains invalid region indices.")
  }

  if (is.null(index_region_map)) {
    index_region_map <- if (n_srv_fleets > 0) rep(1L, n_srv_fleets) else integer(0)
  }
  if (length(index_region_map) != n_srv_fleets) {
    stop("index_region_map must have length n_srv_fleets (", n_srv_fleets, ").")
  }
  index_region_map <- as.integer(index_region_map)
  if (any(index_region_map < 1 | index_region_map > n_regions)) {
    stop("index_region_map contains invalid region indices.")
  }
  srv_to_fish_map <- .parse_srv_to_fish_idx_map(
    srv_to_fish_idx_map,
    n_srv = n_srv_fleets,
    n_fish = n_fish_fleets
  )

  ObsCatch <- array(0, dim = c(n_regions, n_years, n_fish_fleets))
  UseCatch <- array(0, dim = c(n_regions, n_years, n_fish_fleets))
  Catch_CV <- array(0, dim = c(n_regions, n_years, n_fish_fleets))
  Catch_Type <- array(1, dim = c(n_years, n_fish_fleets))

  ObsFishIdx <- array(0, dim = c(n_regions, n_years, n_fish_fleets))
  ObsFishIdx_SE <- array(0, dim = c(n_regions, n_years, n_fish_fleets))
  UseFishIdx <- array(0, dim = c(n_regions, n_years, n_fish_fleets))

  ObsFishAgeComps <- array(0, dim = c(n_regions, n_years, n_ages, n_sexes, n_fish_fleets))
  UseFishAgeComps <- array(0, dim = c(n_regions, n_years, n_fish_fleets))
  ISS_FishAgeComps <- array(0, dim = c(n_regions, n_years, n_sexes, n_fish_fleets))

  ObsFishLenComps <- array(0, dim = c(n_regions, n_years, n_lens, n_sexes, n_fish_fleets))
  UseFishLenComps <- array(0, dim = c(n_regions, n_years, n_fish_fleets))
  ISS_FishLenComps <- array(0, dim = c(n_regions, n_years, n_sexes, n_fish_fleets))

  for (f in seq_len(n_fish_fleets)) {
    region <- fleet_region_map[f]

    ObsCatch[region, , f] <- parsed$fish$catch[, f]
    Catch_CV[region, , f] <- parsed$fish$catch_cv[, f]
    UseCatch[region, is.finite(parsed$fish$catch[, f]), f] <- 1

    if (parsed$fish$n_age_years[f] > 0) {
      y_idx <- .resolve_year_idx(parsed$fish$age_years[[f]], years, paste0("Fish age comp fleet ", f))
      ObsFishAgeComps[region, y_idx, , 1, f] <- parsed$fish$age_comps[[f]]
      UseFishAgeComps[region, y_idx, f] <- 1
      ISS_FishAgeComps[region, y_idx, 1, f] <- parsed$fish$age_sample_sizes[[f]]
    }

    if (parsed$fish$n_length_years[f] > 0) {
      y_idx <- .resolve_year_idx(parsed$fish$length_years[[f]], years, paste0("Fish length comp fleet ", f))
      ObsFishLenComps[region, y_idx, , 1, f] <- parsed$fish$length_comps[[f]]
      UseFishLenComps[region, y_idx, f] <- 1
      ISS_FishLenComps[region, y_idx, 1, f] <- parsed$fish$length_sample_sizes[[f]]
    }
  }

  ObsSrvIdx <- array(0, dim = c(n_regions, n_years, n_srv_fleets))
  ObsSrvIdx_SE <- array(0, dim = c(n_regions, n_years, n_srv_fleets))
  UseSrvIdx <- array(0, dim = c(n_regions, n_years, n_srv_fleets))

  ObsSrvAgeComps <- array(0, dim = c(n_regions, n_years, n_ages, n_sexes, n_srv_fleets))
  UseSrvAgeComps <- array(0, dim = c(n_regions, n_years, n_srv_fleets))
  ISS_SrvAgeComps <- array(0, dim = c(n_regions, n_years, n_sexes, n_srv_fleets))

  ObsSrvLenComps <- array(0, dim = c(n_regions, n_years, n_lens, n_sexes, n_srv_fleets))
  UseSrvLenComps <- array(0, dim = c(n_regions, n_years, n_srv_fleets))
  ISS_SrvLenComps <- array(0, dim = c(n_regions, n_years, n_sexes, n_srv_fleets))

  if (n_srv_fleets > 0) {
    for (i in seq_len(n_srv_fleets)) {
      mapped_fish <- srv_to_fish_map[i]
      is_moved <- mapped_fish > 0L
      region <- if (is_moved) fleet_region_map[mapped_fish] else index_region_map[i]
      y_idx <- .resolve_year_idx(parsed$indices$years[[i]], years, paste0("Index series ", i))
      if (is_moved) {
        ObsFishIdx[region, y_idx, mapped_fish] <- parsed$indices$values[[i]]
        ObsFishIdx_SE[region, y_idx, mapped_fish] <- parsed$indices$se[[i]]
        UseFishIdx[region, y_idx, mapped_fish] <- 1
      } else {
        ObsSrvIdx[region, y_idx, i] <- parsed$indices$values[[i]]
        ObsSrvIdx_SE[region, y_idx, i] <- parsed$indices$se[[i]]
        UseSrvIdx[region, y_idx, i] <- 1
      }

      if (!is_moved && parsed$indices$n_age_years[i] > 0) {
        y_age_idx <- .resolve_year_idx(parsed$indices$age_years[[i]], years, paste0("Index age comp ", i))
        ObsSrvAgeComps[region, y_age_idx, , 1, i] <- parsed$indices$age_comps[[i]]
        UseSrvAgeComps[region, y_age_idx, i] <- 1
        ISS_SrvAgeComps[region, y_age_idx, 1, i] <- parsed$indices$age_sample_sizes[[i]]
      }

      if (!is_moved && parsed$indices$n_length_years[i] > 0) {
        y_len_idx <- .resolve_year_idx(parsed$indices$length_years[[i]], years, paste0("Index length comp ", i))
        ObsSrvLenComps[region, y_len_idx, , 1, i] <- parsed$indices$length_comps[[i]]
        UseSrvLenComps[region, y_len_idx, i] <- 1
        ISS_SrvLenComps[region, y_len_idx, 1, i] <- parsed$indices$length_sample_sizes[[i]]
      }
    }
  }

  WAA_fish <- array(0, dim = c(n_regions, n_years, n_ages, n_sexes, n_fish_fleets))
  for (f in seq_len(n_fish_fleets)) {
    region <- fleet_region_map[f]
    WAA_fish[region, , , 1, f] <- parsed$fish$weight_at_age[f, , ]
  }

  WAA_srv <- array(0, dim = c(n_regions, n_years, n_ages, n_sexes, n_srv_fleets))
  if (n_srv_fleets > 0) {
    for (i in seq_len(n_srv_fleets)) {
      if (srv_to_fish_map[i] > 0L) {
        next
      }
      region <- index_region_map[i]
      WAA_srv[region, , , 1, i] <- parsed$indices$weight_at_age[i, , ]
    }
  }

  WAA <- array(0, dim = c(n_regions, n_years, n_ages, n_sexes))
  for (r in seq_len(n_regions)) {
    f_idx <- which(fleet_region_map == r)
    if (length(f_idx) > 0) {
      WAA[r, , , 1] <- apply(parsed$fish$weight_at_age[f_idx, , , drop = FALSE], c(2, 3), mean)
    } else {
      WAA[r, , , 1] <- apply(parsed$fish$weight_at_age, c(2, 3), mean)
    }
  }

  MatAA <- array(1, dim = dim(WAA))
  AgeingError <- if (is.null(parsed$spawning$ageing_error)) diag(1, n_ages) else parsed$spawning$ageing_error

  fish_idx_type <- rep("none", n_fish_fleets)
  if (n_srv_fleets > 0 && any(srv_to_fish_map > 0L)) {
    idx_type_all <- .infer_index_type(parsed$indices$index_names)
    for (i in which(srv_to_fish_map > 0L)) {
      f <- srv_to_fish_map[i]
      fish_idx_type[f] <- idx_type_all[i]
    }
  }
  srv_idx_type <- .infer_index_type(parsed$indices$index_names)
  if (n_srv_fleets > 0 && any(srv_to_fish_map > 0L)) {
    srv_idx_type[srv_to_fish_map > 0L] <- "none"
  }

  FishAgeComps_LikeType <- ifelse(apply(UseFishAgeComps, 3, sum) > 0, "Multinomial", "none")
  FishLenComps_LikeType <- ifelse(apply(UseFishLenComps, 3, sum) > 0, "Multinomial", "none")
  SrvAgeComps_LikeType <- if (n_srv_fleets > 0) ifelse(apply(UseSrvAgeComps, 3, sum) > 0, "Multinomial", "none") else character(0)
  SrvLenComps_LikeType <- if (n_srv_fleets > 0) ifelse(apply(UseSrvLenComps, 3, sum) > 0, "Multinomial", "none") else character(0)

  make_comp_type <- function(use_array, n_fleets) {
    out <- character(n_fleets)
    for (f in seq_len(n_fleets)) {
      if (sum(use_array[, , f]) > 0) {
        out[f] <- paste0("agg_Year_1-terminal_Fleet_", f)
      } else {
        out[f] <- paste0("none_Year_1-terminal_Fleet_", f)
      }
    }
    out
  }

  list(
    years = years,
    ages = ages,
    lens = lens,
    n_regions = n_regions,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    n_srv_fleets = n_srv_fleets,
    WAA = WAA,
    WAA_fish = WAA_fish,
    WAA_srv = WAA_srv,
    MatAA = MatAA,
    AgeingError = AgeingError,
    SizeAgeTrans = NA,
    ObsCatch = ObsCatch,
    Catch_CV = Catch_CV,
    UseCatch = UseCatch,
    Catch_Type = Catch_Type,
    ObsFishIdx = ObsFishIdx,
    ObsFishIdx_SE = ObsFishIdx_SE,
    UseFishIdx = UseFishIdx,
    fish_idx_type = fish_idx_type,
    ObsFishAgeComps = ObsFishAgeComps,
    UseFishAgeComps = UseFishAgeComps,
    ISS_FishAgeComps = ISS_FishAgeComps,
    ObsFishLenComps = ObsFishLenComps,
    UseFishLenComps = UseFishLenComps,
    ISS_FishLenComps = ISS_FishLenComps,
    FishAgeComps_LikeType = FishAgeComps_LikeType,
    FishLenComps_LikeType = FishLenComps_LikeType,
    FishAgeComps_Type = make_comp_type(UseFishAgeComps, n_fish_fleets),
    FishLenComps_Type = make_comp_type(UseFishLenComps, n_fish_fleets),
    ObsSrvIdx = ObsSrvIdx,
    ObsSrvIdx_SE = ObsSrvIdx_SE,
    UseSrvIdx = UseSrvIdx,
    srv_idx_type = srv_idx_type,
    ObsSrvAgeComps = ObsSrvAgeComps,
    UseSrvAgeComps = UseSrvAgeComps,
    ISS_SrvAgeComps = ISS_SrvAgeComps,
    ObsSrvLenComps = ObsSrvLenComps,
    UseSrvLenComps = UseSrvLenComps,
    ISS_SrvLenComps = ISS_SrvLenComps,
    SrvAgeComps_LikeType = SrvAgeComps_LikeType,
    SrvLenComps_LikeType = SrvLenComps_LikeType,
    SrvAgeComps_Type = make_comp_type(UseSrvAgeComps, n_srv_fleets),
    SrvLenComps_Type = make_comp_type(UseSrvLenComps, n_srv_fleets),
    do_recruits_move = FALSE,
    fleet_region_map = fleet_region_map,
    index_region_map = index_region_map,
    srv_to_fish_idx_map = srv_to_fish_map,
    fleet_names = parsed$fish$fleet_names,
    index_names = parsed$indices$index_names
  )
}

#' Convert JJM format data to SPoRC-style data list
#' @param file_path Path to JJM data file
#' @param treat_fleets_as_regions Logical; map each fleet to a region
#' @param fleet_region_map Optional fleet-to-region map
#' @param index_region_map Optional index-to-region map
#' @param srv_to_fish_idx_map Optional survey-to-fishery index mapping as CSV "survey:fishery"
#' @param n_sexes Number of sexes (currently supports 1)
#' @return SPoRC-style data list
convert_jjm_to_sporc <- function(
  file_path,
  treat_fleets_as_regions = FALSE,
  fleet_region_map = NULL,
  index_region_map = NULL,
  srv_to_fish_idx_map = "",
  n_sexes = 1
) {
  parsed <- parse_jjm_data(file_path)
  sporc_data <- map_jjm_to_sporc(
    parsed = parsed,
    treat_fleets_as_regions = treat_fleets_as_regions,
    fleet_region_map = fleet_region_map,
    index_region_map = index_region_map,
    srv_to_fish_idx_map = srv_to_fish_idx_map,
    n_sexes = n_sexes
  )
  sporc_data$jjm_parsed <- parsed
  sporc_data
}

#' Print a concise validation summary for converted data
#' @param data_list SPoRC-style list produced by convert_jjm_to_sporc()
validate_sporc_data <- function(data_list) {
  cat("SPoRC Data Validation Summary\n")
  cat("=============================\n")
  cat("Years: ", min(data_list$years), "-", max(data_list$years), "\n", sep = "")
  cat("Ages: ", min(data_list$ages), "-", max(data_list$ages), "\n", sep = "")
  cat("Length bins: ", length(data_list$lens), "\n", sep = "")
  cat("Regions: ", data_list$n_regions, "\n", sep = "")
  cat("Fish fleets: ", data_list$n_fish_fleets, "\n", sep = "")
  cat("Survey fleets: ", data_list$n_srv_fleets, "\n", sep = "")

  cat("\nCatch observations used: ", sum(data_list$UseCatch), "\n", sep = "")
  cat("Fish age comp years used: ", sum(data_list$UseFishAgeComps), "\n", sep = "")
  cat("Fish length comp years used: ", sum(data_list$UseFishLenComps), "\n", sep = "")
  cat("Survey index years used: ", sum(data_list$UseSrvIdx), "\n", sep = "")
  cat("Survey age comp years used: ", sum(data_list$UseSrvAgeComps), "\n", sep = "")
  cat("Survey length comp years used: ", sum(data_list$UseSrvLenComps), "\n", sep = "")
}

# Usage example:
# jjm_sporc <- convert_jjm_to_sporc("inst/jurel.dat")
# validate_sporc_data(jjm_sporc)
