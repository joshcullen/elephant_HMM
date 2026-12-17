
# Function to add transformed coordinates

add_trans_coords <- function(data, coords, proj, new_proj) {
  ## data = a data.frame with coordinates to be re-projected
  ## coords = char vector; The names of the coordinates to be tranformed
  ## proj = either an EPSG code or proj string defining the projection of `coords`
  ## new_proj = an EPSG code or proj string defining the projection of the new coords to be added
  
  tmp <- sf::st_as_sf(data, coords = coords, crs = proj, remove = FALSE)
  
  if (sum(coords %in% c('x','X','y','Y')) > 0) {
    tmp |> 
      sf::st_transform(4326) |> 
      mutate(lon = unlist(map(geometry, 1)),
             lat = unlist(map(geometry, 2))) |>  #add cols from new CRS
      sf::st_drop_geometry()
  } else if (sum(coords %in% c('lon','long','longitude','Lon','Long','Longitude',
                               'lat','latitude','Lat','Latitude')) > 0) {
    tmp |> 
      sf::st_transform(new_proj) |> 
      mutate(x = unlist(map(geometry, 1)),
             y = unlist(map(geometry, 2))) |>  #add cols from new CRS
      sf::st_drop_geometry()
  } else {
    stop("Coordinate names must either be x/y or lon/lat.")
  }
  
}

#-----------------------------------

# Calculate displacement manually
calc_disp <- function(data) {
  sqrt((data[['x']] - data[['x']][1])^2 + (data[['y']] - data[['y']][1])^2)
}

#-----------------------------------

# Plot covariate effects from fitted HMM in {hmmTMB}
plot_hmm_effect <- function(model,
                            var,
                            covs,
                            what = c("delta", "tpm"),
                            n_grid = 200,
                            use_observed = FALSE,
                            n_post = 0,
                            level = 0.95,
                            data = NULL,
                            group = NULL,
                            state_names = NULL,
                            rug = TRUE,
                            clip_range = TRUE,
                            clip_by = "auto",
                            clip_probs = c(0, 1),
                            avg_diel = FALSE,
                            diel_hours = 0:23) {
  
  what <- match.arg(what)
  
  if (is.null(data)) {
    data <- model$obs()$data()
  }
  
  diel_cols <- c("hour", "hr", "cos_hr", "sin_hr")
  if (avg_diel && var %in% diel_cols) {
    stop("Cannot set `avg_diel = TRUE` when `var` is a time-of-day variable.")
  }
  
  # Strip diel covariates from `covs` when averaging across the 24-hour cycle
  covs_clean <- covs
  if (avg_diel) {
    dropped <- intersect(names(covs_clean), diel_cols)
    if (length(dropped) > 0) {
      covs_clean[dropped] <- NULL
    }
  }
  
  # Safely align 'hr' -> 'hour' if the user passed 'hour' in covs or var
  obs_data <- data
  if ("hr" %in% names(obs_data) && !"hour" %in% names(obs_data) &&
      ("hour" %in% names(covs_clean) || identical(var, "hour"))) {
    obs_data <- dplyr::rename(obs_data, hour = hr)
  }
  
  # Identify discrete / categorical / multi-level covariates present in obs_data
  discrete_covs <- names(covs_clean)[vapply(names(covs_clean), function(cv) {
    cv %in% names(obs_data) &&
      (length(covs_clean[[cv]]) > 1 ||
         is.character(covs_clean[[cv]]) ||
         is.factor(covs_clean[[cv]]))
  }, logical(1))]
  
  # Filter raw observations to match plotted strata (used for both rug and clipping)
  rug_data <- obs_data
  for (cv in discrete_covs) {
    rug_data <- rug_data[rug_data[[cv]] %in% covs_clean[[cv]], , drop = FALSE]
  }
  
  covs_df <- if (length(covs_clean) > 0) {
    expand.grid(covs_clean, stringsAsFactors = FALSE)
  } else {
    data.frame(.dummy = 1L)
  }
  
  # Build base prediction grid (clipped per stratum or global)
  if (clip_range) {
    clip_cols <- if (identical(clip_by, "auto")) {
      discrete_covs
    } else {
      intersect(clip_by, intersect(names(covs_df), names(rug_data)))
    }
    
    if (length(clip_cols) > 0) {
      x_ranges <- rug_data |>
        dplyr::group_by(dplyr::across(dplyr::all_of(clip_cols))) |>
        dplyr::summarise(
          .xmin = stats::quantile(.data[[var]], probs = clip_probs[1], na.rm = TRUE, names = FALSE),
          .xmax = stats::quantile(.data[[var]], probs = clip_probs[2], na.rm = TRUE, names = FALSE),
          .groups = "drop"
        )
      for (cc in clip_cols) {
        if (is.factor(x_ranges[[cc]]) && is.character(covs_df[[cc]])) {
          x_ranges[[cc]] <- as.character(x_ranges[[cc]])
        }
      }
      covs_with_range <- dplyr::left_join(covs_df, x_ranges, by = clip_cols)
    } else {
      covs_with_range <- covs_df |>
        dplyr::mutate(
          .xmin = stats::quantile(rug_data[[var]], probs = clip_probs[1], na.rm = TRUE, names = FALSE),
          .xmax = stats::quantile(rug_data[[var]], probs = clip_probs[2], na.rm = TRUE, names = FALSE)
        )
    }
    
    missing_strata <- is.na(covs_with_range$.xmin) | is.na(covs_with_range$.xmax)
    if (any(missing_strata)) {
      warning("Dropping covariate combinations with no observed data in `data`.")
      covs_with_range <- covs_with_range[!missing_strata, , drop = FALSE]
    }
    
    obs_vals_all <- sort(unique(rug_data[[var]][!is.na(rug_data[[var]])]))
    
    base_newdata <- dplyr::bind_rows(lapply(seq_len(nrow(covs_with_range)), function(i) {
      row_i <- covs_with_range[i, setdiff(names(covs_with_range), c(".xmin", ".xmax")), drop = FALSE]
      xmin_i <- covs_with_range$.xmin[i]
      xmax_i <- covs_with_range$.xmax[i]
      x_i <- if (use_observed) {
        obs_vals_all[obs_vals_all >= xmin_i & obs_vals_all <= xmax_i]
      } else {
        seq(xmin_i, xmax_i, length.out = n_grid)
      }
      grid_i <- stats::setNames(data.frame(x_i), var)
      dplyr::cross_join(row_i, grid_i)
    }))
  } else {
    x <- if (use_observed) {
      sort(unique(data[[var]][!is.na(data[[var]])]))
    } else {
      seq(
        min(data[[var]], na.rm = TRUE),
        max(data[[var]], na.rm = TRUE),
        length.out = n_grid
      )
    }
    grid_df <- stats::setNames(data.frame(x), var)
    base_newdata <- dplyr::cross_join(covs_df, grid_df)
  }
  
  if (".dummy" %in% names(base_newdata)) {
    base_newdata$.dummy <- NULL
  }
  
  n_base <- nrow(base_newdata)
  n_hr <- length(diel_hours)
  
  # Expand prediction grid across `diel_hours` if avg_diel = TRUE
  # Layout: base rows repeat fastest, hours repeat slowest -> [n_base, n_hr]
  if (avg_diel) {
    pred_newdata <- base_newdata[rep(seq_len(n_base), times = n_hr), , drop = FALSE]
    rownames(pred_newdata) <- NULL
    hr_vec <- rep(diel_hours, each = n_base)
    pred_newdata$cos_hr <- cos(2 * pi * hr_vec / 24)
    pred_newdata$sin_hr <- sin(2 * pi * hr_vec / 24)
    if ("hr" %in% names(data)) pred_newdata$hr <- hr_vec
    if ("hour" %in% names(data)) pred_newdata$hour <- hr_vec
  } else {
    pred_newdata <- base_newdata
    time_var <- intersect(c("hour", "hr"), names(pred_newdata))[1]
    if (!is.na(time_var)) {
      pred_newdata$cos_hr <- cos(2 * pi * pred_newdata[[time_var]] / 24)
      pred_newdata$sin_hr <- sin(2 * pi * pred_newdata[[time_var]] / 24)
    }
  }
  
  # Restore factor levels from original model data where applicable
  for (col in intersect(names(pred_newdata), names(data))) {
    if (is.factor(data[[col]])) {
      pred_newdata[[col]] <- factor(pred_newdata[[col]], levels = levels(data[[col]]))
      if (col %in% names(base_newdata)) {
        base_newdata[[col]] <- factor(base_newdata[[col]], levels = levels(data[[col]]))
      }
    }
  }
  
  # Request raw posterior draws only when needed for diel averaging with CIs
  pred <- model$predict(
    what = what,
    newdata = pred_newdata,
    n_post = n_post,
    level = level,
    return_post = isTRUE(avg_diel && n_post > 0)
  )
  
  # Reshape a single prediction (delta or tpm) into an [n_obs, n_terms] matrix
  reshape_pred_mat <- function(p) {
    if (what == "tpm") {
      n_s <- dim(p)[1]
      n_obs <- dim(p)[3]
      mat <- matrix(aperm(p, c(3, 1, 2)), nrow = n_obs)
      s_labels <- if (!is.null(state_names) && length(state_names) == n_s) {
        state_names
      } else {
        as.character(seq_len(n_s))
      }
      colnames(mat) <- paste0(rep(s_labels, times = n_s), "->", rep(s_labels, each = n_s))
      mat
    } else {
      mat <- if (is.null(dim(p))) matrix(p, nrow = 1L) else as.matrix(p)
      n_s <- ncol(mat)
      if (!is.null(state_names) && length(state_names) == n_s) {
        colnames(mat) <- state_names
      } else if (is.null(colnames(mat))) {
        colnames(mat) <- paste0("state ", seq_len(n_s))
      }
      mat
    }
  }
  
  # Average an [n_base * n_hr, n_terms] matrix across hours -> [n_base, n_terms]
  avg_over_diel <- function(mat) {
    arr <- array(mat, dim = c(n_base, n_hr, ncol(mat)))
    out <- rowMeans(aperm(arr, c(1, 3, 2)), dims = 2, na.rm = TRUE)
    colnames(out) <- colnames(mat)
    out
  }
  
  # Build an accessor function returning draw `k` in `mle_dim` shape
  make_draw_getter <- function(post, mle_dim, n_draws) {
    n_elem <- prod(mle_dim)
    if (is.list(post)) {
      return(function(k) post[[k]])
    }
    d <- dim(post)
    if (!is.null(d) && length(d) == length(mle_dim) + 1) {
      if (all(d[seq_along(mle_dim)] == mle_dim) && d[length(d)] == n_draws) {
        return(function(k) array(post[((k - 1L) * n_elem + 1L):(k * n_elem)], dim = mle_dim))
      }
      if (d[1] == n_draws && all(d[-1] == mle_dim)) {
        post_perm <- aperm(post, c(seq_along(mle_dim) + 1L, 1L))
        return(function(k) array(post_perm[((k - 1L) * n_elem + 1L):(k * n_elem)], dim = mle_dim))
      }
    }
    if (is.matrix(post) && nrow(post) == n_elem && ncol(post) == n_draws) {
      return(function(k) array(post[, k], dim = mle_dim))
    }
    if (is.matrix(post) && nrow(post) == n_draws && ncol(post) == n_elem) {
      return(function(k) array(post[k, ], dim = mle_dim))
    }
    stop(
      "Unexpected `pred$post` dimensions (", paste(d, collapse = " x "),
      ") for `mle` dimensions (", paste(mle_dim, collapse = " x "),
      ") and n_post = ", n_draws, "."
    )
  }
  
  has_ci <- is.list(pred)
  lcl_mat <- NULL
  ucl_mat <- NULL
  
  if (!has_ci) {
    mle_mat <- reshape_pred_mat(pred)
    if (avg_diel) mle_mat <- avg_over_diel(mle_mat)
  } else if (!avg_diel) {
    mle_mat <- reshape_pred_mat(pred$mle)
    lcl_mat <- reshape_pred_mat(pred$lcl)
    ucl_mat <- reshape_pred_mat(pred$ucl)
  } else {
    if (is.null(pred$post)) {
      stop("`model$predict()` did not return `post` draws; cannot compute diel-averaged CIs.")
    }
    mle_dim <- dim(pred$mle)
    if (is.null(mle_dim)) mle_dim <- c(1L, length(pred$mle))
    mle_mat <- avg_over_diel(reshape_pred_mat(pred$mle))
    n_terms <- ncol(mle_mat)
    n_draws <- if (is.list(pred$post)) length(pred$post) else n_post
    
    get_draw <- make_draw_getter(pred$post, mle_dim, n_draws)
    post_avg <- array(NA_real_, dim = c(n_base, n_terms, n_draws))
    for (k in seq_len(n_draws)) {
      post_avg[, , k] <- avg_over_diel(reshape_pred_mat(get_draw(k)))
    }
    
    alpha <- (1 - level) / 2
    lcl_mat <- matrix(
      apply(post_avg, c(1, 2), stats::quantile, probs = alpha, na.rm = TRUE, names = FALSE),
      nrow = n_base, ncol = n_terms, dimnames = list(NULL, colnames(mle_mat))
    )
    ucl_mat <- matrix(
      apply(post_avg, c(1, 2), stats::quantile, probs = 1 - alpha, na.rm = TRUE, names = FALSE),
      nrow = n_base, ncol = n_terms, dimnames = list(NULL, colnames(mle_mat))
    )
  }
  
  # Assemble plotting data frame directly (preserves state order and avoids wide-pivot collisions)
  terms <- colnames(mle_mat)
  n_terms <- ncol(mle_mat)
  df <- base_newdata[rep(seq_len(n_base), times = n_terms), , drop = FALSE]
  rownames(df) <- NULL
  df$term <- factor(rep(terms, each = n_base), levels = terms)
  df$mle <- as.vector(mle_mat)
  if (has_ci) {
    df$lcl <- as.vector(lcl_mat)
    df$ucl <- as.vector(ucl_mat)
  }
  
  if (what == "tpm" && all(grepl("->", df$term))) {
    df <- tidyr::separate(df, term, into = c("from", "to"), sep = "->", remove = FALSE)
    if (!is.null(state_names)) {
      df$from <- factor(df$from, levels = state_names)
      df$to   <- factor(df$to, levels = state_names)
    }
  }
  
  color_target <- if (what == "tpm") "to" else "term"
  legend_label <- if (what == "delta") "State" else "To State"
  
  p_out <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[[var]],
      y = mle,
      color = .data[[color_target]],
      fill = .data[[color_target]]
    )
  )
  
  if (has_ci) {
    p_out <- p_out +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lcl, ymax = ucl), alpha = 0.2, color = NA)
  }
  
  p_out <- p_out +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::labs(
      x = var,
      y = what,
      color = legend_label,
      fill = legend_label
    ) +
    ggplot2::theme_bw()
  
  if (rug && var %in% names(rug_data) && nrow(rug_data) > 0) {
    p_out <- p_out +
      ggplot2::geom_rug(
        data = rug_data,
        ggplot2::aes(x = .data[[var]]),
        inherit.aes = FALSE,
        sides = "b",
        alpha = 0.4,
        color = "gray30"
      )
  }
  
  if (!is.null(group)) {
    if (what == "tpm") {
      p_out <- p_out + ggplot2::facet_grid(from ~ .data[[group]])
    } else {
      p_out <- p_out + ggplot2::facet_wrap(ggplot2::vars(.data[[group]]))
    }
  } else if (what == "tpm") {
    p_out <- p_out + ggplot2::facet_wrap(~ from)
  }
  
  p_out
}


#----------------------------

# Function to plot marginal effects for observation params
plot_obs_marginals <- function(hmm_model,
                               data = NULL,
                               var,
                               covs,
                               target_par = "step.mean",
                               group = NULL,
                               state_names = NULL,
                               n_grid = 100,
                               n_post = 500,
                               level = 0.95,
                               rug = TRUE,
                               clip_range = TRUE,
                               clip_by = "auto",
                               clip_probs = c(0, 1),
                               avg_diel = FALSE,
                               diel_hours = 0:23,
                               output = c("plot", "summary", "draws", "all")) {
  
  output <- match.arg(output)
  
  if (output %in% c("draws", "all") && n_post <= 0) {
    stop("Set `n_post > 0` when `output` is 'draws' or 'all'.")
  }
  
  if (is.null(data)) {
    data <- hmm_model$obs()$data()
  }
  
  diel_cols <- c("hour", "hr", "cos_hr", "sin_hr")
  if (avg_diel && var %in% diel_cols) {
    stop("Cannot set `avg_diel = TRUE` when `var` is a time-of-day variable.")
  }
  
  # Strip diel covariates from `covs` when averaging across the 24-hour cycle
  covs_clean <- covs
  if (avg_diel) {
    dropped <- intersect(names(covs_clean), diel_cols)
    if (length(dropped) > 0) covs_clean[dropped] <- NULL
  }
  
  # Safely align 'hr' <-> 'hour' if the user passed 'hour' in covs or var
  obs_data <- data
  if ("hr" %in% names(obs_data) && !"hour" %in% names(obs_data) &&
      ("hour" %in% names(covs_clean) || identical(var, "hour"))) {
    obs_data <- dplyr::rename(obs_data, hour = hr)
  }
  
  is_categorical <- is.character(obs_data[[var]]) || is.factor(obs_data[[var]])
  
  # Identify discrete / categorical / multi-level covariates present in obs_data
  discrete_covs <- names(covs_clean)[vapply(names(covs_clean), function(cv) {
    cv %in% names(obs_data) &&
      (length(covs_clean[[cv]]) > 1 ||
         is.character(covs_clean[[cv]]) ||
         is.factor(covs_clean[[cv]]))
  }, logical(1))]
  
  # Filter raw observations to match plotted strata (for rug & range clipping)
  rug_data <- obs_data
  for (cv in discrete_covs) {
    rug_data <- rug_data[rug_data[[cv]] %in% covs_clean[[cv]], , drop = FALSE]
  }
  
  covs_df <- if (length(covs_clean) > 0) {
    expand.grid(covs_clean, stringsAsFactors = FALSE)
  } else {
    data.frame(.dummy = 1L)
  }
  
  # 1. Build base prediction grid (categorical or continuous, clipped or global)
  clip_cols <- if (identical(clip_by, "auto")) {
    discrete_covs
  } else {
    intersect(clip_by, intersect(names(covs_df), names(rug_data)))
  }
  
  if (is_categorical) {
    extract_cats <- function(v) {
      vals <- v[!is.na(v)]
      if (is.factor(obs_data[[var]])) {
        lvls <- levels(obs_data[[var]])
        factor(lvls[lvls %in% as.character(vals)], levels = lvls)
      } else {
        unique(vals)
      }
    }
    
    if (clip_range && length(clip_cols) > 0) {
      base_newdata <- dplyr::bind_rows(lapply(seq_len(nrow(covs_df)), function(i) {
        row_i <- covs_df[i, , drop = FALSE]
        keep <- rep(TRUE, nrow(rug_data))
        for (cc in clip_cols) {
          keep <- keep & (as.character(rug_data[[cc]]) == as.character(row_i[[cc]]))
        }
        cats_i <- extract_cats(rug_data[[var]][keep])
        if (length(cats_i) == 0) return(NULL)
        grid_i <- stats::setNames(data.frame(cats_i, stringsAsFactors = FALSE), var)
        dplyr::cross_join(row_i, grid_i)
      }))
    } else {
      x <- extract_cats(if (clip_range) rug_data[[var]] else obs_data[[var]])
      grid_df <- stats::setNames(data.frame(x, stringsAsFactors = FALSE), var)
      base_newdata <- dplyr::cross_join(covs_df, grid_df)
    }
  } else if (clip_range) {
    if (length(clip_cols) > 0) {
      x_ranges <- rug_data |>
        dplyr::group_by(dplyr::across(dplyr::all_of(clip_cols))) |>
        dplyr::summarise(
          .xmin = stats::quantile(.data[[var]], probs = clip_probs[1], na.rm = TRUE, names = FALSE),
          .xmax = stats::quantile(.data[[var]], probs = clip_probs[2], na.rm = TRUE, names = FALSE),
          .groups = "drop"
        )
      for (cc in clip_cols) {
        if (is.factor(x_ranges[[cc]]) && is.character(covs_df[[cc]])) {
          x_ranges[[cc]] <- as.character(x_ranges[[cc]])
        }
      }
      covs_with_range <- dplyr::left_join(covs_df, x_ranges, by = clip_cols)
    } else {
      covs_with_range <- covs_df |>
        dplyr::mutate(
          .xmin = stats::quantile(rug_data[[var]], probs = clip_probs[1], na.rm = TRUE, names = FALSE),
          .xmax = stats::quantile(rug_data[[var]], probs = clip_probs[2], na.rm = TRUE, names = FALSE)
        )
    }
    
    missing_strata <- is.na(covs_with_range$.xmin) | is.na(covs_with_range$.xmax)
    if (any(missing_strata)) {
      warning("Dropping covariate combinations with no observed data in `data`.")
      covs_with_range <- covs_with_range[!missing_strata, , drop = FALSE]
    }
    
    base_newdata <- dplyr::bind_rows(lapply(seq_len(nrow(covs_with_range)), function(i) {
      row_i <- covs_with_range[i, setdiff(names(covs_with_range), c(".xmin", ".xmax")), drop = FALSE]
      x_i <- seq(covs_with_range$.xmin[i], covs_with_range$.xmax[i], length.out = n_grid)
      grid_i <- stats::setNames(data.frame(x_i), var)
      dplyr::cross_join(row_i, grid_i)
    }))
  } else {
    x <- seq(
      min(obs_data[[var]], na.rm = TRUE),
      max(obs_data[[var]], na.rm = TRUE),
      length.out = n_grid
    )
    grid_df <- stats::setNames(data.frame(x), var)
    base_newdata <- dplyr::cross_join(covs_df, grid_df)
  }
  
  if (".dummy" %in% names(base_newdata)) {
    base_newdata$.dummy <- NULL
  }
  
  n_base <- nrow(base_newdata)
  n_hr <- length(diel_hours)
  
  # Expand across `diel_hours` if avg_diel = TRUE (base rows fastest, hours slowest)
  if (avg_diel) {
    pred_newdata <- base_newdata[rep(seq_len(n_base), times = n_hr), , drop = FALSE]
    rownames(pred_newdata) <- NULL
    hr_vec <- rep(diel_hours, each = n_base)
    pred_newdata$cos_hr <- cos(2 * pi * hr_vec / 24)
    pred_newdata$sin_hr <- sin(2 * pi * hr_vec / 24)
    if ("hr" %in% names(data)) pred_newdata$hr <- hr_vec
    if ("hour" %in% names(data)) pred_newdata$hour <- hr_vec
  } else {
    pred_newdata <- base_newdata
    time_var <- intersect(c("hour", "hr"), names(pred_newdata))[1]
    if (!is.na(time_var)) {
      pred_newdata$cos_hr <- cos(2 * pi * pred_newdata[[time_var]] / 24)
      pred_newdata$sin_hr <- sin(2 * pi * pred_newdata[[time_var]] / 24)
    }
  }
  
  # Restore factor levels from original model data
  for (col in intersect(names(pred_newdata), names(data))) {
    if (is.factor(data[[col]])) {
      pred_newdata[[col]] <- factor(pred_newdata[[col]], levels = levels(data[[col]]))
      if (col %in% names(base_newdata)) {
        base_newdata[[col]] <- factor(base_newdata[[col]], levels = levels(data[[col]]))
      }
    }
  }
  
  # 2. Predict observation parameters
  need_post <- isTRUE(n_post > 0 && (avg_diel || output %in% c("draws", "all")))
  
  obs_preds <- hmm_model$predict(
    what = "obspar",
    newdata = pred_newdata,
    n_post = n_post,
    level = level,
    return_post = need_post
  )
  
  has_ci <- is.list(obs_preds)
  mle_arr <- if (has_ci) obs_preds$mle else obs_preds
  mle_dim <- dim(mle_arr)
  n_pred_obs <- nrow(pred_newdata)
  
  # Resolve target_par to an integer index (safe even if `post` lacks dimnames)
  par_names <- dimnames(mle_arr)[[1]]
  if (is.character(target_par)) {
    if (is.null(par_names) || !target_par %in% par_names) {
      stop(
        "`target_par` ('", target_par, "') not found. Available parameters: ",
        paste(par_names, collapse = ", ")
      )
    }
    par_idx <- match(target_par, par_names)
  } else {
    par_idx <- as.integer(target_par)
  }
  
  n_states <- mle_dim[2]
  s_names <- if (!is.null(state_names) && length(state_names) == n_states) {
    state_names
  } else if (!is.null(dimnames(mle_arr)[[2]])) {
    dimnames(mle_arr)[[2]]
  } else {
    paste("State", seq_len(n_states))
  }
  
  # Slice [par, state, obs] -> [obs, state] matrix without dropping dimensions
  slice_target_mat <- function(arr) {
    d <- dim(arr)
    if (length(d) == 2L && n_pred_obs == 1L) {
      mat <- matrix(arr[par_idx, ], nrow = 1L)
    } else {
      sub <- arr[par_idx, , , drop = FALSE]
      mat <- t(matrix(sub, nrow = d[2], ncol = d[3]))
    }
    colnames(mat) <- s_names
    mat
  }
  
  # Average an [n_base * n_hr, n_states] matrix across hours -> [n_base, n_states]
  avg_over_diel <- function(mat) {
    arr <- array(mat, dim = c(n_base, n_hr, ncol(mat)))
    out <- rowMeans(aperm(arr, c(1, 3, 2)), dims = 2, na.rm = TRUE)
    colnames(out) <- colnames(mat)
    out
  }
  
  make_draw_getter <- function(post, target_dim, n_draws) {
    n_elem <- prod(target_dim)
    if (is.list(post)) return(function(k) post[[k]])
    d <- dim(post)
    if (!is.null(d) && length(d) == length(target_dim) + 1L) {
      if (all(d[seq_along(target_dim)] == target_dim) && d[length(d)] == n_draws) {
        return(function(k) array(post[((k - 1L) * n_elem + 1L):(k * n_elem)], dim = target_dim))
      }
      if (d[1] == n_draws && all(d[-1] == target_dim)) {
        post_perm <- aperm(post, c(seq_along(target_dim) + 1L, 1L))
        return(function(k) array(post_perm[((k - 1L) * n_elem + 1L):(k * n_elem)], dim = target_dim))
      }
    }
    if (is.matrix(post) && nrow(post) == n_elem && ncol(post) == n_draws) {
      return(function(k) array(post[, k], dim = target_dim))
    }
    if (is.matrix(post) && nrow(post) == n_draws && ncol(post) == n_elem) {
      return(function(k) array(post[k, ], dim = target_dim))
    }
    stop("Unexpected `obs_preds$post` dimensions (", paste(d, collapse = " x "), ").")
  }
  
  # 3. Compute point estimates, CIs, and (optionally) posterior draws
  mle_raw <- slice_target_mat(mle_arr)
  mle_mat <- if (avg_diel) avg_over_diel(mle_raw) else mle_raw
  lcl_mat <- NULL
  ucl_mat <- NULL
  post_arr <- NULL
  
  if (has_ci) {
    if (need_post) {
      if (is.null(obs_preds$post)) {
        stop("`hmm_model$predict()` did not return `post` draws.")
      }
      n_draws <- if (is.list(obs_preds$post)) {
        length(obs_preds$post)
      } else if (!is.null(dim(obs_preds$post)) && length(dim(obs_preds$post)) == length(mle_dim) + 1L) {
        if (all(dim(obs_preds$post)[seq_along(mle_dim)] == mle_dim)) {
          dim(obs_preds$post)[length(dim(obs_preds$post))]
        } else {
          dim(obs_preds$post)[1]
        }
      } else {
        n_post
      }
      
      get_draw <- make_draw_getter(obs_preds$post, mle_dim, n_draws)
      post_arr <- array(NA_real_, dim = c(n_base, n_states, n_draws))
      for (k in seq_len(n_draws)) {
        mat_k <- slice_target_mat(get_draw(k))
        post_arr[, , k] <- if (avg_diel) avg_over_diel(mat_k) else mat_k
      }
    }
    
    if (avg_diel) {
      alpha <- (1 - level) / 2
      lcl_mat <- matrix(
        apply(post_arr, c(1, 2), stats::quantile, probs = alpha, na.rm = TRUE, names = FALSE),
        nrow = n_base, ncol = n_states, dimnames = list(NULL, s_names)
      )
      ucl_mat <- matrix(
        apply(post_arr, c(1, 2), stats::quantile, probs = 1 - alpha, na.rm = TRUE, names = FALSE),
        nrow = n_base, ncol = n_states, dimnames = list(NULL, s_names)
      )
    } else {
      lcl_mat <- slice_target_mat(obs_preds$lcl)
      ucl_mat <- slice_target_mat(obs_preds$ucl)
    }
  }
  
  # 4. Assemble tidy outputs
  draws_df <- NULL
  if (output %in% c("draws", "all")) {
    n_draws <- dim(post_arr)[3]
    draws_df <- base_newdata[rep(seq_len(n_base), times = n_states * n_draws), , drop = FALSE]
    rownames(draws_df) <- NULL
    draws_df$state <- factor(rep(rep(s_names, each = n_base), times = n_draws), levels = s_names)
    draws_df$draw  <- rep(seq_len(n_draws), each = n_base * n_states)
    draws_df$value <- as.vector(post_arr)
    draws_df <- tibble::as_tibble(draws_df)
    if (output == "draws") return(draws_df)
  }
  
  plot_data <- base_newdata[rep(seq_len(n_base), times = n_states), , drop = FALSE]
  rownames(plot_data) <- NULL
  plot_data$state    <- factor(rep(s_names, each = n_base), levels = s_names)
  plot_data$estimate <- as.vector(mle_mat)
  if (has_ci) {
    plot_data$lower <- as.vector(lcl_mat)
    plot_data$upper <- as.vector(ucl_mat)
  }
  plot_data <- tibble::as_tibble(plot_data)
  
  if (output == "summary") return(plot_data)
  
  # 5. Build the plot
  p_out <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = .data[[var]], y = estimate, color = state)
  )
  
  if (is_categorical) {
    if (has_ci) {
      p_out <- p_out +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = lower, ymax = upper),
          position = ggplot2::position_dodge(width = 0.4),
          width = 0.2,
          linewidth = 1
        )
    }
    p_out <- p_out +
      ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.4), size = 3)
  } else {
    if (has_ci) {
      p_out <- p_out +
        ggplot2::geom_ribbon(
          ggplot2::aes(ymin = lower, ymax = upper, fill = state),
          alpha = 0.2,
          color = NA
        )
    }
    p_out <- p_out + ggplot2::geom_line(linewidth = 1)
    
    if (rug && var %in% names(rug_data) && nrow(rug_data) > 0) {
      p_out <- p_out +
        ggplot2::geom_rug(
          data = rug_data,
          ggplot2::aes(x = .data[[var]]),
          inherit.aes = FALSE,
          sides = "b",
          alpha = 0.4,
          color = "gray30"
        )
    }
  }
  
  p_out <- p_out +
    ggplot2::labs(
      x = var,
      y = paste("Estimated", target_par),
      color = "State",
      fill = "State"
    ) +
    ggplot2::theme_minimal()
  
  if (!is.null(group)) {
    p_out <- p_out + ggplot2::facet_wrap(ggplot2::vars(.data[[group]]))
  }
  
  if (output == "all") {
    return(list(plot = p_out, summary = plot_data, draws = draws_df))
  }
  
  p_out
}

#----------------------------

# Function to build curves for state-dependent distributions
build_statedep_curves <- function(row_idx, var_name, grid, region_name) {
  
  # 1. Extract the parameter matrix for this specific prediction row (Region)
  par_matrix <- obs_preds[, , row_idx]
  
  # 2. Isolate only the parameters belonging to the target variable (e.g., "step.mean", "step.sd")
  var_pars <- par_matrix[startsWith(rownames(par_matrix), paste0(var_name, ".")), , drop = FALSE]
  
  vals <- matrix(NA, nrow = length(grid), ncol = n_states + 1)
  
  # 3. Generate PDFs weighted by the Viterbi proportions
  for (state in 1:n_states) {
    args <- list(grid)
    args <- c(args, as.numeric(var_pars[, state])) # Append parameters for this state
    
    # Extract the internal {hmmTMB} PDF function for this variable
    pdf_func <- fit4$obs()$dists()[[var_name]]$pdf()
    
    # Calculate weighted density
    vals[, state] <- state_weights[state] * do.call(pdf_func, args)
  }
  
  # 4. Calculate the Total Mixture curve
  vals[, n_states + 1] <- rowSums(vals[, 1:n_states])
  
  # 5. Format to a neat dataframe
  state_labels <- c("Encamped", "Exploratory", "Transit") # Update with your 2- or 3-state names
  state_labels <- c(state_labels[1:n_states], "Total Mixture")
  
  data.frame(
    x = rep(grid, times = n_states + 1),
    y = as.vector(vals),
    State = rep(state_labels, each = length(grid)),
    region = region_name,
    variable = ifelse(var_name == "step", "Step Length (km)", "Turning Angle (rad)")
  )
}
