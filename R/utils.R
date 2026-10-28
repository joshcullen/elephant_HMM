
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
                            rug = TRUE) {
  
  what <- match.arg(what)
  
  if (is.null(data)) {
    data <- model$obs()$data()
  }
  
  x <- if (use_observed) {
    sort(unique(data[[var]]))
  } else {
    seq(
      min(data[[var]], na.rm = TRUE),
      max(data[[var]], na.rm = TRUE),
      length.out = n_grid
    )
  }
  
  # --- NEW: Build an expanded grid combining covs and x ---
  covs_df <- expand.grid(covs, stringsAsFactors = FALSE)
  grid_df <- data.frame(x)
  names(grid_df) <- var
  
  # This creates all combinations of your covariates (including multiple seasons) and x
  newdata <- dplyr::cross_join(covs_df, grid_df)
  
  # Dynamically find if 'hour' or 'hr' is present in the dataset
  time_var <- intersect(c("hour", "hr"), names(newdata))[1]
  
  # If variable 'hr' is in grid (as main var or covar), automatically generate the synced trig terms
  if (!is.na(time_var)) {
    newdata$cos_hr <- cos(2 * pi * newdata[[time_var]] / 24)
    newdata$sin_hr <- sin(2 * pi * newdata[[time_var]] / 24)
  }
  
  pred <- model$predict(
    what = what,
    newdata = newdata,
    n_post = n_post,
    level = level
  )
  
  # Helper function to safely reshape predict outputs
  reshape_pred <- function(p) {
    if (what == "tpm") {
      n_s <- dim(p)[1]
      n_obs <- dim(p)[3]
      mat <- matrix(aperm(p, c(3, 1, 2)), nrow = n_obs)
      
      # Validate and fall back to numbers if names don't match state count
      s_labels <- if (!is.null(state_names) && length(state_names) == n_s) {
        state_names
      } else {
        1:n_s
      }
      
      from_seq <- rep(s_labels, times = n_s)
      to_seq <- rep(s_labels, each = n_s)
      colnames(mat) <- paste0(from_seq, "->", to_seq)
      return(as.data.frame(mat))
    } else {
      mat <- as.data.frame(p)
      n_s <- ncol(mat)
      
      if (!is.null(state_names) && length(state_names) == n_s) {
        colnames(mat) <- state_names
      }
      return(mat)
    }
  }
  
  # Define dynamic color targeting based on the plot type
  color_target <- if (what == "tpm") "to" else "term"
  legend_label <- if (what == "delta") "State" else "To State"
  
  # No CI case
  if (!is.list(pred)) {
    df <- bind_cols(newdata, reshape_pred(pred))
    
    long <- df |>
      pivot_longer(
        cols = -all_of(names(newdata)),
        names_to = "term",
        values_to = "mle"
      )
    
    if (what == "tpm" && all(grepl("->", long$term))) {
      long <- long |>
        separate(term, into = c("from", "to"), sep = "->", remove = FALSE)
    }
    
    p_out <- ggplot(long, aes(x = .data[[var]], y = mle, color = .data[[color_target]])) +
      geom_line(linewidth = 1) +
      labs(x = var, y = what, color = legend_label) +
      theme_bw()
    
    # --- NEW: Filter raw data for the rug plot to strictly match the specified covs grid ---
    rug_data <- data |> 
      rename(hour = hr)
    if (rug && !is.null(rug_data)) {
      for (cv in names(covs)) {
        if (cv %in% names(rug_data)) {
          # Only strictly filter if the covariate defines multiple discrete levels (like hour or szn)
          # or if it is categorical (like region). 
          # Skip length-1 numeric variables (like means) because exact matching would drop all rows.
          if (length(covs[[cv]]) > 1 || is.character(covs[[cv]]) || is.factor(covs[[cv]])) {
            rug_data <- rug_data[rug_data[[cv]] %in% covs[[cv]], , drop = FALSE]
          }
        }
      }
    }
    
    # NEW: Add rug plot layer before faceting
    if (rug && !is.null(data[[var]])) { # Added safety check for rug
      p_out <- p_out + geom_rug(
        data = rug_data,
        aes(x = .data[[var]]),
        inherit.aes = FALSE,
        sides = "b",
        alpha = 0.4,
        color = "gray30"
      )
    }
    
    if (!is.null(group)) {
      p_out <- p_out + facet_wrap(vars(.data[[group]]))
    }
    return(p_out)
  }
  
  # CI case: pred should have mle, lcl, ucl
  df <- bind_rows(
    lapply(names(pred), function(type) {
      bind_cols(newdata, reshape_pred(pred[[type]])) |>
        pivot_longer(
          cols = -all_of(names(newdata)),
          names_to = "term",
          values_to = "value"
        ) |>
        mutate(type = type)
    })
  ) |>
    pivot_wider(names_from = type, values_from = value)
  
  if (what == "tpm" && all(grepl("->", df$term))) {
    df <- df |>
      separate(term, into = c("from", "to"), sep = "->", remove = FALSE)
  }
  
  p_out <- ggplot(df, aes(x = .data[[var]], y = mle, 
                          color = .data[[color_target]], 
                          fill = .data[[color_target]])) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.2, color = NA) +
    labs(
      x = var,
      y = what,
      color = legend_label,
      fill = legend_label
    ) +
    theme_bw()
  
  
  # --- NEW: Filter raw data for the rug plot to strictly match discrete/grouping grid variables ---
  rug_data <- data |> 
    rename(hour = hr)
  if (rug && !is.null(rug_data)) {
    for (cv in names(covs)) {
      if (cv %in% names(rug_data)) {
        # Only strictly filter if the covariate defines multiple discrete levels (like hour or szn)
        # or if it is categorical (like region). 
        # Skip length-1 numeric variables (like means) because exact matching would drop all rows.
        if (length(covs[[cv]]) > 1 || is.character(covs[[cv]]) || is.factor(covs[[cv]])) {
          rug_data <- rug_data[rug_data[[cv]] %in% covs[[cv]], , drop = FALSE]
        }
      }
    }
  }
  
  # NEW: Add rug plot layer before faceting
  if (rug && !is.null(data[[var]])) { # Added safety check for rug
    p_out <- p_out + geom_rug(
      data = rug_data,
      aes(x = .data[[var]]),
      inherit.aes = FALSE,
      sides = "b",
      alpha = 0.4,
      color = "gray30"
    )
  }
  
  # Faceting UI Layouts
  if (!is.null(group)) {
    if (what == "tpm") {
      p_out <- p_out + facet_grid(from ~ .data[[group]])
    } else {
      p_out <- p_out + facet_wrap(vars(.data[[group]]))
    }
  } else if (what == "tpm") {
    p_out <- p_out + facet_wrap(~ from)
  }
  
  return(p_out)
}

#----------------------------

# Function to plot marginal effects for observation params
plot_obs_marginals <- function(hmm_model, 
                               data, 
                               var, 
                               covs, 
                               target_par = "step.mean", 
                               group = NULL,
                               state_names = NULL,
                               n_grid = 100,
                               n_post = 500,
                               rug = TRUE) {
  
  # 1. Build the Prediction Grid dynamically based on 'var'
  # Check if the target variable is categorical
  is_categorical <- is.character(data[[var]]) || is.factor(data[[var]])
  
  if (is_categorical) {
    x <- na.omit(unique(data[[var]])) # Extract unique categories
  } else {
    x <- seq(
      min(data[[var]], na.rm = TRUE),
      max(data[[var]], na.rm = TRUE),
      length.out = n_grid
    )
  }
  
  covs_df <- as.data.frame(covs)
  grid_df <- data.frame(x)
  names(grid_df) <- var
  
  # Create all combinations of your covariates and x
  predict_df <- dplyr::cross_join(covs_df, grid_df)
  
  # Dynamic time-of-day trigonometry (just in case you evaluate 'hour' here too)
  if (var == "hr") {
    predict_df$cos_hr <- cos(2 * pi * predict_df$hr / 24)
    predict_df$sin_hr <- sin(2 * pi * predict_df$hr / 24)
  }
  
  # 2. Predict the Observation Parameters (3D Array Output)
  obs_preds <- hmm_model$predict(what = "obspar", 
                                 newdata = predict_df, 
                                 n_post = n_post)
  
  # 3. Slice and Wrangle the 3D Arrays
  df_mle <- as.data.frame(t(obs_preds$mle[target_par, , ]))
  df_lcl <- as.data.frame(t(obs_preds$lcl[target_par, , ]))
  df_ucl <- as.data.frame(t(obs_preds$ucl[target_par, , ]))
  
  # Apply custom state names if provided, otherwise default to State 1, State 2, etc.
  if (!is.null(state_names) && length(state_names) == ncol(df_mle)) {
    s_names <- state_names
  } else {
    s_names <- paste("State", 1:ncol(df_mle))
  }
  
  colnames(df_mle) <- s_names
  colnames(df_lcl) <- s_names
  colnames(df_ucl) <- s_names
  
  # Bind the predictions back to the original grid and pivot long
  df_mle_long <- bind_cols(predict_df, df_mle) |> 
    pivot_longer(cols = all_of(s_names), names_to = "state", values_to = "estimate")
  
  df_lcl_long <- bind_cols(predict_df, df_lcl) |> 
    pivot_longer(cols = all_of(s_names), names_to = "state", values_to = "lower")
  
  df_ucl_long <- bind_cols(predict_df, df_ucl) |> 
    pivot_longer(cols = all_of(s_names), names_to = "state", values_to = "upper")
  
  # 4. Stitch everything into one final plotting dataframe
  plot_data <- df_mle_long |> 
    mutate(
      lower = df_lcl_long$lower,
      upper = df_ucl_long$upper
    )
  
  # 5. Generate the Plot dynamically
  p_out <- ggplot(plot_data, aes(x = .data[[var]], y = estimate, color = state))
  
  if (is_categorical) {
    # Use dodged points and error bars for categorical variables
    p_out <- p_out +
      geom_point(position = position_dodge(width = 0.4), size = 3) +
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    position = position_dodge(width = 0.4), width = 0.2, linewidth = 1)
  } else {
    # Use lines and ribbons for continuous variables
    p_out <- p_out +
      geom_ribbon(aes(ymin = lower, ymax = upper, fill = state), alpha = 0.2, color = NA) +
      geom_line(linewidth = 1)
    
    if (rug) {
      p_out <- p_out +
        geom_rug(data = data, aes(x = .data[[var]]), 
                 inherit.aes = FALSE, sides = "b", alpha = 0.4, color = "gray30")
    }
  }
  
  p_out <- p_out +
    labs(
      # title = "Marginal Effects on Observation Parameters",
      # subtitle = paste("Effect of", var, "on", target_par),
      x = var,
      y = paste("Estimated", target_par)
    ) +
    theme_minimal()
  
  # Add dynamic faceting if a group variable is provided
  if (!is.null(group)) {
    p_out <- p_out + facet_wrap(vars(.data[[group]]))
  }
  
  return(p_out)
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
