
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
                            rug = FALSE) {
  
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
  covs_df <- as.data.frame(covs)
  grid_df <- data.frame(x)
  names(grid_df) <- var
  
  # This creates all combinations of your covariates (including multiple seasons) and x
  newdata <- dplyr::cross_join(covs_df, grid_df)
  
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
    
    # NEW: Add rug plot layer before faceting
    if (rug) {
      p_out <- p_out + geom_rug(
        data = data,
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
  
  # NEW: Add rug plot layer before faceting
  if (rug) {
    p_out <- p_out + geom_rug(
      data = data,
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
