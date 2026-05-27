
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
                            group = NULL) { # NEW: Added group argument
  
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
      from_seq <- rep(1:n_s, times = n_s)
      to_seq <- rep(1:n_s, each = n_s)
      colnames(mat) <- paste0(from_seq, "->", to_seq)
      return(as.data.frame(mat))
    } else {
      return(as.data.frame(p))
    }
  }
  
  # No CI case
  if (!is.list(pred)) {
    # NEW: Safely bind predictions directly to the matching newdata rows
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
    
    p_out <- ggplot(long, aes(x = .data[[var]], y = mle, color = term)) +
      geom_line(linewidth = 1) +
      labs(x = var, y = what, color = if (what == "delta") "State" else "Transition") +
      theme_bw()
    
    if (!is.null(group)) {
      p_out <- p_out + facet_wrap(vars(.data[[group]]))
    }
    return(p_out)
  }
  
  # CI case: pred should have mle, lcl, ucl
  df <- bind_rows(
    lapply(names(pred), function(type) {
      # NEW: Direct column binding retains perfect row-alignment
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
  
  # Set up base plot
  p_out <- ggplot(df, aes(x = .data[[var]], y = mle, color = term, fill = term)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.2, color = NA) +
    labs(
      x = var,
      y = what,
      color = if (what == "delta") "State" else "Transition",
      fill = if (what == "delta") "State" else "Transition"
    ) +
    theme_bw()
  
  # --- NEW: Smart Faceting UI Layouts ---
  if (!is.null(group)) {
    if (what == "tpm") {
      # For TPM: Rows = From State, Columns = Season (highly structured!)
      p_out <- p_out + facet_grid(from ~ .data[[group]], 
                                  labeller = labeller(from = label_both))
    } else {
      # For Delta: Side-by-side seasonal panels
      p_out <- p_out + facet_wrap(vars(.data[[group]]))
    }
  } else if (what == "tpm") {
    p_out <- p_out + facet_wrap(~ from, labeller = labeller(from = label_both))
  }
  
  return(p_out)
}
