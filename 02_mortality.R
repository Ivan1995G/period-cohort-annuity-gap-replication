# Rolling validation, model selection and independent one-year tests.
loss_mse <- function(y_hat, y_true) {
  mean((y_hat - y_true)^2, na.rm = TRUE)
}

coalition_key <- function(S) {
  if (length(S) == 0) return("EMPTY")
  paste(sort(S), collapse = "|")
}

all_nonempty_coalitions <- function(players) {
  out <- list()
  idx <- 1L

  for (s in seq_along(players)) {
    cmb <- combn(players, s, simplify = FALSE)

    for (cc in cmb) {
      out[[idx]] <- cc
      idx <- idx + 1L
    }
  }

  out
}

compute_shapley_exact <- function(v_map, players) {
  n <- length(players)
  phi <- setNames(numeric(n), players)

  for (i in players) {
    others <- setdiff(players, i)

    for (k in 0:length(others)) {
      subsets <- if (k == 0) {
        list(character(0))
      } else {
        combn(others, k, simplify = FALSE)
      }

      for (S in subsets) {
        key_S  <- coalition_key(S)
        key_Si <- coalition_key(c(S, i))

        weight <- factorial(length(S)) *
          factorial(n - length(S) - 1) /
          factorial(n)

        phi[i] <- phi[i] +
          weight * (v_map[[key_Si]] - v_map[[key_S]])
      }
    }
  }

  phi
}

compute_performance_weights_mortality <- function(validation_wide, players) {
  mse_vec <- sapply(players, function(mn) {
    loss_mse(
      y_hat  = validation_wide[[mn]],
      y_true = validation_wide$m_obs
    )
  })

  xi <- mse_vec / max(mse_vec)

  w <- exp(-xi)
  w <- w / sum(w)
  names(w) <- players

  list(
    mse = mse_vec,
    xi = xi,
    weights = w
  )
}

compute_shapley_weights_mortality <- function(validation_wide, players) {
  y_true <- validation_wide$m_obs
  coalitions <- all_nonempty_coalitions(players)

  v_map <- list()

  v_map[["EMPTY"]] <- -loss_mse(
    y_hat  = rep(mean(y_true, na.rm = TRUE), length(y_true)),
    y_true = y_true
  )

  for (S in coalitions) {
    y_hat_S <- rowMeans(as.matrix(validation_wide[, S, drop = FALSE]))
    v_map[[coalition_key(S)]] <- -loss_mse(y_hat_S, y_true)
  }

  phi <- compute_shapley_exact(v_map, players)

  if (!is.finite(sd(phi)) || sd(phi) == 0) {
    w <- rep(1 / length(phi), length(phi))
    names(w) <- names(phi)
  } else {
    z <- (phi - mean(phi)) / sd(phi)
    z <- z - max(z)

    w <- exp(z) / sum(exp(z))
    names(w) <- names(phi)
  }

  list(
    phi = phi,
    weights = w,
    value_map = v_map
  )
}

# Rolling one-year forecasts

fit_status_for_ensemble <- function(result) {
  if (is.null(result) || is.null(result$mx_fc))
    return(list(returned = FALSE, converged = FALSE, admissible = FALSE))
  gnm_fit <- result$fit$fittingModel
  ## StMoMo stores the actual gnm optimizer status here. Other model
  ## families do not expose this flag and remain subject to forecast checks.
  converged <- if (is.null(gnm_fit$converged)) NA else isTRUE(gnm_fit$converged)
  list(returned = TRUE, converged = converged,
       admissible = !identical(converged, FALSE))
}

compute_rolling_one_step <- function(years_eval,
                                     models,
                                     model_names,
                                     DataStMoMo,
                                     MorData,
                                     sex_series,
                                     ages_fit,
                                     years_start,
                                     label = "VALIDATION") {
  rng_states <- list()
  raw <- list()
  status_rows <- list()
  index <- 0L
  for (yr in years_eval) {
    key <- as.character(yr)
    rng_states[[key]] <- list()
    for (mn in model_names) {
      message(label, " ", yr, ", ", mn)
      rng_states[[key]][[mn]] <- get(".Random.seed", envir = .GlobalEnv)
      fit <- tryCatch(
        fit_and_forecast_model(models[[mn]], DataStMoMo, MorData, sex_series,
                               ages_fit, years_start:(yr - 1L), yr, mn),
        error = function(e) { warning(mn, " in ", yr, ": ", conditionMessage(e)); NULL })
      status <- fit_status_for_ensemble(fit)
      index <- index + 1L
      status_rows[[index]] <- tibble(year = yr, model = mn, fit_returned = status$returned,
                         gnm_converged = status$converged, fit_admissible = status$admissible)
      # Keep the forecasts and convergence status for the validation and test tables.
      if (status$returned) raw[[index]] <- surface_to_panel(fit$mx_fc, mn)
    }
  }
  fit_status <- bind_rows(status_rows)
  raw_prediction_panel <- bind_rows(raw) |> rename(m_hat = m)

  prediction_panel <- raw_prediction_panel |>
    dplyr::left_join(fit_status |> dplyr::select(year, model, fit_admissible),
                     by = c("year", "model")) |>
    dplyr::filter(fit_admissible) |>
    dplyr::select(-fit_admissible)

  list(
    prediction_panel = prediction_panel,
    raw_prediction_panel = raw_prediction_panel,
    fit_status = fit_status,
    rng_states = rng_states
  )
}

make_accuracy_table <- function(panel, model_col = "model") {
  panel |>
    dplyr::group_by(.data[[model_col]]) |>
    dplyr::summarise(
      MSE = mean(error_m^2, na.rm = TRUE),
      RMSE = sqrt(mean(error_m^2, na.rm = TRUE)),
      MAE = mean(abs(error_m), na.rm = TRUE),
      Bias = mean(error_m, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::arrange(MSE)
}
make_ensemble_panel <- function(wide_df, weights, method_name) {
  players <- names(weights)
  y_hat <- as.numeric(as.matrix(wide_df[, players, drop = FALSE]) %*% weights)

  tibble::tibble(
    year = wide_df$year,
    age = wide_df$age,
    m_obs = wide_df$m_obs,
    m_hat = y_hat,
    method = method_name
  ) |>
    dplyr::mutate(
      error_m = m_hat - m_obs,
      sq_error = error_m^2,
      abs_error = abs(error_m)
    )
}

fit_baseline <- function(DataStMoMo, MorData, sex_series) {
  mx_obs_validation <- get_observed_mx_surface(
    DataStMoMo = DataStMoMo,
    ages_fit   = ages_fit,
    years_vec  = years_valid
  )

  validation_observed_panel <- surface_to_panel(mx_obs_validation) |>
    dplyr::rename(m_obs = m)

  validation_roll <- compute_rolling_one_step(
    years_eval  = years_valid,
    models      = models,
    model_names = model_names,
    DataStMoMo  = DataStMoMo,
    MorData     = MorData,
    sex_series  = sex_series,
    ages_fit    = ages_fit,
    years_start = years_start,
    label       = "VALIDATION"
  )

  validation_prediction_panel <- validation_roll$prediction_panel
  validation_prediction_panel_raw <- validation_roll$raw_prediction_panel

  # Table 12 describes all returned fits, including non-converged RH fits.
  # Table 1 and selection require an admissible validation series.
  validation_mortality_panel_raw <- validation_prediction_panel_raw |>
    dplyr::left_join(validation_observed_panel, by = c("year", "age")) |>
    dplyr::filter(is.finite(m_hat), is.finite(m_obs), m_hat > 0, m_obs > 0) |>
    dplyr::mutate(error_m = m_hat - m_obs)

  validation_mortality_panel <- validation_prediction_panel |>
    dplyr::left_join(validation_observed_panel, by = c("year", "age")) |>
    dplyr::filter(
      is.finite(m_hat), is.finite(m_obs),
      m_hat > 0, m_obs > 0
    ) |>
    dplyr::mutate(
      error_m = m_hat - m_obs
    )

  validation_mortality_wide <- validation_mortality_panel |>
    dplyr::select(year, age, model, m_hat, m_obs) |>
    tidyr::pivot_wider(names_from = model, values_from = m_hat) |>
    dplyr::arrange(year, age)

  valid_players <- model_names[
    model_names %in% names(validation_mortality_wide) &
      sapply(model_names, function(mn) {
        all(is.finite(validation_mortality_wide[[mn]]))
      })
  ]

  validation_mortality_wide_complete <- validation_mortality_wide |>
    dplyr::select(year, age, m_obs, dplyr::all_of(valid_players)) |>
    dplyr::filter(is.finite(m_obs), m_obs > 0) |>
    dplyr::filter(
      dplyr::if_all(dplyr::all_of(valid_players), ~ is.finite(.x) & .x > 0)
    )

  if (length(valid_players) < n_best_models) {
    stop("Fewer valid models than n_best_models are available.")
  }

  table_validation_model_accuracy <- validation_mortality_panel_raw |>
    make_accuracy_table(model_col = "model")

  selected_players <- table_validation_model_accuracy |>
    dplyr::filter(model %in% valid_players) |>
    dplyr::slice_head(n = n_best_models) |>
    dplyr::pull(model)

  validation_mortality_wide_selected <- validation_mortality_wide_complete |>
    dplyr::select(year, age, m_obs, dplyr::all_of(selected_players))

  shapley_mort_out <- compute_shapley_weights_mortality(
    validation_mortality_wide_selected,
    selected_players
  )

  perf_mort_out <- compute_performance_weights_mortality(
    validation_mortality_wide_selected,
    selected_players
  )

  w_sh_mort <- shapley_mort_out$weights
  w_perf_mort <- perf_mort_out$weights
  w_ew_mort <- setNames(rep(1 / length(selected_players), length(selected_players)), selected_players)

  weights_mortality_table <- tibble::tibble(
    model = selected_players,
    MSE_mortality_valid = as.numeric(perf_mort_out$mse[selected_players]),
    phi_shapley_mortality = as.numeric(shapley_mort_out$phi[selected_players]),
    w_shapley_mortality = as.numeric(w_sh_mort[selected_players]),
    w_perf_mortality = as.numeric(w_perf_mort[selected_players]),
    w_equal = as.numeric(w_ew_mort[selected_players])
  ) |>
    dplyr::arrange(dplyr::desc(w_shapley_mortality))

  mx_obs_test <- get_observed_mx_surface(
    DataStMoMo = DataStMoMo,
    ages_fit   = ages_fit,
    years_vec  = years_test
  )

  test_observed_panel <- surface_to_panel(mx_obs_test) |>
    dplyr::rename(m_obs = m)

  test_roll <- compute_rolling_one_step(
    years_eval  = years_test,
    models      = models,
    model_names = selected_players,
    DataStMoMo  = DataStMoMo,
    MorData     = MorData,
    sex_series  = sex_series,
    ages_fit    = ages_fit,
    years_start = years_start,
    label       = "TEST"
  )

  test_prediction_panel <- test_roll$prediction_panel

  test_mortality_panel <- test_prediction_panel |>
    dplyr::left_join(test_observed_panel, by = c("year", "age")) |>
    dplyr::filter(
      model %in% selected_players,
      is.finite(m_hat), is.finite(m_obs),
      m_hat > 0, m_obs > 0
    ) |>
    dplyr::mutate(
      error_m = m_hat - m_obs
    )

  test_mortality_wide <- test_mortality_panel |>
    dplyr::select(year, age, model, m_hat, m_obs) |>
    tidyr::pivot_wider(names_from = model, values_from = m_hat) |>
    dplyr::arrange(year, age) |>
    dplyr::select(year, age, m_obs, dplyr::all_of(selected_players)) |>
    dplyr::filter(is.finite(m_obs), m_obs > 0) |>
    dplyr::filter(
      dplyr::if_all(dplyr::all_of(selected_players), ~ is.finite(.x) & .x > 0)
    )

  test_ensemble_panel <- dplyr::bind_rows(
    make_ensemble_panel(test_mortality_wide, w_sh_mort, "Shapley"),
    make_ensemble_panel(test_mortality_wide, w_perf_mort, "Performance"),
    make_ensemble_panel(test_mortality_wide, w_ew_mort, "Equal")
  )

  table_test_ensemble_accuracy <- test_ensemble_panel |>
    make_accuracy_table(model_col = "method")

  return(list(selected = selected_players, weights = weights_mortality_table,
    validation = validation_mortality_panel, validation_raw = validation_mortality_panel_raw,
    test = test_mortality_panel, ensembles = test_ensemble_panel,
    accuracy = table_validation_model_accuracy, eligible = valid_players,
    test_accuracy = table_test_ensemble_accuracy, validation_status = validation_roll$fit_status,
    rng = list(validation = validation_roll$rng_states, test = test_roll$rng_states)))
}
