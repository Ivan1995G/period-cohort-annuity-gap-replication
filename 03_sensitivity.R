# Exact-horizon mortality forecasts and five-year cohort survival.
# Replay each one-year random start. For additional test fits use its model/origin seed.
forecast_paths <- function(data, population, baseline, h, split, candidates) {
  origins <- if (split == "validation") (min(years_valid) - 1L):(max(years_valid) - h) else
    (min(years_test) - 1L):(max(years_test) - h)
  rows <- list()
  for (origin in origins) for (model in candidates) {
    seed <- baseline$rng[[split]][[as.character(origin + 1L)]][[model]]
    if (is.null(seed)) {
      derived <- (as.double(analysis_seed) + 100000 + 101 * origin +
                    1009 * match(model, model_names)) %% .Machine$integer.max
      set.seed(as.integer(derived))
    } else {
      assign(".Random.seed", seed, envir = .GlobalEnv)
    }
    fit <- tryCatch(fit_and_forecast_model(models[[model]], data$DataStMoMo,
      data$MorData, population, ages_fit, years_start:origin, origin + h, model),
      error = function(e) {message(model, " at ", origin, ": ", conditionMessage(e)); NULL})
    if (!fit_status_for_ensemble(fit)$admissible) next
    block <- surface_to_panel(fit$mx_fc, model) |> rename(m_hat = m)
    block$origin <- origin
    rows[[length(rows) + 1L]] <- block
  }
  bind_rows(rows)
}

# Build the complete target grid first. A missing forecast stays visible as NA.
point_grid <- function(paths, observations, origins, h) {
  predicted <- paths |> filter(year == origin + h) |>
    select(year, age, model, m_hat) |> pivot_wider(names_from = model, values_from = m_hat)
  grid <- expand_grid(year = origins + h, age = ages_fit) |>
    left_join(observations, by = c("year", "age")) |>
    left_join(predicted, by = c("year", "age"))
  for (model in setdiff(model_names, names(grid))) grid[[model]] <- NA_real_
  stopifnot(nrow(grid) == length(origins) * length(ages_fit), all(is.finite(grid$m_obs)))
  grid
}

complete_models <- function(grid) {
  present <- intersect(model_names, names(grid))
  present[vapply(grid[present], function(x) all(is.finite(x) & x > 0), logical(1))]
}

point_scores <- function(validation, test, h) {
  mse <- function(grid, model) mean((grid[[model]] - grid$m_obs)^2)
  eligible <- complete_models(validation)
  ranking <- eligible[order(vapply(eligible, function(m) mse(validation, m), numeric(1)), eligible)]
  if (length(ranking) < 7L) stop("Fewer than seven eligible models at h = ", h)
  if (!all(head(ranking, 7L) %in% complete_models(test))) stop("Incomplete test grid at h = ", h)
  top <- head(ranking, n_best_models)
  w <- list(Shapley = compute_shapley_weights_mortality(validation, top)$weights,
            Performance = compute_performance_weights_mortality(validation, top)$weights,
            Equal = setNames(rep(1 / length(top), length(top)), top))
  ensemble_mse <- function(weights) {
    pred <- as.vector(as.matrix(test[names(weights)]) %*% weights)
    mean((pred - test$m_obs)^2)
  }
  scores <- data.frame(h, method = names(w), MSE = vapply(w, ensemble_mse, numeric(1)),
                       n = nrow(test), row.names = NULL)
  singles <- intersect(eligible, complete_models(test))
  best <- singles[which.min(vapply(singles, function(m) mse(test, m), numeric(1)))]
  comparison <- data.frame(h, Shapley = ensemble_mse(w$Shapley), validation_model = top[1],
    validation_selected_test_MSE = mse(test, top[1]), ex_post_model = best,
    ex_post_test_MSE = mse(test, best), n = nrow(test))
  # Both forecast loss and annuity valuation use these validation weights.
  configuration_weights <- bind_rows(lapply(c(3L, 5L, 7L), function(K) {
    players <- head(ranking, K)
    phi <- compute_shapley_weights_mortality(validation, players)$phi[players]
    z <- if (sd(phi) > 0) as.numeric(scale(phi)) else rep(0, K)
    bind_rows(lapply(c(0.5, 1, 2), function(tau) {
      weight <- exp((z - max(z)) / tau)
      data.frame(h, K, temperature = tau, model = players, weight = weight / sum(weight))
    }))
  }))
  sensitivity <- configuration_weights |> group_by(h, K, temperature) |>
    summarise(MSE = ensemble_mse(setNames(weight, model)), .groups = "drop")
  list(weights = data.frame(h, model = names(w$Shapley), weight = unname(w$Shapley)),
       scores = scores, single = comparison, sensitivity = sensitivity,
       configuration_weights = configuration_weights)
}

# Each column represents one cohort. The five rows follow its age/year diagonal.
survival_grid <- function(paths, observed, origins) {
  h <- 5L
  diagonal <- expand_grid(origin = origins, x = min(ages_fit):(max(ages_fit) - h + 1L),
                          k = seq_len(h)) |>
    mutate(year = origin + k, age = x + k - 1L)
  wide <- paths |> select(origin, year, age, model, m_hat) |>
    pivot_wider(names_from = model, values_from = m_hat)
  grid <- diagonal |> left_join(observed, by = c("year", "age")) |>
    left_join(wide, by = c("origin", "year", "age")) |> arrange(origin, x, k)
  stopifnot(nrow(grid) == nrow(diagonal), all(is.finite(grid$m_obs) & grid$m_obs > 0))
  grid
}

survival_scores <- function(validation, test, h1, h5) {
  H <- 5L
  survival <- function(m) exp(-colSums(matrix(m, nrow = H)))
  loss <- function(grid, m) mean((survival(m) - survival(grid$m_obs))^2)
  candidates <- intersect(model_names, names(validation))
  candidates <- candidates[vapply(validation[candidates], function(m)
    all(is.finite(m) & m > 0), logical(1))]
  if (length(candidates) < n_best_models) stop("Insufficient eligible survival models")
  ranking <- candidates[order(vapply(candidates, function(m)
    loss(validation, validation[[m]]), numeric(1)))]
  top <- head(ranking, n_best_models)
  observed <- survival(validation$m_obs)
  values <- list(EMPTY = -mean((observed - mean(observed))^2))
  for (coalition in all_nonempty_coalitions(top)) {
    values[[coalition_key(coalition)]] <- -loss(validation, rowMeans(validation[coalition]))
  }
  phi <- compute_shapley_exact(values, top)
  z <- if (sd(phi) > 0) as.numeric(scale(phi)) else rep(0, length(top))
  weights <- setNames(exp(z - max(z)), top)
  weights <- weights / sum(weights)
  methods <- list(mortality_h1 = setNames(h1$weight, h1$model),
                  mortality_h5 = setNames(h5$weight, h5$model),
                  survival_l5 = weights, single_survival_l5 = setNames(1, top[1]))
  used <- unique(unlist(lapply(methods, names)))
  stopifnot(all(used %in% names(test)), all(is.finite(as.matrix(test[used])) & as.matrix(test[used]) > 0))
  mse <- vapply(methods, function(w) loss(test, as.vector(as.matrix(test[names(w)]) %*% w)), numeric(1))
  list(scores = data.frame(method = names(mse), MSE = unname(mse), n = nrow(test) / H),
       weights = data.frame(model = top, weight = unname(weights)))
}

run_sensitivity <- function(data, population, baseline) {
  horizons <- c(1L, 3L, 5L)
  observed <- surface_to_panel(get_observed_mx_surface(data$DataStMoMo, ages_fit,
                           min(years_valid):max(years_test))) |> rename(m_obs = m)
  scores <- list()
  for (h in horizons) {
    message(population, ", h = ", h)
    ov <- (min(years_valid) - 1L):(max(years_valid) - h)
    ot <- (min(years_test) - 1L):(max(years_test) - h)
    if (h == 1L) {
      validation <- mutate(baseline$validation, origin = year - 1L)
    } else {
      validation <- forecast_paths(data, population, baseline, h, "validation", model_names)
    }
    valid_grid <- point_grid(validation, observed, ov, h)
    candidates <- complete_models(valid_grid)
    if (h == 5L) {
      valid_survival <- survival_grid(validation, observed, ov)
      candidates <- union(candidates, complete_models(valid_survival))
    }
    # The test set never determines model eligibility or weights.
    if (h == 1L) {
      extra <- setdiff(candidates, baseline$selected)
      test <- bind_rows(mutate(baseline$test, origin = year - 1L),
                        forecast_paths(data, population, baseline, h, "test", extra))
    } else {
      test <- forecast_paths(data, population, baseline, h, "test", candidates)
    }
    scores[[as.character(h)]] <- point_scores(valid_grid, point_grid(test, observed, ot, h), h)
    if (h == 5L) {
      survival <- survival_scores(valid_survival, survival_grid(test, observed, ot),
                                  scores[["1"]]$weights, scores[["5"]]$weights)
    }
  }
  list(point = scores, survival = survival)
}
