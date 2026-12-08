# Read an annual EIOPA zero-coupon curve from the exact workbook used in the
# paper. The workbook stores maturities in the first column and countries or
# currency areas in subsequent columns.
read_eiopa_curve <- function(workbook, sheet, country = "Euro", k_max = 33L) {
  if (!file.exists(workbook)) {
    stop("Missing EIOPA workbook: ", workbook, call. = FALSE)
  }

  raw <- readxl::read_excel(
    workbook,
    sheet = sheet,
    col_names = FALSE,
    .name_repair = "minimal"
  )
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)

  country_col <- which(as.character(raw[1, ]) == country)
  if (length(country_col) != 1L) {
    stop("Could not identify the EIOPA column for ", country, call. = FALSE)
  }

  maturity <- suppressWarnings(as.integer(raw[[1]]))
  zero_rate <- suppressWarnings(as.numeric(raw[[country_col]]))
  keep <- is.finite(maturity) & maturity >= 1L & is.finite(zero_rate)

  curve <- tibble::tibble(
    maturity = maturity[keep],
    zero_rate = zero_rate[keep]
  )

  if (!all(seq_len(k_max) %in% curve$maturity)) {
    stop("The EIOPA sheet does not contain all required maturities.", call. = FALSE)
  }

  curve[curve$maturity %in% seq_len(k_max), , drop = FALSE]
}

load_paper_discount_curves <- function(workbook, k_max, flat_rate = 0.03) {
  sheets <- c(
    eiopa_spot_no_VA = "RFR_spot_no_VA",
    eiopa_spot_no_VA_up = "Spot_NO_VA_shock_UP",
    eiopa_spot_no_VA_down = "Spot_NO_VA_shock_DOWN"
  )

  labels <- c(
    eiopa_spot_no_VA = "spot curve without VA",
    eiopa_spot_no_VA_up = "interest-rate up",
    eiopa_spot_no_VA_down = "interest-rate down"
  )

  stress <- c(
    eiopa_spot_no_VA = "base",
    eiopa_spot_no_VA_up = "up",
    eiopa_spot_no_VA_down = "down"
  )

  curves <- lapply(names(sheets), function(scenario) {
    x <- read_eiopa_curve(workbook, sheets[[scenario]], k_max = k_max)
    x$scenario <- scenario
    x$scenario_label <- labels[[scenario]]
    x$stress_type <- stress[[scenario]]
    x
  })

  flat <- tibble::tibble(
    maturity = seq_len(k_max),
    zero_rate = rep(flat_rate, k_max),
    scenario = "flat_3pct",
    scenario_label = "flat 3%",
    stress_type = "benchmark"
  )

  out <- dplyr::bind_rows(curves, list(flat))
  out$discount_factor <- (1 + out$zero_rate)^(-out$maturity)
  out
}

extract_mortality_vector <- function(mx_surface, valuation_year, x_ret,
                                     max_age, mortality_type) {
  ages_needed <- x_ret:(max_age - 1)

  if (mortality_type == "period") {
    return(as.numeric(mx_surface[as.character(ages_needed), as.character(valuation_year)]))
  }

  as.numeric(sapply(seq_along(ages_needed), function(k) {
    age_k <- ages_needed[k]
    year_k <- valuation_year + k - 1
    mx_surface[as.character(age_k), as.character(year_k)]
  }))
}

annuity_metrics_zero_curve <- function(mx_surface, valuation_year, x_ret,
                                       max_age, discount_curve,
                                       benefit = 1,
                                       mortality_type = c("period", "cohort")) {
  mortality_type <- match.arg(mortality_type)

  k_vec <- seq_len(max_age - x_ret)
  dc <- discount_curve |>
    dplyr::filter(.data$maturity %in% k_vec) |>
    dplyr::arrange(.data$maturity)

  if (nrow(dc) != length(k_vec)) {
    stop("The discount curve must contain all annual maturities 1,...,max_age-x_ret.")
  }

  m_vec <- extract_mortality_vector(
    mx_surface = mx_surface,
    valuation_year = valuation_year,
    x_ret = x_ret,
    max_age = max_age,
    mortality_type = mortality_type
  )

  if (any(!is.finite(m_vec) | m_vec <= 0)) {
    return(list(value = NA_real_))
  }

  survival <- exp(-cumsum(m_vec))
  pv_contrib <- benefit * dc$discount_factor * survival

  list(
    value = sum(pv_contrib),
    survival = survival,
    pv_contrib = pv_contrib
  )
}

value_annuities <- function(DataStMoMo, MorData, sex_series, baseline) {
  selected_players <- baseline$selected
  w_sh_mort <- with(baseline$weights, setNames(w_shapley_mortality, model))
  max_age_liability <- max(ages_fit)
  forecast_end_liability <- max(years_liability) + (max_age_liability - x_ret)
  final_fit_years <- years_start:max(years_test)
  max_k_liability <- max_age_liability - x_ret

  # EIOPA zero-coupon curves

  discount_curve_panel <- load_paper_discount_curves(
    workbook = eiopa_workbook,
    k_max = max_k_liability,
    flat_rate = flat_rate
  ) |>
    dplyr::mutate(
      discount_level = dplyr::case_when(
        .data$scenario == "eiopa_spot_no_VA" ~ "Base",
        .data$scenario == "flat_3pct" ~ "Benchmark",
        TRUE ~ "Stress"
      )
    ) |>
    dplyr::select(
      discount_level, scenario, scenario_label, stress_type,
      maturity, zero_rate, discount_factor
    ) |>
    dplyr::arrange(.data$discount_level, .data$scenario, .data$maturity)

  discount_scenarios <- discount_curve_panel |>
    dplyr::distinct(
      .data$discount_level,
      .data$scenario,
      .data$scenario_label,
      .data$stress_type
    ) |>
    dplyr::arrange(.data$discount_level, .data$scenario)

  liability_outputs <- list()

  for (mn in selected_players) {
    cat("[LIABILITY FORECAST] model =", mn, "\n")

    liability_outputs[[mn]] <- tryCatch(
      fit_and_forecast_model(
        spec              = models[[mn]],
        DataStMoMo        = DataStMoMo,
        MorData           = MorData,
        sex_series        = sex_series,
        ages_fit          = ages_fit,
        fit_years         = final_fit_years,
        forecast_end_year = forecast_end_liability,
        model_name        = mn
      ),
      error = function(e) {
        warning(paste("Liability forecast failed:", mn, "|", e$message))
        NULL
      }
    )
  }

  liability_mx_list <- lapply(selected_players, function(mn) {
    obj <- liability_outputs[[mn]]

    if (is.null(obj) || is.null(obj$mx_fc)) return(NULL)
    if (!fit_status_for_ensemble(obj)$admissible) {
      warning(paste("Model removed from liability analysis after nonconverged fit:", mn))
      return(NULL)
    }

    mx_tmp <- obj$mx_fc[
      as.character(ages_fit),
      as.character(min(years_liability):forecast_end_liability),
      drop = FALSE
    ]

    ## Reject models whose forecast mortality surface contains non-positive
    ## or non-finite entries. Use na.rm = TRUE to avoid propagating NAs
    ## through the any() call: if na.rm = FALSE and the vector contains
    ## only NA values, any() would return NA rather than FALSE.
    if (any(!is.finite(mx_tmp) | mx_tmp <= 0, na.rm = TRUE)) {
      warning(paste("Model removed from liability analysis due to invalid mx:", mn))
      return(NULL)
    }

    mx_tmp
  })

  names(liability_mx_list) <- selected_players
  liability_mx_list <- liability_mx_list[!sapply(liability_mx_list, is.null)]

  if (length(intersect(selected_players, names(liability_mx_list))) < 2) {
    stop("Insufficient selected models available for the Shapley liability ensemble.")
  }

  w_sh_liability <- w_sh_mort[names(liability_mx_list)]
  w_sh_liability <- w_sh_liability / sum(w_sh_liability)

  liability_mx_list[["Shapley"]] <- combine_mx_surfaces(
    mx_list = liability_mx_list,
    weights = w_sh_liability
  )

  # Annual valuations

  liability_table <- purrr::imap_dfr(liability_mx_list, function(mx_surface, mn) {
    purrr::map_dfr(seq_len(nrow(discount_scenarios)), function(ii) {
      sc <- discount_scenarios[ii, ]

      discount_curve <- discount_curve_panel |>
        dplyr::filter(.data$scenario == sc$scenario) |>
        dplyr::arrange(.data$maturity)

      purrr::map_dfr(years_liability, function(tt) {
        metrics_period <- annuity_metrics_zero_curve(
          mx_surface = mx_surface,
          valuation_year = tt,
          x_ret = x_ret,
          max_age = max_age_liability,
          discount_curve = discount_curve,
          benefit = benefit_annual,
          mortality_type = "period"
        )

        metrics_cohort <- annuity_metrics_zero_curve(
          mx_surface = mx_surface,
          valuation_year = tt,
          x_ret = x_ret,
          max_age = max_age_liability,
          discount_curve = discount_curve,
          benefit = benefit_annual,
          mortality_type = "cohort"
        )

        tibble::tibble(
          model = mn,
          discount_level = sc$discount_level,
          scenario = sc$scenario,
          scenario_label = sc$scenario_label,
          stress_type = sc$stress_type,
          year = tt,
          liability_period = metrics_period$value,
          liability_cohort = metrics_cohort$value,
          gap_abs = metrics_cohort$value - metrics_period$value,
          rel_gap = (metrics_cohort$value - metrics_period$value) / metrics_period$value,
          correction_factor = metrics_period$value / metrics_cohort$value
        )
      })
    })
  })

  list(annual = liability_table, curves = discount_curve_panel,
       fits = liability_outputs, surfaces = liability_mx_list, weights = w_sh_liability)
}

# Only the tail required at retirement age 65 extends beyond the baseline surface.
# Preserve the fitted 2020–2083 cells, including the horizon-dependent CP-spline fit.
retirement_gaps <- function(data, population, valuation) {
  end <- max(years_liability) + max(ages_fit) - min(retirement_ages)
  base <- valuation$surfaces$Shapley
  first_extra <- max(as.integer(colnames(base))) + 1L
  if (first_extra <= end) {
    forecast_years <- (max(years_test) + 1L):end
    tails <- lapply(names(valuation$weights), function(model) {
      spec <- models[[model]]
      fit <- valuation$fits[[model]]$fit
      mx <- switch(spec$type,
        stmomo = extract_forecast_matrix(forecast(fit, h = length(forecast_years)),
                                         ages_fit, forecast_years),
        hu = clean_mx(forecast(fit, h = length(forecast_years))$rate[[population]]),
        cpspline = fit_and_forecast_model(spec, data$DataStMoMo, data$MorData, population,
                       ages_fit, years_start:max(years_test), end, model)$mx_fc)
      mx[as.character(ages_fit), as.character(first_extra:end), drop = FALSE]
    })
    names(tails) <- names(valuation$weights)
    base <- cbind(base, combine_mx_surfaces(tails, valuation$weights))
  }
  curve <- load_paper_discount_curves(eiopa_workbook, max(ages_fit) - min(retirement_ages),
                                      flat_rate) |> filter(stress_type == "base")
  results <- expand_grid(year = years_liability, retirement_age = retirement_ages)
  for (type in c("period", "cohort")) {
    results[[type]] <- mapply(function(year, age)
      annuity_metrics_zero_curve(base, year, age, max(ages_fit), curve,
                                 benefit_annual, type)$value,
      results$year, results$retirement_age)
  }
  stopifnot(all(is.finite(results$cohort)), all(is.finite(results$period)))
  results |> mutate(rel_gap_pct = 100 * (cohort / period - 1))
}

# Apply each validation-based ensemble to the same set of full-history projections.
specification_gaps <- function(data, population, valuation, point) {
  configurations <- bind_rows(lapply(point, "[[", "configuration_weights"))
  surfaces <- valuation$surfaces
  reference <- surfaces[["Shapley"]]
  last_year <- max(as.integer(colnames(reference)))
  for (model in setdiff(unique(configurations$model), names(surfaces))) {
    fit <- fit_and_forecast_model(models[[model]], data$DataStMoMo, data$MorData, population,
                                  ages_fit, years_start:max(years_test), last_year, model)
    if (!fit_status_for_ensemble(fit)$admissible)
      stop("Inadmissible full-history projection for ", population, " / ", model)
    surfaces[[model]] <- fit$mx_fc[rownames(reference), colnames(reference), drop = FALSE]
  }
  used <- surfaces[unique(configurations$model)]
  if (!all(vapply(used, function(mx) all(is.finite(mx) & mx > 0), logical(1))))
    stop("Incomplete full-history mortality projections for ", population)
  curve <- filter(valuation$curves, stress_type == "base")
  grid <- configurations |> distinct(h, K, temperature)
  means <- vapply(seq_len(nrow(grid)), function(i) {
    w <- configurations[configurations$h == grid$h[i] & configurations$K == grid$K[i] &
                          configurations$temperature == grid$temperature[i], ]
    mx <- combine_mx_surfaces(surfaces, setNames(w$weight, w$model))
    gaps <- vapply(years_liability, function(year) {
      annuity <- function(type)
        annuity_metrics_zero_curve(mx, year, x_ret, max(ages_fit), curve, benefit_annual, type)$value
      100 * (annuity("cohort") / annuity("period") - 1)
    }, numeric(1))
    mean(gaps)
  }, numeric(1))
  grid$mean_rel_gap_pct <- means
  central <- filter(grid, h == 1L, K == 5L, temperature == 1)$mean_rel_gap_pct
  baseline <- filter(valuation$annual, model == "Shapley", stress_type == "base")
  stopifnot(nrow(grid) == 27L, length(central) == 1L, all(is.finite(means)),
            abs(central - 100 * mean(baseline$rel_gap)) < 1e-8)
  grid
}
