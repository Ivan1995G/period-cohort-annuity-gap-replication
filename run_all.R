# From the project directory: Rscript --vanilla run_all.R [--bootstrap]
source("01_models.R")
source("02_mortality.R")
source("03_sensitivity.R")
source("04_annuities.R")

analyse_population <- function(population) {
  message("Fitting ", population)
  data <- read_population(population)
  set.seed(analysis_seed)
  baseline <- fit_baseline(data$DataStMoMo, data$MorData, population)
  # Final fits continue the baseline RNG stream before additional horizon fits.
  valuation <- value_annuities(data$DataStMoMo, data$MorData, population, baseline)
  final_rng <- .Random.seed
  retirement <- retirement_gaps(data, population, valuation)
  sensitivity <- run_sensitivity(data, population, baseline)
  # Continue the final-fit seed stream for models used only by alternative ensembles.
  assign(".Random.seed", final_rng, envir = .GlobalEnv)
  alternative_gaps <- specification_gaps(data, population, valuation, sensitivity$point)
  list(baseline = baseline, annual = valuation$annual, curves = valuation$curves,
       alternative_gaps = alternative_gaps,
       retirement = retirement, sensitivity = sensitivity)
}

write_results <- function(results) {
  folder <- "results"
  dir.create(folder, showWarnings = FALSE)
  table_csv <- function(number, data) {
    write.csv(data, file.path(folder, sprintf("table_%02d.csv", number)), row.names = FALSE, na = "")
  }
  figure <- function(number, plot) {
    ggsave(file.path(folder, sprintf("figure_%02d.pdf", number)),
           plot + theme_bw(base_size = 11) + theme(legend.position = "bottom"),
           width = 10.5, height = 4.7)
  }
  # Carry the population key into the combined data before drawing any panels.
  collect <- function(get_data) {
    bind_rows(lapply(results, get_data), .id = "population") |>
      mutate(population = factor(population, populations, c("Male", "Female", "Total")))
  }
  valid <- collect(function(r) {
    status <- r$baseline$validation_status |> group_by(model) |>
      summarise(nonconverged_fits = sum(gnm_converged %in% FALSE), .groups = "drop")
    r$baseline$accuracy |> left_join(status, by = "model") |>
      mutate(eligible = model %in% r$baseline$eligible, selected = model %in% r$baseline$selected)
  })
  weights <- collect(function(r) r$baseline$weights) |>
    select(population, model, Shapley = w_shapley_mortality,
           Performance = w_perf_mortality, Equal = w_equal)
  test <- collect(function(r) r$baseline$test_accuracy)
  point <- function(field) collect(function(r)
    bind_rows(lapply(r$sensitivity$point, "[[", field)))
  annual <- collect(function(r) r$annual) |> mutate(rel_gap_pct = 100 * rel_gap)
  base <- filter(annual, stress_type == "base")
  shapley <- filter(annual, model == "Shapley")
  selected_years <- c(2020L, 2025L, 2030L, 2040L, 2050L)
  at_dates <- filter(shapley, year %in% selected_years)
  retirement <- collect(function(r) r$retirement)
  curves <- results[[1]]$curves |> filter(stress_type != "benchmark")
  rate_summary <- filter(curves, maturity %in% c(1L, 5L, 10L, 20L, 30L))
  # Overlapping baseline entries must agree across tables before any file is written.
  scores <- point("scores")
  common <- inner_join(test, filter(scores, h == 1L), by = c("population", "method"))
  central <- inner_join(filter(scores, method == "Shapley"),
                        filter(point("sensitivity"), K == 5L, temperature == 1),
                        by = c("population", "h"))
  at_67 <- inner_join(filter(retirement, retirement_age == x_ret),
                      filter(base, model == "Shapley"), by = c("population", "year"))
  stopifnot(nrow(common) == 3L * length(populations), max(abs(common$MSE.x - common$MSE.y)) < 1e-12,
            nrow(central) == 3L * length(populations), max(abs(central$MSE.x - central$MSE.y)) < 1e-12,
            nrow(at_67) == length(populations) * length(years_liability),
            max(abs(at_67$rel_gap_pct.x - at_67$rel_gap_pct.y)) < 1e-9)
  # Table 1 leaves the MSE blank for ineligible models.
  table_csv(1, valid |> transmute(population, model, MSE = ifelse(eligible, MSE, NA_real_), selected))
  table_csv(2, weights)
  table_csv(3, select(test, population, method, MSE))
  table_csv(4, filter(scores, h > 1))
  table_csv(5, point("single"))
  table_csv(6, collect(function(r) r$sensitivity$survival$scores))
  table_csv(7, filter(at_dates, stress_type == "base") |>
    select(population, year, liability_period, liability_cohort, rel_gap_pct))
  table_csv(8, retirement |> group_by(population, retirement_age) |>
    summarise(mean_rel_gap_pct = mean(rel_gap_pct), .groups = "drop"))
  table_csv(9, base |> group_by(population, model) |>
    summarise(mean_gap = mean(gap_abs), mean_rel_gap_pct = mean(rel_gap_pct),
              min_rel_gap_pct = min(rel_gap_pct), max_rel_gap_pct = max(rel_gap_pct), .groups = "drop"))
  table_csv(18, filter(at_dates, stress_type != "benchmark") |>
    select(population, scenario, year, rel_gap_pct))
  table_csv(10, filter(shapley, stress_type %in% c("base", "benchmark")) |>
    group_by(population, scenario) |> summarise(mean_rel_gap_pct = mean(rel_gap_pct), .groups = "drop"))
  table_csv(12, valid)
  table_csv(13, test)
  table_csv(14, point("weights"))
  table_csv(15, point("sensitivity"))
  table_csv(16, collect(function(r) r$sensitivity$survival$weights))
  table_csv(17, select(rate_summary, scenario, maturity, zero_rate))

  configurations <- collect(function(r) r$alternative_gaps)
  table_csv(19, configurations |> group_by(population, h) |>
    summarise(central = mean_rel_gap_pct[K == 5L & temperature == 1],
              min = min(mean_rel_gap_pct), max = max(mean_rel_gap_pct), .groups = "drop"))
  write.csv(configurations, file.path(folder, "annuity_gap_by_specification.csv"), row.names = FALSE)

  # Figures use the same population-specific values as the tables above.
  panels <- facet_wrap(~ population, scales = "free_y", nrow = 1)
  val_age <- collect(function(r)
    filter(r$baseline$validation_raw, age == x_ret) |>
      left_join(r$baseline$validation_status, by = c("year", "model")))
  observed <- distinct(val_age, population, year, m_obs)
  figure(1, ggplot(val_age, aes(year, m_hat, colour = model)) +
    geom_line() + geom_point(aes(shape = fit_admissible), size = 1.5) +
    scale_shape_manual(name = "Fit", values = c("TRUE" = 16, "FALSE" = 1),
                       labels = c("TRUE" = "Admissible", "FALSE" = "Non-convergent")) +
    geom_line(data = observed, aes(year, m_obs, linetype = "Observed"), colour = "black",
              inherit.aes = FALSE) + panels + scale_y_log10() +
    scale_x_continuous(breaks = seq(min(years_valid), max(years_valid), by = 2)) +
    labs(x = "Validation year", y = paste("Mortality at age", x_ret), colour = NULL, linetype = NULL))
  figure(2, ggplot(filter(curves, maturity <= 30), aes(maturity, 100 * zero_rate, colour = scenario_label)) +
    geom_line() + geom_point(data = rate_summary) +
    scale_x_continuous(breaks = sort(unique(rate_summary$maturity))) +
    labs(x = "Maturity (years)", y = "Zero-coupon spot rate (%)", colour = NULL))
  figure(3, ggplot(base, aes(year, rel_gap_pct, colour = model)) + geom_line() + panels +
    labs(x = "Valuation year", y = "Relative gap (%)", colour = NULL))
  figure(4, ggplot(filter(shapley, stress_type != "benchmark"),
                   aes(year, rel_gap_pct, colour = scenario_label)) + geom_line() + panels +
    labs(x = "Valuation year", y = "Relative gap (%)", colour = NULL))
  figure(6, ggplot(pivot_longer(weights, Shapley:Equal, names_to = "method", values_to = "weight"),
                   aes(model, weight, fill = method)) +
    geom_col(position = "dodge") + facet_wrap(~population, scales = "free_x", nrow = 1) +
    scale_x_discrete(guide = guide_axis(angle = 35)) +
    labs(x = NULL, y = "Validation weight", fill = NULL))
  forecasts <- collect(function(r) r$baseline$ensembles)
  age_test <- filter(forecasts, age == x_ret)
  obs_test <- distinct(age_test, population, year, m_obs)
  figure(7, ggplot(age_test, aes(year, m_hat, colour = method)) +
    geom_line() + geom_point(size = 1.4) +
    geom_line(data = obs_test, aes(year, m_obs, linetype = "Observed"), colour = "black",
              inherit.aes = FALSE) + panels + scale_y_log10() +
    scale_x_continuous(breaks = seq(min(years_test), max(years_test), by = 2)) +
    labs(x = "Test year", y = paste("Mortality at age", x_ret), colour = NULL, linetype = NULL))
  for (axis in c("age", "year")) {
    rmse <- forecasts |> group_by(population, method, .data[[axis]]) |>
      summarise(RMSE = sqrt(mean(error_m^2)), .groups = "drop")
    ticks <- if (axis == "age") seq(min(ages_fit), max(ages_fit), by = 10) else
      seq(min(years_test), max(years_test), by = 2)
    figure(if (axis == "age") 8 else 9,
           ggplot(rmse, aes(.data[[axis]], RMSE, colour = method)) + geom_line() + panels +
             scale_x_continuous(breaks = ticks) +
             labs(x = if (axis == "age") "Age" else "Test year", colour = NULL))
  }
  figure(10, ggplot(retirement, aes(year, rel_gap_pct, colour = factor(retirement_age))) +
    geom_line() + panels + labs(x = "Valuation year", y = "Relative gap (%)", colour = "Retirement age"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(!args %in% "--bootstrap")) stop("Usage: Rscript run_all.R [--bootstrap]")
  dir.create("data", showWarnings = FALSE)
  inputs <- c(file.path("data", c("Mx_1x1.txt", "Exposures_1x1.txt")), eiopa_workbook)
  if ("--bootstrap" %in% args) inputs <- c(inputs, file.path("data", "Deaths_1x1.txt"))
  if (any(!file.exists(inputs))) stop("Supply the inputs listed in README.md: ",
    paste(inputs[!file.exists(inputs)], collapse = ", "))
  results <- lapply(setNames(populations, populations), analyse_population)
  write_results(results)
  if ("--bootstrap" %in% args) {
    source("bootstrap.R")
    baseline <- bind_rows(lapply(results, function(r)
      filter(r$annual, model == "Shapley", stress_type == "base") |>
        transmute(year, gap_pct = 100 * rel_gap)), .id = "population")
    run_bootstrap(baseline = baseline)
  }
  message("Analysis complete. Files are in results/.")
}
