# Full-pipeline Poisson bootstrap. The data draw and fit have separate seeds.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
source("01_models.R")
source("02_mortality.R")
source("04_annuities.R")

bootstrap_size <- 1000L
master_seed <- 20261003L
cfg <- list(master_seed = master_seed, analysis_seed = analysis_seed,
            populations = populations, deaths_file = file.path("data", "Deaths_1x1.txt"))

fpb_data_seed <- function(cfg, id, population) {
  p <- match(population, cfg$populations)
  stopifnot(!is.na(p), id >= 1L)
  as.integer(cfg$master_seed + (as.integer(id) - 1L) * length(cfg$populations) + p - 1L)
}
fpb_load_env <- function(population) {
  e <- list2env(read_population(population), parent = environment(fpb_load_env))
  e$sex_series <- population
  e$analysis_seed <- analysis_seed
  e$ages_fit <- ages_fit
  e$years_start <- years_start
  e$years_test <- years_test
  e
}

fpb_grid <- function(env) {
  list(ages = as.integer(env$ages_fit),
       years = as.integer(env$years_start:max(env$years_test)))
}

fpb_read_deaths <- function(env, cfg) {
  d <- HMDHFDplus::readHMD(cfg$deaths_file, fixup = TRUE)
  g <- fpb_grid(env)
  col <- c(male = "Male", female = "Female", total = "Total")[[env$sex_series]]
  D <- matrix(NA_real_, length(g$ages), length(g$years),
              dimnames = list(as.character(g$ages), as.character(g$years)))
  keep <- d$Year %in% g$years & d$Age %in% g$ages
  D[cbind(match(d$Age[keep], g$ages), match(d$Year[keep], g$years))] <- d[[col]][keep]
  stopifnot(all(is.finite(D)), all(D >= 0))
  D
}

fpb_draw_deaths <- function(D_obs, data_seed) {
  set.seed(data_seed)
  matrix(stats::rpois(length(D_obs), lambda = as.numeric(D_obs)),
         nrow = nrow(D_obs), ncol = ncol(D_obs), dimnames = dimnames(D_obs))
}

# Update deaths and HU rates on the bootstrap grid.
## DataStMoMo$Dxt (StMoMo models, CPSPLINE, observed validation/test rates) and
## MorData$rate (HU). Exposures are left untouched.
fpb_apply_deaths <- function(env, D) {
  ia <- match(as.integer(rownames(D)), env$DataStMoMo$ages)
  iy <- match(as.integer(colnames(D)), env$DataStMoMo$years)
  ma <- match(as.integer(rownames(D)), env$MorData$age)
  my <- match(as.integer(colnames(D)), env$MorData$year)
  stopifnot(!anyNA(c(ia, iy, ma, my)))
  E_st <- env$DataStMoMo$Ext[ia, iy, drop = FALSE]
  E_md <- env$MorData$pop[[env$sex_series]][ma, my, drop = FALSE]
  stopifnot(isTRUE(all.equal(unname(E_st), unname(E_md), tolerance = 0)), all(E_st > 0))
  env$DataStMoMo$Dxt[ia, iy] <- D
  env$MorData$rate[[env$sex_series]][ma, my] <- unname(D) / unname(E_md)
  invisible(TRUE)
}

# Identify numerical constraint errors reported during model estimation.
with_fit_diagnostics <- function(expr, insufficient_models) {
  link_error <- "The parameter transformation function does not preserve the fitted rates."
  diagnostic <- NA_character_
  tryCatch(withCallingHandlers(expr, warning = function(w) {
    msg <- conditionMessage(w)
    if (is.na(diagnostic) && grepl(link_error, msg, fixed = TRUE)) diagnostic <<- trimws(msg)
  }), error = function(e) {
    msg <- conditionMessage(e)
    if (grepl(link_error, msg, fixed = TRUE)) diagnostic <- trimws(msg)
    else if (!identical(msg, insufficient_models) || is.na(diagnostic)) stop(e)
    stop(errorCondition(msg, class = "bootstrap_link_error", diagnostic = diagnostic))
  })
}

# Selection and valuation use the analysis seed for every sample.
fpb_run_one <- function(population, id = NA_integer_, observed = FALSE) {
  env <- fpb_load_env(population)
  if (!observed) {
    counts <- fpb_read_deaths(env, cfg)
    data_seed <- fpb_data_seed(cfg, id, population)
    simulated <- fpb_draw_deaths(counts, data_seed)
    fpb_apply_deaths(env, simulated)
  }
  set.seed(env$analysis_seed)
  b <- with_fit_diagnostics(fit_baseline(env$DataStMoMo, env$MorData, population),
                            "Fewer valid models than n_best_models are available.")
  a <- with_fit_diagnostics(value_annuities(env$DataStMoMo, env$MorData, population, b),
                            "Insufficient selected models available for the Shapley liability ensemble.")
  annual <- subset(a$annual, scenario == "eiopa_spot_no_VA" & model == "Shapley")
  stopifnot(identical(sort(annual$year), years_liability), all(is.finite(annual$rel_gap)))
  rows <- data.frame(population, id, year = annual$year, rel_gap = annual$rel_gap)
  if (observed) return(transform(rows, gap_pct = 100 * rel_gap))
  w <- setNames(b$weights$w_shapley_mortality, b$weights$model)
  chosen <- model_names %in% names(w)
  weights <- data.frame(population, id, model = model_names, selected = chosen, weight = 0)
  weights$weight[chosen] <- unname(w[model_names[chosen]])
  list(annual = rows, selected = paste(sort(names(w)), collapse = "|"), weights = weights)
}

# Check invariance of fitted log rates relative to the scale of the predictor.
with_scaled_link_check <- function(expr) {
  if (as.character(packageVersion("StMoMo")) != "0.4.1.9000")
    stop("The bootstrap requires StMoMo 0.4.1.9000 (see renv.lock).")
  ns <- asNamespace("StMoMo")
  key <- "applyIdentifiabilyConstraints"
  package_check <- get(key, envir = ns, inherits = FALSE)
  scaled_check <- function(object, fittedCoef, oxt, wxt, ages, years) {
    oldLinkPred <- predictLink(fittedCoef$ax, fittedCoef$bx,
                               fittedCoef$kt, fittedCoef$b0x,
                               fittedCoef$gc, oxt, ages, years)
    constPar <- object$constFun(fittedCoef$ax, fittedCoef$bx,
                               fittedCoef$kt, fittedCoef$b0x,
                               fittedCoef$gc, wxt, ages)
    ax <- constPar$ax
    bx <- constPar$bx
    kt <- constPar$kt
    b0x <- constPar$b0x
    gc <- constPar$gc

    NAinNewParameters <-
      (!is.null(fittedCoef$ax) && (is.null(ax) || anyNA(ax[!is.na(fittedCoef$ax)]))) ||
      (!is.null(fittedCoef$bx) && (is.null(bx) || anyNA(bx[!is.na(fittedCoef$bx)]))) ||
      (!is.null(fittedCoef$kt) && (is.null(kt) || anyNA(kt[!is.na(fittedCoef$kt)]))) ||
      (!is.null(fittedCoef$b0x) && (is.null(b0x) || anyNA(b0x[!is.na(fittedCoef$b0x)]))) ||
      (!is.null(fittedCoef$gc) && (is.null(gc) || anyNA(gc[!is.na(fittedCoef$gc)])))
    if (NAinNewParameters) {
      stop("The parameter transformation function transformed some parameters into NA or NULL.\n",
           "         Check the 'constFun' argument of StMoMo.\n")
    }

    newLinkPred <- predictLink(ax, bx, kt, b0x, gc, oxt, ages, years)
    use <- wxt != 0
    absError <- max(abs(newLinkPred[use] - oldLinkPred[use]), na.rm = TRUE)
    linkScale <- max(1, max(abs(oldLinkPred[use]), na.rm = TRUE))
    scaledError <- absError / linkScale
    if (!is.finite(scaledError) || scaledError > 1e-10) {
      stop("The parameter transformation function does not preserve the fitted rates.\n",
           "          Check the 'constFun' argument of StMoMo.\n")
    }
    list(ax = ax, bx = bx, kt = kt, b0x = b0x, gc = gc)
  }
  environment(scaled_check) <- ns
  on.exit(utils::assignInNamespace(key, package_check, ns = ns), add = TRUE)
  utils::assignInNamespace(key, scaled_check, ns = ns)
  force(expr)
}

fpb_atomic_save <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile("fpb_", tmpdir = dirname(path), fileext = ".rds")
  saveRDS(x, tmp, version = 3)
  if (!file.rename(tmp, path)) { unlink(tmp); stop("Checkpoint install failed: ", path) }
  invisible(path)
}

bootstrap_task <- function(population, id, folder, fingerprint) {
  path <- file.path(folder, "replicates", population, sprintf("rep_%04d.rds", id))
  seed <- fpb_data_seed(cfg, id, population)
  if (file.exists(path)) {
    result <- readRDS(path)
    if (!identical(result$fingerprint, fingerprint) || result$population != population ||
        result$id != id || result$seed != seed) stop("Checkpoint inputs differ: ", path)
    return(result)
  }
  message("Bootstrap ", population, ", ID ", id)
  fit <- tryCatch(fpb_run_one(population, id), bootstrap_link_error = function(e) {
    with_scaled_link_check(fpb_run_one(population, id))
  })
  result <- c(list(population = population, id = id, seed = seed, fingerprint = fingerprint), fit)
  fpb_atomic_save(result, path)
  result
}

summarise_bootstrap <- function(draws, baseline) {
  means <- draws |> group_by(population, id) |>
    summarise(gap_pct = mean(gap_pct), .groups = "drop")
  point <- baseline |> group_by(population) |>
    summarise(baseline = mean(gap_pct), .groups = "drop")
  summary <- means |> group_by(population) |>
    summarise(valid = n(), bootstrap_mean = mean(gap_pct),
              lower = quantile(gap_pct, .025), upper = quantile(gap_pct, .975),
              .groups = "drop") |> left_join(point, by = "population")
  bands <- draws |> group_by(population, year) |>
    summarise(mean = mean(gap_pct), median = median(gap_pct), sd = sd(gap_pct),
              lower = quantile(gap_pct, .025), upper = quantile(gap_pct, .975),
              n = n(), .groups = "drop") |>
    left_join(select(baseline, population, year, baseline = gap_pct), by = c("population", "year"))
  list(summary = summary, bands = bands)
}

write_bootstrap_results <- function(reps, baseline, B, folder) {
  draws <- bind_rows(lapply(reps, "[[", "annual")) |> mutate(gap_pct = 100 * rel_gap)
  weights <- bind_rows(lapply(reps, "[[", "weights"))
  ids <- bind_rows(lapply(reps, function(x) {
    data.frame(population = x$population, id = x$id, data_seed = x$seed, selected = x$selected)
  }))
  stopifnot(nrow(ids) == length(populations) * B, !anyDuplicated(ids[c("population", "id")]),
            all(ids$population %in% populations), all(ids$id %in% seq_len(B)),
            nrow(draws) == nrow(ids) * length(years_liability),
            !anyDuplicated(draws[c("population", "id", "year")]),
            all(draws$population %in% populations), all(draws$id %in% seq_len(B)),
            all(draws$year %in% years_liability), all(is.finite(draws$gap_pct)),
            nrow(baseline) == length(populations) * length(years_liability),
            !anyDuplicated(baseline[c("population", "year")]), all(is.finite(baseline$gap_pct)),
            all(baseline$year %in% years_liability), all(baseline$population %in% populations))
  totals <- weights |> group_by(population, id) |>
    summarise(n_models = n(), n_selected = sum(selected), total = sum(weight), .groups = "drop")
  stopifnot(nrow(totals) == nrow(ids), all(totals$n_models == length(model_names)),
            !anyDuplicated(weights[c("population", "id", "model")]),
            all(weights$population %in% populations), all(weights$id %in% seq_len(B)),
            all(weights$model %in% model_names), all(totals$n_selected == n_best_models),
            all(is.finite(weights$weight) & weights$weight >= 0),
            all(weights$weight[!weights$selected] == 0), all(abs(totals$total - 1) < 1e-10))
  means <- draws |> group_by(population, id) |> summarise(mean_rel_gap_pct = mean(gap_pct), .groups = "drop")
  ids <- left_join(ids, means, by = c("population", "id"))
  out <- summarise_bootstrap(draws, baseline)
  out$summary <- out$summary |>
    mutate(population = factor(population, populations, c("Male", "Female", "Total"))) |>
    arrange(population) |> select(population, baseline, bootstrap_mean, lower, upper, valid)
  out$bands <- out$bands |> arrange(match(population, populations), year) |>
    select(population, year, baseline, mean, median, sd, lower, upper, n)
  selection <- weights |> filter(population == "total", model %in% c("CBD", "RH", "APC")) |>
    group_by(population, model) |> summarise(replicates = sum(selected), .groups = "drop") |>
    mutate(share = replicates / B) |> arrange(desc(replicates))
  write.csv(select(draws, population, id, year, rel_gap),
            file.path(folder, "relative_gap_by_year_all_replicates.csv"), row.names = FALSE)
  write.csv(ids, file.path(folder, "replicate_summary.csv"), row.names = FALSE)
  write.csv(weights, file.path(folder, "shapley_weights_by_replicate.csv"), row.names = FALSE)
  write.csv(selection, file.path(folder, "selection_total.csv"), row.names = FALSE)
  write.csv(out$summary, file.path(folder, "table_11.csv"), row.names = FALSE)
  write.csv(out$bands, file.path(folder, "annual_bands.csv"), row.names = FALSE)
  out$bands$population <- factor(out$bands$population, populations, c("Male", "Female", "Total"))
  fig <- ggplot(out$bands, aes(year)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey85") +
    geom_line(aes(y = baseline, linetype = "Baseline")) +
    geom_line(aes(y = median, linetype = "Bootstrap median")) +
    facet_wrap(~population, nrow = 1) + theme_bw() +
    labs(x = "Valuation year", y = "Relative gap (%)", linetype = NULL)
  ggsave(file.path(folder, "figure_05.pdf"), fig, width = 10, height = 4)
  print(out$summary)
  invisible(out)
}

run_bootstrap <- function(B = bootstrap_size, workers = 1L, baseline = NULL) {
  stopifnot(B >= 1L, workers >= 1L)
  folder <- file.path("results", if (B == bootstrap_size) "bootstrap" else paste0("bootstrap_B", B))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  files <- c("bootstrap.R", "01_models.R", "02_mortality.R",
             "04_annuities.R", file.path("data", c("Mx_1x1.txt", "Exposures_1x1.txt",
             "Deaths_1x1.txt")), eiopa_workbook)
  if (!all(file.exists(files))) stop("Missing inputs: ", paste(files[!file.exists(files)], collapse = ", "))
  software <- c("StMoMo", "gnm", "demography", "forecast", "mgcv", "MortalitySmooth", "svcm",
                "HMDHFDplus", "dplyr", "tidyr", "readxl")
  checksums <- tools::md5sum(files)
  versions <- sapply(software, function(p) as.character(packageVersion(p)))
  signature <- function(x) digest::digest(list(x, R.version.string, RNGkind(), versions))
  fingerprint <- signature(checksums)
  tasks <- expand.grid(population = populations, id = seq_len(B), stringsAsFactors = FALSE)
  run <- function(i) bootstrap_task(tasks$population[i], tasks$id[i], folder, fingerprint)
  if (workers == 1L) {
    reps <- lapply(seq_len(nrow(tasks)), run)
  } else {
    cluster <- parallel::makeCluster(min(workers, nrow(tasks)))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, function(root) {
      setwd(root)
      source("bootstrap.R")
      TRUE
    }, getwd())
    reps <- parallel::parLapplyLB(cluster, seq_len(nrow(tasks)), run)
  }
  if (is.null(baseline)) baseline <- bind_rows(lapply(populations, fpb_run_one, observed = TRUE))
  write_bootstrap_results(reps, baseline, B, folder)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(!grepl("^--(B|workers)=[1-9][0-9]*$", args))) stop("Use --B=N or --workers=N.")
  value <- function(key, default) {
    x <- grep(paste0("^--", key, "="), args, value = TRUE)
    if (length(x)) as.integer(sub(".*=", "", x)) else default
  }
  run_bootstrap(value("B", bootstrap_size), value("workers", 1L))
}
