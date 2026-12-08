# Model specifications, input settings and estimation routines.
if (dir.exists("r-lib")) .libPaths(c(normalizePath("r-lib"), .libPaths()))
suppressPackageStartupMessages({
  library(demography)
  library(StMoMo)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(forecast)
  library(mgcv)
  library(svcm)
  library(MortalitySmooth)
  library(readxl)
})

analysis_seed <- 3L
populations <- c("male", "female", "total")
years_start <- 1960L
years_valid <- 2000:2010
years_test <- 2011:2019
ages_fit <- 60:100
n_best_models <- 5L
x_ret <- 67L
retirement_ages <- c(65L, 67L, 70L)
years_liability <- 2020:2050
flat_rate <- 0.03
benefit_annual <- 1
eiopa_workbook <- file.path("data", "EIOPA_RFR_20191231_Term_Structures.xlsx")

read_population <- function(population) {
  stopifnot(population %in% populations)
  hmd <- function(file) HMDHFDplus::readHMD(file.path("data", file), fixup = TRUE)
  rates <- hmd("Mx_1x1.txt")
  exposures <- hmd("Exposures_1x1.txt")
  stopifnot(identical(rates[, 1:2], exposures[, 1:2]))
  ages <- sort(unique(rates$Age))
  years <- sort(unique(rates$Year))
  stopifnot(identical(as.integer(rates$Age), rep(as.integer(ages), length(years))),
            identical(as.integer(rates$Year), rep(as.integer(years), each = length(ages))),
            all(ages_fit %in% ages), all(years_start:max(years_test) %in% years))
  by_population <- function(data) {
    labels <- tolower(names(data))
    columns <- which(labels %in% populations)
    stopifnot(setequal(labels[columns], populations))
    lapply(setNames(columns, labels[columns]), function(i) {
      values <- data[[i]]
      values[values < 0] <- NA_real_
      matrix(values, length(ages), length(years), dimnames = list(ages, years))
    })
  }
  # HU smooths the complete HMD age range before fitting ages 60 to 100.
  mortality <- structure(list(type = "mortality", label = "ITA", lambda = 0,
    year = years, age = ages, rate = by_population(rates), pop = by_population(exposures)),
    class = "demogdata")
  list(MorData = mortality, DataStMoMo = StMoMoData(mortality, series = population))
}
clean_mx <- function(mx) {
  mx <- as.matrix(mx)
  mx[!is.finite(mx) | mx <= 0] <- NA_real_
  mx
}

get_observed_mx_surface <- function(DataStMoMo, ages_fit, years_vec) {
  idx_age  <- match(ages_fit, DataStMoMo$ages)
  idx_year <- match(years_vec, DataStMoMo$years)

  if (any(is.na(idx_age))) stop("Some requested ages are not available.")
  if (any(is.na(idx_year))) stop("Some requested years are not available.")

  Dxt <- DataStMoMo$Dxt[idx_age, idx_year, drop = FALSE]
  Ext <- DataStMoMo$Ext[idx_age, idx_year, drop = FALSE]

  if (any(Ext <= 0, na.rm = TRUE)) {
    stop("Exposure contains non-positive values.")
  }

  mx <- Dxt / Ext

  dimnames(mx) <- list(
    as.character(ages_fit),
    as.character(years_vec)
  )

  clean_mx(mx)
}

extract_forecast_matrix <- function(fc_obj, ages_fit, fc_years) {
  rates_fc <- as.matrix(fc_obj$rates)

  out <- matrix(
    as.numeric(rates_fc),
    nrow = length(ages_fit),
    ncol = length(fc_years),
    dimnames = list(
      as.character(ages_fit),
      as.character(fc_years)
    )
  )

  clean_mx(out)
}

surface_to_panel <- function(mx_surface, model_name = NULL) {
  out <- tibble::as_tibble(mx_surface, rownames = "age") |>
    tidyr::pivot_longer(
      cols = -age,
      names_to = "year",
      values_to = "m"
    ) |>
    dplyr::mutate(
      age = as.integer(age),
      year = as.integer(year)
    )

  if (!is.null(model_name)) {
    out <- out |>
      dplyr::mutate(model = model_name) |>
      dplyr::select(year, age, model, m)
  }

  out
}

combine_mx_surfaces <- function(mx_list, weights) {
  players <- intersect(names(weights), names(mx_list))

  if (length(players) < 2) {
    stop("At least two models are required for the ensemble.")
  }

  weights <- weights[players]
  weights <- weights / sum(weights)

  ref_dim <- dim(mx_list[[players[1]]])
  ref_dn  <- dimnames(mx_list[[players[1]]])

  mx_ens <- matrix(
    0,
    nrow = ref_dim[1],
    ncol = ref_dim[2],
    dimnames = ref_dn
  )

  for (mn in players) {
    if (!all(dim(mx_list[[mn]]) == ref_dim)) {
      stop(paste("Incompatible dimensions for model:", mn))
    }

    if (!identical(dimnames(mx_list[[mn]]), ref_dn)) {
      stop(paste("Incompatible dimnames for model:", mn))
    }

    mx_ens <- mx_ens + weights[mn] * mx_list[[mn]]
  }

  clean_mx(mx_ens)
}

models <- list(
  LC = list(
    type = "stmomo",
    model = lc(link = "log"),
    scale = "mx"
  ),
  APC = list(
    type = "stmomo",
    model = apc(link = "log"),
    scale = "mx"
  ),
  RH = list(
    type = "stmomo",
    model = rh(link = "log"),
    scale = "mx"
  ),
  CBD = list(
    type = "stmomo",
    model = cbd(link = "log"),
    scale = "mx"
  ),
  M6 = list(
    type = "stmomo",
    model = m6(link = "log"),
    scale = "mx"
  ),
  PLAT = list(
    type = "stmomo",
    model = plat(link = "log"),
    scale = "mx"
  ),
  HU = list(
    type = "hu",
    scale = "mx",
    order = 6,
    method = "classical"
  ),
  CPSPLINE = list(
    type = "cpspline",
    scale = "mx",
    infant = FALSE,
    lambda_lower = c(-4, 1),
    lambda_upper = c(0, 5),
    lambda_ngrid = 15,
    lambda_logscale = TRUE,
    cps_kappas = c(10^4, 10^4)
  )
)

model_names <- names(models)
# Mortality model fits

fit_forecast_stmomo <- function(spec,
                                DataStMoMo,
                                ages_fit,
                                fit_years,
                                forecast_end_year,
                                model_name) {
  fit_end <- max(fit_years)
  h <- forecast_end_year - fit_end

  if (h < 1) stop("Forecast horizon must be positive.")

  fit_obj <- fit(
    object    = spec$model,
    data      = DataStMoMo,
    ages.fit  = ages_fit,
    years.fit = fit_years
  )

  fc_obj <- forecast(fit_obj, h = h)
  fc_years <- (fit_end + 1):forecast_end_year

  mx_fc <- extract_forecast_matrix(
    fc_obj   = fc_obj,
    ages_fit = ages_fit,
    fc_years = fc_years
  )

  list(
    fit      = fit_obj,
    forecast = fc_obj,
    mx_fc    = mx_fc,
    years    = fc_years,
    ages     = ages_fit
  )
}

## HU: standard Hyndman-Ullah functional demographic model
## Implemented with demography::fdm() and forecast.fdm()

fit_forecast_hu <- function(MorData,
                            sex_series,
                            ages_fit,
                            fit_years,
                            forecast_end_year,
                            order = 6,
                            method = "classical") {
  fit_end <- max(fit_years)
  h <- forecast_end_year - fit_end

  if (h < 1) stop("Forecast horizon must be positive.")

  demog_fit <- demography::extract.years(
    data = MorData,
    years = fit_years
  )

  demog_fit_smooth <- demography::smooth.demogdata(demog_fit)

  hu_fit <- demography::fdm(
    data = demog_fit_smooth,
    series = sex_series,
    order = order,
    ages = ages_fit,
    max.age = max(ages_fit),
    method = method
  )

  hu_fc <- forecast(
    hu_fit,
    h = h
  )

  fc_years <- (fit_end + 1):forecast_end_year
  rates_fc <- as.matrix(hu_fc$rate[[sex_series]])

  mx_fc <- rates_fc[
    as.character(ages_fit),
    as.character(fc_years),
    drop = FALSE
  ]

  list(
    fit = hu_fit,
    forecast = hu_fc,
    mx_fc = clean_mx(mx_fc),
    years = fc_years,
    ages = ages_fit
  )
}

## Camarda CP-spline mortality model
## Uses PSinfant(), deltasFUN(), CPSfunction()

fit_forecast_cpspline_camarda <- function(DataStMoMo,
                                          ages_fit,
                                          fit_years,
                                          forecast_end_year,
                                          infant = FALSE,
                                          lambda_lower = c(-4, 1),
                                          lambda_upper = c(0, 5),
                                          lambda_ngrid = 5,
                                          lambda_logscale = TRUE,
                                          cps_kappas = c(10^4, 10^4),
                                          verbose = FALSE) {
  fit_end <- max(fit_years)
  h <- forecast_end_year - fit_end

  if (h < 1) stop("Forecast horizon must be positive.")

  fc_years <- (fit_end + 1):forecast_end_year
  years_all <- fit_years[1]:forecast_end_year

  m <- length(ages_fit)
  n1 <- length(fit_years)
  n <- length(years_all)

  Dxt <- DataStMoMo$Dxt[
    match(ages_fit, DataStMoMo$ages),
    match(fit_years, DataStMoMo$years),
    drop = FALSE
  ]

  Ext <- DataStMoMo$Ext[
    match(ages_fit, DataStMoMo$ages),
    match(fit_years, DataStMoMo$years),
    drop = FALSE
  ]

  Y1 <- as.matrix(Dxt)
  E1 <- as.matrix(Ext)

  Y1[!is.finite(Y1) | Y1 < 0] <- 0
  E1[!is.finite(E1) | E1 <= 0] <- 0

  Y <- matrix(10, m, n)
  E <- matrix(10, m, n)
  Y[, seq_len(n1)] <- Y1
  E[, seq_len(n1)] <- E1

  WEI1 <- matrix(1, m, n1)
  WEI1[E1 <= 0] <- 0
  WEI <- cbind(WEI1, matrix(0, m, n - n1))

  BICinf <- function(par) {
    FITinf <- PSinfant(
      Y = Y1,
      E = E1,
      lambdas = par,
      WEI = WEI1,
      infant = infant,
      verbose = FALSE
    )
    FITinf$bic
  }

  OPTinf <- cleversearch(
    BICinf,
    lower = lambda_lower,
    upper = lambda_upper,
    ngrid = lambda_ngrid,
    logscale = lambda_logscale,
    verbose = FALSE
  )

  FITinf <- PSinfant(
    Y = Y1,
    E = E1,
    lambdas = OPTinf$par,
    WEI = WEI1,
    infant = infant,
    verbose = verbose
  )

  deltas <- deltasFUN(FITinf)

  S <- matrix(1, m, n)
  S[, seq_len(n1)] <- 0

  FITcon <- CPSfunction(
    Y = Y,
    E = E,
    lambdas = OPTinf$par,
    WEI = WEI,
    kappas = cps_kappas,
    deltas = deltas,
    S = S,
    infant = infant,
    verbose = verbose
  )

  ETA_hat <- FITcon$ETA
  mx_all <- clean_mx(exp(ETA_hat))
  dimnames(mx_all) <- list(as.character(ages_fit), as.character(years_all))

  mx_fc <- mx_all[
    as.character(ages_fit),
    as.character(fc_years),
    drop = FALSE
  ]

  list(
    fit = list(
      initial = FITinf,
      constrained = FITcon,
      optimal_lambdas = OPTinf,
      deltas = deltas,
      S = S
    ),
    forecast = NULL,
    mx_fc = clean_mx(mx_fc),
    years = fc_years,
    ages = ages_fit
  )
}

fit_and_forecast_model <- function(spec,
                                   DataStMoMo,
                                   MorData,
                                   sex_series,
                                   ages_fit,
                                   fit_years,
                                   forecast_end_year,
                                   model_name = NULL) {
  if (spec$type == "stmomo") {
    fit_forecast_stmomo(
      spec = spec,
      DataStMoMo = DataStMoMo,
      ages_fit = ages_fit,
      fit_years = fit_years,
      forecast_end_year = forecast_end_year,
      model_name = model_name
    )
  } else if (spec$type == "hu") {
    fit_forecast_hu(
      MorData = MorData,
      sex_series = sex_series,
      ages_fit = ages_fit,
      fit_years = fit_years,
      forecast_end_year = forecast_end_year,
      order = spec$order,
      method = spec$method
    )
  } else if (spec$type == "cpspline") {
    fit_forecast_cpspline_camarda(
      DataStMoMo = DataStMoMo,
      ages_fit = ages_fit,
      fit_years = fit_years,
      forecast_end_year = forecast_end_year,
      infant = spec$infant,
      lambda_lower = spec$lambda_lower,
      lambda_upper = spec$lambda_upper,
      lambda_ngrid = spec$lambda_ngrid,
      lambda_logscale = spec$lambda_logscale,
      cps_kappas = spec$cps_kappas,
      verbose = FALSE
    )
  } else {
    stop("Unknown model type.")
  }
}

# CP-spline routines from C. G. Camarda (2019), doi:10.4054/DemRes.2019.41.38.
################################################################
################################################################
## R-code with a set of functions useful
## for modelling and forecasting
## based on CP-splines

## Associated to the paper (and Supplementary Material)
## "Smooth Constrained Mortality Forecasting"
## ® by Carlo G. Camarda
## 2019.08.28
## published in Demographic Research

## function to build up B-splines and associated bases for derivatives
BsplineGrad <- function(x, xl, xr, ndx=NULL, deg, knots=NULL){
  if(is.null(knots)){
    dx <- (xr - xl)/ndx
    knots <- seq(xl - deg * dx, xr + deg * dx, by=dx)
    knots <- round(knots, 8)
  }else{
    knots <- knots
    dx <- diff(knots)[1]
  }
  P <- outer(x, knots, MortSmooth_tpower, deg)
  n <- dim(P)[2]
  D <- diff(diag(n), diff=deg+1)/(gamma(deg+1)*dx^deg)
  B <- (-1)^(deg + 1) * P %*% t(D)
  ##
  knots1 <- knots[-c(1,length(knots))]
  P <- outer(x, knots1, MortSmooth_tpower, deg-1)
  n <- dim(P)[2]
  D <- diff(diag(n),diff=deg)/(gamma(deg)*dx^(deg-1))
  BB <- ((-1)^(deg) * P %*% t(D))/dx
  D <- diff(diag(ncol(BB) + 1))
  C <- BB %*% D
  ##
  out <- list(dx=dx, knots=knots, B=B, C=C)
}

## function for estimating two-dimensional P-spline
## addressing infant mortality (when infant=TRUE)
## for a given set of smoothing parameters lambdas
PSinfant <- function(Y, E, lambdas, WEI, infant=TRUE, verbose=FALSE){
  ## dimensions
  m <- nrow(Y)
  n <- ncol(Y)
  a <- 1:m
  t <- 1:n
  ## w/o age 0
  a0 <- a[-1]
  m0 <- m-1
  ## log exposure offset
  OFF <- log(E)
  ## B-splines basis
  ## with infant-specilized coeff
  if(infant){
    ## over ages w/o age 0
    a0min <- min(a0)
    a0max <- max(a0)
    nda0 <- floor(m0/5)
    dega <- 3
    BCa0 <- BsplineGrad(a0, a0min, a0max, nda0, dega)
    Ba0 <- BCa0$B
    nba0 <- ncol(Ba0)
    ## adding infant-specific basis
    Ba <- cbind(0, Ba0)
    Ba <- rbind(c(1, rep(0,nba0)), Ba)
    nba <- ncol(Ba)
    ## basis for the derivatives
    ## over ages w/o age 0
    Ca0 <- BCa0$C
    ## adding infant-specific basis
    Ca <- cbind(0, Ca0)
    Ca <- rbind(c(-1,Ba[2,1:dega+1],rep(0,nba0-dega)),
                Ca)
  }else{
    amin <- min(a)
    amax <- max(a)
    nda <- floor(m/5)
    dega <- 3
    BCa <- BsplineGrad(a, amin, amax, nda, dega)
    Ba <- BCa$B
    nba <- ncol(Ba)
    ## basis for the derivatives
    Ca <- BCa$C
  }
  ## over years
  tmin <- min(t)
  tmax <- max(t)
  ndt <- floor(n/5)
  degt <- 3
  BCt <- BsplineGrad(t, tmin, tmax, ndt, degt)
  Bt <- BCt$B
  nbt <- ncol(Bt)
  ## basis for the derivatives
  Ct <- BCt$C
  ## weights for exposures=0
  WEI[E==0] <- 0

  ## tensor product of B-splines for the GLAM
  Ba1 <- kronecker(matrix(1, ncol=nba, nrow=1), Ba)
  Ba2 <- kronecker(Ba, matrix(1, ncol=nba, nrow=1))
  RTBa <- Ba1 * Ba2
  Bt1 <- kronecker(matrix(1, ncol=nbt, nrow=1), Bt)
  Bt2 <- kronecker(Bt, matrix(1, ncol=nbt, nrow=1))
  RTBt <- Bt1 * Bt2

  ## penalty terms
  ## over ages
  Da <- diff(diag(nba), diff=2)
  ## no penalization over age for age 0,
  ## with infant=TRUE
  if(infant){
    Da[1,1] <- 0
  }
  tDDa <- t(Da) %*% Da
  ## over years
  Dt <- diff(diag(nbt), diff=2)
  tDDt <- t(Dt) %*% Dt
  ## kronecker product of difference matrices
  Pa <- kronecker(diag(nbt), tDDa)
  Pt <- kronecker(tDDt, diag(nba))
  ## smoothing parameters
  lambda.a <- lambdas[1]
  lambda.t <- lambdas[2]
  P <- lambda.a * Pa + lambda.t * Pt
  ## data in vector for the starting values
  y <- c(Y)
  e <- c(E)
  wei <- c(WEI)
  off <- log(e)
  off0 <- off
  off0[wei==0] <- 100
  ## "other" offset in matrices
  OFF0 <- matrix(off0, m, n)
  ## starting coeff
  aa <- rep(a, n)
  tt <- rep(t, each = m)
  fit0 <- glm(round(y) ~ aa + tt + offset(off0),
              family = poisson, weights = wei)
  etaGLM <- matrix(log(fit0$fitted) - c(off0), m, n)
  eta0 <- log((Y + 1)) - OFF0
  eta0[WEI == 0] <- etaGLM[WEI == 0]
  BBa <- solve(t(Ba) %*% Ba + 1e-06*diag(nba), t(Ba))
  BBt <- solve(t(Bt) %*% Bt + 1e-06*diag(nbt), t(Bt))
  alphas <- MortSmooth_BcoefB(BBa, BBt, eta0)
  ## Poisson iteration within a GLAM framework
  for(it in 1:20){
    eta <- MortSmooth_BcoefB(Ba, Bt, alphas)
    mu <- exp(OFF0 + eta)
    W <- mu
    z <- eta + (1/mu) * (Y - mu)
    z[which(WEI == 0)] <- 0
    WW <- WEI * W
    BWB <- MortSmooth_BWB(RTBa, RTBt, nba, nbt, WW)
    BWBpP <- BWB + P
    BWz <- MortSmooth_BcoefB(t(Ba), t(Bt), (WW * z))
    alphas0 <- solve(BWBpP, c(BWz))
    alphas.old <- alphas
    alphas <- matrix(alphas0, nrow = nba)
    dalphas <- max(abs(alphas-alphas.old)/abs(alphas))
    if(verbose) cat(it, dalphas, "\n")
    if(dalphas<=10^-6 & it>=4) break
  }
  ## fitted values
  ALPHAS.hat <- alphas
  ETA.hat <- eta
  Y.hat <- exp(OFF0 + ETA.hat)
  ## fitted derivatives over ages
  ETA.hat1a <- MortSmooth_BcoefB(Ca, Bt, ALPHAS.hat)
  ## fitted derivatives over years
  ETA.hat1t <- MortSmooth_BcoefB(Ba, Ct, ALPHAS.hat)
  ## diagnostics
  H <- solve(BWBpP, BWB)
  h <- diag(H)
  ed <- sum(h)
  y0 <- y
  y0[y==0] <- 10^-8
  dev <- 2 * sum(wei * (y * log(y0/mu)))
  bic <- dev + log(sum(wei))*ed
  ## deviance residuals
  res0 <- sign(Y - Y.hat)
  res1 <- log(Y/Y.hat)
  res2 <- Y - Y.hat
  res <- res0 * sqrt(2 * (Y * res1 - res2))
  res[which(is.nan(res))] <- NA
  res <- matrix(res,m,n)

  ## return objects
  out <- list(
    ## input data
    Y=Y, E=E, lambdas=lambdas,
    ## diagnostic
    dev=dev, ed=ed, bic=bic, res=res,
    ## fitted values
    ALPHAS=ALPHAS.hat, ETA=ETA.hat, MU=Y.hat,
    ETA1a=ETA.hat1a, ETA1t=ETA.hat1t,
    ## basis and associated objects
    BCa=ifelse(infant, BCa0, BCa), BCt=BCt,
    ## convergence objects
    dalphas=dalphas, it=it
  )
  return(out)
}

## function to extract deltas from a PSinfant object
## for a given confidence level, default 95% and 50%
## over age and year as reccommened/used in the manuscript
deltasFUN <- function(object, levels=c(95,50)){
  ETA1a <- object$ETA1a
  ETA1t <- object$ETA1t
  ## compute levels and deltas over ages
  p.a.up <- (100 - (100-levels[1])/2)/100
  p.a.low <- ((100-levels[1])/2)/100
  delta.a.up <- apply(ETA1a, 1, quantile,
                      probs=p.a.up)
  delta.a.low <- apply(ETA1a, 1, quantile,
                       probs=p.a.low)
  ## compute levels and deltas over years
  p.t.up <- (100 - (100-levels[2])/2)/100
  p.t.low <- ((100-levels[2])/2)/100
  delta.t.up <- apply(ETA1t, 1, quantile,
                      probs=p.t.up)
  delta.t.low <- apply(ETA1t, 1, quantile,
                       probs=p.t.low)
  ## return objects
  out <- list(delta.a.up=delta.a.up,
              delta.a.low=delta.a.low,
              delta.t.up=delta.t.up,
              delta.t.low=delta.t.low)
  return(out)
}

## function for estimating CP-splines
## for a given set of smoothing parameters lambdas
## commonly taken from the estimated object, PSinfant()
CPSfunction <- function(Y, E, lambdas, WEI,
                        kappas=c(10^4, 10^4),
                        deltas, S,
                        infant=TRUE, verbose=FALSE,
                        st.alphas=NULL){
  ## dimensions
  m <- nrow(Y)
  n <- ncol(Y)
  a <- 1:m
  t <- 1:n
  ## w/o age 0
  a0 <- a[-1]
  m0 <- m-1
  ## log exposure offset
  OFF <- log(E)
  ## B-splines basis
  ## with infant-specilized coeff
  if(infant){
    ## over ages w/o age 0
    a0min <- min(a0)
    a0max <- max(a0)
    nda0 <- floor(m0/5)
    dega <- 3
    BCa0 <- BsplineGrad(a0, a0min, a0max, nda0, dega)
    Ba0 <- BCa0$B
    nba0 <- ncol(Ba0)
    ## adding infant-specific basis
    Ba <- cbind(0, Ba0)
    Ba <- rbind(c(1, rep(0,nba0)), Ba)
    nba <- ncol(Ba)
    ## basis for the derivatives
    ## over ages w/o age 0
    Ca0 <- BCa0$C
    ## adding infant-specific basis
    Ca <- cbind(0, Ca0)
    Ca <- rbind(c(-1,Ba[2,1:dega+1],rep(0,nba0-dega)),
                Ca)
  }else{
    amin <- min(a)
    amax <- max(a)
    nda <- floor(m/5)
    dega <- 3
    BCa <- BsplineGrad(a, amin, amax, nda, dega)
    Ba <- BCa$B
    nba <- ncol(Ba)
    ## basis for the derivatives
    Ca <- BCa$C
  }
  ## over years
  tmin <- min(t)
  tmax <- max(t)
  ndt <- floor(n/5)
  degt <- 3
  BCt <- BsplineGrad(t, tmin, tmax, ndt, degt)
  Bt <- BCt$B
  nbt <- ncol(Bt)
  ## basis for the derivatives
  Ct <- BCt$C
  ## weights for exposures=0
  WEI[E==0] <- 0

  ## tensor product of B-splines for the GLAM
  Ba1 <- kronecker(matrix(1, ncol=nba, nrow=1), Ba)
  Ba2 <- kronecker(Ba, matrix(1, ncol=nba, nrow=1))
  RTBa <- Ba1 * Ba2
  Bt1 <- kronecker(matrix(1, ncol=nbt, nrow=1), Bt)
  Bt2 <- kronecker(Bt, matrix(1, ncol=nbt, nrow=1))
  RTBt <- Bt1 * Bt2
  ## tensor product for the derivatives
  Ca1 <- kronecker(matrix(1, ncol=nba, nrow=1), Ca)
  Ca2 <- kronecker(Ca, matrix(1, ncol=nba, nrow=1))
  RTCa <- Ca1 * Ca2
  Ct1 <- kronecker(matrix(1, ncol=nbt, nrow=1), Ct)
  Ct2 <- kronecker(Ct, matrix(1, ncol=nbt, nrow=1))
  RTCt <- Ct1 * Ct2

  ## penalty terms for smoothing
  ## over ages
  Da <- diff(diag(nba), diff=2)
  ## no penalization over age for age 0,
  ## with infant=TRUE
  if(infant){
    Da[1,1] <- 0
  }
  tDDa <- t(Da) %*% Da
  ## over years
  Dt <- diff(diag(nbt), diff=2)
  tDDt <- t(Dt) %*% Dt
  ## kronecker product of difference matrices
  Pa <- kronecker(diag(nbt), tDDa)
  Pt <- kronecker(tDDt, diag(nba))
  ## smoothing parameters
  lambda.a <- lambdas[1]
  lambda.t <- lambdas[2]
  P <- lambda.a * Pa + lambda.t * Pt

  ## penalty terms for constraints
  ## extract deltas
  delta.a.up <- deltas$delta.a.up
  delta.a.low <- deltas$delta.a.low
  delta.t.up <- deltas$delta.t.up
  delta.t.low <- deltas$delta.t.low
  ## construct G matrices
  ones12 <- matrix(1, n, 1)
  g.a.up <- kronecker(ones12, delta.a.up)
  G.a.up <- matrix(g.a.up, m, n)
  g.a.low <- kronecker(ones12, delta.a.low)
  G.a.low <- matrix(g.a.low, m, n)
  g.t.up <- kronecker(ones12, delta.t.up)
  G.t.up <- matrix(g.t.up, m, n)
  g.t.low <- kronecker(ones12, delta.t.low)
  G.t.low <- matrix(g.t.low, m, n)

  ## data in vector for the starting values
  y <- c(Y)
  e <- c(E)
  wei <- c(WEI)
  off <- log(e)
  off0 <- off
  off0[wei==0] <- 100
  ## "other" offset in matrices
  OFF0 <- matrix(off0, m, n)
  if(is.null(st.alphas)){
    ## starting coeff
    aa <- rep(a, n)
    tt <- rep(t, each = m)
    fit0 <- glm(round(y) ~ aa + tt + offset(off0),
                family = poisson, weights = wei)
    etaGLM <- matrix(log(fit0$fitted) - c(off0), m, n)
    eta0 <- log((Y + 1)) - OFF0
    eta0[WEI == 0] <- etaGLM[WEI == 0]
    BBa <- solve(t(Ba) %*% Ba + 1e-06*diag(nba), t(Ba))
    BBt <- solve(t(Bt) %*% Bt + 1e-06*diag(nbt), t(Bt))
    alphas <- MortSmooth_BcoefB(BBa, BBt, eta0)
  }else{
    alphas=st.alphas
  }
  ## Poisson iteration with asymmetric penalty in a GLAM framework
  for(it in 1:100){
    ## over ages
    CaBt.alphas <- MortSmooth_BcoefB(Ca, Bt, alphas)
    ## up
    v.a.up <- CaBt.alphas > G.a.up
    v.a.up <- v.a.up * S
    P.a.up <- MortSmooth_BWB(RTCa, RTBt,
                            nba, nbt, v.a.up)
    P.a.up <- kappas[1] * P.a.up
    p.a.up <- MortSmooth_BcoefB(t(Ca), t(Bt),
                                v.a.up*G.a.up)
    p.a.up <- kappas[1] * p.a.up
    ## low
    v.a.low <- CaBt.alphas < G.a.low
    v.a.low <- v.a.low * S
    P.a.low <- MortSmooth_BWB(RTCa, RTBt,
                            nba, nbt, v.a.low)
    P.a.low <- kappas[1] * P.a.low
    p.a.low <- MortSmooth_BcoefB(t(Ca), t(Bt),
                                v.a.low*G.a.low)
    p.a.low <- kappas[1] * p.a.low

    P.a <- P.a.up + P.a.low
    p.a <- p.a.up + p.a.low
    ## over years
    BaCt.alphas <- MortSmooth_BcoefB(Ba, Ct, alphas)
    ## up
    v.t.up <- BaCt.alphas > G.t.up
    v.t.up <- v.t.up * S
    P.t.up <- MortSmooth_BWB(RTBa, RTCt, nba, nbt,
                             v.t.up)
    P.t.up <- kappas[2] * P.t.up
    p.t.up <- MortSmooth_BcoefB(t(Ba), t(Ct),
                                v.t.up*G.t.up)
    p.t.up <- kappas[2] * p.t.up
    ## low
    v.t.low <- BaCt.alphas < G.t.low
    v.t.low <- v.t.low * S
    P.t.low <- MortSmooth_BWB(RTBa, RTCt, nba, nbt,
                             v.t.low)
    P.t.low <- kappas[2] * P.t.low
    p.t.low <- MortSmooth_BcoefB(t(Ba), t(Ct),
                                v.t.low*G.t.low)
    p.t.low <- kappas[2] * p.t.low

    P.t <- P.t.up + P.t.low
    p.t <- p.t.up + p.t.low

    eta <- MortSmooth_BcoefB(Ba, Bt, alphas)
    mu <- exp(OFF0 + eta)
    W <- mu
    z <- eta + (1/mu) * (Y - mu)
    z[which(WEI == 0)] <- 0
    WW <- WEI * W
    BWB <- MortSmooth_BWB(RTBa, RTBt, nba, nbt, WW)
    BWBpP <- BWB + P + P.a + P.t
    BWz <- MortSmooth_BcoefB(t(Ba), t(Bt), (WW * z))
    BWzpP <- BWz + p.a + p.t
    alphas0 <- solve(BWBpP, c(BWzpP))
    alphas.old <- alphas
    alphas <- matrix(alphas0, nrow = nba)
    dalphas <- max(abs(alphas-alphas.old)/abs(alphas))
    if(verbose) cat(it, dalphas, "\n")
    if(dalphas<=10^-4 & it>=4) break
  }
  ## fitted values
  ALPHAS.hat <- alphas
  ETA.hat <- eta
  Y.hat <- exp(OFF0 + ETA.hat)
  ## fitted derivatives over ages
  ETA.hat1a <- MortSmooth_BcoefB(Ca, Bt, ALPHAS.hat)
  ## fitted derivatives over years
  ETA.hat1t <- MortSmooth_BcoefB(Ba, Ct, ALPHAS.hat)
  ## diagnostics
  H <- solve(BWBpP, BWB)
  h <- diag(H)
  ed <- sum(h)
  y0 <- y
  y0[y==0] <- 10^-8
  dev <- 2 * sum(wei * (y * log(y0/mu)))
  bic <- dev + log(sum(wei))*ed

  ## return objects
  out <- list(
    ## input data
    Y=Y, E=E, lambdas=lambdas,
    kappas=kappas, deltas=deltas, S=S,
    ## diagnostic
    dev=dev, ed=ed, bic=bic,
    ## fitted values
    ALPHAS=ALPHAS.hat, ETA=ETA.hat, MU=Y.hat,
    ETA1a=ETA.hat1a, ETA1t=ETA.hat1t,
    ## basis and associated objects
    BCa=ifelse(infant, BCa0, BCa), BCt=BCt,
    ## convergence
    dalphas=dalphas, it=it
  )
  return(out)
}
