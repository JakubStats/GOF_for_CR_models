#===============================================================================
# CR_GOF_CL_helpers.R
#
# Functions for fitting the conditional-likelihood (CL) GLMMs with an individual
# random effect (models [eps] and M_h with a random effect) with TMB, using the
# C++ files in cpp/. The model-fitting code is the one used in the GLLVM
# capture--recapture repository (R/helpers.R there); only the parts needed here are
# included, unchanged, plus fit_mh_re() for the M_h model with a random effect.
#
#   - The numerator of the CL is integrated over the individual random effect by
#     the Laplace approximation (TMB); the denominator, the probability of being
#     captured at least once, by Gauss--Hermite quadrature.
#   - N_hat is the Horvitz--Thompson estimator, sum_i 1 / pi_i. Its variance is
#     the sum of the sampling variance, sum_i (1 - pi_i) / pi_i^2, and the
#     delta-method variance due to estimating the parameters (Huggins, 1989).
#
# Needs the packages TMB and statmod, and a C++ compiler configured for R.
#===============================================================================

#-------------------------------------------------------------------------------
# Model labels.
#-------------------------------------------------------------------------------

model_has_X   <- function(model) model %in% c("X", "X_LV", "X_eps", "X_LV_eps")
model_has_LV  <- function(model) model %in% c("LV", "X_LV", "LV_eps", "X_LV_eps")
model_has_eps <- function(model) model %in% c("eps", "X_eps", "LV_eps", "X_LV_eps")

#-------------------------------------------------------------------------------
# Quadrature grids for N(0, I) integrals.
#-------------------------------------------------------------------------------

# Gauss--Hermite rule for the standard normal density.

make_normal_GH_rule <- function(order) {
  gh <- statmod::gauss.quad(order, kind = "hermite")
  list(nodes = sqrt(2) * gh$nodes, weights = gh$weights / sqrt(pi))
}

# Sparse (Smolyak) grid. For dimension = 1 this is plain Gauss--Hermite with
# 2 * level - 1 nodes. Weights can be negative when dimension > 1.

make_sparse_normal_grid <- function(dimension, level = 3) {
  maxsum <- level + dimension - 1
  grid <- expand.grid(lapply(seq_len(dimension), function(x) seq_len(maxsum)))
  grid <- grid[rowSums(grid) <= maxsum, , drop = FALSE]
  nodes <- list(); weights <- list(); b <- 1

  for (r in seq_len(nrow(grid))) {
    ind <- as.integer(grid[r, ])
    excess <- maxsum - sum(ind)
    coefficient <- (-1)^excess * choose(dimension - 1, excess)
    if (!coefficient) next
    rules <- lapply(ind, function(i) make_normal_GH_rule(2 * i - 1))
    combinations <- expand.grid(
      lapply(rules, function(x) seq_along(x$nodes))
    )
    node_block <- matrix(NA_real_, nrow(combinations), dimension)
    weight_block <- rep(coefficient, nrow(combinations))

    for (k in seq_len(dimension)) {
      node_block[, k] <- rules[[k]]$nodes[combinations[[k]]]
      weight_block <- weight_block *
        rules[[k]]$weights[combinations[[k]]]
    }

    nodes[[b]] <- node_block
    weights[[b]] <- weight_block
    b <- b + 1
  }

  grid <- list(nodes = do.call(rbind, nodes), weights = unlist(weights))

  if (abs(sum(grid$weights) - 1) > 1e-8)
    warning("Quadrature weights sum to ", sum(grid$weights), ", not 1.")

  grid
}

# Number of integration variables for the denominator pi_i: the latent
# variables plus one for the individual effect in the eps models.

quad_dimension <- function(model, num_lv) {
  as.integer(model_has_LV(model) * num_lv + model_has_eps(model))
}

# One grid per candidate model (models without latent or random terms need none).
# Grids are shared between models with the same dimension.

make_quad_list <- function(models, num_lv, level) {
  dims <- vapply(models, quad_dimension, integer(1), num_lv = num_lv)
  grids <- lapply(sort(unique(dims[dims > 0])), function(d)
    make_sparse_normal_grid(dimension = d, level = level))
  names(grids) <- sort(unique(dims[dims > 0]))
  stats::setNames(lapply(seq_along(models), function(i)
    if (dims[i] > 0) grids[[as.character(dims[i])]] else NULL), models)
}

#-------------------------------------------------------------------------------
# Compiling the C++ files and fitting.
#-------------------------------------------------------------------------------

# Compiles the C++ files and loads them. cpp_files is a named character vector,
# e.g. c(X = "TMB_X.cpp", X_LV = "TMB_XLV_sparse.cpp"); the names are the model
# labels used everywhere else. cpp_dir is the folder with the .cpp files. Returns a
# named list of DLL names.

compile_and_load <- function(
    cpp_files,
    cpp_dir = "cpp",
    flags = "-Wno-ignored-attributes -O2 -mfpmath=sse -msse2 -mstackrealign") {

  # TMB compiles and loads the DLL in the working directory, so work in cpp_dir
  # (the compiled files are written there).

  owd <- setwd(cpp_dir)
  on.exit(setwd(owd))

  dll_names <- tools::file_path_sans_ext(cpp_files)

  for (dll in dll_names) {

    # A DLL still loaded from an earlier run blocks recompilation on Windows.

    if (dll %in% names(getLoadedDLLs()))
      try(dyn.unload(TMB::dynlib(dll)), silent = TRUE)
  }

  for (f in cpp_files) TMB::compile(f, flags = flags)
  for (dll in dll_names) dyn.load(TMB::dynlib(dll))

  stats::setNames(as.list(dll_names), names(cpp_files))
}

# Starting values for the loadings: positive on the diagonal, zero above it.

make_loading_start <- function(n_occ, num_lv, value = 0.25) {
  z <- rep(value, n_occ * num_lv)
  for (j in seq_len(n_occ)) for (k in seq_len(num_lv)) {
    pos <- (j - 1) * num_lv + k
    if (k > j) z[pos] <- 0
    if (k == j) z[pos] <- max(value, 1e-4)
  }
  z
}

# Bounds for the fixed-effect vector, in the order betas, time_effects,
# [eps parameter], loadings. Diagonal loadings are positive; loadings above the
# diagonal are fixed at zero (lower = upper = 0).

make_parameter_bounds <- function(n_cov, n_occ, num_lv = 0,
                                  include_eps = FALSE) {
  n_fixed <- n_cov + n_occ + as.integer(include_eps)
  n_loadings <- n_occ * num_lv
  lower <- rep(-Inf, n_fixed + n_loadings)
  upper <- rep(Inf, n_fixed + n_loadings)

  if (num_lv > 0) for (j in seq_len(n_occ)) for (k in seq_len(num_lv)) {
    pos <- n_fixed + (j - 1) * num_lv + k
    if (k > j) lower[pos] <- upper[pos] <- 0
    if (k == j) lower[pos] <- 1e-4
  }

  list(lower = lower, upper = upper)
}

# Data-driven starting values (the true parameter values are never used). The
# elements are listed in the order of the PARAMETER declarations in the C++ files.

make_start <- function(model, y, X, num_lv = 1, loading_start = 0.25,
                       sigma_start = 0.5) {

  # Capture rate on each occasion, kept away from 0 and 1.

  occasion_rate <- pmin(pmax(colMeans(y), 0.02), 0.98)

  start <- list()

  if (model_has_X(model)) start$betas <- rep(0, ncol(X))

  start$time_effects <- qlogis(occasion_rate)

  if (model_has_eps(model)) {
    start$individual_effects          <- rep(0, nrow(y))
    start$logsigma_individual_effects <- log(sigma_start)
  }

  if (model_has_LV(model)) {
    start$loadings <- make_loading_start(ncol(y), num_lv, value = loading_start)
    start$lvs      <- matrix(0, nrow(y), num_lv)
  }

  start
}

# Data list passed to TMB. See the interface description at the top.

make_tmb_data <- function(model, y, X, num_lv, quad, ridge_strength) {

  data <- list(y = y)

  if (model_has_X(model)) data$X <- X

  if (quad_dimension(model, num_lv) > 0) {
    if (is.null(quad) || ncol(quad$nodes) != quad_dimension(model, num_lv))
      stop("Model ", model, " needs a quadrature grid with ",
           quad_dimension(model, num_lv), " column(s); see make_quad_list().")
    data$sparse_nodes   <- quad$nodes
    data$sparse_weights <- quad$weights
  }

  if (model_has_LV(model)) {
    data$num_lv         <- num_lv
    data$ridge_strength <- ridge_strength
  }

  data
}

check_capture_data <- function(y, X) {
  if (!is.matrix(y) || !is.matrix(X) || nrow(y) != nrow(X) || nrow(y) == 0)
    stop("y and X must be matrices with the same, non-zero number of rows.")
  if (!all(y %in% c(0, 1)))
    stop("y must contain only 0/1 capture indicators.")
  if (any(rowSums(y) == 0))
    stop("Every row of y must be captured at least once: the conditional ",
         "likelihood uses captured individuals only.")
  if (anyNA(X))
    stop("X contains missing values.")
  invisible(TRUE)
}

fit_failure <- function(reason) {
  list(success = FALSE, reason = reason)
}

# Delta-method variance of N_hat (the estimation term) with safeguards.
#
# When the model is richer than the data (for example [X, LV] fitted to data
# without latent structure) the Hessian can fail to be positive definite and
# sdreport() returns NaN. Safeguards:
#   1. Parameters sitting on a bound are held fixed (removed from the Hessian).
#   2. Eigenvalues below eig_floor * (largest eigenvalue) are raised to that
#      floor. Flat directions then get a large variance, so the SE is inflated
#      rather than lost. The fit is flagged "repaired".
#   3. The repaired Hessian is passed to sdreport(), so the delta method is
#      otherwise unchanged.
# status is "ok", "repaired" or "failed" (variance = NA).

robust_parameter_variance <- function(obj, par, lower, upper,
                                      bound_tol = 1e-6, eig_floor = 1e-6,
                                      big = 1e8) {

  failed <- list(variance = NA_real_, estimate = NA_real_, status = "failed")

  on_bound <- par <= lower + bound_tol | par >= upper - bound_tol
  free <- which(!on_bound)
  if (length(free) == 0) return(failed)

  H <- try(suppressWarnings(stats::optimHess(par, obj$fn, obj$gr)), silent = TRUE)
  if (inherits(H, "try-error") || any(!is.finite(H[free, free]))) return(failed)

  H  <- (H + t(H)) / 2
  Hf <- H[free, free, drop = FALSE]

  ev  <- eigen(Hf, symmetric = TRUE)
  top <- max(ev$values)
  if (!is.finite(top) || top <= 0) return(failed)

  status <- "ok"
  floor_value <- eig_floor * top
  if (min(ev$values) < floor_value) {
    status <- "repaired"
    Hf <- ev$vectors %*% (pmax(ev$values, floor_value) * t(ev$vectors))
    Hf <- (Hf + t(Hf)) / 2
  }

  # Parameters on a bound get huge curvature, that is, variance close to zero.

  H_use <- diag(big, length(par))
  H_use[free, free] <- Hf

  # Return the random effects to their modes at par before sdreport().

  invisible(try(obj$fn(par), silent = TRUE))

  sdrep <- try(suppressWarnings(
    TMB::sdreport(obj, par.fixed = par, hessian.fixed = H_use,
                  bias.correct = FALSE)
  ), silent = TRUE)
  if (inherits(sdrep, "try-error")) return(failed)

  sm  <- suppressWarnings(summary(sdrep, select = "report"))
  row <- which(rownames(sm) == "population_size")
  if (length(row) != 1) return(failed)

  se <- as.numeric(sm[row, "Std. Error"])
  if (!is.finite(se)) return(failed)

  # Standard errors of the fixed parameters (betas, time effects, sigma,
  # loadings) from the same (repaired) Hessian. Parameters on a bound get NA.

  par_se <- try(sqrt(diag(solve(H_use))), silent = TRUE)
  if (inherits(par_se, "try-error")) par_se <- rep(NA_real_, length(par))
  par_se[on_bound] <- NA_real_

  list(variance = se^2, estimate = as.numeric(sm[row, "Estimate"]),
       status = status, par_se = stats::setNames(par_se, names(par)))
}

# One fit from one set of starting values. Returns a list with success = TRUE
# and the results, or success = FALSE and a reason.

fit_once <- function(model, data, start, DLL, num_lv, max_N_ratio) {

  tryCatch({

    y <- data$y
    X <- data$X
    D <- nrow(y)
    has_LV  <- model_has_LV(model)
    has_eps <- model_has_eps(model)
    random  <- c(if (has_eps) "individual_effects", if (has_LV) "lvs")

    obj <- TMB::MakeADFun(data = data, parameters = start, random = random,
                          DLL = DLL, silent = TRUE)

    n_cov <- if (model_has_X(model)) ncol(X) else 0

    bd <- make_parameter_bounds(n_cov, ncol(y),
                                if (has_LV) num_lv else 0, has_eps)
    if (length(bd$lower) != length(obj$par))
      return(fit_failure("bounds do not match the TMB parameter vector"))

    opt <- stats::nlminb(obj$par, obj$fn, obj$gr,
                         lower = bd$lower, upper = bd$upper,
                         control = list(iter.max = 1000, eval.max = 1000))

    if (!all(is.finite(opt$par)) || !is.finite(opt$objective))
      return(fit_failure("non-finite estimates"))
    if (opt$convergence != 0)
      return(fit_failure(paste("nlminb did not converge:", opt$message)))

    par <- stats::setNames(opt$par, names(obj$par))

    # Capture probabilities at the optimum.

    report <- obj$report(obj$env$last.par.best)
    pi_hat <- as.numeric(report$probability_at_least_once)

    if (length(pi_hat) != D || any(!is.finite(pi_hat)) || any(pi_hat <= 0))
      return(fit_failure("invalid capture probabilities"))

    # Horvitz--Thompson estimate and sampling variance.

    N_hat <- sum(1 / pi_hat)
    if (!is.finite(N_hat) || N_hat > max_N_ratio * D)
      return(fit_failure(sprintf("degenerate N_hat (%.3g)", N_hat)))

    var_sampling <- sum((1 - pi_hat) / pi_hat^2)

    # Estimation variance (delta method) and total standard error.

    pv <- robust_parameter_variance(obj, par, bd$lower, bd$upper)

    if (is.finite(pv$estimate) && abs(pv$estimate - N_hat) > 1e-6 * N_hat)
      return(fit_failure("REPORT and ADREPORT disagree on N_hat"))

    se <- if (is.finite(pv$variance)) sqrt(var_sampling + pv$variance) else NA_real_

    # Predicted random effects (latent variables, individual effects) at the
    # optimum, for plots and variance partitioning on real data.

    random_effects <- try(obj$env$parList(par = obj$env$last.par.best), silent = TRUE)
    if (inherits(random_effects, "try-error")) random_effects <- NULL
    else random_effects <- random_effects[intersect(names(random_effects),
                                                    c("individual_effects", "lvs"))]

    # AIC (see top of file): conditional likelihood without the ridge penalty.

    ridge_term <- if (has_LV)
      data$ridge_strength * sum(par[names(par) == "loadings"]^2) else 0
    nll_unpenalised <- opt$objective - ridge_term
    n_par <- sum(bd$upper > bd$lower)

    # Convergence diagnostic: largest gradient among parameters off their bounds.

    inner <- par > bd$lower + 1e-6 & par < bd$upper - 1e-6
    g <- try(as.numeric(obj$gr(par)), silent = TRUE)
    max_grad <- if (inherits(g, "try-error") || !any(inner)) NA_real_
                else max(abs(g[inner]))

    list(
      success         = TRUE,
      reason          = NA_character_,
      model           = model,
      par             = par,
      N_hat           = N_hat,
      se              = se,
      var_sampling    = var_sampling,
      var_param       = pv$variance,
      se_status       = pv$status,
      nll_penalised   = opt$objective,
      nll_unpenalised = nll_unpenalised,
      n_par           = n_par,
      aic             = 2 * nll_unpenalised + 2 * n_par,
      bic             = 2 * nll_unpenalised + n_par * log(D),
      max_grad        = max_grad,
      par_se          = pv$par_se,
      random_effects  = random_effects,
      probability_at_least_once = pi_hat
    )

  }, error = function(e) fit_failure(paste("error:", conditionMessage(e))))
}

# Fits one model. If the optimiser fails for a model with latent or random
# terms, it is retried from other starting values (loadings and sigma).
#   quad            list(nodes, weights) for this model, from make_quad_list()
#   DLLs            named list of DLL names from compile_and_load()
#   ridge_strength  coefficient of sum(Lambda^2); equals phi / 2 in Web Appendix A
#   max_N_ratio     fits with N_hat > max_N_ratio * D are treated as degenerate.
#   best_of_starts  FALSE (simulations): the first start that converges is used.
#                   TRUE (real data): every start is fitted and the one with the
#                   smallest likelihood is kept; n_starts_ok and n_starts_agree
#                   (starts within 0.01 of the best) are returned.

fit_cr_model <- function(model, y, X, num_lv = 1, quad = NULL, DLLs,
                         ridge_strength = 0.05,
                         loading_starts = c(0.25, 0.10, 0.50),
                         sigma_starts = c(0.5, 0.25, 1),
                         max_N_ratio = 50, best_of_starts = FALSE) {

  storage.mode(y) <- "double"
  storage.mode(X) <- "double"
  check_capture_data(y, X)

  data <- make_tmb_data(model, y, X, num_lv, quad, ridge_strength)

  n_attempts <- if (model_has_LV(model) || model_has_eps(model))
    length(loading_starts) else 1

  fits_ok <- list()

  for (a in seq_len(n_attempts)) {
    fit <- fit_once(
      model, data,
      start = make_start(model, y, X, num_lv, loading_start = loading_starts[a],
                         sigma_start = sigma_starts[a]),
      DLL = DLLs[[model]], num_lv = num_lv, max_N_ratio = max_N_ratio
    )
    fit$attempt <- a
    if (isTRUE(fit$success)) {
      if (!best_of_starts) return(fit)
      fits_ok[[length(fits_ok) + 1]] <- fit
    }
  }

  if (length(fits_ok) == 0) return(fit)

  # Keep the fit with the smallest penalised negative log-likelihood.

  nll <- vapply(fits_ok, function(f) f$nll_penalised, numeric(1))
  best <- fits_ok[[which.min(nll)]]
  best$n_starts_ok    <- length(fits_ok)
  best$n_starts_agree <- sum(nll - min(nll) < 0.01)

  best
}

#-------------------------------------------------------------------------------
# M_h model with an individual random effect (cpp/TMB_Mh_eps_sparse.cpp).
#-------------------------------------------------------------------------------

# Fits the CL M_h GLMM: logit p_i = beta_0 + x_i^T beta + sigma * e_i, with the
# same capture probability on every occasion for a given individual.
#   y     D x tau matrix of 0/1 capture histories (every row captured at least once)
#   x     D x p matrix of covariates (without the intercept)
#   quad  list(nodes, weights): a one-dimensional grid from make_sparse_normal_grid(1, level)
#   DLL   name of the compiled DLL (see compile_and_load())
# Returns a list with success, N_hat, se (sampling plus estimation variance), par,
# se_status ("ok", "repaired" or "failed") and probability_at_least_once. If the
# optimiser fails, the fit is retried from other starting values for sigma.

fit_mh_re <- function(y, x, quad, DLL = "TMB_Mh_eps_sparse",
                      sigma_starts = c(0.5, 0.25, 1), max_N_ratio = 50) {

  y <- as.matrix(y); storage.mode(y) <- "double"
  x <- as.matrix(x); storage.mode(x) <- "double"
  X <- cbind(intercept = 1, x)
  D <- nrow(y)
  check_capture_data(y, X)

  data <- list(y = y, X = X, sparse_nodes = quad$nodes,
               sparse_weights = quad$weights)

  fit <- fit_failure("no attempt")

  for (s in sigma_starts) {

    fit <- tryCatch({

      start <- list(betas = c(qlogis(min(max(mean(y), 0.02), 0.98)),
                              rep(0, ncol(x))),
                    individual_effects = rep(0, D),
                    logsigma_individual_effects = log(s))

      obj <- TMB::MakeADFun(data = data, parameters = start,
                            random = "individual_effects", DLL = DLL,
                            silent = TRUE)

      opt <- stats::nlminb(obj$par, obj$fn, obj$gr,
                           control = list(iter.max = 1000, eval.max = 1000))

      if (opt$convergence != 0 || !all(is.finite(opt$par)))
        stop("nlminb did not converge")

      par <- stats::setNames(opt$par, names(obj$par))
      pi_hat <- as.numeric(obj$report(obj$env$last.par.best)$probability_at_least_once)

      if (length(pi_hat) != D || any(!is.finite(pi_hat)) || any(pi_hat <= 0))
        stop("invalid capture probabilities")

      N_hat <- sum(1 / pi_hat)
      if (!is.finite(N_hat) || N_hat > max_N_ratio * D) stop("degenerate N_hat")

      var_sampling <- sum((1 - pi_hat) / pi_hat^2)

      pv <- robust_parameter_variance(obj, par, rep(-Inf, length(par)),
                                      rep(Inf, length(par)))

      list(success = TRUE, N_hat = N_hat,
           se = if (is.finite(pv$variance)) sqrt(var_sampling + pv$variance) else NA_real_,
           se_status = pv$status, par = par, nll = opt$objective,
           probability_at_least_once = pi_hat)

    }, error = function(e) fit_failure(conditionMessage(e)))

    if (isTRUE(fit$success)) break
  }

  fit
}
