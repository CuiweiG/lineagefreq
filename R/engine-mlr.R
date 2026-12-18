#' MLR engine (internal)
#'
#' Fits multinomial logistic regression to lineage frequency data.
#' Called by fit_model(engine = "mlr"). Not exported.
#'
#' BFGS gives a starting value, and Newton steps with the analytic
#' gradient and Hessian take it to the maximum of the likelihood,
#' where the score is zero to numerical precision. The covariance is
#' the inverse of that Hessian, which for this model is also the
#' Fisher information. If the Newton steps do not converge, which
#' happens when the maximum does not exist (a lineage without counts
#' in the window, for example), the BFGS result and its numerical
#' Hessian are used instead. With `ci_method = "quasi"` the
#' covariance is multiplied by the Pearson dispersion estimate when
#' that estimate is above 1.
#'
#' @noRd
.engine_mlr <- function(data,
                        pivot      = NULL,
                        ci_level   = 0.95,
                        window     = NULL,
                        ci_method  = "wald",
                        laplace_smooth = 0) {

  ci_methods <- c("wald", "quasi")
  if (!is.character(ci_method) || length(ci_method) != 1L ||
      is.na(ci_method) || !ci_method %in% ci_methods) {
    cli::cli_abort(
      "{.arg ci_method} must be one of {.val {ci_methods}}."
    )
  }

  # --- Apply time window ---
  if (!is.null(window)) {
    assert_pos_int(window, "window")
    max_date <- max(data$.date)
    data <- data[data$.date >= max_date - window, ]
  }

  # --- Filter to reliable time points ---
  data_fit <- data[data$.reliable, ]
  if (nrow(data_fit) == 0) {
    cli::cli_abort("No reliable time points after filtering.")
  }

  lineages <- sort(unique(data_fit$.lineage))
  n_lin    <- length(lineages)
  dates    <- sort(unique(data_fit$.date))
  n_tp     <- length(dates)

  if (n_lin < 2) cli::cli_abort("At least 2 lineages required.")
  if (n_tp  < 2) cli::cli_abort("At least 2 time points required.")

  # --- Select pivot ---
  # Use only the FIRST time point to avoid bias from lineages that
  # have already grown substantially by the end of the first quarter.
  if (is.null(pivot)) {
    first_date    <- dates[1L]
    first_tp_data <- data_fit[data_fit$.date == first_date, ]
    totals_by_lin <- tapply(first_tp_data$.count, first_tp_data$.lineage,
                            sum, na.rm = TRUE)
    pivot <- names(which.max(totals_by_lin))
  }
  if (!pivot %in% lineages) {
    cli::cli_abort(
      "Pivot {.val {pivot}} not found. Available: {.val {lineages}}."
    )
  }

  non_pivot <- setdiff(lineages, pivot)
  n_params  <- 2L * (n_lin - 1L)

  # --- Reshape to wide count matrix ---
  wide <- data_fit[, c(".date", ".lineage", ".count")]
  wide <- tidyr::pivot_wider(
    wide,
    names_from  = ".lineage",
    values_from = ".count",
    values_fill = 0L
  )
  wide <- dplyr::arrange(wide, .data$.date)

  count_mat  <- as.matrix(wide[, lineages, drop = FALSE])
  row_totals <- rowSums(count_mat)

  # Apply Laplace smoothing if requested
  if (laplace_smooth > 0) {
    count_mat  <- count_mat + laplace_smooth
    row_totals <- rowSums(count_mat)
  }

  # --- Time variable (in weeks) ---
  time_scale <- 7
  t_vec <- as.numeric(wide$.date - min(wide$.date)) / time_scale

  # --- Likelihood, score and information ---
  # Columns in the order pivot, then the other lineages, so that the
  # parameters are the intercepts and then the slopes of the others.
  y_mat <- count_mat[, c(pivot, non_pivot), drop = FALSE]

  # --- Negative log-likelihood ---
  # Kept in this form for the BFGS stage, so that a fit whose Newton
  # steps do not converge is the same as before they were added.
  nll <- function(par) {
    alphas <- par[seq_len(n_lin - 1L)]
    deltas <- par[(n_lin - 1L) + seq_len(n_lin - 1L)]

    alpha_full <- stats::setNames(c(0, alphas), c(pivot, non_pivot))[lineages]
    delta_full <- stats::setNames(c(0, deltas), c(pivot, non_pivot))[lineages]

    ll <- 0
    for (i in seq_len(n_tp)) {
      log_num   <- alpha_full + delta_full * t_vec[i]
      log_denom <- log_sum_exp(log_num)
      log_probs <- log_num - log_denom
      ll <- ll + sum(count_mat[i, ] * log_probs)
    }
    -ll
  }

  # --- Initial values ---
  mean_freq  <- colMeans(count_mat / row_totals)
  mean_freq  <- pmax(mean_freq, 1e-6)
  init_alpha <- log(mean_freq[non_pivot] / mean_freq[pivot])
  init_delta <- rep(0, n_lin - 1L)
  init_par   <- c(unname(init_alpha), init_delta)

  # --- Optimize ---
  opt <- stats::optim(
    par     = init_par,
    fn      = nll,
    method  = "BFGS",
    hessian = TRUE,
    control = list(maxit = 5000, reltol = 1e-12)
  )
  opt <- .mlr_refine(opt, y_mat, t_vec)

  # Only when neither BFGS nor the Newton steps converged
  if (opt$convergence != 0) {
    cli::cli_warn("Optimizer did not converge (code {opt$convergence}).")
  }

  # --- Extract estimates ---
  alpha_est <- opt$par[seq_len(n_lin - 1L)]
  delta_est <- opt$par[(n_lin - 1L) + seq_len(n_lin - 1L)]
  names(alpha_est) <- non_pivot
  names(delta_est) <- non_pivot

  growth_rates <- stats::setNames(
    c(0, delta_est), c(pivot, non_pivot)
  )[lineages]

  intercepts <- stats::setNames(
    c(0, alpha_est), c(pivot, non_pivot)
  )[lineages]

  # --- Variance-covariance matrix ---
  hess <- opt$hessian
  if (any(is.na(hess)) || rcond(hess) < .Machine$double.eps) {
    hess <- numDeriv::hessian(nll, opt$par)
  }
  vcov_mat <- tryCatch(
    solve(hess),
    error = function(e) {
      cli::cli_warn("Hessian singular; using generalized inverse.")
      MASS::ginv(hess)
    }
  )
  param_names <- c(paste0("alpha_", non_pivot),
                   paste0("delta_", non_pivot))
  rownames(vcov_mat) <- colnames(vcov_mat) <- param_names

  # --- Fitted values ---
  prob_mat <- .mlr_probs(opt$par, t_vec)
  colnames(prob_mat) <- c(pivot, non_pivot)
  prob_mat <- prob_mat[, lineages, drop = FALSE]
  fitted_df <- tibble::tibble(
    .date        = rep(dates, each = n_lin),
    .lineage     = rep(lineages, times = n_tp),
    .fitted_freq = as.vector(t(prob_mat))
  )

  # --- Dispersion ---
  disp <- .mlr_dispersion(count_mat, prob_mat)
  vcov_scale <- 1
  if (ci_method == "quasi") {
    if (is.na(disp$dispersion)) {
      cli::cli_warn(c(
        paste("The dispersion cannot be estimated:",
              "no residual degrees of freedom."),
        "i" = "The covariance matrix is not scaled."
      ))
    } else {
      vcov_scale <- max(1, disp$dispersion)
      if (disp$n_small > 0L) {
        cli::cli_warn(c(
          paste("The dispersion estimate is unreliable:",
                "{disp$n_small} expected count{?s} below 1",
                "(smallest {signif(disp$min_expected, 2)})."),
          "i" = "See the section on overdispersion in {.fn fit_model}."
        ))
      }
    }
  }
  vcov_mat <- vcov_mat * vcov_scale

  # --- Residuals ---
  obs_df <- data_fit[, c(".date", ".lineage", ".freq")]
  obs_df <- dplyr::rename(obs_df, .observed = ".freq")

  resid_df <- dplyr::left_join(fitted_df, obs_df,
                               by = c(".date", ".lineage"))

  # Pearson residuals
  p_hat <- resid_df$.fitted_freq
  n_t   <- row_totals[match(resid_df$.date, dates)]
  denom <- sqrt(p_hat * (1 - p_hat) / n_t)
  resid_df$.pearson_resid <- ifelse(
    !is.na(resid_df$.observed) & !is.na(denom) & denom > 0,
    (resid_df$.observed - p_hat) / denom,
    NA_real_
  )

  # --- Model fit statistics ---
  loglik_val <- -opt$value
  aic_val    <- 2 * n_params - 2 * loglik_val
  bic_val    <- log(n_tp) * n_params - 2 * loglik_val

  # --- Return list ---
  list(
    growth_rates  = growth_rates,
    intercepts    = intercepts,
    pivot         = pivot,
    lineages      = lineages,
    fitted_values = fitted_df,
    residuals     = resid_df,
    vcov_matrix   = vcov_mat,
    loglik        = loglik_val,
    aic           = aic_val,
    bic           = bic_val,
    nobs          = as.integer(sum(count_mat)),
    n_timepoints  = as.integer(n_tp),
    df            = as.integer(n_params),
    convergence   = opt$convergence,
    ci_method     = ci_method,
    dispersion    = disp$dispersion,
    df_residual   = disp$df_residual,
    vcov_scale    = vcov_scale,
    date_range    = range(dates),
    time_scale    = time_scale,
    .optim        = opt,
    .count_mat    = count_mat,
    .t_vec        = t_vec,
    .row_totals   = row_totals
  )
}


#' Fitted probabilities of the MLR model (internal)
#'
#' @param par Intercepts of the non-pivot lineages, then their slopes.
#' @param t_vec Time of each row.
#' @return A matrix with one row per time and one column per lineage,
#'   the pivot first.
#' @noRd
.mlr_probs <- function(par, t_vec) {
  k   <- length(par) / 2L
  eta <- cbind(
    0,
    matrix(par[seq_len(k)], length(t_vec), k, byrow = TRUE) +
      outer(t_vec, par[k + seq_len(k)])
  )
  eta <- eta - apply(eta, 1L, max)
  ex  <- exp(eta)
  ex / rowSums(ex)
}

#' Negative multinomial log-likelihood without the constant (internal)
#'
#' @param y_mat Count matrix, pivot in the first column.
#' @noRd
.mlr_nll <- function(par, y_mat, t_vec) {
  k   <- length(par) / 2L
  eta <- cbind(
    0,
    matrix(par[seq_len(k)], length(t_vec), k, byrow = TRUE) +
      outer(t_vec, par[k + seq_len(k)])
  )
  mx  <- apply(eta, 1L, max)
  lse <- mx + log(rowSums(exp(eta - mx)))
  -sum(y_mat * (eta - lse))
}

#' Gradient of the negative log-likelihood (internal)
#' @noRd
.mlr_gradient <- function(par, y_mat, t_vec) {
  res <- y_mat - rowSums(y_mat) * .mlr_probs(par, t_vec)
  res <- res[, -1L, drop = FALSE]
  -unname(c(colSums(res), colSums(t_vec * res)))
}

#' Hessian of the negative log-likelihood (internal)
#'
#' Equal to the Fisher information, because the logit link is
#' canonical for the multinomial distribution.
#' @noRd
.mlr_hessian <- function(par, y_mat, t_vec) {
  k     <- length(par) / 2L
  probs <- .mlr_probs(par, t_vec)[, -1L, drop = FALSE]
  n     <- rowSums(y_mat)
  x_mat <- cbind(1, t_vec)
  hess  <- matrix(0, 2L * k, 2L * k)
  for (a in 1:2) {
    for (b in 1:2) {
      w     <- n * x_mat[, a] * x_mat[, b]
      block <- -crossprod(probs, w * probs)
      diag(block) <- diag(block) + colSums(w * probs)
      hess[(a - 1L) * k + seq_len(k), (b - 1L) * k + seq_len(k)] <- block
    }
  }
  hess
}

#' Newton steps from a starting value to the maximum (internal)
#'
#' A step is halved until it does not increase the negative
#' log-likelihood. The iteration has converged when a full step
#' changes no parameter by more than `tol` (relative to the largest
#' parameter, if that is above 1) and the Hessian there is not
#' singular. It has not converged when the Hessian cannot be solved,
#' when no step helps, or after `max_iter` steps, as happens when the
#' likelihood has no maximum and the parameters drift without bound.
#'
#' @return A list with `par`, `value`, `hessian` and `converged`.
#' @noRd
.mlr_newton <- function(par, y_mat, t_vec, max_iter = 25L,
                        tol = 1e-7) {
  value     <- .mlr_nll(par, y_mat, t_vec)
  converged <- FALSE
  for (iter in seq_len(max_iter)) {
    grad <- .mlr_gradient(par, y_mat, t_vec)
    hess <- .mlr_hessian(par, y_mat, t_vec)
    if (!all(is.finite(hess)) ||
        rcond(hess) < .Machine$double.eps) {
      break
    }
    step <- tryCatch(solve(hess, grad), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    if (max(abs(step)) < tol * max(1, max(abs(par)))) {
      par       <- par - step
      value     <- .mlr_nll(par, y_mat, t_vec)
      converged <- TRUE
      break
    }
    accepted <- FALSE
    slack    <- 8 * .Machine$double.eps * abs(value)
    for (halving in 0:20) {
      par_new   <- par - step / 2^halving
      value_new <- .mlr_nll(par_new, y_mat, t_vec)
      if (is.finite(value_new) && value_new <= value + slack) {
        accepted <- TRUE
        break
      }
    }
    if (!accepted) break
    par   <- par_new
    value <- value_new
  }
  list(par = par, value = value,
       hessian = .mlr_hessian(par, y_mat, t_vec),
       converged = converged)
}

#' Refine a BFGS result with Newton steps (internal)
#'
#' Runs `.mlr_newton()` from the BFGS estimate in `opt`, the list
#' returned by `optim()`. When the Newton steps converge, their
#' estimate, value and Hessian replace those of BFGS and
#' `convergence` is 0, whatever BFGS reported: the result is at the
#' maximum. Otherwise `opt` is returned as BFGS left it. The code
#' reported by BFGS is kept in `bfgs_convergence`.
#'
#' @return `opt` with `newton_converged` and `bfgs_convergence` added.
#' @noRd
.mlr_refine <- function(opt, y_mat, t_vec) {
  newton <- .mlr_newton(opt$par, y_mat, t_vec)
  opt$newton_converged <- newton$converged
  opt$bfgs_convergence <- opt$convergence
  if (newton$converged) {
    opt$par         <- newton$par
    opt$value       <- newton$value
    opt$hessian     <- newton$hessian
    opt$convergence <- 0L
  }
  opt
}

#' Pearson dispersion estimate of a multinomial fit (internal)
#'
#' The Pearson chi-square statistic, the sum over time points and
#' lineages of (count - expected)^2 / expected, divided by the
#' residual degrees of freedom: (time points with sequences - 2)
#' times (lineages with sequences - 1). A lineage without any
#' sequence in the fitted window has no finite estimate and adds
#' about nothing to the statistic, so it is not counted.
#'
#' @param count_mat Counts, one row per time point.
#' @param prob_mat Fitted probabilities in the same layout.
#' @return A list with `pearson`, `df_residual`, `dispersion` (`NA`
#'   without residual degrees of freedom), and the number and the
#'   smallest of the positive expected counts below 1.
#' @noRd
.mlr_dispersion <- function(count_mat, prob_mat) {
  n        <- rowSums(count_mat)
  expected <- n * prob_mat
  cells    <- expected > 0
  pearson  <- sum((count_mat[cells] - expected[cells])^2 /
                    expected[cells])
  k_eff    <- sum(colSums(count_mat) > 0)
  df_res   <- as.integer((sum(n > 0) - 2L) * (k_eff - 1L))
  list(
    pearson     = pearson,
    df_residual = df_res,
    dispersion  = if (df_res > 0L) pearson / df_res else NA_real_,
    n_small     = sum(expected[cells] < 1),
    min_expected = if (any(cells)) min(expected[cells]) else NA_real_
  )
}
