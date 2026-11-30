suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

cfg <- yaml::read_yaml("scripts/config.yaml")

calculate_f <- function(beta, se) {
  # For a single association estimate, the squared t statistic is the
  # directly estimable first-stage F statistic. It avoids assuming that every
  # protein was inverse-normal transformed or otherwise variance-standardised.
  beta^2 / se^2
}

select_strong_instruments <- function(exposure_dt) {
  exposure_dt <- copy(exposure_dt)
  exposure_dt[, f := calculate_f(beta, se)]
  exposure_dt[f >= cfg$mr$minimum_f_statistic]
}

wald_ratio <- function(beta_exposure, beta_outcome, se_outcome) {
  estimate <- beta_outcome / beta_exposure
  se <- abs(se_outcome / beta_exposure)
  data.table(
    method = "Wald ratio",
    estimate = estimate,
    se = se,
    p = 2 * stats::pnorm(-abs(estimate / se)),
    n_instruments = 1L
  )
}

ivw_fixed <- function(beta_exposure, beta_outcome, se_outcome) {
  w <- 1 / se_outcome^2
  estimate <- sum(w * beta_exposure * beta_outcome) /
    sum(w * beta_exposure^2)
  se <- sqrt(1 / sum(w * beta_exposure^2))
  data.table(
    method = "IVW fixed effect",
    estimate = estimate,
    se = se,
    p = 2 * stats::pnorm(-abs(estimate / se)),
    n_instruments = length(beta_exposure)
  )
}

weighted_median_point <- function(beta_exposure, beta_outcome, se_outcome) {
  ratio <- beta_outcome / beta_exposure
  ratio_se <- abs(se_outcome / beta_exposure)
  weight <- 1 / ratio_se^2
  ord <- order(ratio)
  ratio <- ratio[ord]
  weight <- weight[ord] / sum(weight)
  ratio[which(cumsum(weight) >= 0.5)[1L]]
}

mr_egger <- function(beta_exposure, beta_outcome, se_outcome) {
  fit <- stats::lm(beta_outcome ~ beta_exposure, weights = 1 / se_outcome^2)
  coef <- summary(fit)$coefficients
  list(
    slope = data.table(
      method = "MR-Egger",
      estimate = coef["beta_exposure", "Estimate"],
      se = coef["beta_exposure", "Std. Error"],
      p = coef["beta_exposure", "Pr(>|t|)"],
      n_instruments = length(beta_exposure)
    ),
    intercept = data.table(
      estimate = coef["(Intercept)", "Estimate"],
      se = coef["(Intercept)", "Std. Error"],
      p = coef["(Intercept)", "Pr(>|t|)"]
    )
  )
}

run_core_mr <- function(harmonised_dt) {
  required <- c("beta_exposure", "se_exposure", "beta_outcome", "se_outcome")
  missing <- setdiff(required, names(harmonised_dt))
  if (length(missing) > 0L) {
    stop(sprintf("MR input is missing: %s", paste(missing, collapse = ", ")))
  }
  x <- harmonised_dt[
    is.finite(beta_exposure) & is.finite(se_exposure) & se_exposure > 0 &
      is.finite(beta_outcome) & is.finite(se_outcome) & se_outcome > 0
  ]
  x[, f := calculate_f(beta_exposure, se_exposure)]
  x <- x[f >= cfg$mr$minimum_f_statistic]
  if (nrow(x) == 0L) stop("No instruments passed the configured F threshold")
  if (nrow(x) == 1L) return(list(estimates = wald_ratio(
    x$beta_exposure, x$beta_outcome, x$se_outcome
  )))

  estimates <- ivw_fixed(x$beta_exposure, x$beta_outcome, x$se_outcome)
  estimates <- rbind(
    estimates,
    data.table(
      method = "Weighted median (point estimate only)",
      estimate = weighted_median_point(
        x$beta_exposure, x$beta_outcome, x$se_outcome
      ),
      se = NA_real_, p = NA_real_, n_instruments = nrow(x)
    )
  )
  egger <- NULL
  if (nrow(x) >= 3L) {
    egger <- mr_egger(x$beta_exposure, x$beta_outcome, x$se_outcome)
    estimates <- rbind(estimates, egger$slope)
  }
  list(estimates = estimates, egger_intercept = egger$intercept %||% NULL)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# LD clumping, allele harmonisation, reverse MR and Steiger filtering remain
# deliberately gated on a real candidate list and an ancestry-matched LD
# reference. The estimators above are auditable and do not require an online
# package installation; TwoSampleMR can still be used later as a cross-check.
message("Core MR helpers loaded. No MR estimates have been generated.")

