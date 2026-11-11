#!/usr/bin/env Rscript
















args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the removal_comparison directory.")
module <- normalizePath(args[1], mustWork = TRUE)
input_dir <- file.path(module, "original_ascending_lnrr/inputs")
output_dir <- file.path(module, "original_ascending_lnrr/marginalized_intervals/results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

gauss_legendre <- function(n) {
  k <- seq_len(n - 1L)
  beta <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1L)] <- beta
  J[cbind(k + 1L, k)] <- beta
  e <- eigen(J, symmetric = TRUE)
  list(theta = (e$values + 1) * pi / 4,
    weights = 2 * e$vectors[1, ]^2 * pi / 4)
}

quadrature <- function(d, n_angle, span, relative_tolerance) {
  g <- factor(d$NO, levels = c("LH", "HH", "ED", "NG"))
  n <- as.numeric(table(g))
  names(n) <- levels(g)
  stopifnot(all(n > 0), !anyDuplicated(d$plot.ID), all(is.finite(d$lnRR)))
  mu <- tapply(d$lnRR, g, mean)
  sse <- sum((d$lnRR - mu[as.character(g)])^2)
  residual_df <- nrow(d) - length(n)
  gl <- gauss_legendre(n_angle)
  angular_density <- function(s) {
    tau <- outer(s, sin(gl$theta))
    sigma <- outer(s, cos(gl$theta))
    
    product <- (2 * dcauchy(tau, location = 0, scale = 1)) *
      (2 * dt(sigma / 2.5, df = 3) / 2.5)
    as.vector(product %*% gl$weights)
  }
  log_density_x <- function(x) {
    -(residual_df - 2) * x - sse / (2 * exp(2 * x)) +
      log(angular_density(exp(x)))
  }
  mode <- optimize(function(x) -log_density_x(x), c(-15, 5), tol = 1e-12)$minimum
  peak <- log_density_x(mode)
  density_x <- function(x) exp(log_density_x(x) - peak)
  integrate_x <- function(fun) integrate(fun, mode - span, mode + span,
    rel.tol = relative_tolerance, abs.tol = 1e-13, subdivisions = 1000L)
  normalizer <- integrate_x(density_x)
  mixture_cdf <- function(q, lower.tail = TRUE) {
    value <- integrate_x(function(x) {
      pnorm(q / exp(x), lower.tail = lower.tail) * density_x(x)
    })$value / normalizer$value
    pmin(1, pmax(0, value))
  }
  probabilities <- c(`95` = .975, `80` = .90, `50` = .75)
  q <- vapply(probabilities, function(probability) {
    uniroot(function(value) mixture_cdf(value) - probability,
      c(0, 5 * sqrt(sse / residual_df)), tol = 1e-12)$root
  }, numeric(1))
  expected_s_squared <- integrate_x(function(x) {
    exp(2 * x) * density_x(x)
  })$value / normalizer$value
  cdf_errors <- vapply(seq_along(q), function(i) {
    mixture_cdf(q[i]) - probabilities[i]
  }, numeric(1))
  
  
  
  
  left <- mode - span
  right <- mode + span
  left_rate <- sse * exp(-2 * left) - (residual_df + 4)
  right_rate <- (residual_df - 2) - sse * exp(-2 * right)
  stopifnot(left_rate > 0, right_rate > 0)
  log_left_bound <- log_density_x(left) - peak - log(left_rate) - log(normalizer$value)
  log_right_bound <- log_density_x(right) - peak - log(right_rate) - log(normalizer$value)
  list(n = n, mu = mu, q = q, sse = sse,
    expected_s_squared = expected_s_squared, mixture_cdf = mixture_cdf,
    cdf_errors = cdf_errors, normalizer_error = normalizer$abs.error,
    log_left_tail_bound = log_left_bound, log_right_tail_bound = log_right_bound)
}

group_rows <- contrast_rows <- list()
for (scenario in c("fixed_rewiring", "fixed_extinction")) {
  d <- read.csv(file.path(input_dir, paste0(scenario, "_original_model_data.csv")))
  stopifnot(nrow(d) == if (scenario == "fixed_rewiring") 66L else 70L)
  coarse <- quadrature(d, n_angle = 64L, span = 6, relative_tolerance = 1e-11)
  precise <- quadrature(d, n_angle = 128L, span = 8, relative_tolerance = 1e-12)
  stopifnot(max(abs(coarse$q - precise$q)) < 1e-10,
    abs(coarse$expected_s_squared - precise$expected_s_squared) < 1e-12,
    max(abs(precise$cdf_errors)) < 1e-10,
    precise$log_left_tail_bound < log(1e-12),
    precise$log_right_tail_bound < log(1e-12))
  for (group in names(precise$mu)) {
    n <- precise$n[group]
    mean <- precise$mu[group]
    lower <- mean - precise$q / sqrt(n)
    upper <- mean + precise$q / sqrt(n)
    
    
    row <- data.frame(scenario = scenario, group = group, n = unname(n),
      mean_lnRR = unname(mean), median_lnRR = unname(mean),
      posterior_sd = sqrt(precise$expected_s_squared / unname(n)),
      geometric_mean_RR = exp(unname(mean)),
      relative_AUC_change_percent = 100 * expm1(unname(mean)),
      probability_below_zero = precise$mixture_cdf(-unname(mean) * sqrt(unname(n))),
      probability_above_zero = precise$mixture_cdf(-unname(mean) * sqrt(unname(n)), lower.tail = FALSE))
    for (level in names(precise$q)) {
      row[[paste0("lower_", level)]] <- unname(lower[level])
      row[[paste0("upper_", level)]] <- unname(upper[level])
      row[[paste0("relative_change_lower_", level)]] <- 100 * expm1(unname(lower[level]))
      row[[paste0("relative_change_upper_", level)]] <- 100 * expm1(unname(upper[level]))
    }
    group_rows[[paste(scenario, group)]] <- row
  }
  mean <- unname(precise$mu["HH"] - precise$mu["LH"])
  scale <- sqrt(1 / precise$n["HH"] + 1 / precise$n["LH"])
  lower <- mean - precise$q * scale
  upper <- mean + precise$q * scale
  row <- data.frame(scenario = scenario,
    contrast = "HH minus LH in ln(Sorted AUC / Random AUC)",
    n_high = unname(precise$n["HH"]), n_low = unname(precise$n["LH"]),
    mean_difference = mean, median_difference = mean,
    posterior_sd = sqrt(precise$expected_s_squared) * unname(scale),
    ratio_of_response_ratios = exp(mean),
    relative_ratio_difference_percent = 100 * expm1(mean),
    probability_positive = precise$mixture_cdf(mean / unname(scale)),
    probability_negative = precise$mixture_cdf(mean / unname(scale), lower.tail = FALSE))
  for (level in names(precise$q)) {
    row[[paste0("lower_", level)]] <- unname(lower[level])
    row[[paste0("upper_", level)]] <- unname(upper[level])
    row[[paste0("ratio_lower_", level)]] <- exp(unname(lower[level]))
    row[[paste0("ratio_upper_", level)]] <- exp(unname(upper[level]))
    row[[paste0("relative_ratio_difference_lower_", level)]] <- 100 * expm1(unname(lower[level]))
    row[[paste0("relative_ratio_difference_upper_", level)]] <- 100 * expm1(unname(upper[level]))
  }
  contrast_rows[[scenario]] <- row
  cat("\nSCENARIO:", scenario, "\n")
  cat("SSE:", format(precise$sse, digits = 16), "\n")
  cat("Normal-scale-mixture quantiles (95/80/50):\n")
  print(precise$q, digits = 15)
  cat("Maximum quantile change (64/128 angle nodes, spans 6/8):",
    max(abs(coarse$q - precise$q)), "\n")
  cat("E[s^2] change:", abs(coarse$expected_s_squared - precise$expected_s_squared), "\n")
  cat("Integration absolute-error estimate:", precise$normalizer_error, "\n")
  cat("Maximum CDF inversion residual:", max(abs(precise$cdf_errors)), "\n")
  cat("Log upper bounds on omitted posterior mass, left/right:",
    precise$log_left_tail_bound, precise$log_right_tail_bound, "\n")
}
groups <- do.call(rbind, group_rows)
contrasts <- do.call(rbind, contrast_rows)
rownames(groups) <- rownames(contrasts) <- NULL
write.csv(groups, file.path(output_dir, "quadrature_group_effects.csv"), row.names = FALSE)
write.csv(contrasts, file.path(output_dir, "quadrature_high_low_contrasts.csv"), row.names = FALSE)
print(groups[c("scenario", "group", "n", "mean_lnRR", "lower_95", "upper_95")], digits = 12)
print(contrasts[c("scenario", "mean_difference", "lower_95", "upper_95", "probability_positive")], digits = 12)
