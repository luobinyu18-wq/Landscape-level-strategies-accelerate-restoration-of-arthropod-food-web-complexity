




.log_diff_exp <- function(log_x, log_y) {
  if (is.infinite(log_y) && log_y < 0) return(log_x)
  if (log_y > log_x) stop("Invalid ordering in log probability subtraction.")
  if (log_x == log_y) return(-Inf)
  log_x + log(-expm1(log_y - log_x))
}

.normal_log_interval <- function(lower, upper, mean, sd) {
  if (lower >= upper) return(-Inf)
  a <- (lower - mean) / sd
  b <- (upper - mean) / sd
  if (a >= b) return(-Inf)
  
  
  if (is.finite(a) && is.finite(b)) {
    width <- b - a
    middle <- a / 2 + b / 2
    if (width * max(1, abs(middle)) < 1e-5) {
      correction <- (middle^2 - 1) * width^2 / 24 +
        (middle^4 - 6 * middle^2 + 3) * width^4 / 1920
      return(dnorm(middle, log = TRUE) + log(width) + log1p(correction))
    }
  }
  if (a >= 0) {
    return(.log_diff_exp(pnorm(a, lower.tail = FALSE, log.p = TRUE),
                         pnorm(b, lower.tail = FALSE, log.p = TRUE)))
  }
  .log_diff_exp(pnorm(b, log.p = TRUE), pnorm(a, log.p = TRUE))
}

.quadratic_real_roots <- function(a, b, c) {
  if (a == 0) return(if (b == 0) numeric(0) else -c / b)
  coefficient_scale <- max(abs(c(a, b, c)))
  a <- a / coefficient_scale
  b <- b / coefficient_scale
  c <- c / coefficient_scale
  discriminant <- b^2 - 4 * a * c
  tolerance <- 64 * .Machine$double.eps * (b^2 + abs(4 * a * c))
  if (discriminant < -tolerance) return(numeric(0))
  discriminant <- max(0, discriminant)
  if (discriminant == 0) return(-b / (2 * a))
  
  q <- -0.5 * (b + if (b >= 0) sqrt(discriminant) else -sqrt(discriminant))
  c(q / a, c / q)
}

normal_overlap_exact <- function(mu1, sd1, mu2, sd2,
                                 lo1 = -Inf, hi1 = Inf,
                                 lo2 = -Inf, hi2 = Inf) {
  values <- c(mu1, sd1, mu2, sd2, lo1, hi1, lo2, hi2)
  if (length(values) != 8L || anyNA(values) ||
      !all(is.finite(c(mu1, sd1, mu2, sd2))) || sd1 <= 0 || sd2 <= 0 ||
      lo1 >= hi1 || lo2 >= hi2) {
    stop("Supply scalar finite means, positive finite SDs and ordered supports.")
  }
  lower <- max(lo1, lo2)
  upper <- min(hi1, hi2)
  if (lower >= upper) return(0)
  log_z1 <- .normal_log_interval(lo1, hi1, mu1, sd1)
  log_z2 <- .normal_log_interval(lo2, hi2, mu2, sd2)
  if (!all(is.finite(c(log_z1, log_z2)))) {
    stop("A truncation interval has numerically unresolvable probability.")
  }

  
  
  ratio <- sd1 / sd2
  offset <- (mu1 - mu2) / sd2
  a <- if (sd1 == sd2) 0 else 0.5 * (ratio - 1) * (ratio + 1)
  b <- ratio * offset
  c <- 0.5 * offset^2 + log(sd2 / sd1) + log_z2 - log_z1
  if (!all(is.finite(c(a, b, c)))) stop("Normal parameters exceed numeric range.")
  roots <- .quadratic_real_roots(a, b, c)
  t_lower <- (lower - mu1) / sd1
  t_upper <- (upper - mu1) / sd1
  roots <- roots[is.finite(roots) & roots > t_lower & roots < t_upper]
  cuts <- sort(unique(c(t_lower, roots, t_upper)))
  result <- 0
  coefficient_scale <- max(1, abs(c(a, b, c)))
  for (i in seq_len(length(cuts) - 1L)) {
    left <- cuts[i]
    right <- cuts[i + 1L]
    probe <- if (is.finite(left) && is.finite(right)) left / 2 + right / 2 else
      if (is.finite(left)) left + max(1, abs(left) * 0.1) else
      if (is.finite(right)) right - max(1, abs(right) * 0.1) else 0
    log_density_order <- ((a / coefficient_scale) * probe + b / coefficient_scale) *
      probe + c / coefficient_scale
    x_left <- if (is.infinite(left)) left else mu1 + sd1 * left
    x_right <- if (is.infinite(right)) right else mu1 + sd1 * right
    log_piece <- if (log_density_order <= 0) {
      .normal_log_interval(x_left, x_right, mu1, sd1) - log_z1
    } else {
      .normal_log_interval(x_left, x_right, mu2, sd2) - log_z2
    }
    result <- result + exp(log_piece)
  }
  if (!is.finite(result) || result < -1e-12 || result > 1 + 1e-10) {
    stop("Invalid overlap coefficient; inspect numerical inputs.")
  }
  min(1, max(0, result))
}


normal_overlap <- function(mu1, sd1, mu2, sd2) {
  normal_overlap_exact(mu1, sd1, mu2, sd2)
}
truncated_overlap <- function(mu1, sd1, lo1, hi1, mu2, sd2, lo2, hi2) {
  normal_overlap_exact(mu1, sd1, mu2, sd2, lo1, hi1, lo2, hi2)
}
