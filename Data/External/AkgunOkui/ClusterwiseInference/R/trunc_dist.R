# trunc_dist.R

#' Solve the quadratic inequality A φ² + B φ + C ≤ 0
#'
#' @param A Coefficient of φ²
#' @param B Coefficient of φ
#' @param C Constant term
#' @param tol Tolerance for numerical stability
#'
#' @return A numeric vector of length 2 or a matrix of intervals where the inequality holds.
#' @examples
#' solve_quadratic_inequality(1, 0, -1)   # [-1, 1]
#' solve_quadratic_inequality(1, 0, 1)    # empty set (no real root)
#' solve_quadratic_inequality(-1, 0, -1)  # (-Inf, Inf)
#' @export
solve_quadratic_inequality <- function(A, B, C, tol = 1e-10) {
  # Handle linear case
  if (abs(A) <= tol) {
    if (abs(B) <= tol) {
      return(if (C <= 0) c(-Inf, Inf) else numeric(0))  # All φ or none
    } else {
      root <- -C / B
      return(if (B > 0) c(-Inf, root) else c(root, Inf))
    }
  }
  
  D <- B^2 - 4 * A * C
  
  if (D < -tol) {
    # No real roots
    return(if (A < 0) c(-Inf, Inf) else numeric(0))
  }
  
  if (abs(D) <= tol) {
    # One root
    root <- -B / (2 * A)
    return(c(root, root))  # Touches x-axis at vertex
  }
  
  sqrtD <- sqrt(D)
  r1 <- (-B - sqrtD) / (2 * A)
  r2 <- (-B + sqrtD) / (2 * A)
  roots <- sort(c(r1, r2))
  
  if (A > 0) {
    return(roots)  # Between the roots
  } else {
    return(matrix(c(-Inf, roots[1], roots[2], Inf), ncol = 2, byrow = TRUE))  # Outside the roots
  }
}

# Linear complement solver (from KmeansInference)
#' Compute the complement of {φ : B φ + C <= 0}
#'
#' @param B numeric linear coefficient of φ
#' @param C numeric constant term
#' @param tol numeric tolerance for zero-checking (default 1e-8)
#' @return numeric interval vector representing the complement set
#' @keywords internal
#' 
compute_linear_ineq_complement <- function(B, C, tol = 1e-8) {
  if (abs(B) <= tol) {
    if (C > tol) {
      # quad(phi) = C > 0 for all phi: the observed assignment beats
      # the alternative along the entire path. Vacuous constraint,
      # nothing to forbid.
      return(numeric(0))
    }
    if (C < -tol) {
      # quad(phi) = C < 0 for all phi would contradict feasibility at
      # phi_obs (the selection event holds at the observed data).
      # This can only arise from numerical noise or a misaligned
      # (v, w) / history pair; skip the constraint but flag it.
      warning("compute_linear_ineq_complement: B ~ 0 and C < 0; ",
              "constraint infeasible at phi_obs, treated as numerical ",
              "degeneracy and skipped.")
      return(numeric(0))
    }
    # |C| <= tol: exact tie; contributes nothing.
    return(numeric(0))
  }
  ratio <- -C / B
  if (B > tol) {
    return(c(-Inf, ratio))   # {B phi + C <= 0} = (-Inf, -C/B]
  }
  c(ratio, Inf)              # B < 0: {B phi + C <= 0} = [-C/B, Inf)
}

# Quadratic complement solver (from KmeansInference)
#' Solve complement of {φ : A φ^2 + B φ + C <= 0}
#'
#' @param A numeric coefficient of φ^2
#' @param B numeric coefficient of φ
#' @param C numeric constant term
#' @param tol numeric tolerance
#' @return numeric interval vector
#' @keywords internal
solve_quadratic_ineq_complement <- function(A, B, C, tol = 1e-10) {
  scale <- max(abs(A), abs(B), abs(C), 1)
  if (abs(A) <= tol * scale) {
    return(compute_linear_ineq_complement(B, C, tol = tol * scale))
  }
  D <- B^2 - 4 * A * C
  if (D <= tol * scale^2) {
    if (A > 0) {
      # quad >= 0 everywhere (touches zero at most at the vertex):
      # the alternative never strictly wins; nothing to forbid.
      return(numeric(0))
    }
    # A < 0 and D <= 0: quad <= 0 everywhere would forbid the whole
    # line, contradicting feasibility at phi_obs. Numerical tie; skip.
    warning("solve_quadratic_ineq_complement: A < 0 and D <= 0; ",
            "constraint would forbid all phi, treated as numerical ",
            "degeneracy and skipped.")
    return(numeric(0))
  }
  sqrtD <- sqrt(D)
  if (B >= 0) {
    r1 <- (-B - sqrtD) / (2 * A)
    r2 <- (2 * C) / (-B - sqrtD)
  } else {
    r1 <- (-B + sqrtD) / (2 * A)
    r2 <- (2 * C) / (-B + sqrtD)
  }
  roots <- sort(c(r1, r2))
  if (A > 0) {
    return(c(roots[1], roots[2]))                       # between roots
  }
  c(-Inf, roots[1], roots[2], Inf)                      # outside roots
}

# ----- functions for computing tail probabilities of truncated chi-squared distributions -----
# ----- full credit to Shuxiao Chen, the writer of the outference package  -----
#' A helper function for approximating normal tail probabilities
#'
#' For \eqn{Z ~ N(0, 1)}, we have the approximation
#'     \eqn{P(Z \ge z) \approx }\code{magicfun(z)*exp(-z^2/2)}.
#'
#' @keywords internal
#'
#' @param z, the number where the function is evaluated.
#'
#' @return This function returns the value of the function evaluated at \code{z}.
#'
#' @references Bryc, Wlodzimierz. "A uniform approximation to the right normal tail integral."
#'     Applied mathematics and computation 127.2 (2002): 365-374.
magicfun = function(z){
  z2 <- z*z
  z3 <- z*z*z
  temp <- (z2 + 5.575192695 * z + 12.77436324) /
    (sqrt(2*pi) * z3 + 14.38718147*z2 + 31.53531977*z + 2*12.77436324)
  return(temp)
}

#' Make endpoints of intervals finite
#'
#' This function modifies a union of intervals with positive but possibly infinite endpoints
#'    into a union of intervals with positive and \emph{finite} endpoints, while ensuring
#'    the probability of a \eqn{N(0, 1)} falling into it numerically the same.
#'
#' @keywords internal
#'
#' @param E an "Intervals" object or a matrix where rows represents
#'     a union of intervals with \emph{positive} but possibly infinite endpoints.
#'
#' @return This function returns an "Intervals" object or a matrix depending on the input.
finiteE <- function(E) {
  ind.inf <- which(E == Inf)
  if (length(ind.inf) == 0) return(E)
  # we know there are some infinite entries
  E.max <- max(E[-ind.inf])
  E[which(E == Inf)] <- max(10000, E.max * 2)
  return(E)
}

#' Make endpoints of intervals positive
#'
#' This function modifies a union of intervals with possibly negative enpoints
#'     into a union of intervals with \emph{positive} endpoints, while ensuring
#'    the probability of a \eqn{N(0, 1)} falling into it numerically the same.
#'
#' @keywords internal
#'
#' @param E an "Intervals" object or a matrix where rows represents
#'     a union of intervals with \emph{positive} but possibly infinite endpoints.
#'
#' @return This function returns an "Intervals" object or a matrix depending on the input.
sortE <- function(E) {
  E.sorted <- lapply(1:nrow(E), function(i){
    temp <- as.numeric(E[i, ])
    if (temp[1] <= 0 & temp[2] <= 0) {
      return(sort(-temp))
    }
    if (temp[1] >= 0 & temp[2] >= 0) {
      return(sort(temp))
    }
    # we know temp[1] < 0, temp[2] > 0 OR temp[1] > 0, temp[2] < 0
    temp <- abs(temp)
    return(rbind(c(0, temp[1]), c(0, temp[2])))
  })
  E.sorted <- do.call(rbind, E.sorted)
  # in order to use the approximation, we translate Inf to a large number
  return(finiteE(E.sorted))
}

#' Comparison between two intervals
#'
#' This functions returns \code{TRUE} if and only if two intervals are the same.
#'
#' @keywords internal
#'
#' @param int1,int2 "Intervals" objects.
#'
#' @return This function returns the desired logical result.
isSameIntervals <- function(int1, int2) {
  
  # first make int1, int2 to the default order
  int1 <- intervals::reduce(int1)
  int2 <- intervals::reduce(int2)
  
  if (nrow(int1) != nrow(int2)) return(FALSE)
  
  # int1 and int2 has the same number of intervals
  
  if (sum(int1 != int2) > 0) return(FALSE)
  
  # int1 and int2 has the same elements
  return(TRUE)
}

#' Approximation of the ratio of two normal probabilities
#'
#' This function returns an approximation of \eqn{P(Z \in E1)/P(Z \in E2)}, where \eqn{Z ~ N(0, 1)}.
#'
#' @keywords internal
#'
#' @param E1,E2 "Intervals" objects or matrices where rows represents
#'     a union of intervals with \emph{positive and finite} endpoints.
#' @param scale scaling parameter.
#'
#' @return This function returns the value of the approximation.
#'
#' @references Bryc, Wlodzimierz. "A uniform approximation to the right normal tail integral."
#'     Applied mathematics and computation 127.2 (2002): 365-374.
TNRatioApprox <- function(E1, E2, scale = NULL) {
  
  if (is.null(scale)) {
    temp <- (c(E1, E2))^2
    scale.grid <- stats::quantile(temp, probs = seq(0, 1, 0.2))
    
    for(scale in scale.grid) {
      temp <- TNRatioApprox(E1, E2, scale = scale)
      if (!is.na(temp)) {
        return(temp)
      }
      # if temp is NaN, proceed to the next loop
    }
    
    # if all scale.grid does not work, then return NaN
    return(NaN)
  }
  num1 <- magicfun(E1[, 1]) * exp(-(E1[, 1]^2 - scale)/2)
  num2 <- magicfun(E1[, 2]) * exp(-(E1[, 2]^2 - scale)/2)
  denom1 <- magicfun(E2[, 1]) * exp(-(E2[, 1]^2 - scale)/2)
  denom2 <- magicfun(E2[, 2]) * exp(-(E2[, 2]^2 - scale)/2)
  res <- sum(num1-num2)/sum(denom1-denom2)
  return(res)
}

#' Probability of a standard normal in a single interval
#'
#' This function returns \eqn{P(lo \le Z \le up)}, where \eqn{Z ~ N(0, 1)}.
#'
#' @keywords internal
#'
#' @param lo,up quantiles.
#'
#' @return This function returns the desired probability.
TNProbEachInt <- function(lo, up) {
  if (up == Inf) {
    return(stats::pnorm(lo, 0, 1, lower.tail = FALSE))
  }
  # we know up < Inf, want P(lo <= X <= up).
  # we want small - small (big - big will mask small numbers),
  
  try1 <- stats::pnorm(lo, 0, 1, lower.tail = FALSE) - stats::pnorm(up, 0, 1, lower.tail = FALSE)
  if (try1 != 0) return(try1)
  
  try2 <- stats::pnorm(up, 0, 1, lower.tail = TRUE) - stats::pnorm(lo, 0, 1, lower.tail = TRUE)
  return(try2)
  
}

#' Probability of a standard normal in a union of intervals
#'
#' This function returns \eqn{P(Z \in E)}, where \eqn{Z ~ N(0, 1)}.
#'
#' @keywords internal
#'
#' @param E an "Intervals" object or a matrix where rows represents
#'     a union of disjoint intervals.
#'
#' @return This function returns the desired probability.
TNProb <- function(E) {
  # sum cdf over each disjoint interval of E
  res <- sum(sapply(1:nrow(E), function(v) {
    return(TNProbEachInt(E[v, 1], E[v, 2]))
  }))
  return(res)
}

#' Survival function of truncated normal distribution
#'
#' This function returns the upper tail probability of a truncated normal distribution
#'     at quantile \code{q}.
#'
#' Let \eqn{X} be a normal random variable with \code{mean} and \code{sd}. Truncating
#'     \eqn{X} to the set \eqn{E} is equivalent to conditioning on \eqn{{X \in E}}. So this function
#'     returns \eqn{P(X \ge q | X \in E)}.
#'
#' @keywords internal
#'
#' @param q the quantile.
#' @param mean the mean parameter
#' @param sd the standard deviation
#' @param E the truncation set, an "Intervals" object or a matrix where rows represents
#'     a union of disjoint intervals.
#' @param approx should the approximation algorithm be used? Default is \code{FALSE},
#'     where the approximation is not used in the first place. But when the result is wacky,
#'     the approximation will be used.
#'
#' @return This function returns the value of the survival function evaluated at quantile \code{q}.
#'
#' @references Bryc, Wlodzimierz. "A uniform approximation to the right normal tail integral."
#'     Applied mathematics and computation 127.2 (2002): 365-374.
TNSurv <- function(q, mean, sd, E, approx = FALSE) {
  # check if truncation is empty (i.e. truncated to the empty set)
  if (nrow(E) == 0) {
    stop("truncation set is empty")
  }
  
  # check if truncation is the whole real line
  if (isSameIntervals(E, intervals::Intervals(c(-Inf, Inf)))) {
    return(stats::pnorm(q, mean, sd, lower.tail = FALSE))
  }
  
  # E is not empty and is not the whole real line,
  # i.e. 0 < P(X in E) < 1
  
  # we want P(X > q | X in E) = P(X >= q AND X in E) / P(X in E)
  # {X >= q} = {Z >= (q-mean)/sd}
  # {X in E} = {Z in (E-mean)/sd}
  # Z ~ N(0, 1)
  q <- (q-mean)/sd
  E <- (E-mean)/sd
  mean <- 0
  sd <- 1
  q2 <- q*q
  region <- suppressWarnings(intervals::interval_intersection(E, intervals::Intervals(c(q, Inf))))
  # check if the result is 0 or 1
  if(nrow(region) == 0) return(0)
  if (isSameIntervals(E, region)) return(1)
  
  # transform region and E so that intervals have positive endpoints
  region <- sortE(region)
  E <- sortE(E)
  
  # we want P(Z in region) / P(Z in E)
  # try approximate calculation
  if (approx) {
    res <- TNRatioApprox(region, E, scale = q2)
    if (is.nan(res)) { # try approximation one more time
      res <- TNRatioApprox(region, E, scale = NULL)
    }
    return(max(0, min(1, res)))
  }
  
  # try exact calculation
  denom <- TNProb(E)
  num <- TNProb(region)
  
  if (denom < 1e-100 || num < 1e-100) {
    res <- TNRatioApprox(region, E, scale = q2)
    if (is.nan(res)) { # try approximation one more time
      res <- TNRatioApprox(region, E, scale = NULL)
    }
    return(max(0, min(1, res)))
  }
  
  # we know denom and num are both reasonably > 0
  
  res <- num / denom
  # force the result to lie in [0, 1]
  return(max(0, min(1, res)))
}

#' Approximation of the ratio of two chi-squared probabilities
#'
#' This function returns an approximation of \eqn{P(X \in E1)/P(X \in E2)}, where
#'     \eqn{X} is a central chi-squared random variable with \code{df} degrees of freedom.
#'
#' @keywords internal
#'
#' @param df degree of freedom of the chi-squared random variable.
#' @param E1,E2 "Intervals" objects or matrices where rows represents
#'     a union of intervals with \emph{positive and finite} endpoints.
#'
#' @return This function returns the value of the approximation.
#'
#' @references Bryc, Wlodzimierz. "A uniform approximation to the right normal tail integral."
#'     Applied mathematics and computation 127.2 (2002): 365-374.
#' @references Canal, Luisa. "A normal approximation for the chi-square distribution."
#'     Computational statistics & data analysis 48.4 (2005): 803-808.
TChisqRatioApprox <- function(df, E1, E2) {
  
  # the transform that makes x into a N(0, 1) r.v. such that
  # P(X >= x) = P(Z >= Chisq2N(x)), X ~ chisq(df), Z ~ N(0, 1)
  # this function can take either scaler, vector or matrix
  Chisq2N <- function(x, df, tol = 1e-6) {
    
    if (is.numeric(x) && length(x) == 1) {
      if (x <= tol) { # x <= 0
        return(-Inf)
      }
      if (x == Inf) {
        return(Inf)
      }
      # we know x > 0 and x is finite
      x <- (x/df)^(1/6) - (1/2) * (x/df)^(1/3) + (1/3) * (x/df)^(1/2)
      mu <- 5/6 - 1/(9*df) - 7/(648*df^2) + 25/(2187*df^3)
      sig <- sqrt(1/(18*df) + 1/(162*df^2) - 37/(11664*df^3))
      return((x-mu)/sig)
    }
    
    if (is.vector(x)) {
      return(vapply(X = x, FUN = Chisq2N, FUN.VALUE = 0.1, df = df))
    }
    
    if (is.matrix(x)) {
      return(structure(vapply(X = x, FUN = Chisq2N, FUN.VALUE = 0.1, df = df), dim = dim(x)))
    }
    
    return(intervals::Intervals())
    
  }
  
  E1 <- Chisq2N(E1, df)
  E1 <- sortE(E1) # notice that Chisq2N can be negative
  E2 <- Chisq2N(E2, df)
  E2 <- sortE(E2)
  
  # now we want P(Z in E1) / P(Z in E2), Z ~ N(0, 1)
  return(TNRatioApprox(E1, E2))
}

# cw_quad_leq_zero_intervals (used as the ALLOWED set for the IC event)
# has the mirror-image vulnerability: its A ~ 0, B ~ 0, C > tol branch
# returns the empty set, which annihilates the truncation set through
# the intersection even though IC(G_sel) <= IC(g) holds at the observed
# data by construction of the selection. Every IC inequality must hold
# at phi_obs, so an inequality whose interval excludes phi_obs is
# numerically corrupted and can be validly dropped.
#
# Usage: pass phi_obs = sqrt(res$statistic) when calling
# cw_add_ic_conditioning (or leave NULL to keep the old behaviour).
cw_add_ic_conditioning <- function(phi_intervals, ic_quadratics,
                                   tol = 1e-10, phi_obs = NULL,
                                   phi_tol = 1e-7) {
  ints <- lapply(seq_len(nrow(ic_quadratics)), function(j) {
    cw_quad_leq_zero_intervals(ic_quadratics$A[j], ic_quadratics$B[j],
                               ic_quadratics$C[j], tol = tol)
  })
  if (!is.null(phi_obs)) {
    keep <- vapply(ints, function(int) {
      M <- as.matrix(int)
      if (nrow(M) == 0L) return(FALSE)
      any(M[, 1] - phi_tol <= phi_obs & phi_obs <= M[, 2] + phi_tol)
    }, logical(1))
    if (any(!keep)) {
      warning(sum(!keep), " IC inequality(ies) excluded phi_obs; ",
              "treated as numerical degeneracy and skipped.")
      ints <- ints[keep]
    }
  }
  ic_int <- cw_intersect_many_intervals(ints)
  out <- suppressWarnings(intervals::interval_intersection(phi_intervals, ic_int))
  suppressWarnings(intervals::reduce(out, check_valid = FALSE))
}

cw_intervals_from_forbidden <- function(forbidden, lower = 0) {
  if (length(forbidden) == 0) return(intervals::Intervals(c(lower, Inf)))
  M <- do.call(rbind, lapply(forbidden, function(x) matrix(as.numeric(x), ncol = 2, byrow = TRUE)))
  M <- M[is.finite(rowSums(abs(M))) | is.infinite(rowSums(abs(M))), , drop = FALSE]
  if (nrow(M) == 0) return(intervals::Intervals(c(lower, Inf)))
  forbidden_int <- suppressWarnings(intervals::reduce(intervals::Intervals_full(M), check_valid = FALSE))
  allowed <- suppressWarnings(intervals::interval_complement(forbidden_int))
  suppressWarnings(intervals::interval_intersection(intervals::Intervals(c(lower, Inf)), allowed))
}

cw_phi_to_stat_intervals <- function(phi_intervals) {
  if (is.null(phi_intervals) || nrow(phi_intervals) == 0) return(intervals::Intervals(matrix(numeric(0), 0, 2)))
  E <- as.matrix(phi_intervals)
  E <- E[E[, 2] >= 0, , drop = FALSE]
  if (nrow(E) == 0) return(intervals::Intervals(matrix(numeric(0), 0, 2)))
  E[, 1] <- pmax(E[, 1], 0)
  H <- cbind(E[, 1]^2, E[, 2]^2)
  suppressWarnings(intervals::reduce(intervals::Intervals(H), check_valid = FALSE))
}

cw_selective_chisq_pvalue <- function(H_obs, df, phi_intervals, tol = 1e-9) {
  H_trunc <- cw_phi_to_stat_intervals(phi_intervals)
  if (nrow(H_trunc) == 0) return(NA_real_)
  H_trunc <- suppressWarnings(intervals::interval_union(
    H_trunc,
    intervals::Intervals(c(max(0, H_obs - tol), H_obs + tol)),
    check_valid = FALSE
  ))
  tail_region <- suppressWarnings(intervals::interval_intersection(
    intervals::Intervals(c(H_obs, Inf)), H_trunc
  ))
  if (nrow(tail_region) == 0) return(0)
  TChisqRatioApprox(df, tail_region, H_trunc)
}