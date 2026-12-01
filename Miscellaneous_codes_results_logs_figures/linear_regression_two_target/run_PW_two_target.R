# ==============================================================================
# run_PW_two_target_OPTIMIZED.R
#
# High-performance, low-latency Penalized-Wald (PW) Repro for a 2-target model.
#
#   Target:   beta = (beta1, beta0)   p = 2
#   Nuisance: eta  = (mu, tau, sa)    q = 3
#   Release:  s in R^5                k = 5
#
# Jacobian: CENTRAL FINITE DIFFERENCES (Accelerated)
# Area:     FULL MIDPOINT-GRID INVERSION (Exact Midpoint Sums, No Row Skips)
# ==============================================================================

# ==============================================================================
# 1. PATHS & INITIALIZATION
# ==============================================================================

PROJECT_DIR <- path.expand("~/R_Simuls/linear_regression_two_target")
PW_DIR      <- file.path(PROJECT_DIR, "results_PW")
PW_REP_DIR  <- file.path(PW_DIR, "per_replication")
PW_GRID_DIR <- file.path(PW_DIR, "grids")

for (d in c(PROJECT_DIR, PW_DIR, PW_REP_DIR, PW_GRID_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ==============================================================================
# 2. SIMULATION SETTINGS
# ==============================================================================

# Ground truth (used only to generate the observed release and evaluate coverage)
mu_x   <-  0.5
tau_x  <-  1.0
sa_eps <-  0.5

beta1_true <-  1.0
beta0_true <- -0.5

beta_true   <- c(beta1_true, beta0_true)
theta_truth <- c(beta1_true, beta0_true, mu_x, tau_x, sa_eps)

n_obs <- 100L
reps  <- 124L

alpha <- 0.05
delta <- 2.0

ep       <- 1.0
ep_split <- ep / sqrt(5)

R_synthetic <- 200L
R_aux       <- 100L  # High-efficiency auxiliary setting
h_fd        <- 1e-3

lambda_current <- 1 / log(n_obs)
rank_threshold <- floor(alpha * (R_synthetic + 1L)) + 1L
finite_R_bound <- 1 - (rank_threshold - 1L) / (R_synthetic + 1L)

nuisance_lower <- c(-5.0, 0.001, 0.001)
nuisance_upper <- c( 5.0, 5.0,   5.0)
neutral_start  <- c( 0.0, delta / 2, delta / 2)
MAXIT <- 100L

# Noise scales (Gaussian DP)
NOISE_S1 <- (2 * delta)   / (n_obs * ep_split)
NOISE_S2 <- (2 * delta)   / (n_obs * ep_split)
NOISE_S3 <- (delta^2)     / (n_obs * ep_split)
NOISE_S4 <- (delta^2)     / (n_obs * ep_split)
NOISE_S5 <- (2 * delta^2) / (n_obs * ep_split)
DELTA_SQ <- delta^2

# Prespecified symmetric target box
BETA1_LOWER <- -3.00
BETA1_UPPER <-  3.00
BETA0_LOWER <- -3.00
BETA0_UPPER <-  3.00

COARSE_STEP <- 0.25
FINE_STEP   <- 0.05
COARSE_MARGIN_CELLS <- 2L

exact_cells <- function(lo, hi, h, name) {
  n <- (hi - lo) / h
  if (abs(n - round(n)) > 1e-9) {
    stop(sprintf("%s: (%g - %g)/%g = %.6f is not integer; cannot tile", name, hi, lo, h, n))
  }
  lo + (seq_len(as.integer(round(n))) - 0.5) * h
}

COARSE_B1 <- exact_cells(BETA1_LOWER, BETA1_UPPER, COARSE_STEP, "coarse beta1")
COARSE_B0 <- exact_cells(BETA0_LOWER, BETA0_UPPER, COARSE_STEP, "coarse beta0")
FINE_B1   <- exact_cells(BETA1_LOWER, BETA1_UPPER, FINE_STEP,   "fine beta1")
FINE_B0   <- exact_cells(BETA0_LOWER, BETA0_UPPER, FINE_STEP,   "fine beta0")

# Anchor-relative multiplier candidate set (non-oracle)
AREA_MU_MULT  <- c(-1.0, 0.0, 1.0)
AREA_TAU_MULT <- c( 0.6, 1.0, 1.6)
AREA_SA_MULT  <- c( 0.25, 0.5, 1.0)

BENCH_AREA_PW <- 0.7101
BENCH_COV_PW  <- 0.950000

FIRST_ORDER_AREA_RATIO <- qchisq(1 - alpha, df = 5) / qchisq(1 - alpha, df = 2)

FINITE_LAMBDA_AREA_RATIO <- local({
  set.seed(20260101)
  NQ <- 2000000L
  q <- (1 + lambda_current) * rchisq(NQ, df = 2) + lambda_current * rchisq(NQ, df = 3)
  c_pw_eff <- as.numeric(quantile(q, 1 - alpha)) / (1 + lambda_current)
  qchisq(1 - alpha, df = 5) / c_pw_eff
})

# ==============================================================================
# 3. PACKAGES & ENVIRONMENT SETUP
# ==============================================================================

list.of.packages <- c("foreach", "doSNOW", "parallelly")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[, "Package"])]
if (length(new.packages) > 0L) install.packages(new.packages, dependencies = TRUE)

for (p in list.of.packages) suppressPackageStartupMessages(library(p, character.only = TRUE))

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

n.cores <- as.integer(min(parallelly::availableCores(), 124L))

# ==============================================================================
# 4. HIGH-PERFORMANCE LINEAR ALGEBRA & STATISTICAL UTILITIES
# ==============================================================================

clamp_val <- function(x, a, b) {
  pmin(pmax(x, a), b)
}

clamp_nuisance <- function(x) {
  pmin(pmax(x, nuisance_lower), nuisance_upper)
}

encode_acceptance <- function(ans) {
  if (isTRUE(ans)) return(1L)
  if (identical(ans, FALSE)) return(0L)
  -1L
}

# Fast 5x5 Inversion without allocating diagonal matrices
fast_inv_5x5_spd <- function(A, ridge = 1e-8) {
  if (any(!is.finite(A))) return(NULL)
  A_sym <- 0.5 * (A + t(A))
  eg <- tryCatch(eigen(A_sym, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eg) || any(!is.finite(eg$values)) || any(!is.finite(eg$vectors))) return(NULL)
  v <- pmax(eg$values, ridge)
  eg$vectors %*% (t(eg$vectors) / v)
}

# Strict 3x3 Relative Conditioning Inversion
safe_inv_rel_3x3 <- function(A, rel_tol = 1e-8) {
  if (any(!is.finite(A))) return(NULL)
  A_sym <- 0.5 * (A + t(A))
  eg <- tryCatch(eigen(A_sym, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eg) || any(!is.finite(eg$values)) || any(!is.finite(eg$vectors))) return(NULL)
  mx <- max(eg$values)
  if (!is.finite(mx) || mx <= 0 || min(eg$values) <= rel_tol * mx) return(NULL)
  eg$vectors %*% (t(eg$vectors) / eg$values)
}

# Analytic 2x2 Inversion & Rank Conditioning Check (Zero LAPACK Overhead)
inv_2x2_spd <- function(A, rel_tol = 1e-8) {
  a <- A[1, 1]; b <- A[1, 2]; d <- A[2, 2]
  detA <- a * d - b * b
  if (!is.finite(detA) || detA <= 0) return(NULL)
  tr <- a + d
  disc <- (a - d)^2 + 4 * b^2
  if (disc < 0) return(NULL)
  sq <- sqrt(disc)
  ev_max <- 0.5 * (tr + sq)
  ev_min <- 0.5 * (tr - sq)
  if (!is.finite(ev_max) || !is.finite(ev_min) || ev_max <= 0 || ev_min <= rel_tol * ev_max) {
    return(NULL)
  }
  matrix(c(d / detA, -b / detA, -b / detA, a / detA), 2L, 2L)
}

cp_interval <- function(k, m, conf_level = 0.05) {
  if (!is.finite(m) || m <= 0) return(c(NA_real_, NA_real_))
  c(
    if (k == 0L) 0 else qbeta(conf_level / 2, k, m - k + 1),
    if (k == m) 1 else qbeta(1 - conf_level / 2, k + 1, m - k)
  )
}

sdp_vec_lr <- function(ux, uy, noise, theta, n) {
  beta1 <- theta[1]; beta0 <- theta[2]; mu <- theta[3]; tau <- theta[4]; sa <- theta[5]
  if (!all(is.finite(theta)) || tau <= 0 || sa <= 0) return(matrix(NA_real_, nrow(ux), 5L))
  
  x   <- ux * tau + mu
  y   <- beta0 + beta1 * x + uy * sa
  xc  <- clamp_val(x, -delta, delta)
  yc  <- clamp_val(y, -delta, delta)
  xyc <- clamp_val(x * y, -DELTA_SQ, DELTA_SQ)
  
  cbind(
    rowMeans(xc)        + NOISE_S1 * noise[, 1],
    rowMeans(yc)        + NOISE_S2 * noise[, 2],
    rowMeans(xc * xc)   + NOISE_S3 * noise[, 3],
    rowMeans(yc * yc)   + NOISE_S4 * noise[, 4],
    rowMeans(xyc)       + NOISE_S5 * noise[, 5]
  )
}

rep_seed <- function(rep_idx) {
  rep_idx + 1000L
}

draw_replication <- function(rep_idx) {
  set.seed(rep_seed(rep_idx))
  ux1 <- matrix(rnorm(n_obs), nrow = 1L, ncol = n_obs)
  uy1 <- matrix(rnorm(n_obs), nrow = 1L, ncol = n_obs)
  N1  <- matrix(rnorm(5L),   nrow = 1L, ncol = 5L)
  
  s_dp <- sdp_vec_lr(ux1, uy1, N1, theta_truth, n_obs)[1, ]
  
  aux_N <- matrix(rnorm(R_aux * 5L), R_aux, 5L)
  
  list(
    s_dp        = s_dp,
    ux          = matrix(rnorm(R_synthetic * n_obs), R_synthetic, n_obs),
    uy          = matrix(rnorm(R_synthetic * n_obs), R_synthetic, n_obs),
    noise       = matrix(rnorm(R_synthetic * 5L),    R_synthetic, 5L),
    aux_ux      = matrix(rnorm(R_aux * n_obs),       R_aux,       n_obs),
    aux_uy      = matrix(rnorm(R_aux * n_obs),       R_aux,       n_obs),
    aux_N       = aux_N,
    aux_N_means = c(NOISE_S1 * mean(aux_N[, 1]),
                    NOISE_S2 * mean(aux_N[, 2]),
                    NOISE_S3 * mean(aux_N[, 3]),
                    NOISE_S4 * mean(aux_N[, 4]),
                    NOISE_S5 * mean(aux_N[, 5]))
  )
}

# ==============================================================================
# 5. ZERO-ALLOCATION FINITE-DIFFERENCE ENGINE
# ==============================================================================

X_at <- function(aux_ux, aux_N_means, mu, tau, cache) {
  key <- sprintf("X_%.8f_%.8f", mu, tau)
  if (exists(key, envir = cache, inherits = FALSE)) {
    return(get(key, envir = cache, inherits = FALSE))
  }
  x  <- aux_ux * tau + mu
  xc <- clamp_val(x, -delta, delta)
  v <- list(
    x   = x,
    xc  = xc,
    mx1 = mean(xc)      + aux_N_means[1],
    mx3 = mean(xc * xc) + aux_N_means[3]
  )
  assign(key, v, envir = cache)
  v
}

eval_release_fast <- function(Xc, aux_uy, aux_N_means, b1, b0, sa) {
  y   <- b0 + b1 * Xc$x + aux_uy * sa
  yc  <- clamp_val(y, -delta, delta)
  xyc <- clamp_val(Xc$x * y, -DELTA_SQ, DELTA_SQ)
  c(
    Xc$mx1,
    mean(yc)      + aux_N_means[2],
    Xc$mx3,
    mean(yc * yc) + aux_N_means[4],
    mean(xyc)     + aux_N_means[5]
  )
}

jacobian_fd <- function(theta, dat, center_mean, cache) {
  beta1 <- theta[1]; beta0 <- theta[2]; mu <- theta[3]; tau <- theta[4]; sa <- theta[5]
  h <- h_fd
  
  X0 <- X_at(dat$aux_ux, dat$aux_N_means, mu, tau, cache)
  
  at_theta <- function(b1, b0, s) {
    eval_release_fast(X0, dat$aux_uy, dat$aux_N_means, b1, b0, s)
  }
  at_X <- function(m, t) {
    eval_release_fast(X_at(dat$aux_ux, dat$aux_N_means, m, t, cache),
                      dat$aux_uy, dat$aux_N_means, beta1, beta0, sa)
  }
  
  d_beta1 <- (at_theta(beta1 + h, beta0, sa) - at_theta(beta1 - h, beta0, sa)) / (2 * h)
  d_beta0 <- (at_theta(beta1, beta0 + h, sa) - at_theta(beta1, beta0 - h, sa)) / (2 * h)
  d_mu    <- (at_X(mu + h, tau)             - at_X(mu - h, tau))             / (2 * h)
  
  d_tau <- if ((tau - h) <= 0.001) {
    (at_X(mu, tau + h) - center_mean) / h
  } else {
    (at_X(mu, tau + h) - at_X(mu, tau - h)) / (2 * h)
  }
  
  d_sa <- if ((sa - h) <= 0.001) {
    (at_theta(beta1, beta0, sa + h) - center_mean) / h
  } else {
    (at_theta(beta1, beta0, sa + h) - at_theta(beta1, beta0, sa - h)) / (2 * h)
  }
  
  J <- cbind(d_beta1, d_beta0, d_mu, d_tau, d_sa)
  if (any(!is.finite(J))) NULL else J
}

efficient_direction_lr <- function(theta, dat, cache) {
  fail <- matrix(NA_real_, nrow = 5L, ncol = 2L)
  if (!all(is.finite(theta)) || theta[4] <= 0 || theta[5] <= 0) return(fail)
  
  X0 <- X_at(dat$aux_ux, dat$aux_N_means, theta[3], theta[4], cache)
  
  y_c   <- theta[2] + theta[1] * X0$x + dat$aux_uy * theta[5]
  yc_c  <- clamp_val(y_c, -delta, delta)
  xyc_c <- clamp_val(X0$x * y_c, -DELTA_SQ, DELTA_SQ)
  
  center_cloud <- cbind(
    rowMeans(X0$xc)         + NOISE_S1 * dat$aux_N[, 1],
    rowMeans(yc_c)          + NOISE_S2 * dat$aux_N[, 2],
    rowMeans(X0$xc * X0$xc) + NOISE_S3 * dat$aux_N[, 3],
    rowMeans(yc_c * yc_c)   + NOISE_S4 * dat$aux_N[, 4],
    rowMeans(xyc_c)         + NOISE_S5 * dat$aux_N[, 5]
  )
  if (any(!is.finite(center_cloud))) return(fail)
  
  center_mean <- c(X0$mx1,
                   mean(yc_c)        + dat$aux_N_means[2],
                   X0$mx3,
                   mean(yc_c * yc_c) + dat$aux_N_means[4],
                   mean(xyc_c)       + dat$aux_N_means[5])
  
  J <- jacobian_fd(theta, dat, center_mean, cache)
  if (is.null(J)) return(fail)
  
  J_beta <- J[, 1:2, drop = FALSE]
  D_nuis <- J[, 3:5, drop = FALSE]
  
  aux_cov <- cov(center_cloud)
  aux_cov <- 0.5 * (aux_cov + t(aux_cov)) + 1e-8 * diag(5)
  Sigma_inv <- fast_inv_5x5_spd(aux_cov, 1e-8)
  if (is.null(Sigma_inv)) return(fail)
  
  DtSD <- crossprod(D_nuis, Sigma_inv %*% D_nuis)
  DtSB <- crossprod(D_nuis, Sigma_inv %*% J_beta)
  
  DtSD_inv <- safe_inv_rel_3x3(DtSD, 1e-8)
  if (is.null(DtSD_inv)) return(fail)
  
  target    <- J_beta - D_nuis %*% (DtSD_inv %*% DtSB)
  direction <- Sigma_inv %*% target
  
  # Rapid 2x2 target information conditioning check
  info <- 0.5 * (crossprod(target, direction) + t(crossprod(target, direction)))
  a <- info[1, 1]; b <- info[1, 2]; d <- info[2, 2]
  tr <- a + d; disc <- (a - d)^2 + 4 * b^2
  if (!is.finite(disc) || disc < 0) return(fail)
  sq <- sqrt(disc)
  ev_max <- 0.5 * (tr + sq)
  ev_min <- 0.5 * (tr - sq)
  if (!is.finite(ev_max) || !is.finite(ev_min) || ev_max <= 0 || ev_min <= 1e-8 * ev_max) {
    return(fail)
  }
  
  direction
}

# ==============================================================================
# 6. AUGMENTED REPRO DEPTH & SCORING
# ==============================================================================

cloud_parts <- function(synth) {
  nr <- nrow(synth)
  mu <- colMeans(synth)
  centered <- synth - rep(mu, each = nr)
  covariance <- crossprod(centered) / nr
  covariance <- 0.5 * (covariance + t(covariance)) + 1e-10 * diag(5)
  cov_inv <- fast_inv_5x5_spd(covariance, 1e-10)
  if (is.null(cov_inv)) return(NULL)
  
  Q_full <- rowSums((centered %*% cov_inv) * centered)
  if (any(!is.finite(Q_full))) return(NULL)
  
  list(centered = centered, covariance = covariance, Q_full = Q_full)
}

score_theta <- function(theta, dat, cache) {
  synth <- sdp_vec_lr(dat$ux, dat$uy, dat$noise, theta, n_obs)
  if (any(!is.finite(synth))) return(NA_real_)
  
  synth_aug <- rbind(synth, dat$s_dp)
  p <- cloud_parts(synth_aug)
  if (is.null(p)) return(NA_real_)
  
  direction <- efficient_direction_lr(theta, dat, cache)
  if (any(!is.finite(direction))) return(NA_real_)
  
  eff_scale <- 0.5 * (crossprod(direction, p$covariance %*% direction) +
                        t(crossprod(direction, p$covariance %*% direction)))
  eff_inv <- inv_2x2_spd(eff_scale, 1e-10)
  if (is.null(eff_inv)) return(NA_real_)
  
  projection <- p$centered %*% direction
  Q_eff <- rowSums((projection %*% eff_inv) * projection)
  D <- 1 / (1 + Q_eff + lambda_current * p$Q_full)
  
  if (length(D) != R_synthetic + 1L || any(!is.finite(D))) return(NA_real_)
  
  i <- R_synthetic + 1L
  -(sum(D <= D[i]) + D[i])
}

# ==============================================================================
# 7. NON-ORACLE NUISANCE PROFILING
# ==============================================================================

make_data_anchor <- function(target, s_dp) {
  beta1 <- target[1]
  vx <- s_dp[3] - s_dp[1]^2
  tau_hat <- sqrt(max(if (is.finite(vx) && vx > 0) vx else 1.0, 0.001^2))
  
  vy <- s_dp[4] - s_dp[2]^2
  sa_hat <- sqrt(max(if (is.finite(vy) && vy > 0) vy else (delta / 2)^2 - beta1^2 * tau_hat^2, 0.001^2))
  
  clamp_nuisance(c(s_dp[1], tau_hat, sa_hat))
}

anchor_candidates <- function(anchor, s_dp, mm, tm, sm) {
  vy <- s_dp[4] - s_dp[2]^2
  sa_scale <- sqrt(max(if (is.finite(vy) && vy > 0) vy else (delta / 2)^2, (delta / 40)^2))
  
  g <- expand.grid(
    sa  = sa_scale * sm,
    tau = anchor[2] * tm,
    mu  = anchor[1] + mm * anchor[2]
  )
  E <- t(apply(as.matrix(g[, c("mu", "tau", "sa")]), 1, clamp_nuisance))
  unique(round(E, 10))
}

accept_target <- function(target, dat, cache, refine = FALSE, coarse = FALSE) {
  anchor <- make_data_anchor(target, dat$s_dp)
  base <- unique(round(rbind(
    anchor,
    clamp_nuisance(c(anchor[1], 1.6 * anchor[2], 2.0 * anchor[3])),
    clamp_nuisance(neutral_start)
  ), 10))
  
  starts <- if (refine || coarse) base else {
    unique(round(rbind(
      base,
      anchor_candidates(anchor, dat$s_dp, AREA_MU_MULT, AREA_TAU_MULT, AREA_SA_MULT)
    ), 10))
  }
  
  any_resolved <- FALSE
  any_failure  <- FALSE
  
  for (k in seq_len(nrow(starts))) {
    v <- -score_theta(c(target, starts[k, ]), dat, cache)
    if (is.finite(v)) {
      any_resolved <- TRUE
      if (v >= rank_threshold) return(TRUE)
    } else {
      any_failure <- TRUE
    }
  }
  
  if (refine) {
    obj <- function(eta) {
      z <- score_theta(c(target, eta), dat, cache)
      if (!is.finite(z)) 1e12 else z
    }
    for (k in seq_len(nrow(base))) {
      res <- tryCatch(
        optim(par = base[k, ], fn = obj, method = "L-BFGS-B",
              lower = nuisance_lower, upper = nuisance_upper,
              control = list(maxit = MAXIT)),
        error = function(e) NULL
      )
      if (is.null(res) || !is.finite(res$value) || res$value >= 1e11) {
        any_failure <- TRUE
        next
      }
      v <- -score_theta(c(target, res$par), dat, cache)
      if (!is.finite(v)) {
        any_failure <- TRUE
        next
      }
      any_resolved <- TRUE
      if (v >= rank_threshold) return(TRUE)
    }
  }
  
  if (any_failure) return(NA)
  if (any_resolved) return(FALSE)
  NA
}

eval_cells <- function(b1_mid, b0_mid, accept_fn) {
  nr <- length(b0_mid); nc <- length(b1_mid)
  status <- matrix(NA_integer_, nrow = nr, ncol = nc)
  for (i in seq_len(nr)) {
    for (j in seq_len(nc)) {
      status[i, j] <- encode_acceptance(accept_fn(c(b1_mid[j], b0_mid[i])))
    }
  }
  status
}

# ==============================================================================
# 8. TWO-STAGE MIDPOINT-GRID INVERSION (FAST LOCALIZATION)
# ==============================================================================

construct_region <- function(accept_fn, coarse_fn) {
  t_c <- Sys.time()
  cg  <- eval_cells(COARSE_B1, COARSE_B0, coarse_fn)
  secs_coarse <- as.numeric(Sys.time() - t_c, units = "secs")
  
  ins_c <- cg != 0L
  coarse_found <- any(ins_c)
  
  if (!coarse_found) {
    b1_lo <- BETA1_LOWER; b1_hi <- BETA1_UPPER
    b0_lo <- BETA0_LOWER; b0_hi <- BETA0_UPPER
  } else {
    idx <- which(ins_c, arr.ind = TRUE)
    mrg <- COARSE_MARGIN_CELLS * COARSE_STEP
    b1_lo <- max(BETA1_LOWER, min(COARSE_B1[idx[, 2]]) - 0.5 * COARSE_STEP - mrg)
    b1_hi <- min(BETA1_UPPER, max(COARSE_B1[idx[, 2]]) + 0.5 * COARSE_STEP + mrg)
    b0_lo <- max(BETA0_LOWER, min(COARSE_B0[idx[, 1]]) - 0.5 * COARSE_STEP - mrg)
    b0_hi <- min(BETA0_UPPER, max(COARSE_B0[idx[, 1]]) + 0.5 * COARSE_STEP + mrg)
  }
  
  s1 <- which(FINE_B1 - 0.5 * FINE_STEP >= b1_lo - 1e-9 &
                FINE_B1 + 0.5 * FINE_STEP <= b1_hi + 1e-9)
  s0 <- which(FINE_B0 - 0.5 * FINE_STEP >= b0_lo - 1e-9 &
                FINE_B0 + 0.5 * FINE_STEP <= b0_hi + 1e-9)
  if (length(s1) == 0L) s1 <- seq_along(FINE_B1)
  if (length(s0) == 0L) s0 <- seq_along(FINE_B0)
  
  b1_f <- FINE_B1[s1]
  b0_f <- FINE_B0[s0]
  
  t_f <- Sys.time()
  st  <- eval_cells(b1_f, b0_f, accept_fn)
  secs_fine <- as.numeric(Sys.time() - t_f, units = "secs")
  
  accepted   <- st ==  1L
  unresolved <- st == -1L
  inside     <- accepted | unresolved
  cell       <- FINE_STEP^2
  
  touches <- function(M) any(M[1, ]) || any(M[nrow(M), ]) || any(M[, 1]) || any(M[, ncol(M)])
  
  b1_edge_lo <- min(b1_f) - 0.5 * FINE_STEP
  b1_edge_hi <- max(b1_f) + 0.5 * FINE_STEP
  b0_edge_lo <- min(b0_f) - 0.5 * FINE_STEP
  b0_edge_hi <- max(b0_f) + 0.5 * FINE_STEP
  
  list(
    area_lower   = cell * sum(accepted),
    area_upper   = cell * sum(inside),
    n_accepted   = sum(accepted),
    n_rejected   = sum(st == 0L),
    n_unresolved = sum(unresolved),
    n_cells      = length(st),
    secs_coarse  = secs_coarse,
    secs_fine    = secs_fine,
    coarse_found = as.numeric(coarse_found),
    global_boundary_hit = as.numeric(
      (abs(b1_edge_lo - BETA1_LOWER) < 1e-9 && any(inside[, 1])) ||
        (abs(b1_edge_hi - BETA1_UPPER) < 1e-9 && any(inside[, ncol(inside)])) ||
        (abs(b0_edge_lo - BETA0_LOWER) < 1e-9 && any(inside[1, ])) ||
        (abs(b0_edge_hi - BETA0_UPPER) < 1e-9 && any(inside[nrow(inside), ]))
    ),
    fine_boundary_hit = as.numeric(touches(inside)),
    b1_lo = b1_edge_lo, b1_hi = b1_edge_hi,
    b0_lo = b0_edge_lo, b0_hi = b0_edge_hi,
    status = st, b1_mid = b1_f, b0_mid = b0_f
  )
}

# ==============================================================================
# 9. REPLICATION WORKER
# ==============================================================================

RESULT_FIELDS <- c(
  "covered_matched_conservative", "covered_matched_resolved",
  "covered_refined_conservative", "covered_refined_resolved",
  "truth_matched_unresolved",     "truth_refined_unresolved",
  "area_lower", "area_upper",
  "n_accepted", "n_rejected", "n_unresolved", "n_cells",
  "coarse_found", "global_boundary_hit", "fine_boundary_hit",
  "secs_coarse", "secs_fine", "seconds"
)

worker <- function(rep_idx) {
  t0  <- Sys.time()
  dat <- draw_replication(rep_idx)
  cache <- new.env(parent = emptyenv())
  
  truth_matched <- accept_target(beta_true, dat, cache, refine = FALSE)
  truth_refined <- accept_target(beta_true, dat, cache, refine = TRUE)
  
  reg <- construct_region(
    accept_fn = function(tg) accept_target(tg, dat, cache, refine = FALSE, coarse = FALSE),
    coarse_fn = function(tg) accept_target(tg, dat, cache, refine = FALSE, coarse = TRUE)
  )
  
  saveRDS(
    list(
      rep = rep_idx, method = "PW", status = reg$status,
      beta1 = reg$b1_mid, beta0 = reg$b0_mid, fine_step = FINE_STEP,
      bounds = c(b1_lo = reg$b1_lo, b1_hi = reg$b1_hi, b0_lo = reg$b0_lo, b0_hi = reg$b0_hi)
    ),
    file.path(PW_GRID_DIR, sprintf("region_%04d.rds", rep_idx)),
    compress = "gzip"
  )
  
  out <- c(
    rep = as.numeric(rep_idx),
    covered_matched_conservative = if (identical(truth_matched, FALSE)) 0 else 1,
    covered_matched_resolved     = if (isTRUE(truth_matched)) 1 else if (identical(truth_matched, FALSE)) 0 else NA_real_,
    covered_refined_conservative = if (identical(truth_refined, FALSE)) 0 else 1,
    covered_refined_resolved     = if (isTRUE(truth_refined)) 1 else if (identical(truth_refined, FALSE)) 0 else NA_real_,
    truth_matched_unresolved     = as.numeric(is.na(truth_matched)),
    truth_refined_unresolved     = as.numeric(is.na(truth_refined)),
    area_lower          = reg$area_lower,
    area_upper          = reg$area_upper,
    n_accepted          = reg$n_accepted,
    n_rejected          = reg$n_rejected,
    n_unresolved        = reg$n_unresolved,
    n_cells             = reg$n_cells,
    coarse_found        = reg$coarse_found,
    global_boundary_hit = reg$global_boundary_hit,
    fine_boundary_hit   = reg$fine_boundary_hit,
    secs_coarse         = reg$secs_coarse,
    secs_fine           = reg$secs_fine,
    seconds             = as.numeric(Sys.time() - t0, units = "secs")
  )
  
  out <- out[c("rep", RESULT_FIELDS)]
  try(write.csv(as.data.frame(as.list(out)),
                file.path(PW_REP_DIR, sprintf("rep_%04d.csv", rep_idx)),
                row.names = FALSE), silent = TRUE)
  out
}

empty_row <- function(rep_idx) {
  z <- setNames(rep(NA_real_, length(RESULT_FIELDS)), RESULT_FIELDS)
  c(rep = as.numeric(rep_idx), z)
}

# ==============================================================================
# 10. MULTI-CORE ORCHESTRATION
# ==============================================================================

cat("\n============================================================\n")
cat("PW TWO-TARGET REGION SIMULATION (OPTIMIZED)\n")
cat("============================================================\n")
cat(sprintf("Running %d replications across %d cores ...\n", reps, n.cores))

cl <- parallel::makePSOCKcluster(n.cores)
on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
doSNOW::registerDoSNOW(cl)

invisible(parallel::clusterEvalQ(cl, Sys.setenv(
  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")))

export_vars <- c(
  "clamp_val", "clamp_nuisance", "encode_acceptance",
  "fast_inv_5x5_spd", "safe_inv_rel_3x3", "inv_2x2_spd",
  "cp_interval", "exact_cells", "sdp_vec_lr", "rep_seed", "draw_replication",
  "X_at", "eval_release_fast", "jacobian_fd", "efficient_direction_lr",
  "cloud_parts", "score_theta", "make_data_anchor", "anchor_candidates",
  "accept_target", "eval_cells", "construct_region", "worker", "empty_row",
  "RESULT_FIELDS", "mu_x", "tau_x", "sa_eps", "beta1_true", "beta0_true",
  "beta_true", "theta_truth", "alpha", "delta", "ep", "ep_split", "n_obs",
  "reps", "R_synthetic", "R_aux", "h_fd", "lambda_current",
  "rank_threshold", "nuisance_lower", "nuisance_upper", "neutral_start", "MAXIT",
  "AREA_MU_MULT", "AREA_TAU_MULT", "AREA_SA_MULT",
  "COARSE_STEP", "FINE_STEP", "COARSE_MARGIN_CELLS",
  "BETA1_LOWER", "BETA1_UPPER", "BETA0_LOWER", "BETA0_UPPER",
  "COARSE_B1", "COARSE_B0", "FINE_B1", "FINE_B0",
  "NOISE_S1", "NOISE_S2", "NOISE_S3", "NOISE_S4", "NOISE_S5", "DELTA_SQ",
  "PW_REP_DIR", "PW_GRID_DIR"
)

pb <- txtProgressBar(max = reps, style = 3)
opts <- list(progress = function(n) setTxtProgressBar(pb, n))
t_start <- Sys.time()

M <- foreach(
  rep_idx = seq_len(reps),
  .combine = rbind,
  .options.snow = opts,
  .export = export_vars
) %dopar% {
  tryCatch(worker(rep_idx), error = function(e) empty_row(rep_idx))
}

close(pb)
total_elapsed <- as.numeric(Sys.time() - t_start, units = "secs")
try(parallel::stopCluster(cl), silent = TRUE)

# ==============================================================================
# 11. RESULTS COMPILATION & REPORTING
# ==============================================================================

d <- as.data.frame(M)
for (nm in names(d)) d[[nm]] <- as.numeric(d[[nm]])
rownames(d) <- NULL

RAW <- file.path(PW_DIR, "PW_two_target_raw.csv")
try(write.csv(d, RAW, row.names = FALSE), silent = TRUE)

rate_of <- function(v) {
  ok <- is.finite(v)
  k  <- sum(v[ok])
  m  <- sum(ok)
  ci <- cp_interval(k, m, alpha)
  list(k = k, m = m, rate = if (m > 0L) k / m else NA_real_, lo = ci[1], hi = ci[2])
}

mc <- rate_of(d$covered_matched_conservative)
mr <- rate_of(d$covered_matched_resolved)
rc <- rate_of(d$covered_refined_conservative)
rr <- rate_of(d$covered_refined_resolved)

aL <- d$area_lower[is.finite(d$area_lower)]
aU <- d$area_upper[is.finite(d$area_upper)]

summary_table <- data.frame(
  Method                = "PW",
  N_Used                = mc$m,
  Cov_Matched_Conserv   = mc$rate,
  CI_Matched_Cons_Lo    = mc$lo,
  CI_Matched_Cons_Hi    = mc$hi,
  Cov_Matched_Resolv    = mr$rate,
  CI_Matched_Res_Lo     = mr$lo,
  CI_Matched_Res_Hi     = mr$hi,
  Cov_Refined_Conserv   = rc$rate,
  CI_Refined_Cons_Lo    = rc$lo,
  CI_Refined_Cons_Hi    = rc$hi,
  Cov_Refined_Resolv    = rr$rate,
  CI_Refined_Res_Lo     = rr$lo,
  CI_Refined_Res_Hi     = rr$hi,
  Cov_Benchmark         = BENCH_COV_PW,
  Mean_Area_L           = mean(aL),
  Mean_Area_U           = mean(aU),
  SE_Area_U             = sd(aU) / sqrt(length(aU)),
  Median_Area_U         = median(aU),
  Area_Benchmark        = BENCH_AREA_PW,
  Mean_Unres_Cells      = mean(d$n_unresolved, na.rm = TRUE),
  Global_Bdry_Rt        = mean(d$global_boundary_hit, na.rm = TRUE),
  Local_Bdry_Rt         = mean(d$fine_boundary_hit, na.rm = TRUE),
  Truth_Match_Unres_Rt  = mean(d$truth_matched_unresolved, na.rm = TRUE),
  Truth_Refine_Unres_Rt = mean(d$truth_refined_unresolved, na.rm = TRUE),
  Sec_Coarse            = mean(d$secs_coarse, na.rm = TRUE),
  Sec_Fine              = mean(d$secs_fine, na.rm = TRUE),
  Sec_Per_Rep           = mean(d$seconds, na.rm = TRUE),
  Sec_Slowest           = max(d$seconds, na.rm = TRUE),
  row.names = NULL
)

try(write.csv(summary_table, file.path(PW_DIR, "PW_coverage_and_area.csv"), row.names = FALSE), silent = TRUE)

cat("\n============================================================\n")
cat(sprintf("PW COMPLETE: total elapsed = %.1f s (%.2f minutes)\n", total_elapsed, total_elapsed / 60))
cat("============================================================\n")
cat(sprintf("coverage matched conservative %.4f  CI [%.4f, %.4f]  (n = %d)\n",
            mc$rate, mc$lo, mc$hi, mc$m))
cat(sprintf("coverage refined conservative %.4f  CI [%.4f, %.4f]\n",
            rc$rate, rc$lo, rc$hi))
cat(sprintf("area  A_L %.6f | A_U %.6f (SE %.6f) | median %.6f\n",
            mean(aL), mean(aU), sd(aU) / sqrt(length(aU)), median(aU)))
cat(sprintf("timing  coarse %.1f s | fine %.1f s | total %.1f s/rep | slowest %.1f s\n",
            mean(d$secs_coarse, na.rm = TRUE), mean(d$secs_fine, na.rm = TRUE),
            mean(d$seconds, na.rm = TRUE), max(d$seconds, na.rm = TRUE)))
cat("============================================================\n")