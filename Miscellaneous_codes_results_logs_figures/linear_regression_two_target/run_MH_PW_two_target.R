# ==============================================================================
# run_paired_two_target_CORRECTED.R
#
# Paired simulation: Mahalanobis (MH) versus Penalized-Wald (PW)
#
#   Target:   beta = (beta1, beta0)   p = 2
#   Nuisance: eta  = (mu, tau, sa)    q = 3
#   Release:  s in R^5                k = 5
#
# Jacobian: central finite differences, with the X side cached on (mu, tau)
# Area:     full midpoint-grid inversion, no row skips
#
# KEY CORRECTION:
# Strict relative conditioning guard on the nuisance tangent space is restored.
# If an exterior candidate has a rank-deficient tangent space, that specific
# candidate is skipped (disqualified from the supremum) rather than regularized
# into an artificial low-Q_eff direction, and without flagging the entire cell
# as unresolvable.
# ==============================================================================

# ==============================================================================
# 1. PATHS & INITIALIZATION
# ==============================================================================

PROJECT_DIR <- path.expand("~/R_Simuls/linear_regression_two_target")
MH_DIR      <- file.path(PROJECT_DIR, "results_MH")
PW_DIR      <- file.path(PROJECT_DIR, "results_PW")
COMPARE_DIR <- file.path(PROJECT_DIR, "compare")

MH_REP_DIR  <- file.path(MH_DIR, "per_replication")
PW_REP_DIR  <- file.path(PW_DIR, "per_replication")
MH_GRID_DIR <- file.path(MH_DIR, "grids")
PW_GRID_DIR <- file.path(PW_DIR, "grids")

for (d in c(PROJECT_DIR, MH_DIR, PW_DIR, COMPARE_DIR,
            MH_REP_DIR, PW_REP_DIR, MH_GRID_DIR, PW_GRID_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ==============================================================================
# 2. SIMULATION SETTINGS
# ==============================================================================

# Ground truth (used only to generate observed release and evaluate coverage)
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
R_aux       <- 100L   # PW only
h_fd        <- 1e-3   # PW only

lambda_current <- 1 / log(n_obs)
rank_threshold <- floor(alpha * (R_synthetic + 1L)) + 1L
finite_R_bound <- 1 - (rank_threshold - 1L) / (R_synthetic + 1L)

nuisance_lower <- c(-5.0, 0.001, 0.001)
nuisance_upper <- c( 5.0, 5.0,   5.0)
neutral_start  <- c( 0.0, delta / 2, delta / 2)
MAXIT <- 100L

X_CACHE_MAX <- 256L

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
    stop(sprintf("%s: (%g - %g)/%g = %.6f is not integer; cannot tile",
                 name, hi, lo, h, n))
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

# Benchmarks
BENCH_AREA <- c(MH = 1.3120, PW = 0.7101)
BENCH_COV  <- c(MH = 0.996055, PW = 0.950000)

FIRST_ORDER_AREA_RATIO <- qchisq(1 - alpha, df = 5) / qchisq(1 - alpha, df = 2)

FINITE_LAMBDA_AREA_RATIO <- local({
  set.seed(20260101)
  NQ <- 2000000L
  q <- (1 + lambda_current) * rchisq(NQ, df = 2) +
    lambda_current * rchisq(NQ, df = 3)
  c_pw_eff <- as.numeric(quantile(q, 1 - alpha)) / (1 + lambda_current)
  qchisq(1 - alpha, df = 5) / c_pw_eff
})

# ==============================================================================
# 3. PACKAGES & ENVIRONMENT SETUP
# ==============================================================================

list.of.packages <- c("foreach", "doSNOW", "parallelly")
new.packages <- list.of.packages[
  !(list.of.packages %in% installed.packages()[, "Package"])]
if (length(new.packages) > 0L) install.packages(new.packages, dependencies = TRUE)

for (p in list.of.packages) {
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

n.cores <- as.integer(min(parallelly::availableCores(), 124L))

# ==============================================================================
# 4. LINEAR ALGEBRA UTILITIES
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

# Eigenvalue-flooring inverse for the 5x5 covariances
fast_inv_5x5_spd <- function(A, ridge = 1e-8) {
  if (any(!is.finite(A))) return(NULL)
  A_sym <- 0.5 * (A + t(A))
  eg <- tryCatch(eigen(A_sym, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eg) || any(!is.finite(eg$values)) ||
      any(!is.finite(eg$vectors))) {
    return(NULL)
  }
  v <- pmax(eg$values, ridge)
  eg$vectors %*% (t(eg$vectors) / v)
}

# Strict relative conditioning guard for the 3x3 nuisance tangent:
# Returns NULL on singular or ill-conditioned tangent spaces so degenerate
# candidates are cleanly excluded from the supremum search.
safe_inv_rel_3x3 <- function(A, rel_tol = 1e-8) {
  if (any(!is.finite(A))) return(NULL)
  A_sym <- 0.5 * (A + t(A))
  eg <- tryCatch(eigen(A_sym, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eg) || any(!is.finite(eg$values)) ||
      any(!is.finite(eg$vectors))) {
    return(NULL)
  }
  mx <- max(eg$values)
  if (!is.finite(mx) || mx <= 0 || min(eg$values) <= rel_tol * mx) return(NULL)
  eg$vectors %*% (t(eg$vectors) / eg$values)
}

# Closed-form 2x2 SPD inverse with relative conditioning guard
inv_2x2_spd <- function(A, rel_tol = 1e-8) {
  a <- A[1, 1]; b <- A[1, 2]; d <- A[2, 2]
  detA <- a * d - b * b
  if (!is.finite(detA) || detA <= 0) return(NULL)
  tr <- a + d
  sq <- sqrt((a - d)^2 + 4 * b^2)
  ev_max <- 0.5 * (tr + sq)
  ev_min <- 0.5 * (tr - sq)
  if (!is.finite(ev_max) || !is.finite(ev_min) ||
      ev_max <= 0 || ev_min <= rel_tol * ev_max) {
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
  beta1 <- theta[1]; beta0 <- theta[2]
  mu <- theta[3]; tau <- theta[4]; sa <- theta[5]
  if (!all(is.finite(theta)) || tau <= 0 || sa <= 0) {
    return(matrix(NA_real_, nrow(ux), 5L))
  }
  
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
  
  ux    <- matrix(rnorm(R_synthetic * n_obs), R_synthetic, n_obs)
  uy    <- matrix(rnorm(R_synthetic * n_obs), R_synthetic, n_obs)
  noise <- matrix(rnorm(R_synthetic * 5L),    R_synthetic, 5L)
  
  aux_ux <- matrix(rnorm(R_aux * n_obs), R_aux, n_obs)
  aux_uy <- matrix(rnorm(R_aux * n_obs), R_aux, n_obs)
  aux_N  <- matrix(rnorm(R_aux * 5L),    R_aux, 5L)
  
  list(
    s_dp        = s_dp,
    ux          = ux,
    uy          = uy,
    noise       = noise,
    aux_ux      = aux_ux,
    aux_uy      = aux_uy,
    aux_N       = aux_N,
    aux_N_means = c(NOISE_S1 * mean(aux_N[, 1]),
                    NOISE_S2 * mean(aux_N[, 2]),
                    NOISE_S3 * mean(aux_N[, 3]),
                    NOISE_S4 * mean(aux_N[, 4]),
                    NOISE_S5 * mean(aux_N[, 5]))
  )
}

# ==============================================================================
# 5. PW FINITE-DIFFERENCE ENGINE
# ==============================================================================

new_x_cache <- function() {
  e <- new.env(parent = emptyenv())
  assign(".n", 0L, envir = e)
  e
}

X_build <- function(aux_ux, aux_N_means, mu, tau) {
  x  <- aux_ux * tau + mu
  xc <- clamp_val(x, -delta, delta)
  list(
    x   = x,
    mx1 = mean(xc)      + aux_N_means[1],
    mx3 = mean(xc * xc) + aux_N_means[3]
  )
}

X_at <- function(aux_ux, aux_N_means, mu, tau, xcache) {
  if (is.null(xcache)) {
    return(X_build(aux_ux, aux_N_means, mu, tau))
  }
  key <- sprintf("X_%.8f_%.8f", mu, tau)
  if (exists(key, envir = xcache, inherits = FALSE)) {
    return(get(key, envir = xcache, inherits = FALSE))
  }
  v <- X_build(aux_ux, aux_N_means, mu, tau)
  n <- get(".n", envir = xcache, inherits = FALSE)
  if (n < X_CACHE_MAX) {
    assign(key, v, envir = xcache)
    assign(".n", n + 1L, envir = xcache)
  }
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

jacobian_fd <- function(theta, dat, center_mean, xcache) {
  beta1 <- theta[1]; beta0 <- theta[2]
  mu <- theta[3]; tau <- theta[4]; sa <- theta[5]
  h <- h_fd
  
  X0 <- X_at(dat$aux_ux, dat$aux_N_means, mu, tau, xcache)
  
  at_theta <- function(b1, b0, s) {
    eval_release_fast(X0, dat$aux_uy, dat$aux_N_means, b1, b0, s)
  }
  at_X <- function(m, t) {
    eval_release_fast(X_at(dat$aux_ux, dat$aux_N_means, m, t, xcache),
                      dat$aux_uy, dat$aux_N_means, beta1, beta0, sa)
  }
  
  d_beta1 <- (at_theta(beta1 + h, beta0, sa) -
                at_theta(beta1 - h, beta0, sa)) / (2 * h)
  d_beta0 <- (at_theta(beta1, beta0 + h, sa) -
                at_theta(beta1, beta0 - h, sa)) / (2 * h)
  d_mu    <- (at_X(mu + h, tau) - at_X(mu - h, tau)) / (2 * h)
  
  d_tau <- if ((tau - h) <= 0.001) {
    (at_X(mu, tau + h) - center_mean) / h
  } else {
    (at_X(mu, tau + h) - at_X(mu, tau - h)) / (2 * h)
  }
  
  d_sa <- if ((sa - h) <= 0.001) {
    (at_theta(beta1, beta0, sa + h) - center_mean) / h
  } else {
    (at_theta(beta1, beta0, sa + h) -
       at_theta(beta1, beta0, sa - h)) / (2 * h)
  }
  
  J <- cbind(d_beta1, d_beta0, d_mu, d_tau, d_sa)
  if (any(!is.finite(J))) NULL else J
}

efficient_direction_lr <- function(theta, dat, dcache, xcache) {
  key <- paste(sprintf("%.8f", theta), collapse = "_")
  if (!is.null(dcache) && exists(key, envir = dcache, inherits = FALSE)) {
    return(get(key, envir = dcache, inherits = FALSE))
  }
  
  fail <- matrix(NA_real_, nrow = 5L, ncol = 2L)
  put <- function(v) {
    if (!is.null(dcache)) assign(key, v, envir = dcache)
    v
  }
  
  if (!all(is.finite(theta)) || theta[4] <= 0 || theta[5] <= 0) {
    return(put(fail))
  }
  
  X0 <- X_at(dat$aux_ux, dat$aux_N_means, theta[3], theta[4], xcache)
  xc_c <- clamp_val(X0$x, -delta, delta)
  
  y_c   <- theta[2] + theta[1] * X0$x + dat$aux_uy * theta[5]
  yc_c  <- clamp_val(y_c, -delta, delta)
  xyc_c <- clamp_val(X0$x * y_c, -DELTA_SQ, DELTA_SQ)
  
  center_cloud <- cbind(
    rowMeans(xc_c)        + NOISE_S1 * dat$aux_N[, 1],
    rowMeans(yc_c)        + NOISE_S2 * dat$aux_N[, 2],
    rowMeans(xc_c * xc_c) + NOISE_S3 * dat$aux_N[, 3],
    rowMeans(yc_c * yc_c) + NOISE_S4 * dat$aux_N[, 4],
    rowMeans(xyc_c)       + NOISE_S5 * dat$aux_N[, 5]
  )
  if (any(!is.finite(center_cloud))) return(put(fail))
  
  center_mean <- c(X0$mx1,
                   mean(yc_c)        + dat$aux_N_means[2],
                   X0$mx3,
                   mean(yc_c * yc_c) + dat$aux_N_means[4],
                   mean(xyc_c)       + dat$aux_N_means[5])
  
  J <- jacobian_fd(theta, dat, center_mean, xcache)
  if (is.null(J)) return(put(fail))
  
  J_beta <- J[, 1:2, drop = FALSE]
  D_nuis <- J[, 3:5, drop = FALSE]
  
  aux_cov <- cov(center_cloud)
  aux_cov <- 0.5 * (aux_cov + t(aux_cov)) + 1e-8 * diag(5)
  Sigma_inv <- fast_inv_5x5_spd(aux_cov, 1e-8)
  if (is.null(Sigma_inv)) return(put(fail))
  
  DtSD <- crossprod(D_nuis, Sigma_inv %*% D_nuis)
  DtSB <- crossprod(D_nuis, Sigma_inv %*% J_beta)
  
  # Strict relative conditioning guard: excludes degenerate tangent spaces
  DtSD_inv <- safe_inv_rel_3x3(DtSD, rel_tol = 1e-8)
  if (is.null(DtSD_inv)) return(put(fail))
  
  target    <- J_beta - D_nuis %*% (DtSD_inv %*% DtSB)
  direction <- Sigma_inv %*% target
  
  # Strict relative conditioning guard on target information space
  info <- crossprod(target, direction)
  info <- 0.5 * (info + t(info))
  a <- info[1, 1]; b <- info[1, 2]; d <- info[2, 2]
  sq <- sqrt((a - d)^2 + 4 * b^2)
  ev_max <- 0.5 * (a + d + sq)
  ev_min <- 0.5 * (a + d - sq)
  
  if (any(!is.finite(direction)) ||
      !is.finite(ev_max) || !is.finite(ev_min) ||
      ev_max <= 0 || ev_min <= 1e-8 * ev_max) {
    return(put(fail))
  }
  
  put(direction)
}

# ==============================================================================
# 6. REPRO DEPTH AND SCORING
# ==============================================================================

cloud_parts <- function(synth) {
  nr <- nrow(synth)
  centered <- synth - rep(colMeans(synth), each = nr)
  covariance <- crossprod(centered) / nr
  covariance <- 0.5 * (covariance + t(covariance)) + 1e-10 * diag(5)
  cov_inv <- fast_inv_5x5_spd(covariance, 1e-10)
  if (is.null(cov_inv)) return(NULL)
  
  Q_full <- rowSums((centered %*% cov_inv) * centered)
  if (any(!is.finite(Q_full))) return(NULL)
  
  list(centered = centered, covariance = covariance, Q_full = Q_full)
}

score_theta <- function(theta, method, dat, dcache, xcache) {
  synth <- sdp_vec_lr(dat$ux, dat$uy, dat$noise, theta, n_obs)
  if (any(!is.finite(synth))) return(NA_real_)
  
  p <- cloud_parts(rbind(synth, dat$s_dp))
  if (is.null(p)) return(NA_real_)
  
  if (identical(method, "MH")) {
    D <- 1 / (1 + p$Q_full)
  } else {
    direction <- efficient_direction_lr(theta, dat, dcache, xcache)
    if (any(!is.finite(direction))) return(NA_real_)
    
    eff_scale <- crossprod(direction, p$covariance %*% direction)
    eff_scale <- 0.5 * (eff_scale + t(eff_scale))
    eff_inv   <- inv_2x2_spd(eff_scale, 1e-10)
    if (is.null(eff_inv)) return(NA_real_)
    
    projection <- p$centered %*% direction
    Q_eff <- rowSums((projection %*% eff_inv) * projection)
    D <- 1 / (1 + Q_eff + lambda_current * p$Q_full)
  }
  
  if (length(D) != R_synthetic + 1L || any(!is.finite(D))) return(NA_real_)
  
  i <- R_synthetic + 1L
  -(sum(D <= D[i]) + D[i])
}

# ==============================================================================
# 7. NUISANCE PROFILING
# ==============================================================================

make_data_anchor <- function(target, s_dp) {
  beta1 <- target[1]
  
  vx <- s_dp[3] - s_dp[1]^2
  if (!is.finite(vx) || vx <= 0) vx <- 1.0
  tau_hat <- sqrt(max(vx, 0.001^2))
  
  vy <- s_dp[4] - s_dp[2]^2
  if (!is.finite(vy) || vy <= 0) vy <- (delta / 2)^2
  sa_hat <- sqrt(max(vy - beta1^2 * tau_hat^2, 0.001^2))
  
  clamp_nuisance(c(s_dp[1], tau_hat, sa_hat))
}

anchor_candidates <- function(anchor, s_dp, mm, tm, sm) {
  vy <- s_dp[4] - s_dp[2]^2
  if (!is.finite(vy) || vy <= 0) vy <- (delta / 2)^2
  sa_scale <- sqrt(max(vy, (delta / 40)^2))
  
  g <- expand.grid(
    sa  = sa_scale * sm,
    tau = anchor[2] * tm,
    mu  = anchor[1] + mm * anchor[2]
  )
  E <- t(apply(as.matrix(g[, c("mu", "tau", "sa")]), 1, clamp_nuisance))
  unique(round(E, 10))
}

accept_target <- function(target, dat, method, dcache, xcache, refine = FALSE) {
  anchor <- make_data_anchor(target, dat$s_dp)
  base <- unique(round(rbind(
    anchor,
    clamp_nuisance(c(anchor[1], 1.6 * anchor[2], 2.0 * anchor[3])),
    clamp_nuisance(neutral_start)
  ), 10))
  
  starts <- if (refine) base else {
    unique(round(rbind(
      base,
      anchor_candidates(anchor, dat$s_dp,
                        AREA_MU_MULT, AREA_TAU_MULT, AREA_SA_MULT)
    ), 10))
  }
  
  any_resolved <- FALSE
  
  # If a candidate has a singular tangent space, it yields NA and is skipped
  # (disqualified from the supremum). It does not trigger false acceptance.
  for (k in seq_len(nrow(starts))) {
    v <- -score_theta(c(target, starts[k, ]), method, dat, dcache, xcache)
    if (is.finite(v)) {
      any_resolved <- TRUE
      if (v >= rank_threshold) return(TRUE)
    }
  }
  
  if (refine) {
    obj <- function(eta) {
      z <- score_theta(c(target, eta), method, dat, dcache, NULL)
      if (!is.finite(z)) 1e12 else z
    }
    for (k in seq_len(nrow(base))) {
      res <- tryCatch(
        optim(par = base[k, ], fn = obj, method = "L-BFGS-B",
              lower = nuisance_lower, upper = nuisance_upper,
              control = list(maxit = MAXIT)),
        error = function(e) NULL
      )
      if (!is.null(res) && is.finite(res$value) && res$value < 1e11) {
        v <- -score_theta(c(target, res$par), method, dat, dcache, NULL)
        if (is.finite(v)) {
          any_resolved <- TRUE
          if (v >= rank_threshold) return(TRUE)
        }
      }
    }
  }
  
  # Definite rejection if at least one candidate resolved and none passed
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
# 8. MIDPOINT-GRID NUMERICAL INVERSION
# ==============================================================================

construct_region <- function(accept_fn) {
  t_c <- Sys.time()
  cg <- eval_cells(COARSE_B1, COARSE_B0, accept_fn)
  secs_coarse <- as.numeric(Sys.time() - t_c, units = "secs")
  
  ins_c <- !is.na(cg) & cg != 0L
  coarse_found <- any(ins_c)
  
  if (!coarse_found) {
    b1_lo <- BETA1_LOWER; b1_hi <- BETA1_UPPER
    b0_lo <- BETA0_LOWER; b0_hi <- BETA0_UPPER
  } else {
    idx <- which(ins_c, arr.ind = TRUE)
    mrg <- COARSE_MARGIN_CELLS * COARSE_STEP
    b1_lo <- max(BETA1_LOWER,
                 min(COARSE_B1[idx[, 2]]) - 0.5 * COARSE_STEP - mrg)
    b1_hi <- min(BETA1_UPPER,
                 max(COARSE_B1[idx[, 2]]) + 0.5 * COARSE_STEP + mrg)
    b0_lo <- max(BETA0_LOWER,
                 min(COARSE_B0[idx[, 1]]) - 0.5 * COARSE_STEP - mrg)
    b0_hi <- min(BETA0_UPPER,
                 max(COARSE_B0[idx[, 1]]) + 0.5 * COARSE_STEP + mrg)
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
  
  accepted   <- !is.na(st) & st ==  1L
  unresolved <- !is.na(st) & st == -1L
  inside     <- accepted | unresolved
  cell       <- FINE_STEP^2
  
  touches <- function(M) {
    any(M[1, ]) || any(M[nrow(M), ]) || any(M[, 1]) || any(M[, ncol(M)])
  }
  
  b1_edge_lo <- min(b1_f) - 0.5 * FINE_STEP
  b1_edge_hi <- max(b1_f) + 0.5 * FINE_STEP
  b0_edge_lo <- min(b0_f) - 0.5 * FINE_STEP
  b0_edge_hi <- max(b0_f) + 0.5 * FINE_STEP
  
  list(
    area_lower   = cell * sum(accepted),
    area_upper   = cell * sum(inside),
    n_accepted   = sum(accepted),
    n_rejected   = sum(!is.na(st) & st == 0L),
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
  "x_cache_entries",
  "secs_coarse", "secs_fine", "seconds"
)

run_method <- function(rep_idx, method, dat, rep_dir, grid_dir) {
  t0 <- Sys.time()
  dcache <- new.env(parent = emptyenv())
  xcache <- new_x_cache()
  
  truth_matched <- accept_target(beta_true, dat, method, dcache, xcache,
                                 refine = FALSE)
  truth_refined <- accept_target(beta_true, dat, method, dcache, xcache,
                                 refine = TRUE)
  
  reg <- construct_region(
    accept_fn = function(tg) accept_target(tg, dat, method, dcache, xcache,
                                           refine = FALSE)
  )
  
  x_entries <- get(".n", envir = xcache, inherits = FALSE)
  
  saveRDS(
    list(
      rep = rep_idx, method = method, status = reg$status,
      beta1 = reg$b1_mid, beta0 = reg$b0_mid, fine_step = FINE_STEP,
      bounds = c(b1_lo = reg$b1_lo, b1_hi = reg$b1_hi,
                 b0_lo = reg$b0_lo, b0_hi = reg$b0_hi)
    ),
    file.path(grid_dir, sprintf("region_%04d.rds", rep_idx)),
    compress = "gzip"
  )
  
  out <- c(
    covered_matched_conservative =
      if (identical(truth_matched, FALSE)) 0 else 1,
    covered_matched_resolved =
      if (isTRUE(truth_matched)) 1 else
        if (identical(truth_matched, FALSE)) 0 else NA_real_,
    covered_refined_conservative =
      if (identical(truth_refined, FALSE)) 0 else 1,
    covered_refined_resolved =
      if (isTRUE(truth_refined)) 1 else
        if (identical(truth_refined, FALSE)) 0 else NA_real_,
    truth_matched_unresolved = as.numeric(is.na(truth_matched)),
    truth_refined_unresolved = as.numeric(is.na(truth_refined)),
    area_lower          = reg$area_lower,
    area_upper          = reg$area_upper,
    n_accepted          = reg$n_accepted,
    n_rejected          = reg$n_rejected,
    n_unresolved        = reg$n_unresolved,
    n_cells             = reg$n_cells,
    coarse_found        = reg$coarse_found,
    global_boundary_hit = reg$global_boundary_hit,
    fine_boundary_hit   = reg$fine_boundary_hit,
    x_cache_entries     = as.numeric(x_entries),
    secs_coarse         = reg$secs_coarse,
    secs_fine           = reg$secs_fine,
    seconds             = as.numeric(Sys.time() - t0, units = "secs")
  )
  
  out <- out[RESULT_FIELDS]
  
  try(write.csv(as.data.frame(as.list(c(rep = rep_idx, out))),
                file.path(rep_dir, sprintf("rep_%04d.csv", rep_idx)),
                row.names = FALSE), silent = TRUE)
  out
}

worker_both <- function(rep_idx) {
  dat <- draw_replication(rep_idx)
  rMH <- run_method(rep_idx, "MH", dat, MH_REP_DIR, MH_GRID_DIR)
  rPW <- run_method(rep_idx, "PW", dat, PW_REP_DIR, PW_GRID_DIR)
  c(rep = as.numeric(rep_idx),
    setNames(rMH, paste0("MH_", RESULT_FIELDS)),
    setNames(rPW, paste0("PW_", RESULT_FIELDS)))
}

empty_row <- function(rep_idx) {
  z <- setNames(rep(NA_real_, length(RESULT_FIELDS)), RESULT_FIELDS)
  c(rep = as.numeric(rep_idx),
    setNames(z, paste0("MH_", RESULT_FIELDS)),
    setNames(z, paste0("PW_", RESULT_FIELDS)))
}

# ==============================================================================
# 10. MULTI-CORE ORCHESTRATION
# ==============================================================================

cat("\n============================================================\n")
cat("PAIRED TWO-TARGET REGION: MH versus PW (CORRECTED)\n")
cat("============================================================\n")
cat(sprintf("truth beta = (%.2f, %.2f), p = 2 | eta = (%.2f, %.2f, %.2f), q = 3\n",
            beta1_true, beta0_true, mu_x, tau_x, sa_eps))
cat(sprintf("n = %d | R = %d | R_aux = %d | reps = %d | cores = %d\n",
            n_obs, R_synthetic, R_aux, reps, n.cores))
cat(sprintf("alpha = %.3f | a = %d | finite-R bound = %.6f | lambda = %.6f\n",
            alpha, rank_threshold, finite_R_bound, lambda_current))
cat(sprintf("box b1 [%.2f, %.2f] b0 [%.2f, %.2f]\n",
            BETA1_LOWER, BETA1_UPPER, BETA0_LOWER, BETA0_UPPER))
cat(sprintf("coarse %.2f (%d cells) | fine %.2f (%d x %d global)\n",
            COARSE_STEP, length(COARSE_B1) * length(COARSE_B0),
            FINE_STEP, length(FINE_B1), length(FINE_B0)))
cat(sprintf("Jacobian: central finite differences at h = %.0e\n", h_fd))
cat(sprintf("nuisance: 3 starts + %d anchor-centred candidates; refined adds\n",
            length(AREA_MU_MULT) * length(AREA_TAU_MULT) * length(AREA_SA_MULT)))
cat(sprintf("          L-BFGS-B(maxit = %d) from the 3 starts\n", MAXIT))
cat("BOTH arms share one accept_target and one construct_region, and the\n")
cat("coarse pass uses the same profile as the fine grid.\n")
cat(sprintf("X cache: on for the grid, off inside L-BFGS-B, cap %d entries\n",
            X_CACHE_MAX))
cat(sprintf("area-ratio reference: %.4f (lambda -> 0), %.4f (lambda = %.4f)\n",
            FIRST_ORDER_AREA_RATIO, FINITE_LAMBDA_AREA_RATIO, lambda_current))
cat("global_boundary_hit MUST come back 0, else the box clips the region.\n")
cat("============================================================\n\n")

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
  "new_x_cache", "X_build", "X_at", "eval_release_fast",
  "jacobian_fd", "efficient_direction_lr",
  "cloud_parts", "score_theta",
  "make_data_anchor", "anchor_candidates", "accept_target",
  "eval_cells", "construct_region",
  "run_method", "worker_both", "empty_row",
  "RESULT_FIELDS", "mu_x", "tau_x", "sa_eps", "beta1_true", "beta0_true",
  "beta_true", "theta_truth", "alpha", "delta", "ep", "ep_split", "n_obs",
  "reps", "R_synthetic", "R_aux", "h_fd", "lambda_current", "rank_threshold",
  "nuisance_lower", "nuisance_upper", "neutral_start", "MAXIT",
  "X_CACHE_MAX",
  "AREA_MU_MULT", "AREA_TAU_MULT", "AREA_SA_MULT",
  "COARSE_STEP", "FINE_STEP", "COARSE_MARGIN_CELLS",
  "BETA1_LOWER", "BETA1_UPPER", "BETA0_LOWER", "BETA0_UPPER",
  "COARSE_B1", "COARSE_B0", "FINE_B1", "FINE_B0",
  "NOISE_S1", "NOISE_S2", "NOISE_S3", "NOISE_S4", "NOISE_S5", "DELTA_SQ",
  "MH_REP_DIR", "PW_REP_DIR", "MH_GRID_DIR", "PW_GRID_DIR"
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
  tryCatch(worker_both(rep_idx), error = function(e) empty_row(rep_idx))
}

close(pb)
total_elapsed <- as.numeric(Sys.time() - t_start, units = "secs")
try(parallel::stopCluster(cl), silent = TRUE)

# ==============================================================================
# 11. RESULTS COMPILATION & REPORTING
# ==============================================================================

D <- as.data.frame(M)
for (nm in names(D)) D[[nm]] <- as.numeric(D[[nm]])
rownames(D) <- NULL

split_method <- function(df, mth) {
  out <- df[, c("rep", paste0(mth, "_", RESULT_FIELDS))]
  names(out) <- c("rep", RESULT_FIELDS)
  out
}

d_MH <- split_method(D, "MH")
d_PW <- split_method(D, "PW")

try(write.csv(d_MH, file.path(MH_DIR, "MH_two_target_raw.csv"),
              row.names = FALSE), silent = TRUE)
try(write.csv(d_PW, file.path(PW_DIR, "PW_two_target_raw.csv"),
              row.names = FALSE), silent = TRUE)
try(write.csv(D, file.path(COMPARE_DIR, "paired_replications.csv"),
              row.names = FALSE), silent = TRUE)
try(writeLines(capture.output(sessionInfo()),
               file.path(COMPARE_DIR, "sessionInfo.txt")), silent = TRUE)

rate_of <- function(v) {
  ok <- is.finite(v)
  k  <- sum(v[ok])
  m  <- sum(ok)
  ci <- cp_interval(k, m, alpha)
  list(k = k, m = m, rate = if (m > 0L) k / m else NA_real_,
       lo = ci[1], hi = ci[2])
}

summarize_method <- function(df, prefix) {
  mc <- rate_of(df[[paste0(prefix, "_covered_matched_conservative")]])
  mr <- rate_of(df[[paste0(prefix, "_covered_matched_resolved")]])
  rc <- rate_of(df[[paste0(prefix, "_covered_refined_conservative")]])
  rr <- rate_of(df[[paste0(prefix, "_covered_refined_resolved")]])
  
  aL <- df[[paste0(prefix, "_area_lower")]]
  aU <- df[[paste0(prefix, "_area_upper")]]
  aL_ok <- aL[is.finite(aL)]
  aU_ok <- aU[is.finite(aU)]
  
  data.frame(
    Method                = prefix,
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
    Cov_Benchmark         = BENCH_COV[prefix],
    Mean_Area_L           = mean(aL_ok),
    Mean_Area_U           = mean(aU_ok),
    SE_Area_U             = sd(aU_ok) / sqrt(length(aU_ok)),
    Median_Area_U         = median(aU_ok),
    Area_Benchmark        = BENCH_AREA[prefix],
    Mean_Unres_Cells      = mean(df[[paste0(prefix, "_n_unresolved")]],
                                 na.rm = TRUE),
    Global_Bdry_Rt        = mean(df[[paste0(prefix, "_global_boundary_hit")]],
                                 na.rm = TRUE),
    Local_Bdry_Rt         = mean(df[[paste0(prefix, "_fine_boundary_hit")]],
                                 na.rm = TRUE),
    Truth_Match_Unres_Rt  = mean(df[[paste0(prefix, "_truth_matched_unresolved")]],
                                 na.rm = TRUE),
    Truth_Refine_Unres_Rt = mean(df[[paste0(prefix, "_truth_refined_unresolved")]],
                                 na.rm = TRUE),
    X_Cache_Entries       = mean(df[[paste0(prefix, "_x_cache_entries")]],
                                 na.rm = TRUE),
    Sec_Coarse            = mean(df[[paste0(prefix, "_secs_coarse")]],
                                 na.rm = TRUE),
    Sec_Fine              = mean(df[[paste0(prefix, "_secs_fine")]],
                                 na.rm = TRUE),
    Sec_Per_Rep           = mean(df[[paste0(prefix, "_seconds")]],
                                 na.rm = TRUE),
    Sec_Slowest           = max(df[[paste0(prefix, "_seconds")]],
                                na.rm = TRUE),
    row.names = NULL
  )
}

summary_table <- rbind(summarize_method(D, "MH"), summarize_method(D, "PW"))
rownames(summary_table) <- NULL
try(write.csv(summary_table, file.path(COMPARE_DIR, "coverage_and_area.csv"),
              row.names = FALSE), silent = TRUE)

cat("\n============================================================\n")
cat(sprintf("EXECUTION COMPLETE: total elapsed = %.1f s\n", total_elapsed))
cat("============================================================\n")

for (i in seq_len(nrow(summary_table))) {
  r <- summary_table[i, ]
  cat(sprintf("\n%s\n", r$Method))
  cat("------------------------------------------------------------\n")
  cat(sprintf("coverage matched conservative %.4f  CI [%.4f, %.4f]  (n = %d)\n",
              r$Cov_Matched_Conserv, r$CI_Matched_Cons_Lo,
              r$CI_Matched_Cons_Hi, r$N_Used))
  cat(sprintf("coverage matched resolved     %.4f  CI [%.4f, %.4f]\n",
              r$Cov_Matched_Resolv, r$CI_Matched_Res_Lo, r$CI_Matched_Res_Hi))
  cat(sprintf("coverage refined conservative %.4f  CI [%.4f, %.4f]\n",
              r$Cov_Refined_Conserv, r$CI_Refined_Cons_Lo,
              r$CI_Refined_Cons_Hi))
  cat(sprintf("coverage refined resolved     %.4f  CI [%.4f, %.4f]\n",
              r$Cov_Refined_Resolv, r$CI_Refined_Res_Lo, r$CI_Refined_Res_Hi))
  cat(sprintf("  benchmark %.6f | finite-R bound %.6f\n",
              r$Cov_Benchmark, finite_R_bound))
  cat(sprintf("area  A_L %.6f | A_U %.6f (SE %.6f) | median %.6f\n",
              r$Mean_Area_L, r$Mean_Area_U, r$SE_Area_U, r$Median_Area_U))
  cat(sprintf("  benchmark %.4f | A_U / benchmark %.3f\n",
              r$Area_Benchmark, r$Mean_Area_U / r$Area_Benchmark))
  cat(sprintf("diagnostics  global boundary %.4f (MUST be 0) | fine edge %.4f\n",
              r$Global_Bdry_Rt, r$Local_Bdry_Rt))
  cat(sprintf("             unresolved cells %.2f | truth unresolved %.4f / %.4f\n",
              r$Mean_Unres_Cells, r$Truth_Match_Unres_Rt,
              r$Truth_Refine_Unres_Rt))
  cat(sprintf("             X cache entries %.1f of %d allowed\n",
              r$X_Cache_Entries, X_CACHE_MAX))
  cat(sprintf("timing       coarse %.1f s | fine %.1f s | total %.1f s | slowest %.1f s\n",
              r$Sec_Coarse, r$Sec_Fine, r$Sec_Per_Rep, r$Sec_Slowest))
}

okp <- is.finite(D$MH_area_upper) & is.finite(D$PW_area_upper) &
  D$PW_area_upper > 0

if (any(okp)) {
  aMH <- D$MH_area_upper[okp]
  aPW <- D$PW_area_upper[okp]
  rat <- aMH / aPW
  
  cat("\n============================================================\n")
  cat(sprintf("PAIRED AREA COMPARISON, %d replications\n", sum(okp)))
  cat("============================================================\n")
  cat(sprintf("mean MH A_U           %.6f   benchmark %.4f\n",
              mean(aMH), BENCH_AREA["MH"]))
  cat(sprintf("mean PW A_U           %.6f   benchmark %.4f\n",
              mean(aPW), BENCH_AREA["PW"]))
  cat(sprintf("mean(MH - PW)         %.6f   paired SE %.6f\n",
              mean(aMH - aPW), sd(aMH - aPW) / sqrt(length(aMH))))
  cat(sprintf("mean within-rep ratio %.4f   SE %.4f   median %.4f\n",
              mean(rat), sd(rat) / sqrt(length(rat)), median(rat)))
  cat(sprintf("ratio of mean areas   %.4f\n", mean(aMH) / mean(aPW)))
  cat(sprintf("reference, lambda -> 0      %.4f\n", FIRST_ORDER_AREA_RATIO))
  cat(sprintf("reference, lambda = %.4f  %.4f\n",
              lambda_current, FINITE_LAMBDA_AREA_RATIO))
  cat(sprintf("PW smaller in %d of %d replications\n",
              sum(aPW < aMH), length(aMH)))
  cat("============================================================\n")
}

cat(sprintf("\nMH      : %s\n", MH_DIR))
cat(sprintf("PW      : %s\n", PW_DIR))
cat(sprintf("compare : %s\n", COMPARE_DIR))
cat("Done.\n")