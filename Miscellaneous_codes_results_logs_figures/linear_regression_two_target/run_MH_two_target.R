# ==============================================================================
# run_MH_two_target.R
#
# Mahalanobis (MH) repro, two-dimensional target.  Split out of
# run_paired_two_target_fd.R with no change to the statistic, the draws, the
# nuisance profile or the area measurement.
#
#   Target:   beta = (beta1, beta0)   p = 2
#   Nuisance: eta  = (mu, tau, sa)    q = 3
#   Release:  s in R^5                k = 5
#
# Area: FULL MIDPOINT-GRID INVERSION, no row skips
# Covariance inversion: safe_inv_general (eigenvalue flooring)
#
# PAIRING WITH THE PW SCRIPT IS PRESERVED.  draw_replication() fills the
# observed release and the repro cloud BEFORE the auxiliary cloud, so dropping
# the auxiliary draws here leaves s_dp, ux, uy and noise bit-identical to the
# PW script for the same rep_idx.  The seed depends only on rep_idx, so the
# paired comparison is recovered by merging the two raw CSVs on `rep`.
#
# Dropped relative to the paired script, all of it PW-only: R_aux, the
# auxiliary cloud, jacobian_fd, X_at, eval_release_mean,
# efficient_direction_lr, safe_inv_rel, lambda_current, the cached-X check,
# and the MH/PW area-ratio references.
# ==============================================================================

# ==============================================================================
# 1. PATHS & INITIALIZATION
# ==============================================================================

PROJECT_DIR <- path.expand("~/R_Simuls/linear_regression_two_target")
MH_DIR      <- file.path(PROJECT_DIR, "results_MH")
MH_REP_DIR  <- file.path(MH_DIR, "per_replication")
MH_GRID_DIR <- file.path(MH_DIR, "grids")

for (d in c(PROJECT_DIR, MH_DIR, MH_REP_DIR, MH_GRID_DIR)) {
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

# Local Gaussian / asymptotic benchmarks for MH
BENCH_AREA_MH <- 1.3120
BENCH_COV_MH  <- 0.996055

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

# parallelly is available only after the block above
n.cores <- as.integer(min(parallelly::availableCores(), 124L))

# ==============================================================================
# 4. NUMERICAL & LINEAR ALGEBRA UTILITIES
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

# Eigenvalue-flooring inversion (covariance regularization)
safe_inv_general <- function(A, ridge = 1e-8) {
  if (any(!is.finite(A))) return(NULL)
  A_sym <- 0.5 * (A + t(A))
  eg <- tryCatch(eigen(A_sym, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eg) || any(!is.finite(eg$values)) || any(!is.finite(eg$vectors))) {
    return(NULL)
  }
  v <- pmax(eg$values, ridge)
  eg$vectors %*% diag(1 / v, nrow = length(v)) %*% t(eg$vectors)
}

cp_interval <- function(k, m, conf_level = 0.05) {
  if (!is.finite(m) || m <= 0) return(c(NA_real_, NA_real_))
  c(
    if (k == 0L) 0 else qbeta(conf_level / 2, k, m - k + 1),
    if (k == m) 1 else qbeta(1 - conf_level / 2, k + 1, m - k)
  )
}

sdp_vec_lr <- function(ux, uy, noise, theta, n) {
  beta1 <- theta[1]
  beta0 <- theta[2]
  mu    <- theta[3]
  tau   <- theta[4]
  sa    <- theta[5]
  
  if (!all(is.finite(theta)) || tau <= 0 || sa <= 0) {
    return(matrix(NA_real_, nrow = nrow(ux), ncol = 5L))
  }
  
  x <- ux * tau + mu
  y <- beta0 + beta1 * x + uy * sa
  
  xc  <- clamp_val(x, -delta, delta)
  yc  <- clamp_val(y, -delta, delta)
  xyc <- clamp_val(x * y, -DELTA_SQ, DELTA_SQ)
  
  cbind(
    rowMeans(xc)      + NOISE_S1 * noise[, 1],
    rowMeans(yc)      + NOISE_S2 * noise[, 2],
    rowMeans(xc * xc) + NOISE_S3 * noise[, 3],
    rowMeans(yc * yc) + NOISE_S4 * noise[, 4],
    rowMeans(xyc)     + NOISE_S5 * noise[, 5]
  )
}

rep_seed <- function(rep_idx) {
  rep_idx + 1000L
}

# Same seed and the same draw ORDER as the PW script.  The auxiliary cloud is
# drawn last there, so omitting it here does not shift this stream: s_dp, ux,
# uy and noise are bit-identical for a given rep_idx.
draw_replication <- function(rep_idx) {
  set.seed(rep_seed(rep_idx))
  ux1 <- matrix(rnorm(n_obs), nrow = 1L, ncol = n_obs)
  uy1 <- matrix(rnorm(n_obs), nrow = 1L, ncol = n_obs)
  N1  <- matrix(rnorm(5L),   nrow = 1L, ncol = 5L)
  
  s_dp <- sdp_vec_lr(ux1, uy1, N1, theta_truth, n_obs)[1, ]
  
  list(
    s_dp  = s_dp,
    ux    = matrix(rnorm(R_synthetic * n_obs), R_synthetic, n_obs),
    uy    = matrix(rnorm(R_synthetic * n_obs), R_synthetic, n_obs),
    noise = matrix(rnorm(R_synthetic * 5L),    R_synthetic, 5L)
  )
}

# ==============================================================================
# 5. AUGMENTED REPRO DEPTH AND SCORING
# ==============================================================================

cloud_parts <- function(synth) {
  nr <- nrow(synth)
  mu <- colMeans(synth)
  centered <- synth - rep(mu, each = nr)
  covariance <- crossprod(centered) / nr
  covariance <- 0.5 * (covariance + t(covariance)) + 1e-10 * diag(5)
  cov_inv <- safe_inv_general(covariance, 1e-10)
  if (is.null(cov_inv)) return(NULL)
  
  Q_full <- rowSums((centered %*% cov_inv) * centered)
  if (any(!is.finite(Q_full))) return(NULL)
  
  list(centered = centered, covariance = covariance, Q_full = Q_full)
}

score_theta <- function(theta, dat) {
  synth <- sdp_vec_lr(dat$ux, dat$uy, dat$noise, theta, n_obs)
  if (any(!is.finite(synth))) return(NA_real_)
  
  synth_aug <- rbind(synth, dat$s_dp)
  p <- cloud_parts(synth_aug)
  if (is.null(p)) return(NA_real_)
  
  D <- 1 / (1 + p$Q_full)
  
  if (length(D) != R_synthetic + 1L || any(!is.finite(D))) return(NA_real_)
  
  i <- R_synthetic + 1L
  -(sum(D <= D[i]) + D[i])
}

# ==============================================================================
# 6. NON-ORACLE NUISANCE PROFILING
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

accept_target <- function(target, dat, refine = FALSE) {
  anchor <- make_data_anchor(target, dat$s_dp)
  base <- unique(round(rbind(
    anchor,
    clamp_nuisance(c(anchor[1], 1.6 * anchor[2], 2.0 * anchor[3])),
    clamp_nuisance(neutral_start)
  ), 10))
  
  if (refine) {
    starts <- base
  } else {
    starts <- unique(round(rbind(
      base,
      anchor_candidates(anchor, dat$s_dp, AREA_MU_MULT, AREA_TAU_MULT, AREA_SA_MULT)
    ), 10))
  }
  
  any_resolved <- FALSE
  any_failure  <- FALSE
  
  for (k in seq_len(nrow(starts))) {
    v <- -score_theta(c(target, starts[k, ]), dat)
    if (is.finite(v)) {
      any_resolved <- TRUE
      if (v >= rank_threshold) return(TRUE)
    } else {
      any_failure <- TRUE
    }
  }
  
  if (refine) {
    obj <- function(eta) {
      z <- score_theta(c(target, eta), dat)
      if (!is.finite(z)) 1e12 else z
    }
    for (k in seq_len(nrow(base))) {
      res <- tryCatch(
        optim(par = base[k, ], fn = obj, method = "L-BFGS-B",
              lower = nuisance_lower, upper = nuisance_upper,
              control = list(maxit = MAXIT)),
        error = function(e) NULL
      )
      # A failed optimizer must BLOCK a definite rejection: that candidate
      # could in principle have accepted.
      if (is.null(res) || !is.finite(res$value) || res$value >= 1e11) {
        any_failure <- TRUE
        next
      }
      v <- -score_theta(c(target, res$par), dat)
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
  nr <- length(b0_mid)
  nc <- length(b1_mid)
  status <- matrix(NA_integer_, nrow = nr, ncol = nc)
  for (i in seq_len(nr)) {
    for (j in seq_len(nc)) {
      status[i, j] <- encode_acceptance(accept_fn(c(b1_mid[j], b0_mid[i])))
    }
  }
  status
}

# ==============================================================================
# 7. MIDPOINT-GRID NUMERICAL INVERSION
#
# Coarse pass over the global box locates the region with the SAME nuisance
# profile as the fine grid; the fine lattice is an exact sub-block of
# FINE_B1 x FINE_B0, so its cells tile the selected rectangle exactly.  Every
# fine cell is evaluated: no row skipping.
#
#   A_L = h^2 * accepted
#   A_U = h^2 * (accepted + unresolved)
#
# These bracket the effect of unresolved evaluations only.  Neither bounds the
# continuous area: the midpoint rule error is not sign-definite, and a finite
# nuisance profile under-accepts.  Halve FINE_STEP on a few replications to
# measure the discretization rather than assume it.
# ==============================================================================

construct_region <- function(accept_fn) {
  t_c <- Sys.time()
  cg <- eval_cells(COARSE_B1, COARSE_B0, accept_fn)
  secs_coarse <- as.numeric(Sys.time() - t_c, units = "secs")
  
  ins_c <- cg != 0L
  coarse_found <- any(ins_c)
  
  if (!coarse_found) {
    b1_lo <- BETA1_LOWER; b1_hi <- BETA1_UPPER
    b0_lo <- BETA0_LOWER; b0_hi <- BETA0_UPPER
  } else {
    idx <- which(ins_c, arr.ind = TRUE)
    mrg <- COARSE_MARGIN_CELLS * COARSE_STEP
    b1_lo <- min(COARSE_B1[idx[, 2]]) - 0.5 * COARSE_STEP - mrg
    b1_hi <- max(COARSE_B1[idx[, 2]]) + 0.5 * COARSE_STEP + mrg
    b0_lo <- min(COARSE_B0[idx[, 1]]) - 0.5 * COARSE_STEP - mrg
    b0_hi <- max(COARSE_B0[idx[, 1]]) + 0.5 * COARSE_STEP + mrg
    
    b1_lo <- max(BETA1_LOWER, b1_lo); b1_hi <- min(BETA1_UPPER, b1_hi)
    b0_lo <- max(BETA0_LOWER, b0_lo); b0_hi <- min(BETA0_UPPER, b0_hi)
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
  st <- eval_cells(b1_f, b0_f, accept_fn)
  secs_fine <- as.numeric(Sys.time() - t_f, units = "secs")
  
  accepted   <- st ==  1L
  unresolved <- st == -1L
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
# 8. REPLICATION EXECUTION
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
  t0 <- Sys.time()
  dat <- draw_replication(rep_idx)
  
  # matched coverage: the same finite nuisance profile the area grid uses
  truth_matched <- accept_target(beta_true, dat, refine = FALSE)
  # refined coverage: the L-BFGS-B search
  truth_refined <- accept_target(beta_true, dat, refine = TRUE)
  
  reg <- construct_region(
    accept_fn = function(tg) accept_target(tg, dat, refine = FALSE)
  )
  
  saveRDS(
    list(
      rep = rep_idx, method = "MH", status = reg$status,
      beta1 = reg$b1_mid, beta0 = reg$b0_mid, fine_step = FINE_STEP,
      bounds = c(b1_lo = reg$b1_lo, b1_hi = reg$b1_hi,
                 b0_lo = reg$b0_lo, b0_hi = reg$b0_hi)
    ),
    file.path(MH_GRID_DIR, sprintf("region_%04d.rds", rep_idx)),
    compress = "gzip"
  )
  
  out <- c(
    rep = as.numeric(rep_idx),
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
    secs_coarse         = reg$secs_coarse,
    secs_fine           = reg$secs_fine,
    seconds             = as.numeric(Sys.time() - t0, units = "secs")
  )
  
  out <- out[c("rep", RESULT_FIELDS)]
  
  try(write.csv(as.data.frame(as.list(out)),
                file.path(MH_REP_DIR, sprintf("rep_%04d.csv", rep_idx)),
                row.names = FALSE), silent = TRUE)
  out
}

empty_row <- function(rep_idx) {
  z <- setNames(rep(NA_real_, length(RESULT_FIELDS)), RESULT_FIELDS)
  c(rep = as.numeric(rep_idx), z)
}

# ==============================================================================
# 9. MULTI-CORE ORCHESTRATION
# ==============================================================================

cat("\n============================================================\n")
cat("MH TWO-TARGET REGION\n")
cat("============================================================\n")
cat(sprintf("truth beta = (%.2f, %.2f), p = 2 | eta = (%.2f, %.2f, %.2f), q = 3\n",
            beta1_true, beta0_true, mu_x, tau_x, sa_eps))
cat(sprintf("n = %d | R = %d | reps = %d | cores = %d\n",
            n_obs, R_synthetic, reps, n.cores))
cat(sprintf("alpha = %.3f | a = %d | finite-R bound = %.6f\n",
            alpha, rank_threshold, finite_R_bound))
cat(sprintf("box b1 [%.2f, %.2f] b0 [%.2f, %.2f]\n",
            BETA1_LOWER, BETA1_UPPER, BETA0_LOWER, BETA0_UPPER))
cat(sprintf("coarse %.2f (%d cells) | fine %.2f (%d x %d global) | full sweep\n",
            COARSE_STEP, length(COARSE_B1) * length(COARSE_B0),
            FINE_STEP, length(FINE_B1), length(FINE_B0)))
cat(sprintf("nuisance: 3 starts + %d anchor-centred candidates; refined adds\n",
            length(AREA_MU_MULT) * length(AREA_TAU_MULT) * length(AREA_SA_MULT)))
cat(sprintf("          L-BFGS-B(maxit = %d) from the 3 starts\n", MAXIT))
cat(sprintf("benchmarks: area %.4f | coverage %.6f\n",
            BENCH_AREA_MH, BENCH_COV_MH))
cat("global_boundary_hit MUST come back 0, else the box clips the region.\n")
cat("============================================================\n\n")

cat(sprintf("Running %d replications across %d cores ...\n", reps, n.cores))

cl <- parallel::makePSOCKcluster(n.cores)
doSNOW::registerDoSNOW(cl)

invisible(parallel::clusterEvalQ(cl, Sys.setenv(
  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")))

export_vars <- c(
  "clamp_val", "clamp_nuisance", "encode_acceptance", "safe_inv_general",
  "cp_interval", "exact_cells", "sdp_vec_lr", "rep_seed", "draw_replication",
  "cloud_parts", "score_theta", "make_data_anchor", "anchor_candidates",
  "accept_target", "eval_cells", "construct_region", "worker", "empty_row",
  "RESULT_FIELDS", "mu_x", "tau_x", "sa_eps", "beta1_true", "beta0_true",
  "beta_true", "theta_truth", "alpha", "delta", "ep", "ep_split", "n_obs",
  "reps", "R_synthetic", "rank_threshold",
  "nuisance_lower", "nuisance_upper", "neutral_start", "MAXIT",
  "AREA_MU_MULT", "AREA_TAU_MULT", "AREA_SA_MULT",
  "COARSE_STEP", "FINE_STEP", "COARSE_MARGIN_CELLS",
  "BETA1_LOWER", "BETA1_UPPER", "BETA0_LOWER", "BETA0_UPPER",
  "COARSE_B1", "COARSE_B0", "FINE_B1", "FINE_B0",
  "NOISE_S1", "NOISE_S2", "NOISE_S3", "NOISE_S4", "NOISE_S5", "DELTA_SQ",
  "MH_REP_DIR", "MH_GRID_DIR"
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

# release every worker socket before touching the file system
try(parallel::stopCluster(cl), silent = TRUE)

# ==============================================================================
# 10. RESULTS COMPILATION & REPORTING
# ==============================================================================

d <- as.data.frame(M)
for (nm in names(d)) d[[nm]] <- as.numeric(d[[nm]])
rownames(d) <- NULL

RAW <- file.path(MH_DIR, "MH_two_target_raw.csv")
try(write.csv(d, RAW, row.names = FALSE), silent = TRUE)
try(writeLines(capture.output(sessionInfo()),
               file.path(MH_DIR, "sessionInfo.txt")), silent = TRUE)

# Numerator and denominator must agree: count only finite entries, so a
# replication that fell back to empty_row() does not enter as a non-coverage.
rate_of <- function(v) {
  ok <- is.finite(v)
  k  <- sum(v[ok])
  m  <- sum(ok)
  ci <- cp_interval(k, m, alpha)
  list(k = k, m = m, rate = if (m > 0L) k / m else NA_real_,
       lo = ci[1], hi = ci[2])
}

mc <- rate_of(d$covered_matched_conservative)
mr <- rate_of(d$covered_matched_resolved)
rc <- rate_of(d$covered_refined_conservative)
rr <- rate_of(d$covered_refined_resolved)

aL <- d$area_lower[is.finite(d$area_lower)]
aU <- d$area_upper[is.finite(d$area_upper)]

summary_table <- data.frame(
  Method                = "MH",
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
  Cov_Benchmark         = BENCH_COV_MH,
  Mean_Area_L           = mean(aL),
  Mean_Area_U           = mean(aU),
  SE_Area_U             = sd(aU) / sqrt(length(aU)),
  Median_Area_U         = median(aU),
  Area_Benchmark        = BENCH_AREA_MH,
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

try(write.csv(summary_table, file.path(MH_DIR, "MH_coverage_and_area.csv"),
              row.names = FALSE), silent = TRUE)

cat("\n============================================================\n")
cat(sprintf("MH COMPLETE: total elapsed = %.1f s\n", total_elapsed))
cat("============================================================\n")
cat(sprintf("coverage matched conservative %.4f  CI [%.4f, %.4f]  (n = %d)\n",
            mc$rate, mc$lo, mc$hi, mc$m))
cat(sprintf("coverage matched resolved     %.4f  CI [%.4f, %.4f]\n",
            mr$rate, mr$lo, mr$hi))
cat(sprintf("coverage refined conservative %.4f  CI [%.4f, %.4f]\n",
            rc$rate, rc$lo, rc$hi))
cat(sprintf("coverage refined resolved     %.4f  CI [%.4f, %.4f]\n",
            rr$rate, rr$lo, rr$hi))
cat(sprintf("  benchmark %.6f | finite-R bound %.6f\n",
            BENCH_COV_MH, finite_R_bound))
cat(sprintf("area  A_L %.6f | A_U %.6f (SE %.6f) | median %.6f\n",
            mean(aL), mean(aU), sd(aU) / sqrt(length(aU)), median(aU)))
cat(sprintf("  benchmark %.4f | A_U / benchmark %.3f\n",
            BENCH_AREA_MH, mean(aU) / BENCH_AREA_MH))
cat(sprintf("diagnostics  global boundary %.4f (MUST be 0) | fine edge %.4f\n",
            mean(d$global_boundary_hit, na.rm = TRUE),
            mean(d$fine_boundary_hit, na.rm = TRUE)))
cat(sprintf("             unresolved cells %.2f | truth unresolved %.4f / %.4f\n",
            mean(d$n_unresolved, na.rm = TRUE),
            mean(d$truth_matched_unresolved, na.rm = TRUE),
            mean(d$truth_refined_unresolved, na.rm = TRUE)))
cat(sprintf("timing       coarse %.1f s | fine %.1f s | total %.1f s | slowest %.1f s\n",
            mean(d$secs_coarse, na.rm = TRUE),
            mean(d$secs_fine, na.rm = TRUE),
            mean(d$seconds, na.rm = TRUE),
            max(d$seconds, na.rm = TRUE)))
cat("============================================================\n")
cat(sprintf("\nraw     : %s\n", RAW))
cat(sprintf("grids   : %s\n", MH_GRID_DIR))
cat("\nTo recover the paired MH/PW comparison, merge this raw CSV with the\n")
cat("PW one on `rep`: the seed is rep_idx + 1000L in both scripts and the\n")
cat("auxiliary cloud is drawn last, so the observed release and the repro\n")
cat("cloud are bit-identical for a given rep.\n")
cat("Done.\n")