# ==============================================================================
# PB_ADI_two_target_multi_n.R
#
# PB-ADI for the SAME private linear-regression experiment used for MH and PW.
#
# Target:
#   beta = (beta1, beta0)
#
# Full parameter:
#   theta = (beta1, beta0, mu, tau, sigma)
#
# Truth:
#   beta1 =  1
#   beta0 = -0.5
#   mu    =  0.5
#   tau   =  1
#   sigma =  0.5
#
# Sample sizes:
#   n = 100, 500, 1000
#
# Outer Monte Carlo:
#   1000 replications
#
# Privacy:
#   mu-GDP = 1
#   five-coordinate split mu/sqrt(5)
#
# PB-ADI:
#   R_ADI = 50
#   B_paramboot = 200
#
# Joint target region:
#   Bootstrap-calibrated 2D ellipsoid for (beta1,beta0)
#
# Output:
#   joint coverage
#   mean area
#   Monte Carlo SE(area)
#   estimator/optimization diagnostics
#
# ==============================================================================


# ==============================================================================
# 1. PACKAGES
# ==============================================================================

required_packages <- c(
  "foreach",
  "doSNOW",
  "parallelly"
)

new_packages <- required_packages[
  !(required_packages %in% rownames(installed.packages()))
]

if (length(new_packages) > 0L) {
  install.packages(new_packages, dependencies = TRUE)
}

suppressPackageStartupMessages({
  library(foreach)
  library(doSNOW)
  library(parallelly)
})


# ==============================================================================
# 2. GLOBAL SETTINGS
# ==============================================================================

BASE_DIR <- path.expand(
  "~/R_Simuls/linear_regression_two_target/PB_ADI_multi_n"
)

dir.create(
  BASE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------------------------
# Experiment
# ------------------------------------------------------------------------------

N_VALUES <- c(100L, 500L, 1000L)

REPS <- 1000L

alpha <- 0.05

Delta <- 2

GDP_MU <- 1

GDP_COORD <- GDP_MU / sqrt(5)


# ------------------------------------------------------------------------------
# True parameter
# ------------------------------------------------------------------------------

beta1_true <- 1
beta0_true <- -0.5

mu_true <- 0.5
tau_true <- 1
sigma_true <- 0.5

theta_true <- c(
  beta1_true,
  beta0_true,
  mu_true,
  tau_true,
  sigma_true
)

names(theta_true) <- c(
  "beta1",
  "beta0",
  "mu",
  "tau",
  "sigma"
)

beta_true <- theta_true[1:2]


# ------------------------------------------------------------------------------
# PB-ADI settings
#
# These correspond to the authors' simple-linear-regression implementation.
# ------------------------------------------------------------------------------

R_ADI <- 50L

B_PARAMBOOT <- 200L

# Additional cloud used to stabilize the 2D bootstrap covariance.
# The bootstrap itself remains B=200.
MIN_BOOT_OK <- floor(0.80 * B_PARAMBOOT)


# ------------------------------------------------------------------------------
# Parameter bounds
# ------------------------------------------------------------------------------

THETA_LOWER <- c(
  beta1 = -5,
  beta0 = -5,
  mu    = -5,
  tau   = 0.001,
  sigma = 0.001
)

THETA_UPPER <- c(
  beta1 = 5,
  beta0 = 5,
  mu    = 5,
  tau   = 5,
  sigma = 5
)


# ------------------------------------------------------------------------------
# Optimization
# ------------------------------------------------------------------------------

ADI_MAXIT <- 100L

RIDGE <- 1e-10


# ------------------------------------------------------------------------------
# Parallel
# ------------------------------------------------------------------------------

MAX_CORES <- 124L


# ------------------------------------------------------------------------------
# Pilot mode
# ------------------------------------------------------------------------------

PILOT_RUN <- FALSE
PILOT_REPS <- 2L


# ==============================================================================
# 3. RNG
#
# Same outer-replication seed convention as MH/PW.
# ==============================================================================

rep_seed <- function(n, rep_idx) {
  
  as.integer(
    10000000L +
      10000L * as.integer(n) +
      as.integer(rep_idx)
  )
}


# ==============================================================================
# 4. BASIC UTILITIES
# ==============================================================================

clamp <- function(x, lower, upper) {
  
  pmin(
    pmax(x, lower),
    upper
  )
}


safe_inverse <- function(A, ridge = RIDGE) {
  
  A <- 0.5 * (A + t(A))
  
  ee <- eigen(
    A,
    symmetric = TRUE
  )
  
  vals <- pmax(
    ee$values,
    ridge
  )
  
  ee$vectors %*%
    (t(ee$vectors) / vals)
}


safe_cov <- function(X, ridge = RIDGE) {
  
  X <- as.matrix(X)
  
  if (nrow(X) <= 1L) {
    return(
      diag(ridge, ncol(X))
    )
  }
  
  S <- cov(X)
  
  S <- 0.5 * (S + t(S))
  
  S + ridge * diag(ncol(S))
}


# ==============================================================================
# 5. PRIVATE LINEAR-REGRESSION RELEASE
#
# Exactly the five-coordinate release used in the PB-ADI authors' LR code
# and in our MH/PW experiment:
#
#   xbar
#   ybar
#   x2bar
#   y2bar
#   xybar
#
# theta = (beta1,beta0,mu,tau,sigma)
# ==============================================================================

sdp_vec <- function(
    ux,
    uy,
    privacy_noise,
    theta,
    n) {
  
  theta <- as.numeric(theta)
  
  beta1 <- theta[1]
  beta0 <- theta[2]
  mu    <- theta[3]
  tau   <- theta[4]
  sigma <- theta[5]
  
  x <- tau * ux + mu
  
  y <- beta0 +
    beta1 * x +
    sigma * uy
  
  
  # ---------------------------------------------------------------------------
  # Same clamping convention
  # ---------------------------------------------------------------------------
  
  xc <- clamp(
    x,
    -Delta,
    Delta
  )
  
  yc <- clamp(
    y,
    -Delta,
    Delta
  )
  
  x2c <- clamp(
    x^2,
    0,
    Delta^2
  )
  
  y2c <- clamp(
    y^2,
    0,
    Delta^2
  )
  
  xyc <- clamp(
    x * y,
    -Delta^2,
    Delta^2
  )
  
  
  # ---------------------------------------------------------------------------
  # Five-coordinate GDP release
  # ---------------------------------------------------------------------------
  
  xbar <- rowMeans(xc) +
    2 * Delta /
    (n * GDP_COORD) *
    privacy_noise[, 1]
  
  ybar <- rowMeans(yc) +
    2 * Delta /
    (n * GDP_COORD) *
    privacy_noise[, 2]
  
  x2bar <- rowMeans(x2c) +
    Delta^2 /
    (n * GDP_COORD) *
    privacy_noise[, 3]
  
  y2bar <- rowMeans(y2c) +
    Delta^2 /
    (n * GDP_COORD) *
    privacy_noise[, 4]
  
  xybar <- rowMeans(xyc) +
    2 * Delta^2 /
    (n * GDP_COORD) *
    privacy_noise[, 5]
  
  
  out <- cbind(
    xbar,
    ybar,
    x2bar,
    y2bar,
    xybar
  )
  
  colnames(out) <- c(
    "xbar",
    "ybar",
    "x2bar",
    "y2bar",
    "xybar"
  )
  
  out
}


# ==============================================================================
# 6. INITIAL ESTIMATOR
#
# Same moment-based initialization used in the authors' LR implementation.
# ==============================================================================

theta_init_func <- function(s_dp, n) {
  
  s_dp <- as.numeric(s_dp)
  
  xbar  <- s_dp[1]
  ybar  <- s_dp[2]
  x2bar <- s_dp[3]
  y2bar <- s_dp[4]
  xybar <- s_dp[5]
  
  
  tau2_hat <- pmax(
    1e-12,
    x2bar - xbar^2
  )
  
  tau2_unb <- tau2_hat *
    n / (n - 1)
  
  
  beta1_hat <- (
    xybar -
      xbar * ybar
  ) / tau2_hat
  
  
  beta0_hat <- (
    ybar * x2bar -
      xbar * xybar
  ) / tau2_hat
  
  
  sigma2_hat <- (
    y2bar -
      2 * beta0_hat * ybar -
      2 * beta1_hat * xybar +
      beta0_hat^2 +
      2 * beta0_hat * beta1_hat * xbar +
      beta1_hat^2 * x2bar
  ) * n / (n - 2)
  
  
  sigma2_hat <- pmax(
    1e-12,
    sigma2_hat
  )
  
  
  init <- c(
    beta1_hat,
    beta0_hat,
    xbar,
    sqrt(tau2_unb),
    sqrt(sigma2_hat)
  )
  
  
  pmin(
    pmax(
      init,
      THETA_LOWER
    ),
    THETA_UPPER
  )
}


# ==============================================================================
# 7. MAHALANOBIS OBJECTIVE FOR ADAPTIVE INDIRECT ESTIMATION
#
# For candidate theta:
#
#   simulate R_ADI privatized summaries from theta
#   compare observed private statistic with that simulated cloud
#   maximize Mahalanobis depth
#
# equivalently minimize Mahalanobis distance.
# ==============================================================================

adi_objective <- function(
    theta,
    ux,
    uy,
    privacy_noise,
    s_dp,
    n) {
  
  synth <- sdp_vec(
    ux = ux,
    uy = uy,
    privacy_noise = privacy_noise,
    theta = theta,
    n = n
  )
  
  
  center <- colMeans(synth)
  
  S <- safe_cov(
    synth,
    ridge = 1e-8
  )
  
  Sinv <- safe_inverse(
    S,
    ridge = 1e-8
  )
  
  
  v <- as.numeric(
    s_dp - center
  )
  
  
  Q <- as.numeric(
    t(v) %*%
      Sinv %*%
      v
  )
  
  
  if (!is.finite(Q)) {
    return(1e20)
  }
  
  Q
}


# ==============================================================================
# 8. ADAPTIVE INDIRECT ESTIMATOR
# ==============================================================================

theta_hat_ADI <- function(
    s_dp,
    n,
    init = NULL) {
  
  if (is.null(init)) {
    
    init <- theta_init_func(
      s_dp,
      n
    )
  }
  
  
  # ---------------------------------------------------------------------------
  # Independent simulation cloud used by the indirect estimator
  # ---------------------------------------------------------------------------
  
  ux <- matrix(
    rnorm(R_ADI * n),
    nrow = R_ADI,
    ncol = n
  )
  
  uy <- matrix(
    rnorm(R_ADI * n),
    nrow = R_ADI,
    ncol = n
  )
  
  privacy_noise <- matrix(
    rnorm(R_ADI * 5L),
    nrow = R_ADI,
    ncol = 5L
  )
  
  
  # ---------------------------------------------------------------------------
  # Several starts improve numerical robustness without using truth.
  # ---------------------------------------------------------------------------
  
  neutral <- c(
    0,
    0,
    0,
    1,
    1
  )
  
  
  starts <- rbind(
    init,
    neutral
  )
  
  
  best_value <- Inf
  best_par <- rep(
    NA_real_,
    5L
  )
  
  
  for (kk in seq_len(nrow(starts))) {
    
    start_k <- pmin(
      pmax(
        starts[kk, ],
        THETA_LOWER
      ),
      THETA_UPPER
    )
    
    
    # Direct objective
    direct_value <- tryCatch(
      adi_objective(
        start_k,
        ux,
        uy,
        privacy_noise,
        s_dp,
        n
      ),
      error = function(e) Inf
    )
    
    
    if (
      is.finite(direct_value) &&
      direct_value < best_value
    ) {
      
      best_value <- direct_value
      best_par <- start_k
    }
    
    
    # L-BFGS-B
    opt <- tryCatch(
      
      optim(
        par = start_k,
        fn = adi_objective,
        method = "L-BFGS-B",
        lower = THETA_LOWER,
        upper = THETA_UPPER,
        control = list(
          maxit = ADI_MAXIT
        ),
        ux = ux,
        uy = uy,
        privacy_noise = privacy_noise,
        s_dp = s_dp,
        n = n
      ),
      
      error = function(e) NULL
    )
    
    
    if (
      !is.null(opt) &&
      is.finite(opt$value) &&
      all(is.finite(opt$par)) &&
      opt$value < best_value
    ) {
      
      best_value <- opt$value
      best_par <- opt$par
    }
  }
  
  
  list(
    theta_hat = best_par,
    objective = best_value,
    success = all(is.finite(best_par))
  )
}


# ==============================================================================
# 9. ONE PRIVATE RELEASE FROM A PARAMETER VALUE
# ==============================================================================

simulate_one_release <- function(
    theta,
    n) {
  
  ux <- matrix(
    rnorm(n),
    nrow = 1L
  )
  
  uy <- matrix(
    rnorm(n),
    nrow = 1L
  )
  
  privacy_noise <- matrix(
    rnorm(5L),
    nrow = 1L
  )
  
  
  as.numeric(
    sdp_vec(
      ux = ux,
      uy = uy,
      privacy_noise = privacy_noise,
      theta = theta,
      n = n
    )[1, ]
  )
}


# ==============================================================================
# 10. PARAMETRIC BOOTSTRAP
#
# Generate privatized data under theta_hat_ADI and re-run ADI on every
# bootstrap release.
# ==============================================================================

run_parametric_bootstrap <- function(
    theta_hat,
    n) {
  
  boot_theta <- matrix(
    NA_real_,
    nrow = B_PARAMBOOT,
    ncol = 5L
  )
  
  colnames(boot_theta) <- names(theta_true)
  
  
  for (bb in seq_len(B_PARAMBOOT)) {
    
    s_star <- simulate_one_release(
      theta = theta_hat,
      n = n
    )
    
    
    fit_star <- tryCatch(
      theta_hat_ADI(
        s_dp = s_star,
        n = n,
        init = theta_hat
      ),
      error = function(e) NULL
    )
    
    
    if (
      !is.null(fit_star) &&
      isTRUE(fit_star$success)
    ) {
      
      boot_theta[bb, ] <-
        fit_star$theta_hat
    }
  }
  
  
  ok <- apply(
    boot_theta,
    1L,
    function(z) {
      all(is.finite(z))
    }
  )
  
  
  list(
    theta = boot_theta[ok, , drop = FALSE],
    n_ok = sum(ok)
  )
}


# ==============================================================================
# 11. JOINT TWO-DIMENSIONAL PB-ADI REGION
#
# Target beta=(beta1,beta0).
#
# We work with the bootstrap estimation errors
#
#   e_b = beta_hat^*_b - beta_hat
#
# and their covariance.
#
# The empirical bootstrap Mahalanobis radius is
#
#   q_b = e_b' Sigma_boot^{-1} e_b.
#
# Let c_0.95 be the empirical 95% bootstrap quantile.
#
# The resulting joint region is
#
#   C = {
#       beta :
#       (beta-beta_hat)' Sigma_boot^{-1}
#       (beta-beta_hat) <= c_0.95
#       }.
#
# Its exact 2D ellipse area is
#
#   pi * c_0.95 * sqrt(det(Sigma_boot)).
#
# ==============================================================================

build_joint_region <- function(
    theta_hat,
    boot_theta) {
  
  beta_hat <- theta_hat[1:2]
  
  beta_boot <- boot_theta[, 1:2, drop = FALSE]
  
  
  if (nrow(beta_boot) < MIN_BOOT_OK) {
    
    return(
      list(
        success = FALSE,
        coverage = NA_real_,
        area = NA_real_,
        cutoff = NA_real_,
        n_boot = nrow(beta_boot)
      )
    )
  }
  
  
  errors <- sweep(
    beta_boot,
    2L,
    beta_hat,
    "-"
  )
  
  
  Sigma_beta <- safe_cov(
    errors,
    ridge = 1e-10
  )
  
  
  Sigma_inv <- safe_inverse(
    Sigma_beta,
    ridge = 1e-10
  )
  
  
  q_boot <- rowSums(
    (errors %*% Sigma_inv) *
      errors
  )
  
  
  q_boot <- q_boot[
    is.finite(q_boot)
  ]
  
  
  if (length(q_boot) < MIN_BOOT_OK) {
    
    return(
      list(
        success = FALSE,
        coverage = NA_real_,
        area = NA_real_,
        cutoff = NA_real_,
        n_boot = length(q_boot)
      )
    )
  }
  
  
  # ---------------------------------------------------------------------------
  # Empirical bootstrap 1-alpha cutoff
  #
  # order-statistic version analogous to finite bootstrap calibration.
  # ---------------------------------------------------------------------------
  
  B_ok <- length(q_boot)
  
  cutoff_index <- min(
    B_ok,
    ceiling(
      (B_ok + 1) *
        (1 - alpha)
    )
  )
  
  
  cutoff <- sort(
    q_boot
  )[cutoff_index]
  
  
  # ---------------------------------------------------------------------------
  # Coverage of true target
  # ---------------------------------------------------------------------------
  
  diff_true <- as.numeric(
    beta_true -
      beta_hat
  )
  
  
  q_true <- as.numeric(
    t(diff_true) %*%
      Sigma_inv %*%
      diff_true
  )
  
  
  covered <- as.numeric(
    is.finite(q_true) &&
      q_true <= cutoff
  )
  
  
  # ---------------------------------------------------------------------------
  # Exact area of the 2D bootstrap-calibrated ellipse
  # ---------------------------------------------------------------------------
  
  det_sigma <- det(
    Sigma_beta
  )
  
  
  if (
    !is.finite(det_sigma) ||
    det_sigma <= 0 ||
    !is.finite(cutoff)
  ) {
    
    area <- NA_real_
    
  } else {
    
    area <-
      pi *
      cutoff *
      sqrt(det_sigma)
  }
  
  
  list(
    success = is.finite(area),
    coverage = covered,
    area = area,
    cutoff = cutoff,
    n_boot = B_ok,
    beta1_hat = beta_hat[1],
    beta0_hat = beta_hat[2],
    q_true = q_true,
    det_sigma = det_sigma
  )
}


# ==============================================================================
# 12. ONE OUTER MONTE CARLO REPLICATION
# ==============================================================================

one_replication <- function(
    rep_idx,
    n) {
  
  # ---------------------------------------------------------------------------
  # Same outer seed convention as MH/PW
  # ---------------------------------------------------------------------------
  
  set.seed(
    rep_seed(
      n,
      rep_idx
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # Observed private release
  #
  # Because this is generated first after setting the common seed, it matches
  # the observed-data RNG stream used by the MH/PW simulations.
  # ---------------------------------------------------------------------------
  
  s_obs <- simulate_one_release(
    theta = theta_true,
    n = n
  )
  
  
  # ---------------------------------------------------------------------------
  # ADI point estimate
  # ---------------------------------------------------------------------------
  
  init <- theta_init_func(
    s_obs,
    n
  )
  
  
  fit <- tryCatch(
    theta_hat_ADI(
      s_dp = s_obs,
      n = n,
      init = init
    ),
    error = function(e) NULL
  )
  
  
  if (
    is.null(fit) ||
    !isTRUE(fit$success)
  ) {
    
    return(
      c(
        Rep = rep_idx,
        ADI_OK = 0,
        PB_OK = 0,
        Coverage = NA_real_,
        Area = NA_real_,
        Beta1_Hat = NA_real_,
        Beta0_Hat = NA_real_,
        Mu_Hat = NA_real_,
        Tau_Hat = NA_real_,
        Sigma_Hat = NA_real_,
        Cutoff = NA_real_,
        N_Boot_OK = 0,
        Q_True = NA_real_,
        ADI_Objective = NA_real_
      )
    )
  }
  
  
  theta_hat <- fit$theta_hat
  
  
  # ---------------------------------------------------------------------------
  # Parametric bootstrap
  # ---------------------------------------------------------------------------
  
  pb <- tryCatch(
    run_parametric_bootstrap(
      theta_hat = theta_hat,
      n = n
    ),
    error = function(e) NULL
  )
  
  
  if (
    is.null(pb) ||
    pb$n_ok < MIN_BOOT_OK
  ) {
    
    return(
      c(
        Rep = rep_idx,
        ADI_OK = 1,
        PB_OK = 0,
        Coverage = NA_real_,
        Area = NA_real_,
        Beta1_Hat = theta_hat[1],
        Beta0_Hat = theta_hat[2],
        Mu_Hat = theta_hat[3],
        Tau_Hat = theta_hat[4],
        Sigma_Hat = theta_hat[5],
        Cutoff = NA_real_,
        N_Boot_OK = ifelse(
          is.null(pb),
          0,
          pb$n_ok
        ),
        Q_True = NA_real_,
        ADI_Objective = fit$objective
      )
    )
  }
  
  
  # ---------------------------------------------------------------------------
  # Joint region
  # ---------------------------------------------------------------------------
  
  region <- build_joint_region(
    theta_hat = theta_hat,
    boot_theta = pb$theta
  )
  
  
  c(
    Rep = rep_idx,
    ADI_OK = 1,
    PB_OK = as.numeric(region$success),
    Coverage = region$coverage,
    Area = region$area,
    Beta1_Hat = theta_hat[1],
    Beta0_Hat = theta_hat[2],
    Mu_Hat = theta_hat[3],
    Tau_Hat = theta_hat[4],
    Sigma_Hat = theta_hat[5],
    Cutoff = region$cutoff,
    N_Boot_OK = region$n_boot,
    Q_True = region$q_true,
    ADI_Objective = fit$objective
  )
}


# ==============================================================================
# 13. RUN ONE SAMPLE SIZE
# ==============================================================================

run_one_n <- function(n) {
  
  cat("\n")
  cat("====================================================================\n")
  cat(sprintf("PB-ADI | n = %d\n", n))
  cat("====================================================================\n")
  
  cat(sprintf(
    "Truth = (beta1,beta0,mu,tau,sigma) = (%.2f, %.2f, %.2f, %.2f, %.2f)\n",
    theta_true[1],
    theta_true[2],
    theta_true[3],
    theta_true[4],
    theta_true[5]
  ))
  
  cat(sprintf(
    "GDP mu = %.2f | coordinate mu = %.6f\n",
    GDP_MU,
    GDP_COORD
  ))
  
  cat(sprintf(
    "R_ADI = %d | B_paramboot = %d | alpha = %.2f\n",
    R_ADI,
    B_PARAMBOOT,
    alpha
  ))
  
  
  # ---------------------------------------------------------------------------
  # Output folder
  # ---------------------------------------------------------------------------
  
  OUT_DIR <- file.path(
    BASE_DIR,
    sprintf(
      "results_PB_ADI_n%d",
      n
    )
  )
  
  dir.create(
    OUT_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  reps_this <- if (PILOT_RUN) {
    PILOT_REPS
  } else {
    REPS
  }
  
  
  # ---------------------------------------------------------------------------
  # Parallel setup
  # ---------------------------------------------------------------------------
  
  avail <- tryCatch(
    as.integer(
      parallelly::availableCores()
    ),
    error = function(e) 1L
  )
  
  
  n.cores <- max(
    1L,
    min(
      MAX_CORES,
      avail,
      reps_this
    )
  )
  
  
  cat(sprintf(
    "Replications = %d | cores = %d\n",
    reps_this,
    n.cores
  ))
  
  
  cl <- parallel::makePSOCKcluster(
    n.cores
  )
  
  doSNOW::registerDoSNOW(
    cl
  )
  
  
  invisible(
    parallel::clusterEvalQ(
      cl,
      Sys.setenv(
        OMP_NUM_THREADS = "1",
        OPENBLAS_NUM_THREADS = "1",
        MKL_NUM_THREADS = "1",
        VECLIB_MAXIMUM_THREADS = "1",
        NUMEXPR_NUM_THREADS = "1"
      )
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # Progress
  # ---------------------------------------------------------------------------
  
  pb_progress <- txtProgressBar(
    max = reps_this,
    style = 3
  )
  
  
  opts <- list(
    progress = function(k) {
      setTxtProgressBar(
        pb_progress,
        k
      )
    }
  )
  
  
  # ---------------------------------------------------------------------------
  # Exports
  # ---------------------------------------------------------------------------
  
  export_vars <- c(
    "alpha",
    "Delta",
    "GDP_MU",
    "GDP_COORD",
    "R_ADI",
    "B_PARAMBOOT",
    "MIN_BOOT_OK",
    "THETA_LOWER",
    "THETA_UPPER",
    "ADI_MAXIT",
    "RIDGE",
    "theta_true",
    "beta_true",
    "rep_seed",
    "clamp",
    "safe_inverse",
    "safe_cov",
    "sdp_vec",
    "theta_init_func",
    "adi_objective",
    "theta_hat_ADI",
    "simulate_one_release",
    "run_parametric_bootstrap",
    "build_joint_region",
    "one_replication",
    "n"
  )
  
  
  # ---------------------------------------------------------------------------
  # Run
  # ---------------------------------------------------------------------------
  
  start_time <- Sys.time()
  
  
  RESULTS <- tryCatch(
    
    foreach(
      rep_idx = seq_len(reps_this),
      .combine = rbind,
      .options.snow = opts,
      .export = export_vars
    ) %dopar% {
      
      tryCatch(
        one_replication(
          rep_idx = rep_idx,
          n = n
        ),
        error = function(e) {
          
          c(
            Rep = rep_idx,
            ADI_OK = 0,
            PB_OK = 0,
            Coverage = NA_real_,
            Area = NA_real_,
            Beta1_Hat = NA_real_,
            Beta0_Hat = NA_real_,
            Mu_Hat = NA_real_,
            Tau_Hat = NA_real_,
            Sigma_Hat = NA_real_,
            Cutoff = NA_real_,
            N_Boot_OK = 0,
            Q_True = NA_real_,
            ADI_Objective = NA_real_
          )
        }
      )
    },
    
    finally = {
      
      try(
        close(pb_progress),
        silent = TRUE
      )
      
      try(
        parallel::stopCluster(cl),
        silent = TRUE
      )
    }
  )
  
  
  elapsed <- as.numeric(
    Sys.time() - start_time,
    units = "secs"
  )
  
  
  RESULTS <- as.data.frame(
    RESULTS
  )
  
  
  # ---------------------------------------------------------------------------
  # Save replication-level results
  # ---------------------------------------------------------------------------
  
  write.csv(
    RESULTS,
    file.path(
      OUT_DIR,
      sprintf(
        "PB_ADI_replications_n%d.csv",
        n
      )
    ),
    row.names = FALSE
  )
  
  
  # ---------------------------------------------------------------------------
  # Summary
  # ---------------------------------------------------------------------------
  
  valid_cov <- is.finite(
    RESULTS$Coverage
  )
  
  valid_area <- is.finite(
    RESULTS$Area
  )
  
  
  n_cov <- sum(
    valid_cov
  )
  
  n_area <- sum(
    valid_area
  )
  
  
  coverage <- if (n_cov > 0L) {
    mean(
      RESULTS$Coverage[valid_cov]
    )
  } else {
    NA_real_
  }
  
  
  coverage_se <- if (n_cov > 1L) {
    
    sd(
      RESULTS$Coverage[valid_cov]
    ) /
      sqrt(n_cov)
    
  } else {
    
    NA_real_
  }
  
  
  mean_area <- if (n_area > 0L) {
    
    mean(
      RESULTS$Area[valid_area]
    )
    
  } else {
    
    NA_real_
  }
  
  
  area_se <- if (n_area > 1L) {
    
    sd(
      RESULTS$Area[valid_area]
    ) /
      sqrt(n_area)
    
  } else {
    
    NA_real_
  }
  
  
  SUMMARY <- data.frame(
    Method = "PB-ADI",
    N_Obs = n,
    Reps_Requested = reps_this,
    Reps_Coverage = n_cov,
    Reps_Area = n_area,
    R_ADI = R_ADI,
    B_ParamBoot = B_PARAMBOOT,
    Alpha = alpha,
    Joint_Coverage = coverage,
    SE_Coverage = coverage_se,
    Mean_Area = mean_area,
    SE_Area = area_se,
    Mean_Beta1_Hat = mean(
      RESULTS$Beta1_Hat,
      na.rm = TRUE
    ),
    Mean_Beta0_Hat = mean(
      RESULTS$Beta0_Hat,
      na.rm = TRUE
    ),
    Mean_N_Boot_OK = mean(
      RESULTS$N_Boot_OK,
      na.rm = TRUE
    ),
    ADI_Failure_Rate = mean(
      RESULTS$ADI_OK == 0,
      na.rm = TRUE
    ),
    PB_Failure_Rate = mean(
      RESULTS$PB_OK == 0,
      na.rm = TRUE
    ),
    Elapsed_Seconds = elapsed
  )
  
  
  write.csv(
    SUMMARY,
    file.path(
      OUT_DIR,
      sprintf(
        "PB_ADI_summary_n%d.csv",
        n
      )
    ),
    row.names = FALSE
  )
  
  
  cat("\n")
  cat("PB-ADI SUMMARY\n")
  print(
    SUMMARY[
      ,
      c(
        "N_Obs",
        "Reps_Coverage",
        "Joint_Coverage",
        "SE_Coverage",
        "Mean_Area",
        "SE_Area",
        "ADI_Failure_Rate",
        "PB_Failure_Rate"
      )
    ],
    row.names = FALSE
  )
  
  
  cat(sprintf(
    "\nResults saved to:\n%s\n",
    OUT_DIR
  ))
  
  
  list(
    results = RESULTS,
    summary = SUMMARY
  )
}


# ==============================================================================
# 14. RUN n = 100, 500, 1000
# ==============================================================================

ALL_SUMMARIES <- list()


for (nn in N_VALUES) {
  
  ans <- run_one_n(
    as.integer(nn)
  )
  
  ALL_SUMMARIES[[paste0("n", nn)]] <-
    ans$summary
  
  gc()
}


# ==============================================================================
# 15. COMBINED SUMMARY
# ==============================================================================

COMBINED <- do.call(
  rbind,
  ALL_SUMMARIES
)

rownames(COMBINED) <- NULL


write.csv(
  COMBINED,
  file.path(
    BASE_DIR,
    "PB_ADI_summary_all_n.csv"
  ),
  row.names = FALSE
)


cat("\n\n")
cat("====================================================================\n")
cat("ALL PB-ADI SIMULATIONS COMPLETE\n")
cat("====================================================================\n")


print(
  COMBINED[
    ,
    c(
      "N_Obs",
      "Reps_Coverage",
      "R_ADI",
      "B_ParamBoot",
      "Joint_Coverage",
      "SE_Coverage",
      "Mean_Area",
      "SE_Area",
      "ADI_Failure_Rate",
      "PB_Failure_Rate"
    )
  ],
  row.names = FALSE
)


cat("\nCombined summary:\n")

cat(
  file.path(
    BASE_DIR,
    "PB_ADI_summary_all_n.csv"
  ),
  "\n"
)

cat("====================================================================\n")