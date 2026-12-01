# ==============================================================================
# run_PW_n100_n500_n1000.R
#
# Penalized-Wald / Efficient Repro (PW) inference
#
# SAME simulation setting as the MH n=100,500,1000 script.
#
# Target:
#       beta = (beta1, beta0)                    p = 2
#
# Nuisance:
#       eta = (mu, tau, sa)                      q = 3
#
# Full parameter:
#       theta = (beta1,beta0,mu,tau,sa)          m = 5
#
# Private release:
#       s in R^5                                  k = 5
#
# PW statistic:
#
#       Q_PW = Q_eff + lambda_n * Q_full
#
#       lambda_n = 1/log(n)
#
# where Q_eff is the 2-dimensional efficient/residualized target quadratic.
#
# Runs:
#       n = 100
#       n = 500
#       n = 1000
#
# Separate output folders:
#
#   ~/R_Simuls/linear_regression_two_target/PW_multi_n/results_PW_n100/
#   ~/R_Simuls/linear_regression_two_target/PW_multi_n/results_PW_n500/
#   ~/R_Simuls/linear_regression_two_target/PW_multi_n/results_PW_n1000/
#
# No MH/PW ratio is calculated here.
# This script is PW ONLY.
# ==============================================================================


# ==============================================================================
# 0. USER CONTROLS
# ==============================================================================

N_VALUES <- c(100L, 500L, 1000L)

REPS <- 1000L

PILOT_RUN <- FALSE
PILOT_REPS <- 2L

MAX_CORES <- 124L

BASE_DIR <- path.expand(
  "~/R_Simuls/linear_regression_two_target/PW_multi_n"
)

dir.create(
  BASE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 1. TRUE PARAMETERS
# ==============================================================================

mu_x   <-  0.5
tau_x  <-  1.0
sa_eps <-  0.5

beta1_true <-  1.0
beta0_true <- -0.5

beta_true <- c(
  beta1_true,
  beta0_true
)

theta_truth <- c(
  beta1_true,
  beta0_true,
  mu_x,
  tau_x,
  sa_eps
)


# ==============================================================================
# 2. COMMON SIMULATION SETTINGS
# ==============================================================================

alpha <- 0.05
delta <- 2.0

ep <- 1.0
ep_split <- ep / sqrt(5)

R_synthetic <- 200L

# Independent auxiliary cloud used ONLY to construct efficient direction.
R_aux <- 400L

# Finite-difference step, same basic PW setting.
h_fd <- 1e-3

rank_threshold <-
  floor(alpha * (R_synthetic + 1L)) + 1L

finite_R_bound <-
  1 - (rank_threshold - 1L) /
  (R_synthetic + 1L)

nuisance_lower <- c(
  -5.0,
  0.001,
  0.001
)

nuisance_upper <- c(
  5.0,
  5.0,
  5.0
)

neutral_start <- c(
  0.0,
  delta / 2,
  delta / 2
)

MAXIT <- 100L

DELTA_SQ <- delta^2


# ==============================================================================
# 3. NUMERICAL CONTROLS
# ==============================================================================

SIG_SOLVE_ROWS <- 50L
CAL_MAXIT      <- 60L
SIG_TOL        <- 0.02

ETA_PERT <- c(
  -1.0,
  1.0
)

SIG_MULT <- c(
  0.85,
  1.18
)

X_CACHE_MAX <- 32L

RIDGE_COV <- 1e-8
RIDGE_INFO <- 1e-10


# ==============================================================================
# 4. SAME N-SPECIFIC TARGET GRIDS AS MH
# ==============================================================================

get_grid_settings <- function(n) {
  
  if (n == 100L) {
    
    return(list(
      B1_HALF = 2.00,
      B0_HALF = 2.00,
      COARSE_STEP = 0.20,
      FINE_STEP = 0.05,
      COARSE_MARGIN_CELLS = 2L
    ))
  }
  
  if (n == 500L) {
    
    return(list(
      B1_HALF = 0.80,
      B0_HALF = 0.80,
      COARSE_STEP = 0.10,
      FINE_STEP = 0.02,
      COARSE_MARGIN_CELLS = 2L
    ))
  }
  
  if (n == 1000L) {
    
    return(list(
      B1_HALF = 0.40,
      B0_HALF = 0.40,
      COARSE_STEP = 0.05,
      FINE_STEP = 0.01,
      COARSE_MARGIN_CELLS = 2L
    ))
  }
  
  stop(
    "No grid settings for n = ",
    n
  )
}


# ==============================================================================
# 5. PACKAGES
# ==============================================================================

list.of.packages <- c(
  "foreach",
  "doSNOW",
  "parallelly"
)

new.packages <- list.of.packages[
  !(list.of.packages %in%
      installed.packages()[, "Package"])
]

if (length(new.packages) > 0L) {
  
  install.packages(
    new.packages,
    dependencies = TRUE
  )
}

for (p in list.of.packages) {
  
  suppressPackageStartupMessages(
    library(
      p,
      character.only = TRUE
    )
  )
}

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)


# ==============================================================================
# 6. BASIC UTILITIES
# ==============================================================================

clamp_val <- function(x, a, b) {
  
  pmin(
    pmax(x, a),
    b
  )
}


clamp_nuisance <- function(x) {
  
  pmin(
    pmax(
      x,
      nuisance_lower
    ),
    nuisance_upper
  )
}


encode_acceptance <- function(ans) {
  
  if (isTRUE(ans)) {
    return(1L)
  }
  
  if (identical(ans, FALSE)) {
    return(0L)
  }
  
  -1L
}


safe_inv_general <- function(
    A,
    ridge = 1e-8) {
  
  if (any(!is.finite(A))) {
    return(NULL)
  }
  
  A_sym <-
    0.5 * (A + t(A))
  
  eg <- tryCatch(
    
    eigen(
      A_sym,
      symmetric = TRUE
    ),
    
    error = function(e) NULL
  )
  
  if (is.null(eg) ||
      any(!is.finite(eg$values)) ||
      any(!is.finite(eg$vectors))) {
    
    return(NULL)
  }
  
  vals <-
    pmax(
      eg$values,
      ridge
    )
  
  eg$vectors %*%
    (t(eg$vectors) / vals)
}


cp_interval <- function(
    k,
    m,
    alpha_level = 0.05) {
  
  if (!is.finite(m) ||
      m <= 0) {
    
    return(
      c(
        NA_real_,
        NA_real_
      )
    )
  }
  
  c(
    
    if (k == 0L) {
      
      0
      
    } else {
      
      qbeta(
        alpha_level / 2,
        k,
        m - k + 1
      )
    },
    
    if (k == m) {
      
      1
      
    } else {
      
      qbeta(
        1 - alpha_level / 2,
        k + 1,
        m - k
      )
    }
  )
}


exact_cells <- function(
    lo,
    hi,
    h,
    name) {
  
  z <- (hi - lo) / h
  
  if (abs(
    z - round(z)
  ) > 1e-9) {
    
    stop(
      sprintf(
        "%s: (%g-%g)/%g = %.8f is not integer.",
        name,
        hi,
        lo,
        h,
        z
      )
    )
  }
  
  lo +
    (seq_len(
      as.integer(round(z))
    ) - 0.5) * h
}


rep_seed <- function(
    rep_idx,
    n) {
  
  as.integer(
    10000000L +
      10000L * as.integer(n) +
      as.integer(rep_idx)
  )
}


# ==============================================================================
# 7. SINGLE-N PW SIMULATION
# ==============================================================================

run_PW_for_n <- function(n_obs) {
  
  
  # ============================================================================
  # 7.1 OUTPUT FOLDERS
  # ============================================================================
  
  RUN_DIR <- file.path(
    BASE_DIR,
    sprintf(
      "results_PW_n%d",
      n_obs
    )
  )
  
  REP_DIR <- file.path(
    RUN_DIR,
    "per_replication"
  )
  
  GRID_DIR <- file.path(
    RUN_DIR,
    "grids"
  )
  
  dir.create(
    RUN_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  dir.create(
    REP_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  dir.create(
    GRID_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  # ============================================================================
  # 7.2 N-SPECIFIC CONSTANTS
  # ============================================================================
  
  lambda_current <-
    1 / log(n_obs)
  
  NOISE_S1 <-
    (2 * delta) /
    (n_obs * ep_split)
  
  NOISE_S2 <-
    (2 * delta) /
    (n_obs * ep_split)
  
  NOISE_S3 <-
    delta^2 /
    (n_obs * ep_split)
  
  NOISE_S4 <-
    delta^2 /
    (n_obs * ep_split)
  
  NOISE_S5 <-
    (2 * delta^2) /
    (n_obs * ep_split)
  
  
  # ============================================================================
  # 7.3 TARGET GRID
  # ============================================================================
  
  GS <-
    get_grid_settings(
      n_obs
    )
  
  COARSE_STEP <-
    GS$COARSE_STEP
  
  FINE_STEP <-
    GS$FINE_STEP
  
  COARSE_MARGIN_CELLS <-
    GS$COARSE_MARGIN_CELLS
  
  
  BETA1_LOWER <-
    beta1_true -
    GS$B1_HALF
  
  BETA1_UPPER <-
    beta1_true +
    GS$B1_HALF
  
  BETA0_LOWER <-
    beta0_true -
    GS$B0_HALF
  
  BETA0_UPPER <-
    beta0_true +
    GS$B0_HALF
  
  
  if (!(BETA1_LOWER <
        beta1_true &&
        beta1_true <
        BETA1_UPPER &&
        BETA0_LOWER <
        beta0_true &&
        beta0_true <
        BETA0_UPPER)) {
    
    stop(
      "TARGET BOX DOES NOT CONTAIN TRUTH."
    )
  }
  
  
  COARSE_B1 <- exact_cells(
    BETA1_LOWER,
    BETA1_UPPER,
    COARSE_STEP,
    "coarse beta1"
  )
  
  COARSE_B0 <- exact_cells(
    BETA0_LOWER,
    BETA0_UPPER,
    COARSE_STEP,
    "coarse beta0"
  )
  
  FINE_B1 <- exact_cells(
    BETA1_LOWER,
    BETA1_UPPER,
    FINE_STEP,
    "fine beta1"
  )
  
  FINE_B0 <- exact_cells(
    BETA0_LOWER,
    BETA0_UPPER,
    FINE_STEP,
    "fine beta0"
  )
  
  
  # ============================================================================
  # 7.4 PRIVATE RELEASE
  # ============================================================================
  
  sdp_vec_lr <- function(
    ux,
    uy,
    noise,
    theta) {
    
    beta1 <- theta[1]
    beta0 <- theta[2]
    
    mu  <- theta[3]
    tau <- theta[4]
    sa  <- theta[5]
    
    if (!all(is.finite(theta)) ||
        tau <= 0 ||
        sa <= 0) {
      
      return(
        matrix(
          NA_real_,
          nrow = nrow(ux),
          ncol = 5L
        )
      )
    }
    
    x <-
      ux * tau +
      mu
    
    y <-
      beta0 +
      beta1 * x +
      uy * sa
    
    xc <-
      clamp_val(
        x,
        -delta,
        delta
      )
    
    yc <-
      clamp_val(
        y,
        -delta,
        delta
      )
    
    xyc <-
      clamp_val(
        x * y,
        -DELTA_SQ,
        DELTA_SQ
      )
    
    cbind(
      
      rowMeans(xc) +
        NOISE_S1 *
        noise[, 1],
      
      rowMeans(yc) +
        NOISE_S2 *
        noise[, 2],
      
      rowMeans(xc * xc) +
        NOISE_S3 *
        noise[, 3],
      
      rowMeans(yc * yc) +
        NOISE_S4 *
        noise[, 4],
      
      rowMeans(xyc) +
        NOISE_S5 *
        noise[, 5]
    )
  }
  
  
  # ============================================================================
  # 7.5 X CACHE
  # ============================================================================
  
  new_x_cache <- function() {
    
    e <- new.env(
      parent = emptyenv()
    )
    
    assign(
      ".n",
      0L,
      envir = e
    )
    
    e
  }
  
  
  X_build <- function(
    ux,
    noise,
    mu,
    tau) {
    
    x <-
      ux * tau +
      mu
    
    xc <-
      clamp_val(
        x,
        -delta,
        delta
      )
    
    m <-
      min(
        SIG_SOLVE_ROWS,
        nrow(x)
      )
    
    list(
      
      x = x,
      
      col1 =
        rowMeans(xc) +
        NOISE_S1 *
        noise[, 1],
      
      col3 =
        rowMeans(xc * xc) +
        NOISE_S3 *
        noise[, 3],
      
      xs =
        x[
          seq_len(m),
          ,
          drop = FALSE
        ]
    )
  }
  
  
  X_at <- function(
    ux,
    noise,
    mu,
    tau,
    xcache) {
    
    if (is.null(xcache)) {
      
      return(
        X_build(
          ux,
          noise,
          mu,
          tau
        )
      )
    }
    
    key <- sprintf(
      "X_%.8f_%.8f",
      mu,
      tau
    )
    
    if (exists(
      key,
      envir = xcache,
      inherits = FALSE
    )) {
      
      return(
        get(
          key,
          envir = xcache,
          inherits = FALSE
        )
      )
    }
    
    v <- X_build(
      ux,
      noise,
      mu,
      tau
    )
    
    nn <- get(
      ".n",
      envir = xcache,
      inherits = FALSE
    )
    
    if (nn < X_CACHE_MAX) {
      
      assign(
        key,
        v,
        envir = xcache
      )
      
      assign(
        ".n",
        nn + 1L,
        envir = xcache
      )
    }
    
    v
  }
  
  
  cloud_from_X <- function(
    Xc,
    uy,
    noise,
    b1,
    b0,
    sa) {
    
    y <-
      b0 +
      b1 * Xc$x +
      uy * sa
    
    yc <-
      clamp_val(
        y,
        -delta,
        delta
      )
    
    xyc <-
      clamp_val(
        Xc$x * y,
        -DELTA_SQ,
        DELTA_SQ
      )
    
    cbind(
      
      Xc$col1,
      
      rowMeans(yc) +
        NOISE_S2 *
        noise[, 2],
      
      Xc$col3,
      
      rowMeans(yc * yc) +
        NOISE_S4 *
        noise[, 4],
      
      rowMeans(xyc) +
        NOISE_S5 *
        noise[, 5]
    )
  }
  
  
  # ============================================================================
  # 7.6 DRAW ONE REPLICATION
  #
  # IMPORTANT:
  # Auxiliary cloud is independent of inference cloud and observed release.
  # ============================================================================
  
  draw_replication <- function(rep_idx) {
    
    set.seed(
      rep_seed(
        rep_idx,
        n_obs
      )
    )
    
    
    # --------------------------------------------------------------------------
    # Observed release
    # --------------------------------------------------------------------------
    
    ux1 <- matrix(
      rnorm(n_obs),
      nrow = 1L,
      ncol = n_obs
    )
    
    uy1 <- matrix(
      rnorm(n_obs),
      nrow = 1L,
      ncol = n_obs
    )
    
    N1 <- matrix(
      rnorm(5L),
      nrow = 1L,
      ncol = 5L
    )
    
    s_dp <-
      sdp_vec_lr(
        ux1,
        uy1,
        N1,
        theta_truth
      )[1, ]
    
    
    # --------------------------------------------------------------------------
    # Inference cloud
    # --------------------------------------------------------------------------
    
    ux <- matrix(
      rnorm(
        R_synthetic *
          n_obs
      ),
      R_synthetic,
      n_obs
    )
    
    uy <- matrix(
      rnorm(
        R_synthetic *
          n_obs
      ),
      R_synthetic,
      n_obs
    )
    
    noise <- matrix(
      rnorm(
        R_synthetic * 5L
      ),
      R_synthetic,
      5L
    )
    
    
    # --------------------------------------------------------------------------
    # Independent auxiliary cloud
    # --------------------------------------------------------------------------
    
    ux_aux <- matrix(
      rnorm(
        R_aux *
          n_obs
      ),
      R_aux,
      n_obs
    )
    
    uy_aux <- matrix(
      rnorm(
        R_aux *
          n_obs
      ),
      R_aux,
      n_obs
    )
    
    noise_aux <- matrix(
      rnorm(
        R_aux * 5L
      ),
      R_aux,
      5L
    )
    
    
    m <-
      min(
        SIG_SOLVE_ROWS,
        R_synthetic
      )
    
    
    list(
      
      s_dp = s_dp,
      
      ux = ux,
      uy = uy,
      noise = noise,
      
      ux_aux = ux_aux,
      uy_aux = uy_aux,
      noise_aux = noise_aux,
      
      ux_s =
        ux[
          seq_len(m),
          ,
          drop = FALSE
        ],
      
      uy_s =
        uy[
          seq_len(m),
          ,
          drop = FALSE
        ],
      
      noise_s =
        noise[
          seq_len(m),
          ,
          drop = FALSE
        ]
    )
  }
  
  
  # ============================================================================
  # 7.7 AUXILIARY EXPECTED RELEASE
  # ============================================================================
  
  aux_mean_release <- function(
    theta,
    dat) {
    
    Z <-
      sdp_vec_lr(
        dat$ux_aux,
        dat$uy_aux,
        dat$noise_aux,
        theta
      )
    
    if (any(!is.finite(Z))) {
      return(rep(NA_real_, 5L))
    }
    
    colMeans(Z)
  }
  
  
  # ============================================================================
  # 7.8 PW EFFICIENT DIRECTION
  #
  # J_beta: 5 x 2
  # J_eta : 5 x 3
  #
  # T = J_beta -
  #     J_eta (J_eta' Sigma^-1 J_eta)^-1
  #     J_eta' Sigma^-1 J_beta
  #
  # A = Sigma^-1 T
  #
  # Q_eff =
  #     (A'v)' (A'Sigma A)^-1 (A'v)
  # ============================================================================
  
  build_pw_geometry <- function(
    theta,
    dat) {
    
    if (!all(is.finite(theta)) ||
        theta[4] <= 0 ||
        theta[5] <= 0) {
      
      return(NULL)
    }
    
    
    # --------------------------------------------------------------------------
    # Auxiliary cloud at theta
    # --------------------------------------------------------------------------
    
    Z0 <-
      sdp_vec_lr(
        dat$ux_aux,
        dat$uy_aux,
        dat$noise_aux,
        theta
      )
    
    if (any(!is.finite(Z0))) {
      return(NULL)
    }
    
    
    aux_mu <-
      colMeans(Z0)
    
    
    Zc <-
      Z0 -
      rep(
        aux_mu,
        each = nrow(Z0)
      )
    
    
    aux_cov <-
      crossprod(Zc) /
      nrow(Z0)
    
    
    aux_cov <-
      0.5 *
      (aux_cov +
         t(aux_cov))
    
    
    aux_cov <-
      aux_cov +
      RIDGE_COV *
      diag(5L)
    
    
    aux_inv <-
      safe_inv_general(
        aux_cov,
        RIDGE_COV
      )
    
    
    if (is.null(aux_inv)) {
      return(NULL)
    }
    
    
    # --------------------------------------------------------------------------
    # Finite-difference Jacobian of expected release.
    #
    # theta:
    # 1 beta1
    # 2 beta0
    # 3 mu
    # 4 tau
    # 5 sa
    # --------------------------------------------------------------------------
    
    J <- matrix(
      NA_real_,
      nrow = 5L,
      ncol = 5L
    )
    
    
    for (j in seq_len(5L)) {
      
      th_plus <- theta
      th_minus <- theta
      
      
      # Relative step but never below h_fd.
      hj <-
        h_fd *
        max(
          1,
          abs(theta[j])
        )
      
      
      # tau and sa must remain positive.
      if (j %in% c(4L, 5L)) {
        
        max_minus <-
          theta[j] -
          nuisance_lower[j - 2L]
        
        if (is.finite(max_minus) &&
            max_minus > 0) {
          
          hj <-
            min(
              hj,
              0.45 * max_minus
            )
        }
      }
      
      
      if (!is.finite(hj) ||
          hj <= 0) {
        
        return(NULL)
      }
      
      
      th_plus[j] <-
        theta[j] + hj
      
      th_minus[j] <-
        theta[j] - hj
      
      
      if (j == 4L &&
          th_minus[j] <= 0) {
        
        return(NULL)
      }
      
      
      if (j == 5L &&
          th_minus[j] <= 0) {
        
        return(NULL)
      }
      
      
      mp <-
        aux_mean_release(
          th_plus,
          dat
        )
      
      mm <-
        aux_mean_release(
          th_minus,
          dat
        )
      
      
      if (any(!is.finite(mp)) ||
          any(!is.finite(mm))) {
        
        return(NULL)
      }
      
      
      J[, j] <-
        (mp - mm) /
        (2 * hj)
    }
    
    
    J_beta <-
      J[
        ,
        1:2,
        drop = FALSE
      ]
    
    
    J_eta <-
      J[
        ,
        3:5,
        drop = FALSE
      ]
    
    
    nuisance_info <-
      crossprod(
        J_eta,
        aux_inv %*% J_eta
      )
    
    
    nuisance_info_inv <-
      safe_inv_general(
        nuisance_info,
        RIDGE_INFO
      )
    
    
    if (is.null(
      nuisance_info_inv
    )) {
      
      return(NULL)
    }
    
    
    projection_coeff <-
      nuisance_info_inv %*%
      crossprod(
        J_eta,
        aux_inv %*% J_beta
      )
    
    
    J_eff <-
      J_beta -
      J_eta %*%
      projection_coeff
    
    
    A <-
      aux_inv %*%
      J_eff
    
    
    eff_cov <-
      crossprod(
        A,
        aux_cov %*% A
      )
    
    
    eff_cov_inv <-
      safe_inv_general(
        eff_cov,
        RIDGE_INFO
      )
    
    
    if (is.null(
      eff_cov_inv
    )) {
      
      return(NULL)
    }
    
    
    list(
      
      A = A,
      
      eff_cov_inv =
        eff_cov_inv,
      
      aux_cov =
        aux_cov,
      
      J =
        J,
      
      J_eff =
        J_eff
    )
  }
  
  
  # ============================================================================
  # 7.9 INFERENCE CLOUD PARTS
  # ============================================================================
  
  cloud_parts <- function(synth) {
    
    nr <-
      nrow(synth)
    
    mu <-
      colMeans(synth)
    
    centered <-
      synth -
      rep(
        mu,
        each = nr
      )
    
    covariance <-
      crossprod(centered) /
      nr
    
    covariance <-
      0.5 *
      (
        covariance +
          t(covariance)
      )
    
    covariance <-
      covariance +
      1e-10 *
      diag(5L)
    
    
    cov_inv <-
      safe_inv_general(
        covariance,
        1e-10
      )
    
    
    if (is.null(cov_inv)) {
      return(NULL)
    }
    
    
    Q_full <-
      rowSums(
        (centered %*%
           cov_inv) *
          centered
      )
    
    
    if (any(
      !is.finite(Q_full)
    )) {
      
      return(NULL)
    }
    
    
    list(
      
      centered =
        centered,
      
      covariance =
        covariance,
      
      cov_inv =
        cov_inv,
      
      Q_full =
        Q_full
    )
  }
  
  
  # ============================================================================
  # 7.10 PW SCORE
  # ============================================================================
  
  score_theta <- function(
    theta,
    dat,
    xcache) {
    
    if (!all(is.finite(theta)) ||
        theta[4] <= 0 ||
        theta[5] <= 0) {
      
      return(NA_real_)
    }
    
    
    # --------------------------------------------------------------------------
    # Independent auxiliary PW geometry
    # --------------------------------------------------------------------------
    
    geom <-
      build_pw_geometry(
        theta,
        dat
      )
    
    
    if (is.null(geom)) {
      return(NA_real_)
    }
    
    
    # --------------------------------------------------------------------------
    # Inference cloud
    # --------------------------------------------------------------------------
    
    Xc <-
      X_at(
        dat$ux,
        dat$noise,
        theta[3],
        theta[4],
        xcache
      )
    
    
    synth <-
      cloud_from_X(
        Xc,
        dat$uy,
        dat$noise,
        theta[1],
        theta[2],
        theta[5]
      )
    
    
    if (any(!is.finite(synth))) {
      return(NA_real_)
    }
    
    
    full <-
      rbind(
        synth,
        dat$s_dp
      )
    
    
    p <-
      cloud_parts(full)
    
    
    if (is.null(p)) {
      return(NA_real_)
    }
    
    
    # --------------------------------------------------------------------------
    # Efficient target quadratic.
    #
    # IMPORTANT:
    # Use the inference-cloud covariance inside the quadratic scaling.
    # The auxiliary cloud determines the direction A.
    # --------------------------------------------------------------------------
    
    A <- geom$A
    
    
    eff_scale <-
      crossprod(
        A,
        p$covariance %*% A
      )
    
    
    eff_scale_inv <-
      safe_inv_general(
        eff_scale,
        RIDGE_INFO
      )
    
    
    if (is.null(
      eff_scale_inv
    )) {
      
      return(NA_real_)
    }
    
    
    projected <-
      p$centered %*% A
    
    
    Q_eff <-
      rowSums(
        (projected %*%
           eff_scale_inv) *
          projected
      )
    
    
    if (any(
      !is.finite(Q_eff)
    )) {
      
      return(NA_real_)
    }
    
    
    Q_PW <-
      Q_eff +
      lambda_current *
      p$Q_full
    
    
    if (any(
      !is.finite(Q_PW)
    )) {
      
      return(NA_real_)
    }
    
    
    D <-
      1 /
      (1 + Q_PW)
    
    
    obs_idx <-
      R_synthetic + 1L
    
    
    r <-
      rank(
        D,
        ties.method = "max"
      )[obs_idx]
    
    
    -(r + D[obs_idx])
  }
  
  
  # ============================================================================
  # 7.11 CALIBRATE (mu,tau)
  #
  # SAME CALIBRATION AS MH SCRIPT.
  # ============================================================================
  
  moment_start <- function(s_dp) {
    
    vx <-
      s_dp[3] -
      s_dp[1]^2
    
    if (!is.finite(vx) ||
        vx <= 0) {
      
      vx <- 1.0
    }
    
    c(
      s_dp[1],
      sqrt(
        max(
          vx,
          0.001^2
        )
      )
    )
  }
  
  
  x_moments_small <- function(
    dat,
    mu,
    tau) {
    
    x <-
      dat$ux_s *
      tau +
      mu
    
    xc <-
      clamp_val(
        x,
        -delta,
        delta
      )
    
    c(
      
      mean(
        rowMeans(xc) +
          NOISE_S1 *
          dat$noise_s[, 1]
      ),
      
      mean(
        rowMeans(xc * xc) +
          NOISE_S3 *
          dat$noise_s[, 3]
      )
    )
  }
  
  
  calibrate_mu_tau <- function(dat) {
    
    s1 <-
      dat$s_dp[1]
    
    s3 <-
      dat$s_dp[3]
    
    
    obj <- function(p) {
      
      if (!all(is.finite(p)) ||
          p[2] <= 0) {
        
        return(1e12)
      }
      
      
      mm <-
        x_moments_small(
          dat,
          p[1],
          p[2]
        )
      
      
      z <-
        (mm[1] - s1)^2 +
        (mm[2] - s3)^2
      
      
      if (!is.finite(z)) {
        1e12
      } else {
        z
      }
    }
    
    
    st <-
      moment_start(
        dat$s_dp
      )
    
    
    st <-
      pmin(
        pmax(
          st,
          nuisance_lower[1:2]
        ),
        nuisance_upper[1:2]
      )
    
    
    res <- tryCatch(
      
      optim(
        par = st,
        fn = obj,
        method = "L-BFGS-B",
        lower =
          nuisance_lower[1:2],
        upper =
          nuisance_upper[1:2],
        control = list(
          maxit = CAL_MAXIT
        )
      ),
      
      error = function(e) NULL
    )
    
    
    if (is.null(res) ||
        !is.finite(res$value) ||
        res$value >= 1e11) {
      
      return(
        list(
          par = st,
          resid =
            sqrt(obj(st)),
          ok = 0
        )
      )
    }
    
    
    list(
      
      par =
        pmin(
          pmax(
            res$par,
            nuisance_lower[1:2]
          ),
          nuisance_upper[1:2]
        ),
      
      resid =
        sqrt(res$value),
      
      ok = 1
    )
  }
  
  
  # ============================================================================
  # 7.12 SIGMA CALIBRATION
  # ============================================================================
  
  solve_sigma <- function(
    target,
    Xc,
    dat) {
    
    s <-
      dat$s_dp
    
    xs <-
      Xc$xs
    
    ns <-
      dat$noise_s
    
    us <-
      dat$uy_s
    
    
    obj <- function(sa) {
      
      if (!is.finite(sa) ||
          sa <= 0) {
        
        return(1e12)
      }
      
      
      y <-
        target[2] +
        target[1] * xs +
        us * sa
      
      
      yc <-
        clamp_val(
          y,
          -delta,
          delta
        )
      
      
      xyc <-
        clamp_val(
          xs * y,
          -DELTA_SQ,
          DELTA_SQ
        )
      
      
      m2 <-
        mean(
          rowMeans(yc) +
            NOISE_S2 *
            ns[, 2]
        )
      
      
      m4 <-
        mean(
          rowMeans(yc * yc) +
            NOISE_S4 *
            ns[, 4]
        )
      
      
      m5 <-
        mean(
          rowMeans(xyc) +
            NOISE_S5 *
            ns[, 5]
        )
      
      
      z <-
        (m2 - s[2])^2 +
        (m4 - s[4])^2 +
        (m5 - s[5])^2
      
      
      if (!is.finite(z)) {
        1e12
      } else {
        z
      }
    }
    
    
    res <- tryCatch(
      
      optimize(
        obj,
        interval = c(
          nuisance_lower[3],
          nuisance_upper[3]
        ),
        tol = SIG_TOL
      ),
      
      error = function(e) NULL
    )
    
    
    if (is.null(res) ||
        !is.finite(
          res$minimum
        )) {
      
      return(NA_real_)
    }
    
    
    min(
      max(
        res$minimum,
        nuisance_lower[3]
      ),
      nuisance_upper[3]
    )
  }
  
  
  # ============================================================================
  # 7.13 FINITE NUISANCE PROFILE
  # ============================================================================
  
  build_candidates <- function(
    target,
    dat,
    mu_tau,
    xcache) {
    
    mu_h <-
      mu_tau[1]
    
    tau_h <-
      mu_tau[2]
    
    
    Xc <-
      X_at(
        dat$ux,
        dat$noise,
        mu_h,
        tau_h,
        xcache
      )
    
    
    sa_h <-
      solve_sigma(
        target,
        Xc,
        dat
      )
    
    
    if (!is.finite(sa_h)) {
      
      sa_h <-
        delta / 2
    }
    
    
    d <-
      1 /
      sqrt(n_obs)
    
    
    cand <- rbind(
      
      c(
        mu_h,
        tau_h,
        sa_h
      ),
      
      c(
        mu_h,
        tau_h,
        sa_h *
          SIG_MULT[1]
      ),
      
      c(
        mu_h,
        tau_h,
        sa_h *
          SIG_MULT[2]
      ),
      
      c(
        mu_h,
        tau_h +
          d * ETA_PERT[1],
        sa_h
      ),
      
      c(
        mu_h,
        tau_h +
          d * ETA_PERT[2],
        sa_h
      ),
      
      neutral_start
    )
    
    
    cand <-
      t(
        apply(
          cand,
          1,
          clamp_nuisance
        )
      )
    
    
    unique(
      round(
        cand,
        10
      )
    )
  }
  
  
  accept_target <- function(
    target,
    dat,
    mu_tau,
    xcache,
    refine = FALSE) {
    
    starts <-
      build_candidates(
        target,
        dat,
        mu_tau,
        xcache
      )
    
    
    any_resolved <- FALSE
    any_failure  <- FALSE
    
    
    # --------------------------------------------------------------------------
    # Matched finite candidate profile
    # --------------------------------------------------------------------------
    
    for (k in seq_len(
      nrow(starts)
    )) {
      
      v <-
        -score_theta(
          c(
            target,
            starts[k, ]
          ),
          dat,
          xcache
        )
      
      
      if (is.finite(v)) {
        
        any_resolved <- TRUE
        
        if (v >=
            rank_threshold) {
          
          return(TRUE)
        }
        
      } else {
        
        any_failure <- TRUE
      }
    }
    
    
    # --------------------------------------------------------------------------
    # Optional refinement
    # --------------------------------------------------------------------------
    
    if (refine) {
      
      obj <- function(eta) {
        
        z <-
          score_theta(
            c(
              target,
              eta
            ),
            dat,
            NULL
          )
        
        if (!is.finite(z)) {
          1e12
        } else {
          z
        }
      }
      
      
      for (k in seq_len(
        min(
          3L,
          nrow(starts)
        )
      )) {
        
        res <- tryCatch(
          
          optim(
            par =
              starts[k, ],
            fn = obj,
            method =
              "L-BFGS-B",
            lower =
              nuisance_lower,
            upper =
              nuisance_upper,
            control = list(
              maxit = MAXIT
            )
          ),
          
          error =
            function(e) NULL
        )
        
        
        if (is.null(res) ||
            !is.finite(
              res$value
            ) ||
            res$value >=
            1e11) {
          
          any_failure <- TRUE
          next
        }
        
        
        v <-
          -score_theta(
            c(
              target,
              res$par
            ),
            dat,
            NULL
          )
        
        
        if (!is.finite(v)) {
          
          any_failure <- TRUE
          next
        }
        
        
        any_resolved <- TRUE
        
        
        if (v >=
            rank_threshold) {
          
          return(TRUE)
        }
      }
    }
    
    
    if (any_failure) {
      return(NA)
    }
    
    
    if (any_resolved) {
      return(FALSE)
    }
    
    
    NA
  }
  
  
  # ============================================================================
  # 7.14 MIDPOINT GRID
  # ============================================================================
  
  eval_cells <- function(
    b1_mid,
    b0_mid,
    accept_fn) {
    
    nr <-
      length(b0_mid)
    
    nc <-
      length(b1_mid)
    
    
    status <-
      matrix(
        NA_integer_,
        nrow = nr,
        ncol = nc
      )
    
    
    for (i in seq_len(nr)) {
      
      for (j in seq_len(nc)) {
        
        status[i, j] <-
          encode_acceptance(
            accept_fn(
              c(
                b1_mid[j],
                b0_mid[i]
              )
            )
          )
      }
    }
    
    
    status
  }
  
  
  construct_region <- function(
    accept_fn) {
    
    # --------------------------------------------------------------------------
    # Coarse grid
    # --------------------------------------------------------------------------
    
    t_c <-
      Sys.time()
    
    
    cg <-
      eval_cells(
        COARSE_B1,
        COARSE_B0,
        accept_fn
      )
    
    
    secs_coarse <-
      as.numeric(
        Sys.time() - t_c,
        units = "secs"
      )
    
    
    ins_c <-
      cg != 0L
    
    
    coarse_found <-
      any(ins_c)
    
    
    if (!coarse_found) {
      
      # Full global fine-grid fallback.
      b1_lo <- BETA1_LOWER
      b1_hi <- BETA1_UPPER
      
      b0_lo <- BETA0_LOWER
      b0_hi <- BETA0_UPPER
      
    } else {
      
      idx <-
        which(
          ins_c,
          arr.ind = TRUE
        )
      
      
      mrg <-
        COARSE_MARGIN_CELLS *
        COARSE_STEP
      
      
      b1_lo <-
        max(
          BETA1_LOWER,
          min(
            COARSE_B1[
              idx[, 2]
            ]
          ) -
            0.5 *
            COARSE_STEP -
            mrg
        )
      
      
      b1_hi <-
        min(
          BETA1_UPPER,
          max(
            COARSE_B1[
              idx[, 2]
            ]
          ) +
            0.5 *
            COARSE_STEP +
            mrg
        )
      
      
      b0_lo <-
        max(
          BETA0_LOWER,
          min(
            COARSE_B0[
              idx[, 1]
            ]
          ) -
            0.5 *
            COARSE_STEP -
            mrg
        )
      
      
      b0_hi <-
        min(
          BETA0_UPPER,
          max(
            COARSE_B0[
              idx[, 1]
            ]
          ) +
            0.5 *
            COARSE_STEP +
            mrg
        )
    }
    
    
    # --------------------------------------------------------------------------
    # Fine grid
    # --------------------------------------------------------------------------
    
    s1 <-
      which(
        
        FINE_B1 -
          0.5 *
          FINE_STEP >=
          b1_lo - 1e-9
        
        &
          
          FINE_B1 +
          0.5 *
          FINE_STEP <=
          b1_hi + 1e-9
      )
    
    
    s0 <-
      which(
        
        FINE_B0 -
          0.5 *
          FINE_STEP >=
          b0_lo - 1e-9
        
        &
          
          FINE_B0 +
          0.5 *
          FINE_STEP <=
          b0_hi + 1e-9
      )
    
    
    if (length(s1) == 0L) {
      
      s1 <-
        seq_along(
          FINE_B1
        )
    }
    
    
    if (length(s0) == 0L) {
      
      s0 <-
        seq_along(
          FINE_B0
        )
    }
    
    
    b1_f <-
      FINE_B1[s1]
    
    b0_f <-
      FINE_B0[s0]
    
    
    t_f <-
      Sys.time()
    
    
    st <-
      eval_cells(
        b1_f,
        b0_f,
        accept_fn
      )
    
    
    secs_fine <-
      as.numeric(
        Sys.time() - t_f,
        units = "secs"
      )
    
    
    accepted <-
      st == 1L
    
    unresolved <-
      st == -1L
    
    inside <-
      accepted |
      unresolved
    
    
    cell <-
      FINE_STEP^2
    
    
    b1_edge_lo <-
      min(b1_f) -
      0.5 *
      FINE_STEP
    
    b1_edge_hi <-
      max(b1_f) +
      0.5 *
      FINE_STEP
    
    b0_edge_lo <-
      min(b0_f) -
      0.5 *
      FINE_STEP
    
    b0_edge_hi <-
      max(b0_f) +
      0.5 *
      FINE_STEP
    
    
    touches <- function(M) {
      
      any(M[1, ]) ||
        any(
          M[nrow(M), ]
        ) ||
        any(M[, 1]) ||
        any(
          M[, ncol(M)]
        )
    }
    
    
    global_boundary_hit <-
      as.numeric(
        
        (
          abs(
            b1_edge_lo -
              BETA1_LOWER
          ) < 1e-9 &&
            any(
              inside[, 1]
            )
        )
        
        ||
          
          (
            abs(
              b1_edge_hi -
                BETA1_UPPER
            ) < 1e-9 &&
              any(
                inside[
                  ,
                  ncol(inside)
                ]
              )
          )
        
        ||
          
          (
            abs(
              b0_edge_lo -
                BETA0_LOWER
            ) < 1e-9 &&
              any(
                inside[1, ]
              )
          )
        
        ||
          
          (
            abs(
              b0_edge_hi -
                BETA0_UPPER
            ) < 1e-9 &&
              any(
                inside[
                  nrow(inside),
                  
                ]
              )
          )
      )
    
    
    list(
      
      area_lower =
        cell *
        sum(accepted),
      
      area_upper =
        cell *
        sum(inside),
      
      n_accepted =
        sum(accepted),
      
      n_rejected =
        sum(
          st == 0L
        ),
      
      n_unresolved =
        sum(unresolved),
      
      n_cells =
        length(st),
      
      coarse_found =
        as.numeric(
          coarse_found
        ),
      
      global_boundary_hit =
        global_boundary_hit,
      
      fine_boundary_hit =
        as.numeric(
          touches(inside)
        ),
      
      b1_lo =
        b1_edge_lo,
      
      b1_hi =
        b1_edge_hi,
      
      b0_lo =
        b0_edge_lo,
      
      b0_hi =
        b0_edge_hi,
      
      secs_coarse =
        secs_coarse,
      
      secs_fine =
        secs_fine,
      
      status = st,
      
      b1_mid =
        b1_f,
      
      b0_mid =
        b0_f
    )
  }
  
  
  # ============================================================================
  # 7.15 STARTUP CHECK
  # ============================================================================
  
  cat("\n")
  cat("============================================================\n")
  cat(sprintf(
    "STARTING PW: n = %d\n",
    n_obs
  ))
  cat("============================================================\n")
  
  cat(sprintf(
    "target beta = (%.3f, %.3f)\n",
    beta1_true,
    beta0_true
  ))
  
  cat(
    "target dimension = 2\n"
  )
  
  cat(
    "nuisance dimension = 3\n"
  )
  
  cat(
    "release dimension = 5\n"
  )
  
  cat(sprintf(
    "lambda_n = 1/log(n) = %.6f\n",
    lambda_current
  ))
  
  cat(sprintf(
    "R inference = %d | R auxiliary = %d\n",
    R_synthetic,
    R_aux
  ))
  
  cat(sprintf(
    "h_fd = %.4g\n",
    h_fd
  ))
  
  cat(sprintf(
    "beta1 box = [%.3f, %.3f]\n",
    BETA1_LOWER,
    BETA1_UPPER
  ))
  
  cat(sprintf(
    "beta0 box = [%.3f, %.3f]\n",
    BETA0_LOWER,
    BETA0_UPPER
  ))
  
  cat(sprintf(
    "coarse step = %.3f | fine step = %.3f\n",
    COARSE_STEP,
    FINE_STEP
  ))
  
  cat(sprintf(
    "rank threshold = %d | finite-R reference = %.6f\n",
    rank_threshold,
    finite_R_bound
  ))
  
  
  local({
    
    dat <-
      draw_replication(1L)
    
    cal <-
      calibrate_mu_tau(
        dat
      )
    
    cat(sprintf(
      "calibrated (mu,tau) = (%.4f, %.4f), residual %.3e\n",
      cal$par[1],
      cal$par[2],
      cal$resid
    ))
    
    
    geom <-
      build_pw_geometry(
        theta_truth,
        dat
      )
    
    
    if (is.null(geom)) {
      
      stop(
        "PW startup geometry failed at truth."
      )
    }
    
    
    cat(
      "PW geometry at truth: OK\n"
    )
    
    
    cat(sprintf(
      "rank(J_eff) = %d\n",
      qr(
        geom$J_eff
      )$rank
    ))
    
    
    xcache <-
      new_x_cache()
    
    
    a0 <-
      accept_target(
        beta_true,
        dat,
        cal$par,
        xcache,
        refine = FALSE
      )
    
    
    a1 <-
      accept_target(
        beta_true,
        dat,
        cal$par,
        xcache,
        refine = TRUE
      )
    
    
    cat(sprintf(
      "rep 1 truth: matched=%s refined=%s\n",
      if (isTRUE(a0)) {
        "TRUE"
      } else if (
        identical(
          a0,
          FALSE
        )
      ) {
        "FALSE"
      } else {
        "NA"
      },
      if (isTRUE(a1)) {
        "TRUE"
      } else if (
        identical(
          a1,
          FALSE
        )
      ) {
        "FALSE"
      } else {
        "NA"
      }
    ))
  })
  
  
  # ============================================================================
  # 7.16 WORKER
  # ============================================================================
  
  RESULT_FIELDS <- c(
    
    "covered_matched_conservative",
    "covered_matched_resolved",
    
    "covered_refined_conservative",
    "covered_refined_resolved",
    
    "truth_matched_unresolved",
    "truth_refined_unresolved",
    
    "area_lower",
    "area_upper",
    
    "n_accepted",
    "n_rejected",
    "n_unresolved",
    "n_cells",
    
    "coarse_found",
    
    "global_boundary_hit",
    "fine_boundary_hit",
    
    "cal_resid",
    "cal_ok",
    
    "mu_hat",
    "tau_hat",
    
    "x_cache_entries",
    
    "secs_coarse",
    "secs_fine",
    "seconds"
  )
  
  
  worker <- function(rep_idx) {
    
    t0 <-
      Sys.time()
    
    
    dat <-
      draw_replication(
        rep_idx
      )
    
    
    xcache <-
      new_x_cache()
    
    
    cal <-
      calibrate_mu_tau(
        dat
      )
    
    
    mu_tau <-
      cal$par
    
    
    # --------------------------------------------------------------------------
    # Coverage at exact true target
    # --------------------------------------------------------------------------
    
    truth_matched <-
      accept_target(
        beta_true,
        dat,
        mu_tau,
        xcache,
        refine = FALSE
      )
    
    
    truth_refined <-
      accept_target(
        beta_true,
        dat,
        mu_tau,
        xcache,
        refine = TRUE
      )
    
    
    # --------------------------------------------------------------------------
    # Area: matched finite nuisance profile
    # --------------------------------------------------------------------------
    
    reg <-
      construct_region(
        
        accept_fn =
          function(tg) {
            
            accept_target(
              tg,
              dat,
              mu_tau,
              xcache,
              refine = FALSE
            )
          }
      )
    
    
    x_entries <-
      get(
        ".n",
        envir = xcache,
        inherits = FALSE
      )
    
    
    saveRDS(
      
      list(
        
        rep =
          rep_idx,
        
        method =
          "PW",
        
        n_obs =
          n_obs,
        
        lambda =
          lambda_current,
        
        R_aux =
          R_aux,
        
        h_fd =
          h_fd,
        
        beta_true =
          beta_true,
        
        status =
          reg$status,
        
        beta1 =
          reg$b1_mid,
        
        beta0 =
          reg$b0_mid,
        
        fine_step =
          FINE_STEP,
        
        mu_tau =
          mu_tau,
        
        cal_resid =
          cal$resid,
        
        bounds = c(
          b1_lo =
            reg$b1_lo,
          b1_hi =
            reg$b1_hi,
          b0_lo =
            reg$b0_lo,
          b0_hi =
            reg$b0_hi
        )
      ),
      
      file.path(
        GRID_DIR,
        sprintf(
          "region_%04d.rds",
          rep_idx
        )
      ),
      
      compress =
        "gzip"
    )
    
    
    out <- c(
      
      rep =
        as.numeric(
          rep_idx
        ),
      
      covered_matched_conservative =
        if (identical(
          truth_matched,
          FALSE
        )) {
          0
        } else {
          1
        },
      
      covered_matched_resolved =
        if (isTRUE(
          truth_matched
        )) {
          1
        } else if (
          identical(
            truth_matched,
            FALSE
          )
        ) {
          0
        } else {
          NA_real_
        },
      
      covered_refined_conservative =
        if (identical(
          truth_refined,
          FALSE
        )) {
          0
        } else {
          1
        },
      
      covered_refined_resolved =
        if (isTRUE(
          truth_refined
        )) {
          1
        } else if (
          identical(
            truth_refined,
            FALSE
          )
        ) {
          0
        } else {
          NA_real_
        },
      
      truth_matched_unresolved =
        as.numeric(
          is.na(
            truth_matched
          )
        ),
      
      truth_refined_unresolved =
        as.numeric(
          is.na(
            truth_refined
          )
        ),
      
      area_lower =
        reg$area_lower,
      
      area_upper =
        reg$area_upper,
      
      n_accepted =
        reg$n_accepted,
      
      n_rejected =
        reg$n_rejected,
      
      n_unresolved =
        reg$n_unresolved,
      
      n_cells =
        reg$n_cells,
      
      coarse_found =
        reg$coarse_found,
      
      global_boundary_hit =
        reg$global_boundary_hit,
      
      fine_boundary_hit =
        reg$fine_boundary_hit,
      
      cal_resid =
        cal$resid,
      
      cal_ok =
        cal$ok,
      
      mu_hat =
        mu_tau[1],
      
      tau_hat =
        mu_tau[2],
      
      x_cache_entries =
        as.numeric(
          x_entries
        ),
      
      secs_coarse =
        reg$secs_coarse,
      
      secs_fine =
        reg$secs_fine,
      
      seconds =
        as.numeric(
          Sys.time() - t0,
          units = "secs"
        )
    )
    
    
    out <-
      out[
        c(
          "rep",
          RESULT_FIELDS
        )
      ]
    
    
    try(
      
      write.csv(
        
        as.data.frame(
          as.list(out)
        ),
        
        file.path(
          REP_DIR,
          sprintf(
            "rep_%04d.csv",
            rep_idx
          )
        ),
        
        row.names =
          FALSE
      ),
      
      silent =
        TRUE
    )
    
    
    out
  }
  
  
  empty_row <- function(rep_idx) {
    
    z <-
      setNames(
        rep(
          NA_real_,
          length(
            RESULT_FIELDS
          )
        ),
        RESULT_FIELDS
      )
    
    c(
      rep =
        as.numeric(
          rep_idx
        ),
      z
    )
  }
  
  
  # ============================================================================
  # 7.17 PARALLEL EXECUTION
  # ============================================================================
  
  reps_this <-
    if (PILOT_RUN) {
      PILOT_REPS
    } else {
      REPS
    }
  
  
  avail <- tryCatch(
    
    as.integer(
      parallelly::
        availableCores()
    ),
    
    error =
      function(e) 1L
  )
  
  
  n.cores <-
    max(
      1L,
      min(
        MAX_CORES,
        avail,
        reps_this
      )
    )
  
  
  cat(sprintf(
    "replications = %d | cores = %d\n",
    reps_this,
    n.cores
  ))
  
  cat(
    "============================================================\n\n"
  )
  
  
  cl <- parallel::makePSOCKcluster(n.cores)
  
  
  doSNOW::registerDoSNOW(cl)
  
  
  invisible(
    
    parallel::
      clusterEvalQ(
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
  
  
  export_vars <- c(
    
    "clamp_val",
    "clamp_nuisance",
    "encode_acceptance",
    "safe_inv_general",
    
    "rep_seed",
    
    "sdp_vec_lr",
    
    "new_x_cache",
    "X_build",
    "X_at",
    "cloud_from_X",
    
    "draw_replication",
    
    "aux_mean_release",
    "build_pw_geometry",
    
    "cloud_parts",
    "score_theta",
    
    "moment_start",
    "x_moments_small",
    "calibrate_mu_tau",
    
    "solve_sigma",
    "build_candidates",
    "accept_target",
    
    "eval_cells",
    "construct_region",
    
    "worker",
    "empty_row",
    
    "RESULT_FIELDS",
    
    "beta_true",
    "theta_truth",
    
    "delta",
    "DELTA_SQ",
    
    "n_obs",
    
    "R_synthetic",
    "R_aux",
    
    "h_fd",
    
    "lambda_current",
    
    "rank_threshold",
    
    "nuisance_lower",
    "nuisance_upper",
    
    "neutral_start",
    "MAXIT",
    
    "SIG_SOLVE_ROWS",
    "CAL_MAXIT",
    "SIG_TOL",
    
    "ETA_PERT",
    "SIG_MULT",
    
    "X_CACHE_MAX",
    
    "RIDGE_COV",
    "RIDGE_INFO",
    
    "NOISE_S1",
    "NOISE_S2",
    "NOISE_S3",
    "NOISE_S4",
    "NOISE_S5",
    
    "BETA1_LOWER",
    "BETA1_UPPER",
    
    "BETA0_LOWER",
    "BETA0_UPPER",
    
    "COARSE_STEP",
    "FINE_STEP",
    
    "COARSE_MARGIN_CELLS",
    
    "COARSE_B1",
    "COARSE_B0",
    
    "FINE_B1",
    "FINE_B0",
    
    "REP_DIR",
    "GRID_DIR"
  )
  
  
  pb <-
    txtProgressBar(
      max =
        reps_this,
      style = 3
    )
  
  
  opts <- list(
    
    progress =
      function(k) {
        
        setTxtProgressBar(
          pb,
          k
        )
      }
  )
  
  
  t_start <-
    Sys.time()
  
  
  M <- tryCatch(
    
    foreach(
      rep_idx =
        seq_len(
          reps_this
        ),
      .combine = rbind,
      .options.snow = opts,
      .export = export_vars
    ) %dopar% {
      
      tryCatch(
        
        worker(
          rep_idx
        ),
        
        error =
          function(e) {
            
            empty_row(
              rep_idx
            )
          }
      )
    },
    
    finally = {
      
      try(
        close(pb),
        silent = TRUE
      )
      
      try(
        parallel::
          stopCluster(
            cl
          ),
        silent = TRUE
      )
    }
  )
  
  
  total_elapsed <-
    as.numeric(
      Sys.time() -
        t_start,
      units = "secs"
    )
  
  
  # ============================================================================
  # 7.18 RAW RESULTS
  # ============================================================================
  
  d <-
    as.data.frame(
      M
    )
  
  
  for (nm in names(d)) {
    
    d[[nm]] <-
      as.numeric(
        d[[nm]]
      )
  }
  
  
  rownames(d) <-
    NULL
  
  
  RAW <-
    file.path(
      RUN_DIR,
      sprintf(
        "PW_raw_n%d.csv",
        n_obs
      )
    )
  
  
  write.csv(
    d,
    RAW,
    row.names = FALSE
  )
  
  
  writeLines(
    
    capture.output(
      sessionInfo()
    ),
    
    file.path(
      RUN_DIR,
      "sessionInfo.txt"
    )
  )
  
  
  # ============================================================================
  # 7.19 SUMMARY
  # ============================================================================
  
  rate_of <- function(v) {
    
    ok <-
      is.finite(v)
    
    k <-
      sum(
        v[ok]
      )
    
    m <-
      sum(ok)
    
    
    ci <-
      cp_interval(
        k,
        m,
        alpha
      )
    
    
    list(
      
      k = k,
      
      m = m,
      
      rate =
        if (m > 0L) {
          k / m
        } else {
          NA_real_
        },
      
      lo =
        ci[1],
      
      hi =
        ci[2]
    )
  }
  
  
  mc <-
    rate_of(
      d$
        covered_matched_conservative
    )
  
  
  mr <-
    rate_of(
      d$
        covered_matched_resolved
    )
  
  
  rc <-
    rate_of(
      d$
        covered_refined_conservative
    )
  
  
  rr <-
    rate_of(
      d$
        covered_refined_resolved
    )
  
  
  aL <-
    d$area_lower[
      is.finite(
        d$area_lower
      )
    ]
  
  
  aU <-
    d$area_upper[
      is.finite(
        d$area_upper
      )
    ]
  
  
  summary_table <-
    data.frame(
      
      Method = "PW",
      
      N_Obs = n_obs,
      
      Reps = reps_this,
      
      Reps_Used = mc$m,
      
      Target_Dim = 2L,
      
      Nuisance_Dim = 3L,
      
      Release_Dim = 5L,
      
      Lambda =
        lambda_current,
      
      R_Aux =
        R_aux,
      
      H_FD =
        h_fd,
      
      Beta1_True =
        beta1_true,
      
      Beta0_True =
        beta0_true,
      
      Beta1_Box_Lo =
        BETA1_LOWER,
      
      Beta1_Box_Hi =
        BETA1_UPPER,
      
      Beta0_Box_Lo =
        BETA0_LOWER,
      
      Beta0_Box_Hi =
        BETA0_UPPER,
      
      Fine_Step =
        FINE_STEP,
      
      Cov_Matched_Conserv =
        mc$rate,
      
      CI_Matched_Cons_Lo =
        mc$lo,
      
      CI_Matched_Cons_Hi =
        mc$hi,
      
      Cov_Matched_Resolv =
        mr$rate,
      
      CI_Matched_Res_Lo =
        mr$lo,
      
      CI_Matched_Res_Hi =
        mr$hi,
      
      Cov_Refined_Conserv =
        rc$rate,
      
      CI_Refined_Cons_Lo =
        rc$lo,
      
      CI_Refined_Cons_Hi =
        rc$hi,
      
      Cov_Refined_Resolv =
        rr$rate,
      
      CI_Refined_Res_Lo =
        rr$lo,
      
      CI_Refined_Res_Hi =
        rr$hi,
      
      Finite_R_Reference =
        finite_R_bound,
      
      Mean_Area_L =
        if (length(aL) > 0L) {
          mean(aL)
        } else {
          NA_real_
        },
      
      Mean_Area_U =
        if (length(aU) > 0L) {
          mean(aU)
        } else {
          NA_real_
        },
      
      SE_Area_U =
        if (length(aU) > 1L) {
          sd(aU) /
            sqrt(
              length(aU)
            )
        } else {
          NA_real_
        },
      
      Median_Area_U =
        if (length(aU) > 0L) {
          median(aU)
        } else {
          NA_real_
        },
      
      Mean_Accepted_Cells =
        mean(
          d$n_accepted,
          na.rm = TRUE
        ),
      
      Mean_Unresolved_Cells =
        mean(
          d$n_unresolved,
          na.rm = TRUE
        ),
      
      Global_Boundary_Rate =
        mean(
          d$global_boundary_hit,
          na.rm = TRUE
        ),
      
      Fine_Boundary_Rate =
        mean(
          d$fine_boundary_hit,
          na.rm = TRUE
        ),
      
      Truth_Matched_Unresolved =
        mean(
          d$truth_matched_unresolved,
          na.rm = TRUE
        ),
      
      Truth_Refined_Unresolved =
        mean(
          d$truth_refined_unresolved,
          na.rm = TRUE
        ),
      
      Cal_Resid_Mean =
        mean(
          d$cal_resid,
          na.rm = TRUE
        ),
      
      Cal_OK_Rate =
        mean(
          d$cal_ok,
          na.rm = TRUE
        ),
      
      Mu_Hat_Mean =
        mean(
          d$mu_hat,
          na.rm = TRUE
        ),
      
      Mu_Hat_SD =
        sd(
          d$mu_hat,
          na.rm = TRUE
        ),
      
      Tau_Hat_Mean =
        mean(
          d$tau_hat,
          na.rm = TRUE
        ),
      
      Tau_Hat_SD =
        sd(
          d$tau_hat,
          na.rm = TRUE
        ),
      
      Sec_Coarse =
        mean(
          d$secs_coarse,
          na.rm = TRUE
        ),
      
      Sec_Fine =
        mean(
          d$secs_fine,
          na.rm = TRUE
        ),
      
      Sec_Per_Rep =
        mean(
          d$seconds,
          na.rm = TRUE
        ),
      
      Total_Elapsed_Sec =
        total_elapsed,
      
      row.names = NULL
    )
  
  
  SUMMARY_FILE <-
    file.path(
      RUN_DIR,
      sprintf(
        "PW_summary_n%d.csv",
        n_obs
      )
    )
  
  
  write.csv(
    summary_table,
    SUMMARY_FILE,
    row.names = FALSE
  )
  
  
  # ============================================================================
  # 7.20 PRINT SUMMARY
  # ============================================================================
  
  cat("\n")
  cat("============================================================\n")
  
  cat(sprintf(
    "PW COMPLETE: n = %d\n",
    n_obs
  ))
  
  cat("============================================================\n")
  
  
  cat(
    "target p = 2: beta=(beta1,beta0)\n"
  )
  
  cat(
    "nuisance q = 3: eta=(mu,tau,sa)\n"
  )
  
  
  cat(sprintf(
    "lambda_n = %.6f\n",
    lambda_current
  ))
  
  
  cat(sprintf(
    "actual target box: beta1 [%.3f, %.3f], beta0 [%.3f, %.3f]\n",
    BETA1_LOWER,
    BETA1_UPPER,
    BETA0_LOWER,
    BETA0_UPPER
  ))
  
  
  cat(sprintf(
    "truth: (%.3f, %.3f)\n\n",
    beta1_true,
    beta0_true
  ))
  
  
  cat(sprintf(
    "matched conservative coverage = %.4f  CI [%.4f, %.4f]\n",
    mc$rate,
    mc$lo,
    mc$hi
  ))
  
  
  cat(sprintf(
    "matched resolved coverage     = %.4f  CI [%.4f, %.4f]\n",
    mr$rate,
    mr$lo,
    mr$hi
  ))
  
  
  cat(sprintf(
    "refined conservative coverage = %.4f  CI [%.4f, %.4f]\n",
    rc$rate,
    rc$lo,
    rc$hi
  ))
  
  
  cat(sprintf(
    "refined resolved coverage     = %.4f  CI [%.4f, %.4f]\n",
    rr$rate,
    rr$lo,
    rr$hi
  ))
  
  
  cat(sprintf(
    "\nfinite-R reference = %.6f\n",
    finite_R_bound
  ))
  
  
  cat(sprintf(
    "\nmean area lower = %.6f\n",
    mean(aL)
  ))
  
  
  cat(sprintf(
    "mean area upper = %.6f\n",
    mean(aU)
  ))
  
  
  if (length(aU) > 1L) {
    
    cat(sprintf(
      "SE(mean area upper) = %.6f\n",
      sd(aU) /
        sqrt(
          length(aU)
        )
    ))
  }
  
  
  cat(sprintf(
    "mean accepted cells = %.2f\n",
    mean(
      d$n_accepted,
      na.rm = TRUE
    )
  ))
  
  
  cat(sprintf(
    "mean unresolved cells = %.2f\n",
    mean(
      d$n_unresolved,
      na.rm = TRUE
    )
  ))
  
  
  cat(sprintf(
    "\nglobal boundary rate = %.4f\n",
    mean(
      d$global_boundary_hit,
      na.rm = TRUE
    )
  ))
  
  
  cat(sprintf(
    "fine/local boundary rate = %.4f\n",
    mean(
      d$fine_boundary_hit,
      na.rm = TRUE
    )
  ))
  
  
  cat(sprintf(
    "\nmu_hat mean = %.4f | true %.4f\n",
    mean(
      d$mu_hat,
      na.rm = TRUE
    ),
    mu_x
  ))
  
  
  cat(sprintf(
    "tau_hat mean = %.4f | true %.4f\n",
    mean(
      d$tau_hat,
      na.rm = TRUE
    ),
    tau_x
  ))
  
  
  cat(sprintf(
    "\ntime = %.1f sec = %.2f hr\n",
    total_elapsed,
    total_elapsed / 3600
  ))
  
  
  cat(sprintf(
    "\nraw results: %s\n",
    RAW
  ))
  
  
  cat(sprintf(
    "summary: %s\n",
    SUMMARY_FILE
  ))
  
  
  cat(sprintf(
    "grids: %s\n",
    GRID_DIR
  ))
  
  
  cat(
    "============================================================\n"
  )
  
  
  invisible(
    list(
      raw = d,
      summary =
        summary_table
    )
  )
}


# ==============================================================================
# 8. RUN PW FOR n = 100, 500, 1000
# ==============================================================================

ALL_SUMMARIES <- list()


for (nn in N_VALUES) {
  
  ans <-
    run_PW_for_n(
      as.integer(nn)
    )
  
  ALL_SUMMARIES[[paste0("n", nn)]] <- ans$summary
  
  gc()
}


# ==============================================================================
# 9. COMBINED PW SUMMARY
# ==============================================================================

COMBINED <-
  do.call(
    rbind,
    ALL_SUMMARIES
  )


rownames(COMBINED) <-
  NULL


write.csv(
  
  COMBINED,
  
  file.path(
    BASE_DIR,
    "PW_summary_all_n.csv"
  ),
  
  row.names =
    FALSE
)


cat("\n\n")
cat("====================================================================\n")
cat("ALL PW SIMULATIONS COMPLETE\n")
cat("====================================================================\n")


print(
  
  COMBINED[
    ,
    c(
      "N_Obs",
      "Reps_Used",
      "Lambda",
      "Cov_Matched_Conserv",
      "Cov_Refined_Conserv",
      "Mean_Area_L",
      "Mean_Area_U",
      "SE_Area_U",
      "Global_Boundary_Rate",
      "Fine_Boundary_Rate"
    )
  ]
)


cat("\nIndividual folders:\n")


for (nn in N_VALUES) {
  
  cat(
    sprintf(
      "  n=%d: %s\n",
      nn,
      file.path(
        BASE_DIR,
        sprintf(
          "results_PW_n%d",
          nn
        )
      )
    )
  )
}


cat("\nCombined PW summary:\n")

cat(
  file.path(
    BASE_DIR,
    "PW_summary_all_n.csv"
  ),
  "\n"
)


cat("====================================================================\n")