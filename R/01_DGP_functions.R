# Design and data-generating process. Sourced by 02, 03, 04 and the checks.

MU     <- 0.5    # grand mean
V_BASE <- 0.07   # mean sampling variance; each v_ij is drawn from U(0.04, 0.10)

####
#### Factors ####
####

tau2_levels <- c(0.01, 0.04, 0.16)     # residual heterogeneity
k_levels    <- c(20, 40, 100)          # studies
nj_levels   <- c(3, 5, 10)             # effect sizes per study (n_j = 1 is a separate block, below)
rhoe_levels <- c(0.0, 0.2, 0.5, 0.8)   # sampling error correlation

# Sparsity: the same coefficients for the effect-size (X) and the study (Z) moderators
betas <- list(
  sparse   = c(0.144, 0.09, 0.0, 0.0, 0.0, 0.0),
  moderate = c(0.144, 0.09, 0.036, 0.0, 0.0, 0.0),
  dense    = c(0.144, 0.09, 0.036, 0.036, 0.0, 0.0)
)

MOD_NAMES  <- c(paste0("X", 1:6), paste0("Z", 1:6))
MOD_LEVELS <- c(rep("ES", 6), rep("Study", 6))


####
#### Data-generating function ####
####

generate_dataset <- function(k, n_j, tau2_total, rho_e,
                             beta_es, beta_study, seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  tau2   <- tau2_total / 2   # between-study variance
  omega2 <- tau2_total / 2   # within-study variance

  # Study random effects and study moderators
  u_j <- rnorm(k, mean = 0, sd = sqrt(tau2))
  Z_study           <- matrix(rnorm(k * 6), nrow = k, ncol = 6)
  colnames(Z_study) <- paste0("Z", 1:6)

  rows <- vector("list", k)

  for (j in seq_len(k)) {

    w_ij <- rnorm(n_j, mean = 0, sd = sqrt(omega2))
    v_ij <- runif(n_j, min = 0.04, max = 0.10)

    # Sampling errors, correlated within the study when rho_e > 0
    if (n_j == 1 || rho_e == 0) {
      e_ij <- rnorm(n_j, mean = 0, sd = sqrt(v_ij))
    } else {
      D_half  <- diag(sqrt(v_ij), nrow = n_j)
      R_e     <- (1 - rho_e) * diag(n_j) + rho_e * matrix(1, n_j, n_j)
      Sigma_e <- D_half %*% R_e %*% D_half
      L       <- t(chol(Sigma_e))
      e_ij    <- as.vector(L %*% rnorm(n_j))
    }

    # Effect-size moderators; study moderators repeated for each effect size
    X_es           <- matrix(rnorm(n_j * 6), nrow = n_j, ncol = 6)
    colnames(X_es) <- paste0("X", 1:6)
    Z_j            <- matrix(rep(Z_study[j, ], each = n_j), nrow = n_j, ncol = 6)
    colnames(Z_j)  <- paste0("Z", 1:6)

    y_ij <- MU +
      as.vector(X_es %*% beta_es) +
      as.vector(Z_j  %*% beta_study) +
      u_j[j] + w_ij + e_ij

    rows[[j]] <- data.frame(
      study = j,
      es    = seq_len(n_j),
      y     = y_ij,
      v     = v_ij,
      X_es,
      Z_j
    )
  }

  do.call(rbind, rows)
}


####
#### Condition grid ####
####

# Independent block: n_j = 1, so rho_e = 0 (27 conditions)
grid_ind <- expand.grid(
  tau2_total = tau2_levels,
  k          = k_levels,
  n_j        = 1,
  rho_e      = 0,
  sparsity   = names(betas),
  stringsAsFactors = FALSE
)

# Dependent block: n_j > 1, crossed with rho_e (324 conditions)
grid_dep <- expand.grid(
  tau2_total = tau2_levels,
  k          = k_levels,
  n_j        = nj_levels,
  rho_e      = rhoe_levels,
  sparsity   = names(betas),
  stringsAsFactors = FALSE
)

conditions     <- rbind(grid_ind, grid_dep)
conditions$id  <- seq_len(nrow(conditions))
conditions$dep <- ifelse(conditions$n_j == 1, "Independent",
                         ifelse(conditions$rho_e == 0, "HE", "CHE"))
