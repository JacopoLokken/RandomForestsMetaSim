# PURPOSE
#   Single source of truth for the data-generating process (DGP) and the
#   experimental design. Sourced by 02_DGP_Pregenerate.R (generation),
#   03_Simulation.R (analysis), and 04_Results.R (aggregation), so all three
#   see identical factor levels, the same generate_dataset(), and the same
#   condition grid.
#
# WHAT IT DEFINES
#   - fixed parameters (grand mean, variance conventions)
#   - the five design factors and their levels
#   - generate_dataset(): one simulated meta-analytic dataset
#   - conditions: the fully crossed condition grid, with an integer id per cell
#   - moderator name/level lookups used downstream
#
# DESIGN NOTE
#   Within-study variance is always half of tau2_total, so between = within =
#   tau2_total / 2 and ICC = 0.5 throughout.
#
# REPRODUCIBILITY
#   generate_dataset(seed = ...) makes each dataset deterministic. Seeds are
#   assigned by the callers, not here.
#
# STUDY-SPECIFIC
#   Everything in this file is the study definition. To run a different design,
#   this is the file to be replaced/modified replace. Nothing here is cluster-specific.


# Fixed parameters
MU     <- 0.5   # grand mean: effect sizes are centred around 0.5
V_BASE <- 0.07  # base sampling variance (documentation only; per-obs sampling variance is drawn later from U(0.04, 0.10))



####
#### Factors ####
####

# FACTOR 1: Residual heterogeneity (tau2_total)
tau2_levels <- c(0.01, 0.04, 0.16)   # low / medium / high (Note. Careful with language)

# FACTOR 2: Number of studies (k)
k_levels <- c(20, 40, 100)

# FACTOR 3: Effect sizes per study (n_j)
nj_levels <- c(1, 3, 5, 10)

# FACTOR 4: Sampling error correlation (rho_e)
rhoe_levels <- c(0.0, 0.2, 0.5, 0.8)

# FACTOR 5: Sparsity
betas <- list(
  sparse   = c(0.144, 0.09, 0.0, 0.0, 0.0, 0.0),
  moderate = c(0.144, 0.09, 0.036, 0.0, 0.0, 0.0),
  dense    = c(0.144, 0.09, 0.036, 0.036, 0.0, 0.0)
)


####
#### DATA GENERATING FUNCTION ####
####

generate_dataset <- function(k, n_j, tau2_total, rho_e,
                             beta_es, beta_study, seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  # Variance components
  tau2   <- tau2_total / 2   # between-study variance
  omega2 <- tau2_total / 2   # within-study variance

  # Between-study random effects
  u_j <- rnorm(k, mean = 0, sd = sqrt(tau2))

  # Study-level moderators: Z1-Z6 ~ N(0,1)
  Z_study           <- matrix(rnorm(k * 6), nrow = k, ncol = 6)
  colnames(Z_study) <- paste0("Z", 1:6)

  # Build one row per effect size
  rows <- vector("list", k)

  for (j in seq_len(k)) {

    w_ij <- rnorm(n_j, mean = 0, sd = sqrt(omega2))
    v_ij <- runif(n_j, min = 0.04, max = 0.10)

    if (n_j == 1 || rho_e == 0) {
      e_ij <- rnorm(n_j, mean = 0, sd = sqrt(v_ij))
    } else {
      D_half  <- diag(sqrt(v_ij), nrow = n_j)
      R_e     <- (1 - rho_e) * diag(n_j) + rho_e * matrix(1, n_j, n_j)
      Sigma_e <- D_half %*% R_e %*% D_half
      L       <- t(chol(Sigma_e))
      e_ij    <- as.vector(L %*% rnorm(n_j))
    }

    X_es           <- matrix(rnorm(n_j * 6), nrow = n_j, ncol = 6)
    colnames(X_es) <- paste0("X", 1:6)

    Z_j           <- matrix(rep(Z_study[j, ], each = n_j), nrow = n_j, ncol = 6)
    colnames(Z_j) <- paste0("Z", 1:6)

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
#### CONDITION GRID ####
####

# Independent block: n_j = 1, rho_e = 0
grid_ind <- expand.grid(
  tau2_total = tau2_levels,
  k          = k_levels,
  n_j        = 1,
  rho_e      = 0,
  sparsity   = c("sparse", "moderate", "dense"),
  stringsAsFactors = FALSE
)

# Dependent block: n_j > 1, fully crossed with rho_e
grid_dep <- expand.grid(
  tau2_total = tau2_levels,
  k          = k_levels,
  n_j        = c(3, 5, 10),
  rho_e      = rhoe_levels,
  sparsity   = c("sparse", "moderate", "dense"),
  stringsAsFactors = FALSE
)

conditions    <- rbind(grid_ind, grid_dep)
conditions$id <- seq_len(nrow(conditions))

conditions$dep <- ifelse(conditions$n_j == 1, "Independent",
                         ifelse(conditions$rho_e == 0, "HE", "CHE"))


####
#### Moderator labels (used downstream) ####
####

MOD_NAMES  <- c(paste0("X", 1:6), paste0("Z", 1:6))
MOD_LEVELS <- c(rep("ES", 6), rep("Study", 6))
