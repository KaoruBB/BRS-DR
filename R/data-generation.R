# data generating functions
 
# %%
logistic <- function(x){ 1/(1+exp(-x)) }

# %%
create_dgp_with_omitted_covariates <- function(dgp_function, vars_to_omit) {
  new_dgp <- function(...) {
    dgp_list <- dgp_function(...)
    dgp_list$data[, vars_to_omit] <- NULL
    return(dgp_list)
  }
  new_dgp
}

# %%
#' Generate Data for Simulation 1-A
#'
#' @param n The number of observations to generate.
#' @param p The number of latent covariates.
#' @param noise_sd The standard deviation of the Gaussian noise added to the outcome variable y.
#'
mkdata_1a <- function(n, p, noise_sd) {
  L <- matrix(rnorm(n * p), n, p) # latent variable
  ps <- logistic(-L[, 1] + 0.5 * L[, 2] - 0.25 * L[, 3] - 0.1 * L[, 4])
  mu0 <- 210 + 27.4 * L[, 1] + 13.7 * L[, 2] + 13.7 * L[, 3] + 13.7 * L[, 4]
  hte <- 0
  ate <- hte
  mu1 <- mu0 + hte
  z <- rbinom(n, 1, ps)
  mu <- mu0 * (1 - z) + mu1 * z
  y <- mu + noise_sd * rnorm(n)
  x1 <- exp(L[, 1] / 2)
  x2 <- L[, 2] / (1 + exp(L[, 1])) + 10
  x3 <- (L[, 1] * L[, 3] / 25 + 0.6)^3
  x4 <- (L[, 2] * L[, 4] + 20)^2
  x_df <- as.data.frame(cbind(x1, x2, x3, x4))
  if (p > 4) {
    x_df <- cbind(x_df, as.data.frame(L[, 5:p, drop = FALSE]))
    names(x_df)[5:p] <- paste0("x", 5:p)
  }
  data <- cbind(data.frame(y = y, z = z, ps = ps, mu0 = mu0, mu1 = mu1, mu = mu, hte = hte), x_df)
  list(data = data, ate = ate)
}

# %%
#' Generate Data for Simulation 1-B
#'
#' @param n The number of observations to generate.
#' @param p The number of latent covariates.
#' @param noise_sd The standard deviation of the Gaussian noise added to the outcome variable y.
#'
mkdata_1b <- function(n, p, noise_sd) {
  X <- matrix(rnorm(n * p), n, p)
  u1 <- abs(X[, 1]) / (sqrt(1 - 2 / pi))
  ps <- logistic(0.4 * u1 + 0.4 * X[, 2] + 0.8 * X[, 3])
  mu0 <- -u1 - X[, 2] - X[, 4]
  hte <- 1
  ate <- hte
  mu1 <- mu0 + hte
  z <- rbinom(n, 1, ps)
  mu <- mu0 + z * hte
  y <- mu + noise_sd * rnorm(n)
  x_df <- as.data.frame(X)
  names(x_df) <- paste0("x", 1:p)
  data <- cbind(data.frame(y = y, z = z, ps = ps, mu0 = mu0, mu1 = mu1, mu = mu, hte = hte, u1 = u1), x_df)
  list(data = data, ate = ate)
}

# %%
#' Generate Data for Simulation 2-A
#'
#' @param n The number of observations to generate.
#' @param p The number of latent covariates (p >= 5).
#' @param noise_sd The standard deviation of the Gaussian noise added to the outcome variable y.
#'
mkdata_2a <- function(n, p, noise_sd) {
  X12 <- matrix(rnorm(n * 2, 1, 1), n, 2)
  X34 <- matrix(rnorm(n * 2, -1, 1), n, 2)
  X5toP <- matrix(rnorm(n * (p - 4)), n, p - 4)
  X <- cbind(X12, X34, X5toP)
  ps <- logistic(0.3 * X[, 1] + 0.9 * X[, 2] - 1.25 * X[, 3] + 1.5 * X[, 4])
  mu0 <- X[, 1] + X[, 2] + X[, 3] + X[, 4] + 0.25 * X[, 1]^2 + 0.75 * X[, 2] * X[, 4] + 0.75 * X[, 3] * X[, 4]
  hte <- 1 + 2 * X[, 1]
  mu1 <- mu0 + hte
  ate <- 3

  z <- rbinom(n, 1, ps)
  mu <- mu0 + z * hte
  y <- mu + noise_sd * rnorm(n)

  x_df <- as.data.frame(X)
  names(x_df) <- paste0("x", 1:p)
  data <- cbind(data.frame( y = y, z = z, ps = ps, mu0 = mu0, mu1 = mu1, mu = mu, hte = hte), x_df)
  list(data = data, ate = ate)
}


# %%
mk_tau_2b <- function(X){1 + 2 * X[,2] * X[,5] + X[,3]^2/2}

mk_ps_2b <- function(X){
  logistic(
    -0.5 + X[,2]*X[,4]
    + (X[,5]==1)*(0.3*X[,1] + 0.6*X[,3]^2)
    + (X[,5]==2)*(0.3*X[,1]^2 + 0.6*X[,3]^2)
    + (X[,5]==3)*(0.3*exp(X[,1]) + 0.6*abs(X[,3]))
  )
}

mk_mu_2b <- function(X){(X[,5]==1)*(-7 + 6*X[,3]) + (X[,5]==2)*(2 + 2*X[,3]^2) + (X[,5]==3)*(2 + 2*sin(3*X[,3]))}

mk_x_2b <- function(population_size,p){
  X <- matrix(rnorm(population_size*p), population_size, p)
  X[,4] <- rbinom(population_size, 1, 0.5)
  X[,5] <- sample(1:3, population_size, replace=T, prob=c(0.3, 0.3, 0.4))
  X
}

# %%
#' Generate Data for Simulation 2-B
#'
#' @param n The number of observations to generate.
#' @param p The number of latent covariates (p >= 5).
#' @param noise_sd The standard deviation of the Gaussian noise added to the outcome variable y.
#'
mkdata_2b <- function(n, p, noise_sd, population_size=100000){
  X <- mk_x_2b(population_size,p)
  ps <- mk_ps_2b(X)
  z <- rbinom(population_size, 1, ps)
  mu0 <- mk_mu_2b(X)
  hte <- mk_tau_2b(X)
  mu1 <- mu0 + hte
  mu <- mu0 + z*hte
  y <- mu + noise_sd*rnorm(population_size)
  ate <- mean(mu1 - mu0)
  x_df <- as.data.frame(X)
  names(x_df) <- paste0("x", 1:p)
  data <- cbind(data.frame( y = y, z = z, ps = ps, mu0 = mu0, mu1 = mu1, mu = mu, hte = hte), x_df)
  list(data=data[1:n,], ate=ate)
}

# %%
#' @export
dgp <- function(params) {
  scenario <- params$scenario
  if (is.null(scenario)) {
    stop("Parameter 'scenario' is missing from the dgp configuration.")
  }
  scenario_dict <- list(
    "1a"         = mkdata_1a,
    "1b"         = mkdata_1b,
    "2a"         = mkdata_2a,
    "2a_omit_x3" = create_dgp_with_omitted_covariates(mkdata_2a, vars_to_omit = "x3"),
    "2b"         = mkdata_2b
  )
  if (!scenario %in% names(scenario_dict)) {
    stop(
      "Invalid scenario: '", scenario, "'. ",
      "Available scenarios are: ", paste(names(scenario_dict), collapse = ", ")
    )
  }
  dgpFunc <- scenario_dict[[scenario]]
  args_for_dgp <- params[names(params) != "scenario"]
  do.call(dgpFunc, args = args_for_dgp)
}
