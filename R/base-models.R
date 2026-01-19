## base model functions

## helpers
# %%
.get_x <- function(d) dplyr::select(d, dplyr::starts_with("x"))
.clip_prob <- function(p, eps = 1e-15) pmin(1 - eps, pmax(eps, p))
.clip_logit <- function(logit_vals, max_abs = 10) pmax(-max_abs, pmin(max_abs, logit_vals)) # logit(10) ≈ 0.99995、logit(-10) ≈ 0.00005
.ret <- function(fit, pred, var_pred = NULL, aic = NA_real_, bic = NA_real_, scale = c("identity", "logit"), preds_posterior=NULL) {
  scale <- match.arg(scale)
  list(
    fit = fit,
    pred = as.numeric(pred),
    var_pred = if (is.null(var_pred)) NULL else as.numeric(var_pred),
    aic = aic,
    bic = bic,
    scale = scale,
    preds_posterior = preds_posterior
  )
}

## Estimator functions
# %%
#' Fit GLM and Return Standardized Predictions
#' @description Fits a generalized linear model using all columns starting with "x" as predictors.
#' For binomial family, returns predictions on link (logit) scale with var_pred = NULL.
#' For Gaussian family, returns predictions on response scale with replicated variance estimate.
#' @param data_fit Training data frame with columns starting with "x" and target variable
#' @param obj_var Name of the outcome variable (e.g., "y" or "z")
#' @param data_pred Prediction data frame. Defaults to data_fit if not specified
#' @param formula Model formula. Auto-generated as "obj_var ~ x1 + x2 + ..." if NULL
#' @param ... Additional arguments passed to stats::glm (e.g., family = binomial())
#' @return List with elements: fit, pred, var_pred, aic, bic, scale
#' @export
glm_fit <- function(data_fit, obj_var, data_pred = NULL, formula = NULL, ...) {
  if (is.null(data_pred)) data_pred <- data_fit
  if (is.null(formula)) {
    x_vars <- names(data_fit)[starts_with("x", vars = names(data_fit))]
    formula <- paste0(obj_var, " ~ ", paste(x_vars, collapse = " + "))
  }
  if (lgr::lgr$threshold >= 600) { # trace
    lgr::lgr$trace("Generated formula for glm_fit: %s", formula)
    fit <- glm(as.formula(formula), data = data_fit, ...)
  } else {
    fit <- suppressWarnings(glm(as.formula(formula), data = data_fit, ...))
  }
  fam <- fit$family$family
  type <- if (identical(fam, "binomial")) "link" else "response"
  pred <- predict(fit, newdata = data_pred, type = type)
  aic <- AIC(fit)
  bic <- BIC(fit)
  if (identical(fam, "binomial")) {
    return(.ret(fit, pred, NULL, aic, bic, "logit"))
  }
  var_scalar <- summary(fit)$dispersion
  var_pred <- if (is.na(var_scalar) || length(var_scalar) == 0) NULL else rep(var_scalar, nrow(data_pred))
  .ret(fit, pred, var_pred, aic, bic, "identity")
}

# %%
#' Fit GLM with Quadratic Terms
#' @description Adds quadratic terms I(x^2) for continuous variables before fitting GLM.
#' Otherwise behaves identically to glm_fit.
#' @param data_fit Training data frame
#' @param obj_var Name of the outcome variable
#' @param data_pred Prediction data frame. Defaults to data_fit if not specified
#' @param formula Model formula. Auto-generated with quadratic terms if NULL
#' @param ... Additional arguments passed to stats::glm
#' @return List with elements: fit, pred, var_pred, aic, bic, scale
#' @export
qr_glm_fit <- function(data_fit, obj_var, data_pred = NULL, formula = NULL, ...) {
  if (is.null(formula)) {
    x_vars <- names(data_fit)[starts_with("x", vars = names(data_fit))]
    x_nunique <- purrr::map_int(data_fit[x_vars], ~length(unique(.)))
    x_cont_names <- x_vars[x_nunique > 3]
    x_cate_names <- x_vars[x_nunique <= 3]
    qr_terms <- paste0("I(", x_cont_names, "^2)")
    all_terms <- c(qr_terms, x_cate_names)
    formula <- paste0(obj_var, " ~ ", paste(all_terms, collapse = " + "))
  }
  lgr::lgr$trace("Generated formula for qr_glm_fit: %s", formula)
  glm_fit(data_fit = data_fit, obj_var = obj_var, data_pred = data_pred, formula = formula, ...)
}

# %%
#' Fit GAM with Automatic Smoothing
#' @description Automatically generates GAM formula with smoothing splines s(x) for continuous variables.
#' For binomial family, returns predictions on logit scale. For Gaussian, returns response scale.
#' @param data_fit Training data frame
#' @param obj_var Name of the outcome variable
#' @param data_pred Prediction data frame. Defaults to data_fit if not specified
#' @param formula Model formula. Auto-generated with smooth terms if NULL
#' @param ... Additional arguments passed to gam::gam
#' @return List with elements: fit, pred, var_pred, aic, bic, scale
#' @importFrom gam gam s
#' @export
gam_fit <- function(data_fit, obj_var, data_pred = NULL, formula = NULL, ...) {
  if (is.null(data_pred)) data_pred <- data_fit
  if (is.null(formula)) {
    x_vars <- names(data_fit)[starts_with("x", vars = names(data_fit))]
    x_nunique <- purrr::map_int(data_fit[x_vars], ~length(unique(.)))
    x_cont_names <- x_vars[x_nunique > 3]
    x_cate_names <- x_vars[x_nunique <= 3]
    gam_terms <- paste0("s(", x_cont_names, ")")
    all_terms <- c(gam_terms, x_cate_names)
    formula <- paste0(obj_var, " ~ ", paste(all_terms, collapse = " + "))
  }
  lgr::lgr$trace("Generated formula for gam_fit: %s", formula)
  fit <- gam::gam(as.formula(formula), data = data_fit, ...)
  fam <- fit$family$family
  type <- if (identical(fam, "binomial")) "link" else "response"
  pred <- predict(fit, newdata = data_pred, type = type)
  aic <- AIC(fit)
  bic <- BIC(fit)
  
  if (identical(fam, "binomial")) {
    return(.ret(fit, pred, NULL, aic, bic, "logit"))
  }
  
  var_scalar <- tryCatch(summary(fit)$dispersion, error = function(e) NA_real_)
  var_pred <- if (is.na(var_scalar)) NULL else rep(var_scalar, nrow(data_pred))
  .ret(fit, pred, var_pred, aic, bic, "identity")
}

# %%
#' Sparse Linear Model using Lasso Regularization
#' @description Performs Lasso variable selection and refits GLM with selected variables only.
#' @param data_fit Training data frame
#' @param obj_var Name of the outcome variable
#' @param data_pred Prediction data frame. Defaults to data_fit if not specified
#' @param alpha glmnet alpha parameter (default 1 = Lasso)
#' @param ... Additional arguments passed to glmnet::cv.glmnet
#' @return List with elements: fit, pred, var_pred, aic, bic, scale
#' @importFrom glmnet cv.glmnet glmnet
#' @export
sparse_lm_fit <- function(data_fit, obj_var, data_pred = NULL, alpha = 1, ...) {
  if (is.null(data_pred)) data_pred <- data_fit
  x_vars <- names(data_fit)[starts_with("x", vars = names(data_fit))]
  X <- as.matrix(data_fit[, x_vars])
  y <- data_fit[[obj_var]]
  
  # Cross-validation for optimal lambda
  cv_fit <- glmnet::cv.glmnet(X, y, alpha = alpha, ...)
  opt_lambda <- cv_fit$lambda.1se
  
  # Fit with optimal lambda
  lasso_fit <- glmnet::glmnet(X, y, alpha = alpha, lambda = opt_lambda, ...)
  
  # Extract selected variables
  beta_coefs <- as.vector(lasso_fit$beta[, 1])
  selected_vars <- x_vars[beta_coefs != 0]
  
  # Refit with selected variables using GLM
  if (length(selected_vars) == 0) {
    formula <- paste0(obj_var, " ~ 1")
  } else {
    formula <- paste0(obj_var, " ~ ", paste(selected_vars, collapse = " + "))
  }
  lgr::lgr$trace("Refitting GLM with selected variables: %s", formula)
  fit <- glm(as.formula(formula), data = data_fit, ...)
  
  # Prediction
  fam <- fit$family$family
  type <- if (identical(fam, "binomial")) "link" else "response"
  pred <- predict(fit, newdata = data_pred, type = type)
  aic <- AIC(fit)
  bic <- BIC(fit)
  
  if (identical(fam, "binomial")) {
    pred <- .clip_logit(pred)
    return(.ret(fit, pred, NULL, aic, bic, "logit"))
  }
  
  var_scalar <- tryCatch(summary(fit)$dispersion, error = function(e) NA_real_)
  var_pred <- if (is.na(var_scalar)) NULL else rep(var_scalar, nrow(data_pred))
  .ret(fit, pred, var_pred, aic, bic, "identity")
}

# %%
#' Sparse Quadratic Model using Lasso Regularization
#' @description Adds quadratic terms for continuous variables, performs Lasso selection, and refits GLM.
#' @param data_fit Training data frame
#' @param obj_var Name of the outcome variable
#' @param data_pred Prediction data frame. Defaults to data_fit if not specified
#' @param alpha glmnet alpha parameter (default 1 = Lasso)
#' @param ... Additional arguments passed to glmnet::cv.glmnet
#' @return List with elements: fit, pred, var_pred, aic, bic, scale
#' @importFrom glmnet cv.glmnet glmnet
#' @export
sparse_qr_fit <- function(data_fit, obj_var, data_pred = NULL, alpha = 1, ...) {
  if (is.null(data_pred)) data_pred <- data_fit
  
  x_vars <- names(data_fit)[starts_with("x", vars = names(data_fit))]
  x_nunique <- purrr::map_int(data_fit[x_vars], ~length(unique(.)))
  x_cont_names <- x_vars[x_nunique > 3]
  x_cate_names <- x_vars[x_nunique <= 3]
  
  # Create design matrix with quadratic terms for continuous variables
  X_base <- data_fit[, x_vars]
  X_quad <- data.frame(X_base[, x_cate_names, drop = FALSE])
  
  # Add quadratic terms for continuous variables
  for (var in x_cont_names) {
    quad_name <- paste0("I(", var, "^2)")
    X_quad[[quad_name]] <- data_fit[[var]]^2
  }
  
  X <- as.matrix(X_quad)
  y <- data_fit[[obj_var]]
  
  # Cross-validation for optimal lambda with more conservative choice
  cv_fit <- glmnet::cv.glmnet(X, y, alpha = alpha, ...)
  # Use lambda.1se for more regularization to prevent extreme predictions
  opt_lambda <- cv_fit$lambda.1se
  
  # Fit with optimal lambda
  lasso_fit <- glmnet::glmnet(X, y, alpha = alpha, lambda = opt_lambda, ...)
  
  # Extract selected variables
  beta_coefs <- as.vector(lasso_fit$beta[, 1])
  selected_vars <- colnames(X)[beta_coefs != 0]
  
  # Refit with selected variables using GLM
  if (length(selected_vars) == 0) {
    formula <- paste0(obj_var, " ~ 1")
  } else {
    formula <- paste0(obj_var, " ~ ", paste(selected_vars, collapse = " + "))
  }
  lgr::lgr$trace("Refitting QR GLM with selected variables: %s", formula)
  
  fit <- glm(as.formula(formula), data = data_fit, ...)
  fam <- fit$family$family
  type <- if (identical(fam, "binomial")) "link" else "response"
  pred <- predict(fit, newdata = data_pred, type = type)
  aic <- AIC(fit); bic <- BIC(fit)

  if (identical(fam, "binomial")) {
    pred <- .clip_logit(pred)
    return(.ret(fit, pred, NULL, aic, bic, "logit"))
  }

  var_scalar <- summary(fit)$dispersion
  var_pred <- rep(var_scalar, nrow(data_pred))
  .ret(fit, pred, var_pred, aic, bic, "identity")
}

# %%
#' Sparse GAM using sparseGAM Package
#' @description Performs variable selection using sparse GAM and refits with selected variables.
#' Includes retry logic for handling non-finite variance predictions.
#' @param data_fit Training data frame
#' @param obj_var Name of the outcome variable
#' @param data_pred Prediction data frame. Defaults to data_fit if not specified
#' @param retry_seed Seed for retries when numerical issues occur (default: 42)
#' @param max_attempts Maximum retry attempts (default: 10)
#' @param ... Additional arguments passed to sparseGAM::cv.SFGAM
#' @return List with elements: fit, pred, var_pred, aic, bic, scale
#' @importFrom sparseGAM cv.SFGAM SFGAM
#' @importFrom gam gam s
#' @export
sparse_gam_fit <- function(data_fit, obj_var, data_pred = NULL, retry_seed = 42, max_attempts = 10, ...) {
  if (is.null(data_pred)) data_pred <- data_fit
  
  # Helper function to execute the sparse GAM logic
  .execute_sparse_gam <- function() {
    x_vars <- names(data_fit)[starts_with("x", vars = names(data_fit))]
    x_nunique <- purrr::map_int(data_fit[x_vars], ~length(unique(.)))
    x_cont_names <- x_vars[x_nunique > 3]
    
    X <- data_fit[, x_vars]
    y <- data_fit[[obj_var]]
    
    # Sparse GAM with cross-validation
    cv_result <- sparseGAM::cv.SFGAM(y = y, X = X)
    opt_lambda <- cv_result$lambda.min
    
    # Fit sparse GAM with optimal lambda
    sgam_fit <- sparseGAM::SFGAM(y = y, X = X, lambda = opt_lambda)
    
    # Extract selected variables
    selected_idx <- as.vector(sgam_fit$classifications) != 0
    selected_vars <- x_vars[selected_idx]
    
    # Build formula for refitting with GAM
    if (length(selected_vars) == 0) {
      formula <- paste0(obj_var, " ~ 1")
    } else {
      terms <- purrr::map_chr(selected_vars, function(var) {
        if (var %in% x_cont_names) {
          paste0("s(", var, ")")
        } else {
          var
        }
      })
      formula <- paste0(obj_var, " ~ ", paste(terms, collapse = " + "))
    }
    lgr::lgr$trace("Refitting GAM with selected variables: %s", formula)
    
    # Refit with GAM
    fit <- gam::gam(as.formula(formula), data = data_fit, ...)
    
    # Prediction
    fam <- fit$family$family
    type <- if (identical(fam, "binomial")) "link" else "response"
    pred <- predict(fit, newdata = data_pred, type = type)
    aic <- AIC(fit)
    bic <- BIC(fit)
    
    if (identical(fam, "binomial")) {
      pred <- .clip_logit(pred)
      return(.ret(fit, pred, NULL, aic, bic, "logit"))
    }
    
    var_scalar <- tryCatch(summary(fit)$dispersion, error = function(e) NA_real_)
    var_pred <- if (is.na(var_scalar)) NULL else rep(var_scalar, nrow(data_pred))
    .ret(fit, pred, var_pred, aic, bic, "identity")
  }
  
  is_problematic <- function(res) {
    !is.null(res$var_pred) && any(!is.finite(res$var_pred))
  }
  
  # First attempt without fixed seed
  result <- .execute_sparse_gam()
  if (!is_problematic(result)) {
    return(result)
  }
  
  lgr::lgr$warn("sparse_gam_fit: Non-finite variance predictions detected; starting seeded retries.")
  
  seed_list <- retry_seed + seq_len(max_attempts) - 1L
  for (i in seq_along(seed_list)) {
    s <- seed_list[i]
    lgr::lgr$warn("sparse_gam_fit: Retry %d/%d with seed %d", i, length(seed_list), s)
    result_try <- with_seed(.execute_sparse_gam, s)
    if (!is_problematic(result_try)) {
      lgr::lgr$info("sparse_gam_fit: Finite variance predictions obtained with seed %d on retry %d.", s, i)
      return(result_try)
    }
    lgr::lgr$warn("sparse_gam_fit: Non-finite variance predictions persist with seed %d.", s)
  }
  
  lgr::lgr$warn("sparse_gam_fit: Returning last result after %d retries; variance still non-finite.", length(seed_list))
  result
}

# %%
#' BART for Binary Outcomes (pbart wrapper)
#' @description Fits probit BART and transforms predictions to logit scale using delta method.
#' Returns predictions and variances on the link (logit) scale.
#' @param data_fit Training data frame
#' @param obj_var Name of the binary outcome variable
#' @param ... Additional arguments passed to BART::pbart
#' @return List with elements: fit, pred, var_pred, aic, bic, scale (scale = "logit")
#' @importFrom BART pbart
#' @export
pbart_fit <- function(data_fit, obj_var, ...) {
  x_train <- .get_x(data_fit)
  z_train <- data_fit[[obj_var]]
  dots <- list(...)
  args <- c(list(x.train = x_train, y.train = z_train), dots)
  if (lgr::lgr$threshold >= 600) { # trace
    fit <-  do.call(BART::pbart, args)
  } else {
    tmp_out <- capture.output({ fit <- do.call(BART::pbart, args) }, type = "output")
  }
  mean_prob <- as.numeric(fit$prob.train.mean)
  var_prob  <- apply(fit$prob.train, 2, stats::var)
  ## pred <- qlogis(.clip_prob(mean_prob))
  pred <- qlogis(mean_prob)
  var_pred_logit <- var_prob / (mean_prob * (1 - mean_prob))^2
  .ret(fit, pred, var_pred_logit, NA_real_, NA_real_, "logit", preds_posterior = fit$prob.train)
}

# %%
#' BART for Continuous Outcomes (wbart wrapper)
#' @description Fits BART for continuous outcomes and computes posterior mean and variance.
#' Returns predictions on response scale.
#' @param data_fit Training data frame
#' @param obj_var Name of the continuous outcome variable
#' @param data_pred Prediction data frame. Defaults to data_fit if not specified
#' @param ... Additional arguments passed to BART::wbart
#' @return List with elements: fit, pred, var_pred, aic, bic, scale (scale = "identity")
#' @importFrom BART wbart
#' @export
wbart_fit <- function(data_fit, obj_var, data_pred = NULL, ...) {
  if (is.null(data_pred)) data_pred <- data_fit
  x_train <- .get_x(data_fit)
  y_train <- data_fit[[obj_var]]

  if (lgr::lgr$threshold >= 600) { # trace
    fit <-  do.call(BART::wbart, list(x.train = x_train, y.train = y_train, ...))
    pred_samples <- predict(fit, newdata = .get_x(data_pred))
  } else {
    tmp_out <- capture.output({
      fit <- do.call(BART::wbart, list(x.train = x_train, y.train = y_train, ...))
      pred_samples <- predict(fit, newdata = .get_x(data_pred))
    }, type = "output")
  }

  pred <- apply(pred_samples, 2, mean)
  var_pred <- apply(pred_samples, 2, stats::var)
  .ret(fit, pred, var_pred, NA_real_, NA_real_, "identity", preds_posterior = pred_samples)
}
