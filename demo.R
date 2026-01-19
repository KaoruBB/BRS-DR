# %%
# Simulation 1-A: One-shot run 

# %%
## load libraries

# %%
suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(gam)
  library(MCMCpack)
  library(simpleboot)
  library(boot)
  library(pgdraw)
})

# %%
for(f in c("R/data-generation.R", "R/base-models.R", "R/BRS-Gauss.R", "R/BRS-bin.R")) source(f)

# %%
## generate data

# %%
set.seed(42)

# %%
n <- 200 # sample size
p <- 4 # number of covariates
noise_sd <- 1 # The standard deviation of the Gaussian noise added to the outcome variable
scenario <- '1a'
cfg_dfp <- list('scenario' = scenario, 'n' = n, 'p' = p, 'noise_sd' = noise_sd)

# %%
dgps <- dgp(cfg_dfp)

# %%
data <- dgps$data
head(data)

# %%
true_ate <- dgps$ate
true_ate

# %%
Y <- data$y
Z <- data$z
X <- as.matrix(dplyr::select(data, starts_with("x")))

# %%
## propensity score modeling

# %%
### candidate models fitting

# %%
boot_size <- 100   # bootstrap samples
f1.boot <- matrix(NA, boot_size, n)
f2.boot <- matrix(NA, boot_size, n)
f3.boot <- matrix(NA, boot_size, n)
bic1.boot <- c()
bic2.boot <- c()
bic3.boot <- c()
aic1.boot <- c()
aic2.boot <- c()
aic3.boot <- c()

for(b in 1:boot_size){
  weights <- n*as.vector(rdirichlet(1, rep(1, n)))

  # Prediction 1: GLM with linear terms
  fit1 <- glm_fit(data, 'z', weights=weights, family='binomial')
  f1.boot[b,] <- fit1$pred
  bic1.boot[b] <- fit1$bic
  aic1.boot[b] <- fit1$aic

  # Prediction 2: GLM with quadratic terms
  fit2 <- qr_glm_fit(data, 'z', weights=weights, family='binomial')
  f2.boot[b,] <- fit2$pred
  bic2.boot[b] <- fit2$bic
  aic2.boot[b] <- fit2$aic

  # Prediction 3: GAM
  fit3 <- suppressWarnings(gam_fit(data, 'z', weights=weights, family='binomial'))
  f3.boot[b,] <- fit3$pred
  bic3.boot[b] <- fit3$bic
  aic3.boot[b] <- fit3$aic
}

# %%
bic_boots <- list(bic1.boot, bic2.boot, bic3.boot)
bics <- purrr::map_dbl(bic_boots, mean)
bics

# %%
aic_boots <- list(aic1.boot, aic2.boot, aic3.boot)
aics <- purrr::map_dbl(aic_boots, mean)
aics

# %%
f_boots <- list(f1.boot, f2.boot, f3.boot)
preds_logit_ps <- purrr::map(f_boots, function(fb) apply(fb, 2, mean))
preds_ps <- purrr::map(preds_logit_ps, logistic)

# %%
vars_ps <- purrr::map(f_boots, function(fb) apply(fb, 2, var))

# %%
### simple average
preds_ps_sa <- apply(do.call(cbind, preds_ps), 1, mean)
head(preds_ps_sa)

# %%
### BMA
.ic_averaging <- function(preds, ics){
  weights <- purrr::map_dbl(ics, ~ exp((-0.5*.x)-max(-0.5*ics)) / sum(exp((-0.5*ics)-max(-0.5*ics))))
  apply(t(do.call(cbind, preds))*weights, 2, sum)
}

# %%
preds_ps_bma <- .ic_averaging(preds_ps, bics)
head(preds_ps_bma)

# %%
### SAIC
preds_ps_saic <- .ic_averaging(preds_ps, aics)
head(preds_ps_saic)

# %%
###  BRS
mc <- 2000
burn <- 500
m <- 10
mF <- do.call(cbind, preds_logit_ps)
vF <- do.call(cbind, vars_ps)
res_brs_ps <- BRS_bin(Y=Z, X=X, mF=mF, vF=vF, mc=mc, burn=burn, m=m, print=T)

# %%
preds_ps_brs <- apply(res_brs_ps$prob, 2, mean)
head(preds_ps_brs)

# %%
## Outcome modeling

# %%
Y_tre <- Y[Z==1]
Y_con <- Y[Z==0]
X_tre <- X[Z==1, ]
X_con <- X[Z==0, ]
data_tre <- data[Z==1, ]
data_con <- data[Z==0, ]

# %%
### candidate models fitting

# %%
fit1_tre <- glm_fit(data_tre, 'y', data_pred=data)
fit1_con <- glm_fit(data_con, 'y', data_pred=data)

# %%
fit2_tre <- qr_glm_fit(data_tre, 'y', data_pred=data)
fit2_con <- qr_glm_fit(data_con, 'y', data_pred=data)

# %%
fit3_tre <- gam_fit(data_tre, 'y', data_pred=data)
fit3_con <- gam_fit(data_con, 'y', data_pred=data)

# %%
fits_tre <- list(fit1_tre, fit2_tre, fit3_tre)
preds_tre <- purrr::map(fits_tre, ~ .x$pred)
mF_tre <- do.call(cbind, preds_tre)
vF_tre <- do.call(cbind, purrr::map(fits_tre, ~ .x$var_pred))

fits_con <- list(fit1_con, fit2_con, fit3_con)
preds_con <- purrr::map(fits_con, ~ .x$pred)
mF_con <- do.call(cbind, preds_con)
vF_con <- do.call(cbind, purrr::map(fits_con, ~ .x$var_pred))   

# %%
### simple average
preds_mu1_sa <- apply(mF_tre, 1, mean)
preds_mu0_sa <- apply(mF_con, 1, mean)

# %%
### BMA
bics_tre <- purrr::map_dbl(fits_tre, ~ .x$bic)
bics_con <- purrr::map_dbl(fits_con, ~ .x$bic)

preds_mu1_bma <- .ic_averaging(preds_tre, bics_tre)
preds_mu0_bma <- .ic_averaging(preds_con, bics_con)

# %%
### SAIC
aics_tre <- purrr::map_dbl(fits_tre, ~ .x$aic)
preds_mu1_saic <- .ic_averaging(preds_tre, aics_tre)
aics_con <- purrr::map_dbl(fits_con, ~ .x$aic)
preds_mu0_saic <- .ic_averaging(preds_con, aics_con)

# %%
### BRS
#### treatment group
res_brs_tre <- BRS_Gauss(
  Y=Y_tre,
  X=X_tre,
  mF=mF_tre[Z==1,], vF=vF_tre[Z==1,], mc=mc, burn=burn,
  m=m, prediction=T, X_test=X_con, mF_test=mF_tre[Z==0,], vF_test=vF_tre[Z==0,], print=T,
)
preds_mu1_brs <- c()
preds_mu1_brs[Z==1] <- apply(res_brs_tre$reg, 2, mean)
preds_mu1_brs[Z==0] <- apply(res_brs_tre$pred, 2, mean)

# %%
#### control group
res_brs_con <- BRS_Gauss(
  Y=Y_con, X=X_con,
  mF=mF_con[Z==0,], vF=vF_con[Z==0,], mc=mc, burn=burn,
  m=m, prediction=T, X_test=X_tre, mF_test=mF_con[Z==1,], vF_test=vF_con[Z==1,], print=T
)
preds_mu0_brs <- c()
preds_mu0_brs[Z==0] <- apply(res_brs_con$reg, 2, mean)
preds_mu0_brs[Z==1] <- apply(res_brs_con$pred, 2, mean)

# %%
## Douby Robust Estimation of ATE

# %%
.get_dr_est <- function(Y, Z, ps, reg_tre, reg_con){
  n <- length(Y)
  e1 <- Y*Z/ps + (1-Z/ps)*reg_tre
  e0 <- Y*(1-Z)/(1-ps) + (1-(1-Z)/(1-ps))*reg_con
  diff <- e1-e0
  est <- mean(diff)
  boot.out <- one.boot(diff, mean, R=10000)
  ci <- boot.ci(boot.out, conf = 0.95, type="bca")$bca[4:5]
  se <- sd(boot.out$t)
  return(list(est=est, ci=ci, se=se))
}

# %%
methods <- list(
  list(name = "GLM",  ps = unlist(preds_ps[1]), mu_tre = fit1_tre$pred, mu_con = fit1_con$pred),
  list(name = "GQM",  ps = unlist(preds_ps[2]), mu_tre = fit2_tre$pred, mu_con = fit2_con$pred),
  list(name = "GAM",  ps = unlist(preds_ps[3]), mu_tre = fit3_tre$pred, mu_con = fit3_con$pred),
  list(name = "SA",   ps = preds_ps_sa,         mu_tre = preds_mu1_sa, mu_con = preds_mu0_sa),
  list(name = "SAIC", ps = preds_ps_saic,       mu_tre = preds_mu1_saic, mu_con = preds_mu0_saic),
  list(name = "BMA",  ps = preds_ps_bma,        mu_tre = preds_mu1_bma, mu_con = preds_mu0_bma)
)

dr_results <- lapply(methods, function(m) {
  res <- .get_dr_est(Y, Z, m$ps, m$mu_tre, m$mu_con)
  data.frame( method = m$name, est = res$est, se = res$se, ci_lower = res$ci[1], ci_upper = res$ci[2])
})

dr_df <- do.call(rbind, dr_results)
rownames(dr_df) <- NULL
print(dr_df)

# %%
.dr_randomized <- function(y, z, ps, mu0, mu1, w){
  e1 <- y*z/ps + (1-z/ps)*mu1
  e0 <- y*(1-z)/(1-ps) + (1-(1-z)/(1-ps))*mu0
  mean(w*(e1-e0))
}

# %%
### DR-posterior
mc_eff <- mc - burn
post_mu1 <- post_mu0 <- matrix(NA, mc_eff, n)

post_mu1[,Z==1] <- res_brs_tre$reg
post_mu1[,Z==0] <- res_brs_tre$pred
post_mu0[,Z==0] <- res_brs_con$reg
post_mu0[,Z==1] <- res_brs_con$pred
post_ps <- res_brs_ps$prob

post_ate <- c()
for(k in 1:mc_eff){
  w <- as.vector(n*rdirichlet(1, rep(1,n)))
  post_ate[k] <- .dr_randomized(Y, Z, post_ps[k,], post_mu0[k,], post_mu1[k,], w=w)
}
ate_brs <- mean(post_ate, na.rm=TRUE)
ci_brs <- quantile(post_ate, prob=c(0.025, 0.975), na.rm=TRUE)
se_brs <- sd(post_ate, na.rm=TRUE)

# %%
dr_df <- rbind(
    dr_df,
    data.frame( method = "BRS-DR", est = ate_brs, se = se_brs, ci_lower = ci_brs[1], ci_upper = ci_brs[2])   
)
rownames(dr_df) <- NULL
print(dr_df)
