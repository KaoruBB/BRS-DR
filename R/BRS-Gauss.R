#' Bayesian Regression Synthesis for Outcomes
#'
#' @description Performs Bayesian regression synthesis (BRS) for outcome variables.
#'
#' @param Y Numeric vector. Response variable (outcome)
#' @param X Numeric matrix. Covariate matrix (n × p). Each row is an observation, each column is a covariate
#' @param mF Numeric matrix. Base model prediction means (n × J).
#' @param vF Numeric matrix. Base model prediction variances (n × J).
#' @param m Integer. Number of neighbors in NNGP (default: 10)
#' @param mc Integer. Number of MCMC iterations (default: 2000)
#' @param burn Integer. Burn-in period (default: 500).
#'   Final posterior samples returned will be `mc - burn` samples
#' @param Phi.set Numeric vector (optional). Candidate values for spatial range parameters.
#'   If unspecified, automatically generated based on median distance in covariate matrix (length 10)
#' @param print Logical. Display MCMC iteration progress every 100 iterations (default: TRUE)
#' @param prediction Logical. Perform prediction on test data (default: FALSE).
#'   If TRUE, must specify `X_test`, `mF_test`, and `vF_test`
#' @param X_test Numeric matrix (optional). Test data covariate matrix (n_test × p)
#' @param mF_test Numeric matrix (optional). Test data base model prediction means (n_test × J)
#' @param vF_test Numeric matrix (optional). Test data base model prediction variances (n_test × J)
#' @param prior_var Numeric. The hyperparameter for the Inverse Gamma prior distributions 
#'   assigned to the variance parameters: the observation noise variance (\eqn{\sigma^2}) 
#'   and the NNGP process variance (\eqn{\tau_j^2}). 
#'   This value sets both the shape (\eqn{\alpha}) and scale (\eqn{\beta}) parameters 
#'   of the Inverse Gamma distribution, i.e., \eqn{IG(\text{prior\_var}, \text{prior\_var})}.
#'   Defaults to 1, which corresponds to \eqn{IG(1, 1)}, a weakly informative prior 
#'   with undefined mean and variance, ensuring the data likelihood dominates the posterior.
#' @param x_jitter Numeric. Standard deviation of Gaussian jitter to add to covariate matrix X (default: 0).
#'   When `x_jitter > 0`, adds `x_jitter * rnorm(n*p)` to X and X_test to prevent numerical singularity
#'   from duplicate covariate rows. Useful for reproducibility with older results that used manual jitter.
#'   Note: Introduces randomness; use `set.seed()` before calling for reproducibility
#'
#' @return List containing the following elements:
#'   \describe{
#'     \item{`beta`}{3D array (mc-burn) × n × J. Posterior samples of weight coefficients for each observation and model}
#'     \item{`phi`}{Numeric matrix (mc-burn) × J. Posterior samples of spatial range parameters for each model}
#'     \item{`tau`}{Numeric matrix (mc-burn) × J. Posterior samples of scale parameters for each model}
#'     \item{`sig`}{Numeric vector (mc-burn). Posterior samples of error standard deviation}
#'     \item{`reg`}{Numeric matrix (mc-burn) × n. Fitted values on training data (posterior samples)}
#'     \item{`pred`}{Numeric matrix (mc-burn) × n_test or NULL.
#'       Posterior samples of predictions on test data if `prediction=TRUE`, otherwise NULL}
#'   }
#'
#' @importFrom MASS mvrnorm
#' @importFrom MCMCpack rinvgamma
#' @export
BRS_Gauss <- function(Y, X, mF, vF, m=10, mc=2000, burn=500, Phi.set=NULL, print=T, prediction=F, X_test=NULL, mF_test=NULL, vF_test=NULL, prior_var=1, x_jitter=0){
  # preparation
  n <- length(Y)     # the number of sampled locations
  p <- dim(X)[2]
  
  if(x_jitter > 0){X <- X + x_jitter * matrix(rnorm(n*p), n, p)}
  MF <- cbind(1, mF)
  VF <- cbind(NA, vF)
  J <- dim(MF)[2] 
  tau_prior <- rep(prior_var, J)
  
  # correlation function 
  CF <- function(dist.mat, phi){ exp(-dist.mat/phi) } 
  
  # neighbor location for prognostic term 
  X_mm <- apply(X, 2, mean)
  X_ss <- apply(X, 2, sd)
  X <- t( (t(X) - X_mm)/X_ss )
  dd <- as.matrix( dist(X) )
  NN <- matrix(NA, n, m)
  for(i in 2:n){
    if(i<=m){  NN[i, 1:(i-1)] <- sort(order(dd[i,1:(i-1)]))  }
    if(i>m){   NN[i,] <- sort(order(dd[i,1:(i-1)])[1:m])  }
  }
  
  # set of children indices 
  In <- function(x, i){ i %in% x }
  UU <- list()
  for(i in 1:n){
    UU[[i]] <- (1:n)[apply(NN, 1, In, i=i)]
  }
  
  # set of spatial range parameters
  L <- length(Phi.set)
  if(is.null(Phi.set)){
    L <- 10
    Phi.range <- c(0, median(dist(X)))
    Phi.set <- seq(Phi.range[1], Phi.range[2], length=L+1)[-1]
  }
  
  # set of prior parameters in NNGP for each candidate value of Phi (treatment effect term)
  BB.set <- list()    # coefficient for neighbor locations
  FF.set <- list()    # conditional variance 
  for(l in 1:L){
    BB <- matrix(NA, n, m)
    FF <- c()
    FF[1] <- 1
    for(i in 2:n){
      if(i<=m){
        mat <- CF(as.matrix( dist(X[c(NN[i,1:(i-1)], i),])), Phi.set[l])
        C1 <- solve(mat[1:(i-1), 1:(i-1)])
        C2 <- mat[i, 1:(i-1)]
        FF[i] <- mat[i, i] - t(C2)%*%C1%*%C2   # conditional variance  
        BB[i,1:(i-1)] <- as.vector(C2%*%C1)   # coefficient for neighbour variables 
      }
      if(i>m){
        mat <- CF(as.matrix(dist(X[c(NN[i,], i),])), Phi.set[l])
        C1 <- solve(mat[1:m, 1:m])
        C2 <- mat[m+1, 1:m]
        FF[i] <- mat[m+1, m+1] - t(C2)%*%C1%*%C2   # conditional variance  
        BB[i,] <- as.vector(C2%*%C1)   # coefficient for neighbour variables 
      }
    }
    BB.set[[l]] <- BB
    FF.set[[l]] <- FF
  }
  
  # matrices/arrays to store posterior samples 
  Beta.pos <- array(NA, c(mc, n, J))    # model weight
  Phi.pos <- matrix(NA, mc, J)
  Tau.pos <- matrix(NA, mc, J)
  Sig.pos <- rep(NA, mc)
  Reg.pos <- matrix(NA, mc, n)
  
  # initial values
  Beta <- matrix(0, n, J)      # coefficients 
  Tau <- rep(1, J)     # scale parameters in NNGP
  Sig <- 1
  Phi.index <- rep(round(L/2), J)     # spatial ranges in NNGP
  TP <- MF     # true predictor 
  
  # MCMC iteration 
  BB <- array(NA, c(n, m, J))
  FF <- matrix(NA, n, J)
  for(r in 1:mc){
    # Beta (update centered model weight)
    for(k in 1:J){
      BB[,,k] <- BB.set[[Phi.index[k]]]
      FF[,k] <- FF.set[[Phi.index[k]]]
    }
    tFF <- t( Tau^2*t(FF) )
    for(i in 1:n){
      Us <- UU[[i]]
      if(length(Us)==0){ 
        V <- TP[i,]%*%t(TP[i,])/Sig^2 + diag(1/tFF[i,])
        prior.mean <- apply(na.omit(BB[i,,]*Beta[NN[i,],]), 2, sum) / tFF[i,] 
        pos.mean <- TP[i,]*Y[i]/Sig^2 + prior.mean
      }
      if(length(Us)>0){
        sNN <- matrix(NN[Us,], length(Us), m)     # set of parents ID including "i" (matrix object)
        prior.prec <- matrix(0, J, J)
        for(k in 1:J){
          prior.prec[k, k] <- 1/tFF[i, k] + sum( na.omit((BB[Us,,k]^2/tFF[Us, k])[sNN==i]) )
        }
        V <- TP[i,]%*%t(TP[i,])/Sig^2 + prior.prec
        length.Us <- length(Us)
        prior.mean <- c()
        for(k in 1:J){
          mBeta <- matrix(Beta[as.vector(sNN), k], length.Us, m)
          mBeta[sNN==i] <- 0
          mBeta[is.na(mBeta)] <- 0
          sBB <- BB[Us,,k]
          sBB[is.na(sBB)] <- 0
          bb <- na.omit( (t(sBB))[t(sNN)==i] )
          sBB[sNN==i] <- 0
          a <- Beta[Us, k] - apply(mBeta*sBB, 1, sum)
          prior.mean[k] <- sum(bb*a/tFF[Us,k])
        }
        prior.mean <- prior.mean + apply(na.omit(BB[i,,]*Beta[NN[i,],]), 2, sum) / tFF[i,] 
        pos.mean <- TP[i,]*Y[i]/Sig^2 + prior.mean
      }
      IV <- solve(V)
      Beta[i,] <- mvrnorm(1, IV%*%pos.mean, IV) 
    }
    Beta.pos[r,,] <- Beta
    
    # TP: Predictor (latent factor)
    for(j in 2:J){
      A <- 1/(Beta[,j]^2/Sig^2 + 1/VF[,j])
      resid <- Y - apply(as.matrix(TP[,-j]*Beta[,-j]), 1, sum)
      B <- Beta[,j]*resid/Sig^2 + MF[,j]/VF[,j]
      TP[,j] <- rnorm(n, A*B, sqrt(A))
    }
    
    # Sig
    resid <- Y - apply(TP*Beta, 1, sum)
    Sig <- sqrt( rinvgamma(1, prior_var+n/2, prior_var+sum(resid^2)/2) )
    Sig.pos[r] <- Sig
    
    # Tau 
    prior.Beta <- matrix(NA, n, J)
    for(k in 1:J){
      prior <- BB[,,k]*matrix(Beta[NN,k], n, m)
      prior[is.na(prior)] <- 0
      prior.Beta[,k] <- apply(prior, 1, sum)
    }
    ss <- apply((Beta - prior.Beta)^2/FF, 2, sum)
    Tau <- sqrt( rinvgamma(J, prior_var+n/2, prior_var+ss/2) )
    Tau.pos[r, ] <- Tau
    
    # Phi 
    for(k in 1:J){
      new.index <- Phi.index[k] + sample(c(1, -1), 1) 
      if(new.index<1){ new.index <- 1 }
      if(new.index>L){ new.index <- L }
      new.BB <- BB.set[[new.index]]
      new.FF <- FF.set[[new.index]]
      new.prior.Beta <- new.BB*matrix(Beta[NN,k], n, m)
      new.prior.Beta[is.na(new.prior.Beta)] <- 0
      new.prior.Beta <- apply(new.prior.Beta, 1, sum)
      L1 <- sum( dnorm(x=Beta[,k], mean=prior.Beta[,k], sd=Tau[k]*sqrt(FF[,k]), log=T) )
      L2 <- sum( dnorm(x=Beta[,k], mean=new.prior.Beta, sd=Tau[k]*sqrt(new.FF), log=T) )
      pp <- min(1, exp(L2-L1))
      if(runif(1)<pp){ Phi.index[k] <- new.index }
    }
    Phi.pos[r,] <- Phi.set[Phi.index]
    
    # fitted probability (in-sample)
    Reg.pos[r,] <- apply(TP*Beta, 1, sum) 
 
    # print
    if(print & round(r/100)==(r/100)){
      print(paste0("iteration=", r))
      print( apply(Beta.pos[1:r,,], 3, mean) )
    }
  }
  
  ## omit burn-in samples
  om <- 1:burn
  Beta.pos <- Beta.pos[-om,,]
  Phi.pos <- Phi.pos[-om,]
  Tau.pos <- Tau.pos[-om,]
  Sig.pos <- Sig.pos[-om]
  Reg.pos <- Reg.pos[-om,]
  
  ## Prediction 
  if(prediction){
    MC <- mc - burn
    MF_test <- cbind(1, mF_test)
    VF_test <- cbind(NA, vF_test)
    tau2.pos <- Tau.pos^2

    if(x_jitter > 0){X_test <- X_test + x_jitter * matrix(rnorm(nrow(X_test)*ncol(X_test)), nrow(X_test), ncol(X_test))}
    X_test <- t((t(X_test)-X_mm)/X_ss)
    n_test <- dim(X_test)[1]
    Pred.pos <- matrix(NA, MC, n_test)
    for(i in 1:n_test){
      dd <- sqrt( apply((X_test[i,] - t(X))^2, 2, sum) )
      NN <- sort(order(dd)[1:m]) 
      dd2 <- as.matrix(dist(X[NN,]))
      dd3 <- sqrt( apply((X_test[i,] - t(X[NN,]))^2, 2, sum) )
      fBeta <- matrix(NA, MC, J)
      for(k in 1:J){
        for(r in 1:MC){
          C1 <- solve( tau2.pos[r,k]*exp(-dd2/Phi.pos[r,k]) )
          C2 <- tau2.pos[r,k]*exp(-dd3/Phi.pos[r,k])
          fFF <- tau2.pos[r,k] - t(C2)%*%C1%*%C2   
          fBB <- as.vector(C2%*%C1) 
          mm <- sum( fBB*Beta.pos[r, NN, k] )
          fBeta[r,k] <- rnorm(1, mm, sqrt(fFF)) 
        }
      }
      FP_test <- rep(1, MC)
      for(j in 2:J){
        FP_test <- cbind(FP_test, rnorm(MC, MF_test[i,j], sqrt(VF_test[i,j])))
      }
      Pred.pos[,i] <- apply(fBeta*FP_test, 1, sum) + Sig.pos*rnorm(MC) 
    }
  }
  
  ## Summary
  if(prediction==F){ Pred.pos <- NULL }
  result <- list(beta=Beta.pos, phi=Phi.pos, tau=Tau.pos, sig=Sig.pos, pred=Pred.pos, reg=Reg.pos)
  return(result)
}
