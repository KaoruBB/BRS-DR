#' Bayesian Regression Synthesis for Binary variables
#'
#' @description Performs Bayesian regression synthesis (BRS) for binary variables.
#'
#' @param Y Numeric vector. Binary response variable (0 or 1)
#' @param X Numeric matrix. Covariate matrix (n × p). Each row is an observation, each column is a covariate
#' @param mF Numeric matrix. Base model prediction means on logit scale / linear predictor scale (n × J).
#' @param vF Numeric matrix. Base model prediction variances (n × J).
#' @param m Integer. Number of neighbors in NNGP (default: 10)
#' @param mc Integer. Number of MCMC iterations (default: 2000)
#' @param burn Integer. Burn-in period (default: 500).
#'   Final posterior samples returned will be `mc - burn` samples
#' @param Phi.set Numeric vector (optional). Candidate values for spatial range parameters.
#'   If unspecified, automatically generated based on median distance in covariate matrix (length 15)
#' @param var_prior Numeric vector of length 2. Hyperparameters for the Inverse Gamma prior 
#'   assigned to the NNGP process variance (\eqn{\tau_j^2}).
#'   \itemize{
#'     \item \code{var_prior[1]}: The shape parameter (\eqn{\alpha}) used when only a single model is fitted ($J=1$). 
#'           Defaults to 50, providing a highly informative prior to prevent overfitting in single-model cases.
#'     \item \code{var_prior[2]}: The scale parameter (\eqn{\beta}) used in all cases, 
#'           AND the shape parameter (\eqn{\alpha}) used when synthesizing multiple models ($J > 1$). 
#'           Defaults to 1.
#'   }
#'   For ensemble estimation ($J > 1$), the default \code{c(50, 1)} implies \eqn{\tau_j^2 \sim IG(1, 1)}, 
#'   a weakly informative prior allowing for flexible spatial weights.
#' @param print Logical. Display MCMC progress every 10% of iterations (default: TRUE)
#' @param x_jitter Numeric. Standard deviation of Gaussian jitter to add to covariate matrix X (default: 0.01).
#'   When `x_jitter > 0`, adds `x_jitter * rnorm(n*p)` to X to prevent numerical singularity
#'   from duplicate covariate rows. Note: Introduces randomness; use `set.seed()` before calling for reproducibility
#'
#' @return List containing the following elements:
#'   \describe{
#'     \item{`beta`}{3D array (mc-burn) × n × J. Posterior samples of weight coefficients for each observation and model}
#'     \item{`phi`}{Numeric matrix (mc-burn) × J. Posterior samples of spatial range parameters for each model}
#'     \item{`tau`}{Numeric matrix (mc-burn) × J. Posterior samples of scale parameters for each model}
#'     \item{`prob`}{Numeric matrix (mc-burn) × n. Fitted probabilities on training data (posterior samples)}
#'   }
#'
#' @importFrom pgdraw pgdraw
#' @importFrom MASS mvrnorm
#' @importFrom MCMCpack rinvgamma
#' @export
BRS_bin <- function(Y, X, mF, vF, m=10, mc=2000, burn=500, Phi.set=NULL, var_prior=c(50, 1), print=T, x_jitter=0.01){
  # preparation
  n <- length(Y)     # the number of sampled locations
  MF <- cbind(1, mF)
  VF <- cbind(NA, vF)
  J <- dim(MF)[2] 
  #Beta_center <- c(0, rep(1/(J-1), J-1))
  Beta_center <- c(0, rep(0, J-1))
  logit <- function(x){ 1/(1+exp(-x)) }
  beta_limit <- 1.5
  
  # correlation function 
  CF <- function(dist.mat, phi){ exp(-dist.mat/phi) }   
  
  # neighbor location 
  # Apply jitter to X if requested (before standardization)
  if(x_jitter > 0){X <- X + x_jitter * rnorm(prod(dim(X)))}
  X_mm <- apply(X, 2, mean)
  X_ss <- apply(X, 2, sd)
  X <- t( (t(X) - X_mm)/X_ss )
  dd <- as.matrix( dist(X) )
  NN <- matrix(NA, n, m)
  for(i in 2:n){
    if(i<=m){  NN[i, 1:(i-1)] <- sort(order(dd[i,1:(i-1)]))  }
    if(i>m){   NN[i,] <- sort(order(dd[i,1:(i-1)])[1:m])  }
  }
  
  # set of parents indices 
  In <- function(x, i){ i %in% x }
  UU <- list()
  for(i in 1:n){
    UU[[i]] <- (1:n)[apply(NN, 1, In, i=i)]
  }
  
  # set of range parameters
  L <- length(Phi.set)
  if(is.null(Phi.set)){
    L <- 15
    Phi.range <- c(0, 0.5*median(dd))
    Phi.set <- seq(Phi.range[1], Phi.range[2], length=L+1)[-1]
  }
  
  # set of prior parameters in NNGP for each candidate value of Phi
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
  Beta.pos <- array(NA, c(mc, n, J))
  Phi.pos <- matrix(NA, mc, J)
  Tau.pos <- matrix(NA, mc, J)
  Prob.pos <- matrix(NA, mc, n)
  
  # initial values
  Beta <- t(Beta_center + matrix(0, J, n))      # coefficients 
  Tau <- rep(0.7, J)     # scale parameters in NNGP
  Phi.index <- rep(round(L/2), J)     # range parameters in NNGP
  TP <- MF     # true predictor 
  Om <- pgdraw(rep(1, n), rep(0, n))
  Y.ast <- Y - 0.5
  
  # MCMC iteration 
  BB <- array(NA, c(n, m, J))
  FF <- matrix(NA, n, J)

  if( print ){
    print("preparation of MCMC completed")
  }
  
  for(r in 1:mc){
    # Beta
    for(k in 1:J){
      BB[,,k] <- BB.set[[Phi.index[k]]]
      FF[,k] <- FF.set[[Phi.index[k]]]
    }
    tFF <- t( Tau^2*t(FF) )
    for(i in 1:n){
      Us <- UU[[i]]   # parents indices for location i
      if(length(Us)==0){ 
        V <- Om[i]*TP[i,]%*%t(TP[i,]) + diag(1/tFF[i,])
        prior.mean <- apply(na.omit(BB[i,,]*Beta[NN[i,],]), 2, sum) / tFF[i,] 
        mu <- TP[i,]*Y.ast[i] + prior.mean
      }
      if(length(Us)>0){
        sNN <- matrix(NN[Us,], length(Us), m)     # set of parents ID including "i" (matrix object)
        prior.prec <- matrix(0, J, J)
        for(k in 1:J){
          prior.prec[k, k] <- 1/tFF[i, k] + sum( na.omit((BB[Us,,k]^2/tFF[Us, k])[sNN==i]) )
        }
        V <- Om[i]*TP[i,]%*%t(TP[i,]) + prior.prec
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
        mu <- TP[i,]*Y.ast[i] + prior.mean
      }
      IV <- solve(V)
      beta_rn <- mvrnorm(1, IV%*%mu, IV)
      beta_rn[beta_rn>beta_limit] <- beta_limit
      beta_rn[beta_rn<(-beta_limit)] <- (-beta_limit)
      Beta[i,] <- beta_rn
    }
    Beta.pos[r,,] <- Beta
    if(mean(Beta)>1000){ break }
    
    # omega 
    psi <- apply(TP*Beta, 1, sum)
    Om <- pgdraw(1, psi)
    
    # TP: Predictor (latent factor)
    for(j in 2:J){
      A <- Om*Beta[,j]^2 + 1/VF[,j]
      resid <- Y.ast - Om*apply(as.matrix(TP[,-j]*Beta[,-j]), 1, sum)
      B <- Beta[,j]*resid + MF[,j]/VF[,j]
      TP[,j] <- rnorm(n, B/A, sqrt(1/A))
    }
  
    # Tau 
    sBeta <- t( t(Beta) - Beta_center ) 
    prior.Beta <- matrix(NA, n, J)
    for(k in 1:J){
      prior <- BB[,,k]*matrix(sBeta[NN,k], n, m)
      prior[is.na(prior)] <- 0
      prior.Beta[,k] <- apply(prior, 1, sum)
    }
    ss <- apply((sBeta - prior.Beta)^2/FF, 2, sum)

    if(k==1){ # k=J=1 Intercept-only model
      Tau <- sqrt( rinvgamma(J, var_prior[1]+n/2, var_prior[2]+ss/2) )
    }else{ # J>1 Multiple models
       Tau <- sqrt( rinvgamma(J, var_prior[2]+n/2, var_prior[2]+ss/2) )
    }
    Tau.pos[r,] <- Tau
    
    for(k in 1:J){
      loglike <- c()
      for(l in 1:L){
        new.BB <- BB.set[[l]]
        new.FF <- FF.set[[l]]
        new.prior.Beta <- new.BB*matrix(sBeta[NN,k], n, m)
        new.prior.Beta[is.na(new.prior.Beta)] <- 0
        new.prior.Beta <- apply(new.prior.Beta, 1, sum)
        loglike[l] <- sum( dnorm(x=sBeta[,k], mean=new.prior.Beta, sd=Tau[k]*sqrt(new.FF), log=T) )
      }
      like <- exp(loglike - max(loglike))
      pp <- like / sum(like)
      Phi.index[k] <- sample(1:L, size=1, prob=pp)
    }
    Phi.pos[r,] <- Phi.set[Phi.index]
    
    # fitted probability (in-sample)
    Prob.pos[r,] <- logit( apply(TP*Beta, 1, sum) )
    
    # print
    if( print & round(10*r/mc)==(10*r/mc)){ 
      print( paste(round(100*r/mc), "% completed") ) 
    }
  }
  
  ## omit burn-in samples
  om <- 1:burn
  Beta.pos <- Beta.pos[-om,,]
  Phi.pos <- Phi.pos[-om,]
  Tau.pos <- Tau.pos[-om,]
  Prob.pos <- Prob.pos[-om,]
  
  ## Summary
  result <- list(beta=Beta.pos, phi=Phi.pos, tau=Tau.pos, prob=Prob.pos)
  return(result)
}
