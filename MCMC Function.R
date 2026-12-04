library (BayesLogit)
library (MASS)
library (coda)
library (spam)
library (loo)

###############
### Inputs  ###
###############

#y1 = binary outcome for measure 1
#y2 = binary outcome for measure 2
#X = design matix for health model, including intercept
#Z_{} = design matrix for sensitivity/specificity, including intercept

#n.iter = total MCMC iterations
#n.thin = thinning step
#n.burn = number of burn-in interations
#n.check = iterations to update M-H proposal variance

MCMC.fcn = function (y1 = NULL, y2 = NULL,
                     X = NULL, 
                     Z_sens1 = NULL, Z_sens2 = NULL, Z_spec1 = NULL, Z_spec2 = NULL,
                     n.iter = 5000, n.thin = 1, n.burn = 1000, n.check = 100,
                     MH_sd = 0.1,   MH_tunes = rep (0.1, 4), 
                     waic.track = FALSE){ 
  
  #### Get Info ####
  n = length (y1)
  p = ncol (X)
  ds = c(ncol(Z_sens1), ncol(Z_sens2), ncol(Z_spec1), ncol(Z_spec2))
  
  ###############################
  ### Initial Values fo MCMC  ###
  ###############################
  y = as.numeric (y1==1 | y2==1)
  beta = coef (glm (y~X-1, family = "binomial"))
  m = X%*%beta
  w = rpg.devroye(n, 1, m) #latent Polya-Gamma variable
  
  a0 = log(0.95/(1-0.95))
  alpha_sens1 = rep(a0,ds[1])
  alpha_sens2 = rep(a0,ds[2])
  alpha_spec1 = rep(a0,ds[3])
  alpha_spec2 = rep(a0,ds[4])
  
  sens1 =  1/(1+exp(-Z_sens1%*%alpha_sens1))
  sens2 =  1/(1+exp(-Z_sens2%*%alpha_sens2))
  spec1 =  1/(1+exp(-Z_spec1%*%alpha_spec1))
  spec2 =  1/(1+exp(-Z_spec2%*%alpha_spec2))
  
  #Prob of PTB for the two estimates
  p1= sens1*y + (1-spec1)*(1-y) 
  p2= sens2*y + (1-spec2)*(1-y) 
  
  #Complete Likelihood
  prob = 1/(1+exp(-X%*%beta))
  #loglik = sum(dbinom (y1, 1, p1, log = TRUE) +  dbinom (y2, 1, p2, log = TRUE) + dbinom (y, 1, prob, log = TRUE)) 
  
  ################################
  ### MCMC Parameters to save  ###
  ################################
  
  n.size = n.iter/n.thin #Total posterior samples to keep, including burn-in
  
  beta.save = matrix(NA, nrow=n.size, ncol = p)
  alpha_sens1.save = matrix(NA, nrow= n.size, ncol = ds[1])
  alpha_sens2.save = matrix(NA, nrow= n.size, ncol = ds[2])
  alpha_spec1.save = matrix(NA, nrow= n.size, ncol = ds[3])
  alpha_spec2.save = matrix(NA, nrow= n.size, ncol = ds[4])
  
  loglik.save = rep(NA, n.size)
  if (waic.track==TRUE){
    loglik.mat.save = matrix(NA, nrow=n.size, ncol = n)
  } else{
      waic = NA
  }
  
  Y.save = rep (0, n)
  p1.save = rep (0, n)
  p2.save = rep (0, n)
  
  MH_counters = rep(0,4)

  start_time <- Sys.time()
  
  for (i in 1:n.iter){
    
    if (i %% 200 == 0){ 
      print (paste0("MCMC Iteration ", i, " of ", n.iter))
      par (mfrow = c(3,2))
      plot (loglik.save, type = "l", ylab = "", main = "Log Likelihood")
      plot (beta.save[,1], type = "l", ylab = "", main = "Beta[1]")
      plot (alpha_sens1.save[,1], type = "l", ylab = "", main = "Sens1 alpha[1]")
      plot (alpha_sens2.save[,1], type = "l", ylab = "", main = "Sens2 alpha[1]")
      plot (alpha_spec1.save[,1], type = "l", ylab = "", main = "Spec1 alpha[1]")
      plot (alpha_spec2.save[,1], type = "l", ylab = "", main = "Spec2 alpha[1]")
    }
    
    #update omega w
    m = X%*%beta
    w = rpg.devroye(n, 1, m)
    
    #Update beta
    #VVV = solve (t(X)%*%diag(w)%*%X)
    u = sweep (X, 1, sqrt(w),"*") 
    VVV = solve(crossprod (u))
    
    MMM = VVV %*% t(X)%*%(y-0.5)
    beta = mvrnorm (1, MMM, VVV)
    
    #Update alphas for sens1
    alpha_sens1.prop = mvrnorm (1, alpha_sens1, MH_tunes[1]*diag(MH_sd,ds[1]))
    sens1.prop = 1/(1+exp(-Z_sens1%*%alpha_sens1.prop))
    p1.prop = sens1.prop*y + (1-spec1)*(1-y) 
    loglik.diff = sum(dbinom (y1, 1, p1.prop, log = TRUE)) - sum(dbinom (y1, 1, p1, log = TRUE) )
    if ( loglik.diff > log (runif(1))){
      alpha_sens1 = alpha_sens1.prop
      sens1 = sens1.prop
      p1 = p1.prop
      MH_counters[1] = MH_counters[1] + 1
    }
    
    #Update alphas for sens2
    alpha_sens2.prop = mvrnorm (1, alpha_sens2, MH_tunes[2]*diag(MH_sd,ds[2]))
    sens2.prop = 1/(1+exp(-Z_sens2%*%alpha_sens2.prop))
    p2.prop = sens2.prop*y + (1-spec2)*(1-y) 
    loglik.diff = sum(dbinom (y2, 1, p2.prop, log = TRUE)) - sum(dbinom (y2, 1, p2, log = TRUE) )
    if ( loglik.diff > log (runif(1))){
      alpha_sens2 = alpha_sens2.prop
      sens2 = sens2.prop
      p2 = p2.prop
      MH_counters[2] = MH_counters[2] + 1
    }
    
    #Update alphas for spec1
    alpha_spec1.prop = mvrnorm (1, alpha_spec1, MH_tunes[3]*diag(MH_sd,ds[3]))
    spec1.prop = 1/(1+exp(-Z_spec1%*%alpha_spec1.prop))
    p1.prop = sens1*y + (1-spec1.prop)*(1-y) 
    loglik.diff = sum(dbinom (y1, 1, p1.prop, log = TRUE)) - sum(dbinom (y1, 1, p1, log = TRUE) )
    if ( loglik.diff > log (runif(1))){
      alpha_spec1 = alpha_spec1.prop
      spec1 = spec1.prop
      p1 = p1.prop
      MH_counters[3] = MH_counters[3] + 1
    }
    
    #Update alphas for spec2
    alpha_spec2.prop = mvrnorm (1, alpha_spec2, MH_tunes[4]*diag(MH_sd,ds[4]))
    spec2.prop = 1/(1+exp(-Z_spec2%*%alpha_spec2.prop))
    p2.prop = sens2*y + (1-spec2.prop)*(1-y) 
    loglik.diff = sum(dbinom (y2, 1, p2.prop, log = TRUE)) - sum(dbinom (y2, 1, p2, log = TRUE) )
    if ( loglik.diff > log (runif(1))){
      alpha_spec2 = alpha_spec2.prop
      spec2 = spec2.prop
      p2 = p2.prop
      MH_counters[4] = MH_counters[4] + 1
    }
    
    #Update Y, p1 and p2
    prob = 1/(1+exp(-X%*%beta))
    
    numer_y1 =  sens1*y1 + (1-sens1)*(1-y1) 
    numer_y2 =  sens2*y2 + (1-sens2)*(1-y2)
    denom_y1 =  (1-spec1)*y1+spec1*(1-y1)
    denom_y2 =  (1-spec2)*y2+spec2*(1-y2)
    numer = (numer_y1 * numer_y2 * prob)
    prob_cond = numer / (numer + denom_y1*denom_y2*(1-prob))
    
    y = rbinom (n, 1, prob_cond)  
    p1= sens1*y + (1-spec1)*(1-y) 
    p2= sens2*y + (1-spec2)*(1-y) 
    
    #Check tuning for MH updates
    if (i < n.burn & i %% n.check == 0){
      if (i %% 100 == 0){ 
        print ("MH Acceptance Rate ")
        print (MH_counters/n.check, 2)
      }
      
      for (j in 1:4){
        if(MH_counters[j]/n.check > 0.30){MH_tunes[j] = MH_tunes[j]*1.2}
        if(MH_counters[j]/n.check < 0.20){MH_tunes[j] = MH_tunes[j]*0.8}
      }
      
      MH_counters = rep(0,4)
      
    }
    
    #save results
    if (i %% n.thin == 0){
      step.i = i/n.thin
      
      beta.save[step.i,] = beta 
      alpha_sens1.save[step.i,] = alpha_sens1
      alpha_sens2.save[step.i,] = alpha_sens2
      alpha_spec1.save[step.i,] = alpha_spec1
      alpha_spec2.save[step.i,] = alpha_spec2
      
      if (waic.track==TRUE){
        loglik.mat.save[step.i,] = dbinom (y1, 1, p1, log = TRUE) +  dbinom (y2, 1, p2, log = TRUE) #+ dbinom (y, 1, prob, log = TRUE)
      }
      loglik.save[step.i] = sum(dbinom (y1, 1, p1, log = TRUE) +  dbinom (y2, 1, p2, log = TRUE))
      
      #Only keep posterior means of these parameters
      if (i > n.burn){
        Y.save = Y.save + y/(n.size-n.burn/n.thin)
        p1.save = p1.save + p1/(n.size-n.burn/n.thin)
        p2.save = p2.save + p2/(n.size-n.burn/n.thin)
      }
    }
  }
  
  #Compute MCMC statistics
  burn.rm = c(1:n.burn/n.thin)
  
  #MH Acceptance
  MH_Acc = MH_counters/(n.iter-n.burn)
  
  #WAIC
  if (waic.track==TRUE){
    waic = waic (loglik.mat.save[-burn.rm,])$estimates[,1]
  }
  
  #DIC
  D_bar = sum(-2*(dbinom (y1, 1, p1.save, log = TRUE) +  dbinom (y2, 1, p2.save, log = TRUE) ))
  pD = mean (-2*loglik.save[-burn.rm]) - D_bar
  dic = pD + mean (-2*loglik.save)
  
  #Posterior summary
  beta.post = beta.save
  colnames(beta.post) = paste0("beta[", 1:p, "]")
  alphas.post = cbind (alpha_sens1.save, alpha_sens2.save, alpha_spec1.save, alpha_spec2.save)
  colnames(alphas.post) = c(paste0("alpha_sens1[", 1:ds[1], "]"),
                          paste0("alpha_sens2[", 1:ds[2], "]"),
                          paste0("alpha_spec1[", 1:ds[3], "]"),
                          paste0("alpha_spec2[", 1:ds[4], "]") )
  beta.post = beta.post[-burn.rm,]
  alphas.post = alphas.post[-burn.rm,]
  
  beta.post = cbind(summary (as.mcmc(beta.post))$statistics[,c(1,2)], summary (as.mcmc(beta.post))$quantiles[,c(1,3,5)])
  alphas.post = cbind(summary (as.mcmc(alphas.post))$statistics[,c(1,2)], summary (as.mcmc(alphas.post))$quantiles[,c(1,3,5)])
  
  end_time <- Sys.time()
  
  #Return values
  list (beta = beta.save,
        alpha_sens1 = alpha_sens1.save, alpha_sens2 = alpha_sens2.save,
        alpha_spec1 = alpha_spec1.save, alpha_spec2 = alpha_spec2.save,
        loglik = loglik.save, Y.Mean = Y.save, p1.Mean = p1.save, p2.Mean = p2.save,
        MH_Acc = MH_Acc, waic = waic, dic = dic, pD = pD,
        beta.summary = beta.post, alphas.summary = alphas.post,
        run.time = end_time - start_time)
  
        
}