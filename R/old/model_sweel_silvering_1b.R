# DIASPARA WP2.2 LHT models - Viktor Thunell
# Eel length at silvering model and mcmc

library(nimbleHMC)

sweelsilv.code2 <- nimbleCode({
  
  # length
  # prior par. from Durif 2005 indiv. mean, https://doi.org/10.1111/j.0022-1112.2005.00662.x
  sig_l <- sqrt(log(1 + (150/700)^2))
  mu_l <- log(700) - sig_l^2/2
  
  # overall "global" silver length
  mu_l_gl ~ dnorm(mu_l, sd = 0.1)
  log_sig_l_gl ~ dnorm(log(sig_l), sd = 0.1)
  sig_l_gl <- exp(log_sig_l_gl)
  
  # group mean sd
  mu_sig ~ dgamma(shape = 1.5, rate = 1.5 / lsigs) # group sd mean 
  log_sig_sig ~ dnorm(0, sd = 1)  # sd for su-level
  sig_sig <- exp(log_sig_sig)
    
  # group basin estimates
  for(j in 1:nsu){
    alpha[j] ~ dnorm(mu_gl, sd = sig_gl)
    sig_su[j] ~ dlnorm(meanlog = log(mu_sig) - (sig_sig^2/2), sdlog = sig_sig)
  }
  
  # weight
  wsigs <- sqrt(log(1 + (300/900)^2)) #https://onlinelibrary.wiley.com/doi/full/10.1002/aff2.70203
  wms <- log(900) - wsigs^2/2

  # overall "global" silver length
  wmu_gl ~ dnorm(wms, sd = 0.2)
  wlog_sig_gl ~ dnorm(log(wsigs), sd = 0.2)
  wsig_gl <- exp(wlog_sig_gl)

  # group mean sd
  wmu_sig ~ dgamma(shape = 1.5, rate = 1.5 / wsigs) # group sd mean
  wlog_sig_sig ~ dnorm(0, sd = 1)  # sd for su-level
  wsig_sig <- exp(wlog_sig_sig)

  # group basin estimates
  for(j in 1:nsu){
    alpha_w[j] ~ dnorm(wmu_gl, sd = wsig_gl)
    wsig_su[j] ~ dlnorm(meanlog = log(wmu_sig) - (wsig_sig^2/2), sdlog = wsig_sig)
  }

  
  
  #bs ~ dnorm(susl, sd = sdbsl)
  
  # Likelihood
  # for(i in 1:nobs){
  #   length1[i] ~ dlnorm(meanlog = mu_s[i], sdlog = sig_s)
  #   mu_s[i] <- alpha[su[i]] #+ bs[er[i]]*sex[i] + bt*temp.sc[i]
  # }
  
  #ps[1] ~ dbeta(1,1)  # prop of males (prob. to be 1)
  #ps[2] <- 1-ps[1]
  bla ~ dnorm(1,1)
  # Likelihood
  for(i in 1:nobs){
    length[i] ~ dlnorm(meanlog = mu_s[i], sdlog = sig_su[su[i]])
    mu_s[i] <- alpha[su[i]] + bla*lat_sc[i] 
    #sex[i]~dbern(ps[1])
  }
  
  wbla ~ dnorm(1,1)
  # Likelihood
  for(i in 1:nobs){
    weight[i] ~ dlnorm(meanlog = wmu_s[i], sdlog = wsig_su[su[i]])
    wmu_s[i] <- alpha_w[su[i]] + wbla*lat_sc[i] 
    #sex[i]~dbern(ps[1])
  }
  # 
  # # first year alpha and bs
  # for(l in 1:ner){
  #   alpha[l,1] ~ dnorm(mu.a.gl[l], sd = sd.a.gl[l]) 
  #   bs[l] ~ dnorm(susl, sd = sdbsl)
  # }
  # 
  # # transition of pars from year i to i+1
  # for(i in 1:(nyear-1)){
  #   alpha[1:ner, (i+1)] ~ dmnorm(alpha[1:ner, i], prec = tau_p[1:ner,1:ner])
  # }
  # 
  # for(k in 1:ner){
  #   for(j in 1:ner){
  #     sigma_p[k,j] <- Rnew[k,j] * sd.a.gl[k] * sd.a.gl[j]  
  #   }
  # }
  # 
  # tau_p[1:ner, 1:ner]<- inverse(sigma_p[1:ner, 1:ner])
  
  # #Prior for correlation matrix Rnew (LKJ prior) on the cholesky of the Rnew, R. 
  # phi[1]  <- eta + (ner - 2)/2
  # corY[1] ~ dbeta(phi[1], phi[1])
  # r12   <- 2 * corY[1] - 1
  # ##
  # R[1,1]     <- 1
  # R[1,2]     <- r12
  # R[2,2]     <- sqrt(1 - r12^2)
  # 
  # R[2:ner,1]   <- 0
  # 
  # for (m in 2:(ner-1)) {
  #   ## Draw beta random variable
  #   phi[m] <- phi[(m-1)] - 0.5
  #   corY[m] ~ dbeta(m / 2, phi[m])
  #   ## Draw uniformly on a hypersphere
  #   for (jj in 1:m) {
  #     corZ[m, jj] ~ dnorm(0, 1)
  #   }
  #   scZ[m, 1:m] <- corZ[m, 1:m] / sqrt(inprod(corZ[m, 1:m], corZ[m, 1:m]))
  #   R[1:m,(m+1)] <- sqrt(corY[m]) * scZ[m,1:m] 
  #   R[(m+1),(m+1)] <- sqrt(1 - corY[m])
  #   for(jk in (m+1):ner){
  #     R[jk,m] <- 0 
  #   }
  # }  #m
  # 
  # Rnew[1:ner,1:ner] <- t(R[1:ner,1:ner]) %*% R[1:ner,1:ner]
  # 
  
})

inits <- function() {
  sdsl  <- sqrt(log(1 + (124/658)^2))
  msl   <- log(658) - sdsl^2 / 2
  list(
    mu_gl   = rnorm(1, msl, sdsl * 0.1),          # start near prior mean
    sd_gl   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    mu_sig   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    sd_sig   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    sig_s   = rgamma(const$nsu, shape = 1.5, rate = 1.5 / sdsl),
    ps = rnorm(2,0.5,.1),
    alpha   = rnorm(const$nsu, msl, sdsl * 0.1)          # nsu must exist in your env
    #alpha_w   = rnorm(const$nsu, msl, sdsl * 0.1)          # nsu must exist in your env
  )
}


# initial values generating function for all nodes
# inits <- function() {
#   list(s.sigma = rexp(1,5),
#        alpha = matrix(rnorm(const$ner * const$nyear, log(658), 0.05),
#                       nrow = const$ner, ncol = const$nyear),
#        bs = rnorm(const$ner, log(393/658), 0.05),
#        bt = rnorm(1, 0, 0.1),
#        mu.a.gl  = rnorm(const$ner, log(658), 0.05),
#        sd.a.gl  = runif(const$ner, 0.2, 0.5),
#        corZ = matrix(rnorm((const$ner-1)*(const$ner-1), 0, 1),
#                      nrow = const$ner-1, ncol = const$ner-1),
#        corY = runif((const$ner-1), 0, 1)
#   )
# }

silvs <- df_inddra_mq %>% 
  filter(silver == 1) %>% pull(ind_id)

df.sweel4 <- df.sweel3 %>%
  filter(ind_id %in% silvs) %>%
  mutate(su = as.integer(factor(spat_unit)))

df.sweel4 %>%
  ggplot() +
  geom_histogram(aes(length)) +
df.sweel4 %>%
  ggplot() +
  geom_histogram(aes(weight)) +
df.sweel4 %>%
  ggplot() +
  geom_histogram(aes(age))

nobs <- nrow(df.sweel4)
nsu <- length(unique(df.sweel4$su))
#nyear <- length(unique(df$year))

const <- list(nobs = nobs,
              #eta = 2,
              #ner = ner,
              nsu = nsu,
              su = df.sweel4$su,
              #nyear = nyear,
              lat_sc = df.sweel4$lat_sc
              # temp.sc = data.silv$temp.sc,
              # year = data.silv$year,
              # er = data.silv$er
              )

# build model
sweelsilv.model2 <- nimbleModel(sweelsilv.code2,
                                constants = const,
                                #inits=inits(),
                                data = df.sweel4 %>% select(length,weight), buildDerivs = TRUE)

sweelsilv.model2$simulate()
sweelsilv.model2$calculate()
sweelsilv.model2$initializeInfo()

dataNodes <- sweelsilv.model2$getNodeNames(dataOnly = TRUE)
parentNodes <- sweelsilv.model2$getParents(dataNodes, stochOnly = TRUE) #all of these should be added to monitor below to recreate other model variables...
stnodes <- sweelsilv.model2$getNodeNames(stochOnly = TRUE, includeData = FALSE)
allvars <- sweelsilv.model2$getVarNames(nodes = stnodes)
mvars <- allvars[!(grepl("lifted",allvars))]

# calculate vars to id NAs
vs <- mvars
for(i in 1:length(vs)){
  print(paste0(vs[i]," ",sweelsilv.model2$calculate(vs[i]) ))
}

# compile model
sweelsilv.c <- compileNimble(sweelsilv.model2)

monits = c(mvars,"mu_s","wmu_s")

# configure and build mcmc and add hmc to alpha and sigma nodes
sweelsilv.confmcmc <- configureHMC(sweelsilv.c, monitors = monits, enableWAIC = TRUE)

sweelsilv.mcmc <- buildMCMC(sweelsilv.confmcmc, project = sweelsilv.model2)

# compile mcmc
sweelsilv.mcmcc <- compileNimble(sweelsilv.mcmc, project = sweelsilv.model2)

sweelsilv.samples2 <- runMCMC(sweelsilv.mcmcc, niter = 4000, nburnin = 3000, nchains = 1, WAIC=TRUE)

saveRDS(sweelsilv.samples2, file = paste0(home,"/data/samples/sweelsilv.samples2_",Sys.Date(),".RData"))
