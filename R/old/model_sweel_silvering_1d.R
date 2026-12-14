#sweelt models - Viktor Thunell
# Eel length at silvering model and mcmc

library(nimbleHMC)

sweelsilv.code2 <- nimbleCode({
  
  # Length
  sigl <- sqrt(log(1 + (150/700)^2)) # prior par. from Durif 2005 indiv. mean, https://doi.org/10.1111/j.0022-1112.2005.00662.x
  mul <- log(700) - sigl^2/2

  # global silver length and sd on log scale
  mul_gl ~ dnorm(mul, sd = 0.1)
  log_sigl_gl ~ dnorm(log(sigl), sd = 0.1)
  sigl_gl <- exp(log_sigl_gl)

  # group sd on log scale
  log_mu_sigl ~ dnorm(log(0.5), sd = 0.1)
  sig_sigl ~ T(dnorm(0,0.5),0,)

  # group estimates
  for(j in 1:nsu){
    alpha_l[j] ~ dnorm(mul_gl, sd = sigl_gl)
    sigl_su[j] ~ dlnorm(meanlog = log_mu_sigl, sdlog = sig_sigl)
  }

  bla_l ~ dnorm(0,1)

  for(i in 1:nobs){
    mu_l[i] <- alpha_l[su[i]] + bla_l*lat_sc[i]
    length[i] ~ dlnorm(meanlog = mu_l[i], sdlog = sigl_su[su[i]])
  }


  # Weight
  sigw <- sqrt(log(1 + (300/900)^2)) #https://onlinelibrary.wiley.com/doi/full/10.1002/aff2.70203
  muw <- log(900) - sigw^2/2

  # global silver weight
  muw_gl ~ dnorm(muw, sd = 0.1)
  log_sigw_gl ~ dnorm(log(sigw), sd = 0.1)
  sigw_gl <- exp(log_sigw_gl)

  # # group sd on log scale
  log_mu_sigw ~ dnorm(log(0.5), sd = 0.1)
  sig_sigw ~ T(dnorm(0,0.5),0,)

  # group estimates
  for(j in 1:nsu){
    alpha_w[j] ~ dnorm(muw_gl, sd = sigw_gl)
    sigw_su[j] ~ dlnorm(meanlog = log_mu_sigw, sdlog = sig_sigw)
  }

  bla_w ~ dnorm(0,1)

  for(i in 1:nobs){
    mu_w[i] <- alpha_w[su[i]] + bla_w*lat_sc[i]
    weight[i] ~ dlnorm(meanlog = mu_w[i], sdlog = sigw_su[su[i]])
  }
  
  # Age
  siga <- sqrt(log(1 + (5/15)^2)) #https://onlinelibrary.wiley.com/doi/full/10.1002/aff2.70203
  mua <- log(15) - siga^2/2
  
  # global silver weight
  mua_gl ~ dnorm(mua, sd = 0.3)
  log_siga_gl ~ dnorm(log(siga), sd = 0.3)
  siga_gl <- exp(log_siga_gl)
  
  # # group sd on log scale
  log_mu_siga ~ dnorm(log(0.5), sd = 0.1)
  sig_siga ~ T(dnorm(0,0.5),0,)
  
  # group estimates
  for(j in 1:nsu){
    alpha_a[j] ~ dnorm(mua_gl, sd = siga_gl)
    siga_su[j] ~ dlnorm(meanlog = log_mu_siga, sdlog = sig_siga)
  }
  
  bla_a ~ dnorm(0,1)
  
  for(i in 1:nobs){
    mu_a[i] <- alpha_a[su[i]] + bla_a*lat_sc[i]
    age[i] ~ dlnorm(meanlog = mu_a[i], sdlog = siga_su[su[i]])
  }

})


inits <- function() {
  sdsl  <- sqrt(log(1 + (124/658)^2))
  msl   <- log(658) - sdsl^2 / 2
  list(
    mu_l_gl   = rnorm(1, msl, sdsl * 0.1),          # start near prior mean
    sig_l_gl   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    lmu_sig   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    sd_sig   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    sig_s   = rgamma(const$nsu, shape = 1.5, rate = 1.5 / sdsl),
    sigl_su = runif(nsu,0.1,0.5),
    sig_sigl = runif(1,0.1,0.5),
    mu_sigl = 0.1,
    ps = rnorm(2,0.5,.1),
    alpha_l = rnorm(const$nsu, msl, sdsl * 0.1)          # nsu must exist in your env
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

nobs <- nrow(df.sweel4)
nsu <- length(unique(df.sweel4$su))
#nyear <- length(unique(df$year))

const <- list(nobs = nobs,
              nsu = nsu,
              su = df.sweel4$su,
              lat_sc = df.sweel4$lat_sc
              )

# build model
sweelsilv.model2 <- nimbleModel(sweelsilv.code2,
                                constants = const,
                                #inits=inits(),
                                data = list(length = df.sweel4$length,
                                            weight = df.sweel4$weight,
                                            age = df.sweel4$age_est
                                            ))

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

monits = c(mvars,"mu_l","mu_w","mu_a")

# configure and build mcmc and add hmc to alpha and sigma nodes
sweelsilv.confmcmc <- configureMCMC(sweelsilv.c, monitors = monits, enableWAIC = TRUE)

sweelsilv.mcmc <- buildMCMC(sweelsilv.confmcmc, project = sweelsilv.model2)

# compile mcmc
sweelsilv.mcmcc <- compileNimble(sweelsilv.mcmc, project = sweelsilv.model2)

sweelsilv.samples2 <- runMCMC(sweelsilv.mcmcc, niter = 10000, nburnin = 9000, nchains = 2, WAIC=TRUE)

saveRDS(sweelsilv.samples2, file = paste0(home,"/data/samples/sweelsilv.samples2_",Sys.Date(),".RData"))
