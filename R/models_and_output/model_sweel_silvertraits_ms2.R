#sweelt models - Viktor Thunell
# Eel length at silvering model and mcmc

library(nimbleHMC)

sweelsilv.traitcode <- nimbleCode({
  
  # Length
  sigl <- sqrt(log(1 + (150/780)^2)) #https://onlinelibrary.wiley.com/doi/full/10.1002/aff2.70203
  mul <- log(780) - sigl^2/2

  # global silver length and sd on log scale
  mul_gl ~ dnorm(mul, sd = 0.1)
  # log_sigl_gl ~ dnorm(log(sigl), sd = 0.1)
  # sigl_gl <- exp(log_sigl_gl)
  sigl_gl_raw ~ dnorm(0, sd = sigl)
  sigl_gl <- abs(sigl_gl_raw)
  
  # group sd on log scale
  log_mu_sigl ~ dnorm(log(sigl), sd = 1)
  # log_sig_sigl ~ dnorm(0, sd = 0.5)
  # sig_sigl <- exp(log_sig_sigw)
  sig_sigl_raw ~ dnorm(0, sd = 0.5)
  sig_sigl <- abs(sig_sigl_raw)

  # group estimates
  for(j in 1:nsu){
    alpha_l[j] ~ dnorm(mul_gl, sd = sigl_gl)
    sigl_su[j] ~ dlnorm(meanlog = log_mu_sigl, sdlog = sig_sigl)
  }

  bla_l ~ dnorm(0,1)
  bar_l ~ dnorm(0,1)

  for(i in 1:nobs){
    mu_l[i] <- alpha_l[su[i]] + bla_l*lat_sc[i] + bar_l*area_sc[i]
    length[i] ~ dlnorm(meanlog = mu_l[i], sdlog = sigl_su[su[i]])
  }

  # Weight
  sigw <- sqrt(log(1 + (300/900)^2)) #https://onlinelibrary.wiley.com/doi/full/10.1002/aff2.70203
  muw <- log(900) - sigw^2/2

  # global silver weight
  muw_gl ~ dnorm(muw, sd = 0.1)
  # log_sigw_gl ~ dnorm(log(sigw), sd = 0.1)
  # sigw_gl <- exp(log_sigw_gl)
  sigw_gl_raw ~ dnorm(0, sd = sigw)
  sigw_gl <- abs(sigw_gl_raw)
  
  # # group sd on log scale
  log_mu_sigw ~ dnorm(log(sigw), sd = 1)
  sig_sigw_raw ~ dnorm(0, sd = 0.5)
  sig_sigw <- abs(sig_sigw_raw)
  #sig_sigw ~ T(dnorm(0, sd = 0.5),0,)
  #sig_sigw ~ dexp(4)

  # group estimates
  for(j in 1:nsu){
    alpha_w[j] ~ dnorm(muw_gl, sd = sigw_gl)
    sigw_su[j] ~ dlnorm(meanlog = log_mu_sigw, sdlog = sig_sigw)
  }

  bla_w ~ dnorm(0,1)
  bar_w ~ dnorm(0,1)

  for(i in 1:nobs){
    mu_w[i] <- alpha_w[su[i]] + bla_w*lat_sc[i] + bar_w*area_sc[i]
    weight[i] ~ dlnorm(meanlog = mu_w[i], sdlog = sigw_su[su[i]])
  }
  
  # Age
  siga <- sqrt(log(1 + (3/13)^2)) #https://onlinelibrary.wiley.com/doi/full/10.1002/aff2.70203
  mua <- log(15) - siga^2/2
  
  # global silver weight
  mua_gl ~ dnorm(mua, sd = 0.3)
  log_siga_gl ~ dnorm(log(siga), sd = 0.3)
  siga_gl <- exp(log_siga_gl)
  
  # # group sd on log scale
  log_mu_siga ~ dnorm(log(siga), sd = 1)
  # log_sig_siga ~ dnorm(0, sd = 0.5)
  # sig_siga <- exp(log_sig_siga)
  # sig_siga ~ T(dnorm(0, sd = 0.5),0,)
  # sig_siga ~ dexp(4)
  sig_siga_raw ~ dnorm(0, sd = 0.5)
  sig_siga <- abs(sig_siga_raw)
  
  # group estimates
  for(j in 1:nsu){
    alpha_a[j] ~ dnorm(mua_gl, sd = siga_gl)
    siga_su[j] ~ dlnorm(meanlog = log_mu_siga, sdlog = sig_siga)
  }
  
  bla_a ~ dnorm(0,1)
  bar_a ~ dnorm(0,1)
  
  for(i in 1:nageobs){
    mu_a[i] <- alpha_a[su[i]] + bla_a*lat_sc[i] + bar_a*area_sc[i]
    age[i] ~ dlnorm(meanlog = mu_a[i], sdlog = siga_su[su[i]])
  }

  # predict to haros without data
  for(k in 1:nnew_su){
    
    alphal_pred_su[k] ~ dnorm(mul_gl, sd = sigl_gl)
    sigl_pred_su[k] ~ dlnorm(meanlog = log_mu_sigl, sdlog = sig_sigl)
    mul_pred_su[k] <- alphal_pred_su[k] + bla_l * lat_new_su[k]
    
    alphaw_pred_su[k] ~ dnorm(muw_gl, sd = sigw_gl)
    sigw_pred_su[k] ~ dlnorm(meanlog = log_mu_sigw, sdlog = sig_sigw)
    muw_pred_su[k] <- alphaw_pred_su[k] + bla_w * lat_new_su[k]
    
    alphaa_pred_su[k] ~ dnorm(mua_gl, sd = siga_gl)
    siga_pred_su[k] ~ dlnorm(meanlog = log_mu_siga, sdlog = sig_siga)
    mua_pred_su[k] <- alphaa_pred_su[k] + bla_a * lat_new_su[k]
    
  }
})

inits <- function() {
  sdsl  <- sqrt(log(1 + (124/658)^2))
  msl   <- log(658) - sdsl^2 / 2
  list(
    mu_l_gl   = rnorm(1, msl, sdsl * 0.1),          # start near prior mean
    sig_l_gl   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    lmu_sig   = rgamma(1, shape = 1.5, rate = 1.5 / sdsl),
    sd_sig   = dunif(1, shape = 1.5, rate = 1.5 / sdsl),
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
nageobs <- nrow(df.sweel4 %>% filter(!is.na(age)))
nsu <- length(unique(df.sweel4$su))
nnew_su <- nrow(unobs_haros)

const <- list(nobs = nobs,
              nsu = nsu,
              su = df.sweel4$su,
              lat_sc = df.sweel4$lat_sc,
              area_sc = df.sweel4$area_sc,
              lat_new_su = unobs_haros$lat_sc,
              nnew_su = nnew_su,
              nageobs = nageobs
              )

# build model
sweelsilv.modeltraits <- nimbleModel(sweelsilv.traitcode,
                                constants = const,
                                #inits=inits(),
                                data = list(length = df.sweel4$length,
                                            weight = df.sweel4$weight,
                                            age = df.sweel4 %>% filter(!is.na(age)) %>% pull(age)
                                            #age = df.sweel4$age_est
                                            ),
                                buildDerivs = TRUE)

sweelsilv.modeltraits$simulate() 
sweelsilv.modeltraits$calculate()
sweelsilv.modeltraits$initializeInfo()

dataNodes <- sweelsilv.modeltraits$getNodeNames(dataOnly = TRUE)
parentNodes <- sweelsilv.modeltraits$getParents(dataNodes, stochOnly = TRUE) #all of these should be added to monitor below to recreate other model variables...
stnodes <- sweelsilv.modeltraits$getNodeNames(stochOnly = TRUE, includeData = FALSE)
allvars <- sweelsilv.modeltraits$getVarNames(nodes = stnodes)
mvars <- allvars[!(grepl("lifted",allvars))]

# calculate vars to id NAs
vs <- mvars
for(i in 1:length(vs)){
  print(paste0(vs[i]," ",sweelsilv.modeltraits$calculate(vs[i]) ))
}

# compile model
sweelsilvt.c <- compileNimble(sweelsilv.modeltraits)

monits = c(mvars,"mu_l","mu_w","mu_a",
           "mul_pred_su","muw_pred_su","mua_pred_su",
           "sigl_pred_su","sigw_pred_su","siga_pred_su")

# configure and build mcmc and add hmc to alpha and sigma nodes
#sweelsilv.confmcmc <- configureMCMC(sweelsilv.c, monitors = monits, enableWAIC = TRUE)
sweelsilvt.confmcmc <- configureHMC(sweelsilvt.c, monitors = monits, enableWAIC = TRUE, control = list(delta = 0.99))

sweelsilvt.mcmc <- buildMCMC(sweelsilvt.confmcmc, project = sweelsilv.modeltraits)

# compile mcmc
sweelsilvt.mcmcc <- compileNimble(sweelsilvt.mcmc, project = sweelsilv.modeltraits)

#sweelsilvtraits.samples <- runMCMC(sweelsilv.mcmcc, niter = 150000, nburnin = 140000, thin = 5, nchains = 1, WAIC=TRUE)
sweelsilvtraits.samples <- runMCMC(sweelsilvt.mcmcc, niter = 4000, nburnin = 3000, nchains = 1, WAIC=TRUE)

sweelsilvtraits.samples$code <-sweelsilv.traitcode

saveRDS(sweelsilvtraits.samples, file = paste0(home,"/data/samples/sweelsilvtrait.samples_",Sys.Date(),".RData"))
