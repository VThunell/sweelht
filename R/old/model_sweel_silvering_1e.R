#sweelt models - Viktor Thunell
# Eel length at silvering model and mcmc

library(nimbleHMC)

sweelsilv.code2 <- nimbleCode({
  # Length
  sigl <- sqrt(log(1 + (150/700)^2)) # prior par. from Durif 2005 indiv. mean, https://doi.org/10.1111/j.0022-1112.2005.00662.x
  mul <- log(700) - sigl^2/2
  
  # Priors informed by expected length (~700, CV ~ 0.21)
  mul_gl ~ dnorm(mul, sd = 0.3)          # loosened
  sig_a  ~ dexp(5)                       # between-group sd of mean (log scale)
    
  # Group-level residual sd (log-normal hierarchy)
  mu_sigl  ~ dnorm(log(0.2), 0.5)
  sig_sigl ~ dexp(5)
    
  for (j in 1:nsu) {
    z_a[j]   ~ dnorm(0, 1)
    z_s[j]   ~ dnorm(0, 1)
    alpha_l[j] <- mul_gl + sig_a * z_a[j]
    sigl_su[j] <- exp(mu_sigl + sig_sigl * z_s[j])
  }
    
  bla_l ~ dnorm(0, 1)
  
  for (i in 1:nobs) {
    mu_l[i] <- alpha_l[su[i]] + bla_l * lat_sc[i]
    length[i] ~ dlnorm(meanlog = mu_l[i], sdlog = sigl_su[su[i]])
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
                                data = df.sweel4 %>% select(length),
                                #             #weight = df.sweel4$weight,
                                #             #constraint_sig_sigl = 1
                                #             ),
                                # data = list(length = df.sweel4$length
                                #             #weight = df.sweel4$weight,
                                #             #constraint_sig_sigl = 1
                                #             ),
                                            #constraint_sigl_su = rep(1,nsu)), 
                                
                                            buildDerivs = TRUE
                                )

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

monits = c(mvars,"mu_l")#,"wmu_s")

# configure and build mcmc and add hmc to alpha and sigma nodes
sweelsilv.confmcmc <- configureHMC(sweelsilv.c, monitors = monits, enableWAIC = TRUE)

sweelsilv.mcmc <- buildMCMC(sweelsilv.confmcmc, project = sweelsilv.model2)

# compile mcmc
sweelsilv.mcmcc <- compileNimble(sweelsilv.mcmc, project = sweelsilv.model2)

sweelsilv.samples2 <- runMCMC(sweelsilv.mcmcc, niter = 4000, nburnin = 3000, nchains = 1, WAIC=TRUE)

saveRDS(sweelsilv.samples2, file = paste0(home,"/data/samples/sweelsilv.samples2_",Sys.Date(),".RData"))
