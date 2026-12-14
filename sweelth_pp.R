
ppSamplerNF <- nimbleFunction(
  setup = function(model, mcmc) {
    dataNodes <- model$getNodeNames(dataOnly = TRUE)
    parentNodes <- model$getParents(dataNodes, stochOnly = TRUE)
    cat("Stochastic parents of data are:", paste(parentNodes, collapse = ','), ".\n")
    simNodes <- model$getDependencies(parentNodes, self = FALSE)
    vars <- mcmc$mvSamples$getVarNames()  # need ordering of variables in mvSamples / samples matrix
    cat("Using posterior samples of:", paste(vars, collapse = ','), ".\n")
    n <- length(model$expandNodeNames(dataNodes, returnScalarComponents = TRUE))
  },
  run = function(samples = double(2)) {
    nSamp <- dim(samples)[1]
    ppSamples <- matrix(nrow = nSamp, ncol = n)   
    for(i in 1:nSamp) {
      values(model, vars) <<- samples[i, ]
      model$simulate(simNodes, includeData = TRUE)
      ppSamples[i, ] <- values(model, dataNodes)
    }
    returnType(double(2))       
    return(ppSamples)
  })

ppSampler <- ppSamplerNF(sweelsilvt.c, sweelsilvt.mcmcc)
cppSampler <- compileNimble(ppSampler, project = sweelsilv.modeltraits)

# Strip draws attribute
identical(variables(s.samples2), 
          sweelsilv.modeltraits$expandNodeNames(sweelsilvt.mcmcc$mvSamples$getVarNames(), returnScalarComponents = TRUE))

colnames(ppSamples_via_nf) %>% 
  str_remove("\\[.*\\]") %>% unique()
  
set.seed(1)
#system.time(ppSamples_via_nf <- cppSampler$run(sweelsilvtraits.samples$samples$chain1))
system.time(ppSamples_via_nf <- cppSampler$run(as_draws_matrix(s.samples2)))
colnames(ppSamples_via_nf) <- dataNodes

df.sweel_pp <- df.sweel4 %>% 
  mutate(indid = row_number())

ppSamples_via_nf[, grepl("length", colnames(ppSamples_via_nf)), drop = FALSE][,sample(20)]

ppSamples_via_nf[, grepl("length", colnames(ppSamples_via_nf)), drop = FALSE][,sample(20)] %>% 
  as_draws() %>%
  gather_draws(length[indid]) %>%
  left_join(df.sweel_pp %>% select(length,indid,su)) %>%
  ggplot() +
  geom_vline(aes(xintercept = length), alpha = 0.5) +
  geom_density(aes(.value, color = factor(su))) +
  facet_wrap(~indid)

set.seed(3)
ppSamples_via_nf[, grepl("length", colnames(ppSamples_via_nf)), drop = FALSE][sample(10),sample(20000)] %>% 
  gather_draws(length[indid]) %>%
  left_join(df.sweel_pp %>% select(length,spat_unit,balance,indid)) %>%
  mutate(spat_unit = factor(str_remove_all(as.character(spat_unit), "21200"))) %>%
  ggplot() +
  geom_density(aes(x = length), 
               alpha = 0.3, 
               color = NA,
               fill =  "darkgrey") +
  geom_density(aes(x = .value, group = .draw), 
               color = discrete_cols[6], 
               linewidth = 0.3) +
  facet_wrap(~spat_unit, scales = "free_y", ncol = 2)
ggsave(paste0(home, "/figures/pplength.pdf"), width = 17, height = 22, units = "cm")

#weight
set.seed(3)
ppSamples_via_nf[, grepl("weight", colnames(ppSamples_via_nf)), drop = FALSE][sample(10),] %>% 
  gather_draws(weight[indid]) %>%
  left_join(df.sweel_pp %>% select(weight,indid,spat_unit,balance)) %>%
  mutate(spat_unit = factor(str_remove_all(as.character(spat_unit), "21200"))) %>%
  ggplot() +
  geom_density(aes(x = weight), 
               alpha = 0.3, 
               color = NA,
               fill =  "darkgrey") +
  geom_density(aes(x = .value, group = .draw), 
               color = discrete_cols[6], 
               linewidth = 0.3) +
  facet_wrap(~spat_unit, scales = "free_y", ncol = 2) +
  xlim(NA,4500)
ggsave(paste0(home, "/figures/ppweight.pdf"), width = 17, height = 22, units = "cm")

# age
set.seed(3)
ppSamples_via_nf[, grepl("age", colnames(ppSamples_via_nf)), drop = FALSE][sample(10),sample(20000)] %>% 
  gather_draws(age[indid]) %>%
  left_join(df.sweel_pp %>% select(age,indid,spat_unit,balance)) %>%
  mutate(spat_unit = factor(str_remove_all(as.character(spat_unit), "21200"))) %>%
  ggplot() +
  geom_density(aes(x = age), 
               alpha = 0.3, 
               color = NA,
               fill =  "darkgrey") +
  geom_density(aes(x = .value, group = .draw), 
               color = discrete_cols[6], 
               linewidth = 0.3) +
  facet_wrap(~spat_unit, scales = "free_y", ncol = 2) +
  xlim(NA,40)
ggsave(paste0(home, "/figures/ppage.pdf"), width = 17, height = 22, units = "cm")
