# Data preparation and model fitting

# Model specification:
# - measurement: individual reporter (actor and partner), individual symmetric reporter dyad,
#                hh reporter (actor and partner), hh symmetric reporter dyad
# - structural: individual (actor and partner), correlated individual directed dyad,
#               hh (actor and partner), correlated hh directed dyad

# Dataset document responses to two sociometric questions: 
# 1) "Who provides tangible support to you at least once per month?"  
# 2) "To whom do you provide tangible support to at least once per month?" 
# Responses to the first question, which are given in the dataset in the column labled “y”, is j’s report on whether actor i provides assistance to j. 
# Responses to the the second, which are given in the dataset in the column labled “y.donor.oriented,” is i's report on whether actor i provides assistance to j.

rm(list = ls())

library(dplyr)
library(tidyr)
library(matrixStats)
require(rstan)
rename <- dplyr::rename

options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

############################################################
# Input full dataset (including within and between-hh ties)
############################################################

#Data with between and within household dyads
dbw <- read.csv(file = "nic_alldata.csv")

nrow(dbw)
table(dbw$y,exclude=NULL)
table(dbw$y.donor.oriented,exclude=NULL)

#Drop within-hh ties
db <- subset(dbw, k_ID != l_ID)
nrow(db)
length(unique(db$i_ID))
length(unique(db$j_ID))
length(unique(db$ij_dyad_ID))
length(unique(db$k_ID))
length(unique(db$l_ID))
length(unique(db$kl_dyad_ID))
length(unique(db$il_ID))
length(unique(db$jk_ID))

## What follows ultimately facilitates the assignment of house dyads to the appropriate spot in the covariance matrix.
kl_dyad_record <- sort(unique(db$kl_dyad_ID))
kl.dyads <- data.frame(kl_dyad_record)
kl.dyads$kl_id1 <- db$k_ID[match(kl.dyads$kl_dyad_record, db$kl_dyad_ID)]
kl.dyads$kl_id2 <- db$l_ID[match(kl.dyads$kl_dyad_record, db$kl_dyad_ID)]
db$kl_id1 <- kl.dyads$kl_id1[match(db$kl_dyad_ID, kl.dyads$kl_dyad_record)]
db$kl_id2 <- kl.dyads$kl_id2[match(db$kl_dyad_ID, kl.dyads$kl_dyad_record)]
db$k_in_dyad <- as.numeric(db$k_ID!=db$kl_id1)+1

##############################################
# Long form data 
##############################################

#sort by dyad ID (shared by i-j and j-i) then i_ID (actor)
db <- db[order(db$ij_dyad_ID,db$i_ID), ]

#number of observations per dyad (check how many=2)
#all have 2 members (but y is missing for 210 observations)
db <- db %>% group_by(ij_dyad_ID) %>% mutate(ij_dyad_ID_rec = row_number())
db <- db %>% group_by(ij_dyad_ID) %>% mutate(ij_dyad_ID_n=n())
print(db[,c("y","i_ID","j_ID","ij_dyad_ID","ij_dyad_ID_n","ij_dyad_ID_rec")], n=30)
table(db$ij_dyad_ID_n)
table(db$y, exclude=FALSE)

db$ij_ID <- seq(1, nrow(db))

db$ydonor <- db$y.donor.oriented
db$yrecip <- db$y

dblong <- db %>% pivot_longer(cols=c("ydonor","yrecip"), names_to="y_index", 
                              values_to="ylong")

dblong$m_ID <- dblong$i_ID*(dblong$y_index=="ydonor") + dblong$j_ID*(dblong$y_index=="yrecip")

dblong <- dblong %>% group_by(ij_dyad_ID,ij_dyad_ID_rec) %>% mutate(ij_dyad_mrole=row_number())

dblong$ij_dyad_m_ID <- as.numeric(as.factor(dblong$ij_dyad_ID*1000+dblong$m_ID))

dblong <- dblong[order(dblong$ij_dyad_ID,dblong$ij_ID,dblong$ij_dyad_m_ID), ]
dblong <- dblong %>% group_by(ij_dyad_ID,ij_ID) %>% mutate(ij_dyad_mindex=row_number())

dblong <- dblong[order(dblong$ij_dyad_ID,dblong$ij_ID,dblong$ij_dyad_mindex), ]

# Household ID of reporter
dblong$m_hh_ID <- dblong$k_ID*(dblong$y_index=="ydonor") + dblong$l_ID*(dblong$y_index=="yrecip")
# Household dyad reporter ID 
# m_hh_dyad_ID shared by dyads with reporters from same hh h(m) and alter in same hh h(m')
dblong$m_hh_dyad_ID <- as.numeric(as.factor(dblong$kl_dyad_ID*1000+dblong$m_hh_ID))

#sort by dyad ID (shared by i-j and j-i) then i_ID (actor)
dblong <- dblong[order(dblong$ij_dyad_ID,dblong$i_ID,dblong$ij_dyad_mrole), ]

#Omit records with missing ylong
dblong <- subset(dblong, !is.na(ylong))

#Number dyads
length(unique(dblong$ij_dyad_ID))

#Number directed dyads
length(unique(dblong$ij_ID))

#Number of observations per dyad
tmp <- dblong %>%
  group_by(ij_dyad_ID) %>%
  summarise(nrec=n()) 
table(tmp$nrec)



################################################################################
#Fit model in Stan

##Key variables for analysis:

#ylong response
#i_ID donor id
#j_ID recipient ID
#m_ID reporter ID
#ij_dyad_mrole reported by donor or recipient?
#ij_dyad_ID individual dyad ID (undirected)
#ij_dyad_m_ID reporter dyad ID (same |ij|m)
#ij_ID ID of directed relationship 
#k_ID ID of donor household
#l_ID ID of recipient household 
#m_hh_ID of reporter household
#kl_dyad_ID household dyad ID
#m_hh_dyad_ID household dyad ID with reporter from same household
#k_in_dyad: indicator to distinguish direction of tie between households when 
#filtered down to a specific kl_dyad_ID

#Calculate relevant counts for analysis
N <- nrow(dblong)                               #Number observations
N_ij_d <- length(unique(dblong$ij_dyad_ID))     #Number individual dyads (same ij)
N_ij_m <- length(unique(dblong$ij_dyad_m_ID))   #Number reporter dyads (same |ij|m)
N_kl_m <- length(unique(dblong$m_hh_dyad_ID))   #Number household dyads with reporter from same hh
N_ij <- length(unique(dblong$ij_ID))            #Number individual directed dyads
N_i_j <- max(length(unique(dblong$i_ID)),length(unique(dblong$j_ID))) #Number individuals
N_k_l <- max(length(unique(dblong$k_ID)),length(unique(dblong$l_ID))) #Number households
N_kl_d <- length(unique(dblong$kl_dyad_ID))     #Number household dyads

#Recalculate dyad IDs (to ensure numbered consecutively)
ij_dyad_ID <- as.numeric(as.factor(dblong$ij_dyad_ID))
ij_ID <- as.numeric(as.factor(dblong$ij_ID))
ij_dyad_m_ID <- as.numeric(as.factor(dblong$ij_dyad_m_ID))
kl_dyad_ID <- as.numeric(as.factor(dblong$kl_dyad_ID))
m_hh_dyad_ID <- as.numeric(as.factor(dblong$m_hh_dyad_ID))

household_dyad_index_1 <- data.frame(k_ID = dblong$k_ID, 
                                     l_ID = dblong$l_ID, 
                                     kl_dyad_ID = as.numeric(as.factor(dblong$kl_dyad_ID)), 
                                     k_in_dyad = dblong$k_in_dyad) %>%
  distinct() %>%
  arrange(kl_dyad_ID) %>%
  filter(k_in_dyad == 1) %>%
  select(k_ID, l_ID)

household_dyad_index_2 <- data.frame(k_ID = dblong$k_ID, 
                                     l_ID = dblong$l_ID, 
                                     kl_dyad_ID = as.numeric(as.factor(dblong$kl_dyad_ID)), 
                                     k_in_dyad = dblong$k_in_dyad) %>%
  distinct() %>%
  arrange(kl_dyad_ID) %>%
  filter(k_in_dyad == 2) %>%
  select(k_ID, l_ID)

directed_dyad_index <- data.frame(i_ID = dblong$i_ID, 
                                  j_ID = dblong$j_ID, 
                                  ij_dyad_ID = ij_dyad_ID, 
                                  ij_dyad_ID_rec= dblong$ij_dyad_ID_rec, 
                                  k_ID = dblong$k_ID, 
                                  l_ID = dblong$l_ID, 
                                  kl_dyad_ID = kl_dyad_ID, 
                                  k_in_dyad = dblong$k_in_dyad) %>%
  distinct() %>%
  arrange(i_ID, j_ID)

stan_data <- list(
  N= N, 
  N_ij_dyad= N_ij_d, 
  N_ij_m= N_ij_m, 
  N_ij= N_ij, 
  N_i_j= N_i_j, 
  N_k_l= N_k_l, 
  N_kl_dyad= N_kl_d, 
  N_kl_m = N_kl_m,
  i_ID= dblong$i_ID, 
  j_ID= dblong$j_ID,
  m_ID= dblong$m_ID,
  ij_dyad_ID= ij_dyad_ID,
  ij_ID= ij_ID,
  ij_dyad_ID_rec= dblong$ij_dyad_ID_rec,
  k_ID= dblong$k_ID,
  l_ID= dblong$l_ID,
  kl_dyad_ID= kl_dyad_ID,
  k_in_dyad= dblong$k_in_dyad,
  ij_dyad_m_ID= ij_dyad_m_ID,
  ij_dyad_mindex= dblong$ij_dyad_mindex,
  ij_dyad_mrole= dblong$ij_dyad_mrole,
  ij_dyad_mrole_donor = as.numeric(dblong$ij_dyad_mrole == 1),
  ij_dyad_mrole_recip = as.numeric(dblong$ij_dyad_mrole == 2),
  y= dblong$ylong,
  household_index_1 = household_dyad_index_1,
  household_index_2 = household_dyad_index_2,
  directed_dyad_index = directed_dyad_index,
  m_hh_ID = dblong$m_hh_ID,
  m_hh_dyad_ID = m_hh_dyad_ID
)

### MCMC settings
niter = 12000
nwarmup = 5000
nchains= 4
nrefresh = 50
nthin = 2
## Settings for testing
#niter = 40
#nwarmup = 20
#nchains = 2
#nrefresh = 10
#nthin = 1

start <- proc.time()

#Notes:
# - pi is used for deriving the household network
# - y_rep is used for posterior predictive model checks
#Both are large and require large amount of RAM for processing chains
#Preferable to monitor separately with increased thinning
fit_stan <- stan(
  file = "srm2lev.stan",
  data = stan_data, 
  chains = nchains,             
  warmup = nwarmup,         
  iter = niter,          
  cores = nchains,             
  refresh = nrefresh,
  thin = nthin,
  init_r = 0.2,
  control = list(adapt_delta = 0.95),
  seed = 20726,
  pars = c("b","tau_v_i_j_r","Rho_v_i_j_r","tau_v_ij_dyad_r","tau_v_k_l_r",
         "Rho_v_k_l_r","tau_v_kl_dyad_r","tau_v_i_j","Rho_v_i_j",
         "tau_v_ij_dyad","Rho_v_ij_dyad","tau_v_k_l","Rho_v_k_l",
         "tau_v_kl_dyad","Rho_v_kl_dyad", "pi", "y_rep"),
  include = T
)

runtime <- proc.time()-start

sampler_params <- get_sampler_params(fit_stan, inc_warmup = FALSE)

fit_keep <- list(
  draws = rstan::extract(fit_stan, permuted=FALSE),
  summary = summary(fit_stan)$summary,
  sampler_params = sampler_params,
  runtime = runtime,
  nchains = nchains,
  niter = niter,
  nwarmup = nwarmup
)

saveRDS(fit_keep,file="srm2lev.rds",compress="xz")

