# This code takes as input the network data and predicted probabilities of between-individual ties (pi_{i,j}).
# to compute the following:
# 1. Model-based predictions of between-household ties (aggregation and density models)
# 2. Descriptive measures of between-household ties from combining double-sampled reports or
#    using one report only (union method, i.e. binary 'any tie', and sample proportion)
# Centrality statistics are computed for each household network and compared using scatter plots

# Note that the manipulations of the network data was copied from srm2lev_Stan.R; not all is
# essential for the analysis of the between-household networks

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(matrixStats)
require(rstan)
rename <- dplyr::rename
require(PoissonBinomial)
require(poisbinom)
require(latex2exp)
library(igraph)

############################################################
# Input full dataset (including within and between-hh ties)
############################################################

#Data with between and within household dyads
dbw <- read.csv("nic_alldata.csv")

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
table(db$k_in_dyad)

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

#Number of observations per directed household dyad
dblong %>%
  group_by(kl_dyad_ID,k_in_dyad) %>%
  summarise(nob=n()) %>%
  ungroup %>%
  summarise(minob=min(nob),maxob=max(nob))

#Number of observations per household (as actor or partner)
dblong %>%
  group_by(k_ID) %>%
  summarise(nob=n()) %>%
  ungroup %>%
  summarise(minob=min(nob),maxob=max(nob))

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

directed_dyad_index <- data.frame(i_ID = dblong$i_ID, 
                                  j_ID = dblong$j_ID, 
                                  ij_dyad_ID = ij_dyad_ID, 
                                  ij_dyad_ID_rec= dblong$ij_dyad_ID_rec, #THIS WAS MODIFIED TO FIT THE NEW MODEL STRUCTURE
                                  k_ID = dblong$k_ID, 
                                  l_ID = dblong$l_ID, 
                                  kl_dyad_ID = kl_dyad_ID, 
                                  k_in_dyad = dblong$k_in_dyad) %>%
  distinct() %>%
  arrange(i_ID, j_ID)


#######################################
#Construct household edge weights
#######################################

posterior <- readRDS("srm2lev.rds")

new_dblong <- dblong %>% 
  ungroup() %>%
  mutate(
    i_ID = as.numeric(as.factor(dblong$i_ID)), 
    j_ID = as.numeric(as.factor(dblong$j_ID)),
    m_ID = as.numeric(as.factor(dblong$m_ID)),
    ij_dyad_ID = as.numeric(as.factor(dblong$ij_dyad_ID)),
    ij_ID = as.numeric(as.factor(dblong$ij_ID)),
    ij_dyad_m_ID = as.numeric(as.factor(dblong$ij_dyad_m_ID)),
    k_ID = as.numeric(as.factor(dblong$k_ID)),
    l_ID = as.numeric(as.factor(dblong$l_ID)),
    kl_dyad_ID = as.numeric(as.factor(dblong$kl_dyad_ID)),
    i_ID.orig = dblong$i_ID,
    j_ID.orig = dblong$j_ID,
    m_ID.orig = dblong$m_ID,
    k_ID.orig = dblong$k_ID,
    l_ID.orig = dblong$l_ID
  )

# Calculate between-household tie probabilities (density method)
posterior_array <- posterior$draws
posterior_df <- as.data.frame(apply(posterior_array, 3, as.vector, simplify = FALSE))
pi_posterior <- posterior_df[,grep("^pi", names(posterior_df), value=TRUE)]

pi <- cbind(directed_dyad_index, t(pi_posterior)) %>%
  gather(9:14008, key = "sim", value = "posterior") %>%
  select(k_ID, l_ID, kl_dyad_ID, k_in_dyad, sim, posterior) %>%
  group_by(k_ID, l_ID, kl_dyad_ID, k_in_dyad, sim) %>% #averaging at the household dyad level
  summarise(household_pi = mean(posterior)) %>%
  ungroup() 

or_function <- function(x){
  1-prod(1-x)
}

# function to calculate probability of at least 4 ties between households (aggregation, q=4)
p_binom_function <- function(x){
  ppoisbinom(3, x, lower_tail = F)
}
# function to calculate probability of at least 1 tie between households (aggregation, q=1)
p_binom_function_q1 <- function(x){
  ppbinom(0, x, lower.tail = F)
}

# calculate between-household tie probabilities (aggregation, q=4)
pi_prod <-  cbind(directed_dyad_index, t(pi_posterior)) %>%
  gather(9:14008, key = "sim", value = "posterior") %>%
  select(k_ID, l_ID, kl_dyad_ID, k_in_dyad, sim, posterior) %>%
  group_by(k_ID, l_ID, kl_dyad_ID, k_in_dyad, sim) %>% #averaging at the household dyad level
  summarise(household_pi_prod = p_binom_function(posterior)) %>%
  ungroup() 

# calculate between-household tie probabilities (aggregation, q=1)
pi_prod_q1 <-  cbind(directed_dyad_index, t(pi_posterior)) %>%
  gather(9:14008, key = "sim", value = "posterior") %>%
  select(k_ID, l_ID, kl_dyad_ID, k_in_dyad, sim, posterior) %>%
  group_by(k_ID, l_ID, kl_dyad_ID, k_in_dyad, sim) %>% #averaging at the household dyad level
  summarise(household_pi_prod_q1 = p_binom_function_q1(posterior)) %>%
  ungroup() 

# Calculate sample proportion of individual dyads in a household dyad with a tie (descriptive density method)
# calculate using combined double-sampled reports and actor and partner reports separately
# Combine with model-based measures in the same data frame
full_samp_prop <- new_dblong %>% group_by(k_ID, l_ID, kl_dyad_ID, k_in_dyad) %>% 
  summarize(kl_sum = sum(ylong), kl_n = n(), samp_prop = mean(ylong), 
            samp_prop_a=sum(ylong*(m_ID.orig==i_ID))/sum(m_ID.orig==i_ID),
            samp_prop_p=sum(ylong*(m_ID.orig==j_ID))/sum(m_ID.orig==j_ID),.groups = "keep") %>%
  ungroup() 

#Posterior means of edge prevalence 
mean(pi$household_pi)
mean(pi_prod$household_pi_prod)
mean(pi_prod_q1$household_pi_prod_q1)

########################################################
#Create network graphs and calculate centrality measures
########################################################

# calculate size of actor and partner households
k_size_df <- new_dblong %>% dplyr::select(k_ID, i_ID) %>% distinct() %>% group_by(k_ID) %>% summarise(k_size = n())
l_size_df <- new_dblong %>% dplyr::select(l_ID, j_ID) %>% distinct() %>% group_by(l_ID) %>% summarise(l_size = n())

# function to calculate summary statistics for centrality measures
centrality_sum <- function(x) {
  mean.x <- mean(x)
  sd.x <- sd(x)
  cv.x <- sd.x/mean.x
  return(c("mean"=mean.x, "sd"=sd.x, "coeff_var"=cv.x))
}


# The following commented-out code calculates posterior summaries of centrality measures from the 
# model-based network, together with 95% credible intervals

# To save time when re-running code, run the code below once to create master_posterior_df, 
# save as .rds and then input 

#POSTERIOR CALCULATIONS START

#DO THIS FOR EVERY SIM VALUE

#ERROR IN ITERATION 611 or 612 betweenness(pois_binom_graph, weights = 1/E(pois_binom_graph)$weight) - INVESTIGATE INCREDIBLY SMALL NEGATIVE VALUE - MAKE POSITIVE

#sims <- 14000

# master_posterior_df <- data.frame()
# 
# for(i in 1:sims){
# 
#   pi_sim <- pi %>% filter(sim == i) %>%
#     select(-sim)
#   pi_prod_sim <- pi_prod %>% filter(sim == i) %>%
#     select(-sim)
#   pi_prod_q1_sim <- pi_prod_q1 %>% filter(sim == i)
# 
# 
#   full_samp_prop_sim <- full_samp_prop %>%
#     full_join(pi_sim, by = c("kl_dyad_ID", "k_in_dyad", "k_ID", "l_ID")) %>%
#     full_join(pi_prod_sim, by = c("kl_dyad_ID", "k_in_dyad", "k_ID", "l_ID")) %>%
#     full_join(pi_prod_q1_sim, by = c("kl_dyad_ID", "k_in_dyad", "k_ID", "l_ID")) %>%
#     arrange(kl_dyad_ID) %>%
#     ungroup() %>%
#     mutate(household_pi_prod = ifelse(household_pi_prod < 0, 0, household_pi_prod)) %>%
#     mutate(sim = as.numeric(sim))
# 
# 
#   #create huge sim dataframe
# 
#   pois_binom_edge_list <- as.matrix(full_samp_prop_sim %>% dplyr::select(k_ID, l_ID))
# 
#   ## Model-based aggregation, q=4
#
#   pois_binom_graph <- graph_from_edgelist(pois_binom_edge_list)
#   E(pois_binom_graph)$weight <- full_samp_prop_sim$household_pi_prod
#   pois_betweeness <- betweenness(pois_binom_graph, weights = 1/E(pois_binom_graph)$weight)/max(betweenness(pois_binom_graph, weights = 1/E(pois_binom_graph)$weight))
#   pois_eigen <- eigen_centrality(pois_binom_graph, directed=TRUE)$vector
#   pois_out_degree <- rowSums(get.adjacency(pois_binom_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(pois_binom_graph, attr = "weight", sparse = F))))
#   pois_in_degree <- colSums(get.adjacency(pois_binom_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(pois_binom_graph, attr = "weight", sparse = F))))
#   # unstandardised betweenness
#   pois_betweeness_us <- betweenness(pois_binom_graph, weights = 1/E(pois_binom_graph)$weight)
#   # unstandardised in and out-degree
#   pois_out_degree_us <- rowSums(get.adjacency(pois_binom_graph, attr = "weight", sparse = F))
#   pois_in_degree_us <- colSums(get.adjacency(pois_binom_graph, attr = "weight", sparse = F))
# 
#   cen.lst <- list(pois_eigen,pois_betweeness,pois_out_degree,pois_in_degree)
#   cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
#   names(cen.tmp) <- c("eigen", "bet", "out_deg", "in_deg")
#   #print(cen.tmp, digits=3)
# 
#   ## Model-based aggregation, q=1
#
#   pois_binom_graph_q1 <- graph_from_edgelist(pois_binom_edge_list)
#   E(pois_binom_graph_q1)$weight <- full_samp_prop_sim$household_pi_prod_q1
#   pois_betweeness_q1 <- betweenness(pois_binom_graph_q1, weights = 1/E(pois_binom_graph_q1)$weight)/max(betweenness(pois_binom_graph_q1, weights = 1/E(pois_binom_graph_q1)$weight))
#   pois_eigen_q1 <- eigen_centrality(pois_binom_graph_q1, directed=TRUE)$vector
#   pois_out_degree_q1 <- rowSums(get.adjacency(pois_binom_graph_q1, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(pois_binom_graph_q1, attr = "weight", sparse = F))))
#   pois_in_degree_q1 <- colSums(get.adjacency(pois_binom_graph_q1, attr = "weight", sparse = F))/(max(colSums(get.adjacency(pois_binom_graph_q1, attr = "weight", sparse = F))))
#   # unstandardised betweenness
#   pois_betweeness_q1_us <- betweenness(pois_binom_graph_q1, weights = 1/E(pois_binom_graph_q1)$weight)
#   # unstandardised in and out-degree
#   pois_out_degree_q1_us <- rowSums(get.adjacency(pois_binom_graph_q1, attr = "weight", sparse = F))
#   pois_in_degree_q1_us <- colSums(get.adjacency(pois_binom_graph_q1, attr = "weight", sparse = F))
# 
#   cen.lst <- list(pois_eigen_q1,pois_betweeness_q1,pois_out_degree_q1,pois_in_degree_q1)
#   cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
#   names(cen.tmp) <- c("eigen", "bet", "out_deg", "in_deg")
#   #print(cen.tmp, digits=3)
# 
#   ## Model-based density
# 
#   samp_edge_list <- as.matrix(full_samp_prop_sim %>% dplyr::select(k_ID, l_ID))
#   samp_graph <- graph_from_edgelist(samp_edge_list)
#   E(samp_graph)$weight <- full_samp_prop_sim$household_pi
#   samp_betweeness <- betweenness(samp_graph, weights = 1/E(samp_graph)$weight)/max(betweenness(samp_graph, weights = 1/E(samp_graph)$weight))
#   samp_eigen <- eigen_centrality(samp_graph, directed=TRUE)$vector
#   samp_out_degree <- rowSums(get.adjacency(samp_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(samp_graph, attr = "weight", sparse = F))))
#   samp_in_degree <- colSums(get.adjacency(samp_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(samp_graph, attr = "weight", sparse = F))))
#   # unstandardised betweenness
#   samp_betweeness_us <- betweenness(samp_graph, weights = 1/E(samp_graph)$weight)
#   # unstandardised in and out-degree
#   samp_out_degree_us <- rowSums(get.adjacency(samp_graph, attr = "weight", sparse = F))
#   samp_in_degree_us <- colSums(get.adjacency(samp_graph, attr = "weight", sparse = F))
# 
#   cen.lst <- list(samp_betweeness,samp_eigen,samp_out_degree, samp_in_degree)
#   cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
#   names(cen.tmp) <- c("bet", "eigen", "out_deg", "in_deg")
#   #print(cen.tmp, digits=3)
# 
#   master_posterior_df <- rbind(master_posterior_df,
#                                data.frame(samp_betweeness = samp_betweeness, samp_eigen = samp_eigen,
#                                           samp_out_degree = samp_out_degree, samp_in_degree = samp_in_degree,
#                                           pois_eigen = pois_eigen, pois_betweeness = pois_betweeness,
#                                           pois_out_degree = pois_out_degree, pois_in_degree = pois_in_degree,
#                                           pois_eigen_q1 = pois_eigen_q1, pois_betweeness_q1 = pois_betweeness_q1,
#                                           pois_out_degree_q1 = pois_out_degree_q1, pois_in_degree_q1 = pois_in_degree_q1,
#                                           pois_betweeness_us = pois_betweeness_us,
#                                           pois_out_degree_us = pois_out_degree_us,
#                                           pois_in_degree_us = pois_in_degree_us,
#                                           pois_betweeness_q1_us = pois_betweeness_q1_us,
#                                           pois_out_degree_q1_us = pois_out_degree_q1_us,
#                                           pois_in_degree_q1_us = pois_in_degree_q1_us,
#                                           samp_betweeness_us = samp_betweeness_us,
#                                           samp_in_degree_us = samp_in_degree_us,
#                                           samp_out_degree_us = samp_out_degree_us,
#                                           sim = i))
# 
#   print(i)
# 
# 
# }


#POSTERIOR CALCULATIONS END

#saveRDS(master_posterior_df, file = "master_posterior_df.rds")

#END OF COMMENTED OUT SECTION


samp_edge_list <- as.matrix(full_samp_prop %>% dplyr::select(k_ID, l_ID))

union_edge_list <- as.matrix(full_samp_prop %>% dplyr::select(k_ID, l_ID))
union_graph <- graph_from_edgelist(samp_edge_list)
E(union_graph)$weight <- ifelse(full_samp_prop$samp_prop>0,1,0)
union_betweeness <- betweenness(union_graph, weights = 1/E(union_graph)$weight)/max(betweenness(union_graph, , weights = 1/E(union_graph)$weight))
union_eigen <- eigen_centrality(union_graph, directed=TRUE)$vector
union_out_degree <- rowSums(get.adjacency(union_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(union_graph, attr = "weight", sparse = F))))
union_in_degree <- colSums(get.adjacency(union_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(union_graph, attr = "weight", sparse = F))))
# unstandardised in and out-degree
union_out_degree_us <- rowSums(get.adjacency(union_graph, attr = "weight", sparse = F))
union_in_degree_us <- colSums(get.adjacency(union_graph, attr = "weight", sparse = F))

cen.lst <- list(union_betweeness,union_eigen,union_out_degree,union_in_degree)
cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
names(cen.tmp) <- c("bet", "eigen", "out_deg", "in_deg")
print(cen.tmp, digits=3)

## Union graph (actor reports)

union_a_edge_list <- as.matrix(full_samp_prop %>% dplyr::select(k_ID, l_ID))
union_a_graph <- graph_from_edgelist(samp_edge_list)
E(union_a_graph)$weight <- ifelse(full_samp_prop$samp_prop_a>0,1,0)
union_a_betweeness <- betweenness(union_a_graph, weights = 1/E(union_a_graph)$weight)/max(betweenness(union_a_graph, , weights = 1/E(union_a_graph)$weight))
union_a_eigen <- eigen_centrality(union_a_graph, directed=TRUE)$vector
union_a_out_degree <- rowSums(get.adjacency(union_a_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(union_a_graph, attr = "weight", sparse = F))))
union_a_in_degree <- colSums(get.adjacency(union_a_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(union_a_graph, attr = "weight", sparse = F))))
# unstandardised in and out-degree
union_a_out_degree_us <- rowSums(get.adjacency(union_a_graph, attr = "weight", sparse = F))
union_a_in_degree_us <- colSums(get.adjacency(union_a_graph, attr = "weight", sparse = F))

cen.lst <- list(union_a_betweeness,union_a_eigen,union_a_out_degree,union_a_in_degree)
cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
names(cen.tmp) <- c("bet", "eigen", "out_deg", "in_deg")
print(cen.tmp, digits=3)

## Union graph (partner reports)

union_p_edge_list <- as.matrix(full_samp_prop %>% dplyr::select(k_ID, l_ID))
union_p_graph <- graph_from_edgelist(samp_edge_list)
E(union_p_graph)$weight <- ifelse(full_samp_prop$samp_prop_p>0,1,0)
union_p_betweeness <- betweenness(union_p_graph, weights = 1/E(union_p_graph)$weight)/max(betweenness(union_p_graph, , weights = 1/E(union_p_graph)$weight))
union_p_eigen <- eigen_centrality(union_p_graph, directed=TRUE)$vector
union_p_out_degree <- rowSums(get.adjacency(union_p_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(union_p_graph, attr = "weight", sparse = F))))
union_p_in_degree <- colSums(get.adjacency(union_p_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(union_p_graph, attr = "weight", sparse = F))))
# unstandardised in and out-degree
union_p_out_degree_us <- rowSums(get.adjacency(union_p_graph, attr = "weight", sparse = F))
union_p_in_degree_us <- colSums(get.adjacency(union_p_graph, attr = "weight", sparse = F))

cen.lst <- list(union_p_betweeness,union_p_eigen,union_p_out_degree,union_p_in_degree)
cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
names(cen.tmp) <- c("bet", "eigen", "out_deg", "in_deg")
print(cen.tmp, digits=3)


## Sample proportion graph 

unionp_edge_list <- as.matrix(full_samp_prop %>% dplyr::select(k_ID, l_ID))
unionp_graph <- graph_from_edgelist(samp_edge_list)
E(unionp_graph)$weight <- full_samp_prop$samp_prop
unionp_betweeness <- betweenness(unionp_graph, weights = 1/E(unionp_graph)$weight)/max(betweenness(unionp_graph, , weights = 1/E(unionp_graph)$weight))
unionp_eigen <- eigen_centrality(unionp_graph, directed=TRUE)$vector
unionp_out_degree <- rowSums(get.adjacency(unionp_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(unionp_graph, attr = "weight", sparse = F))))
unionp_in_degree <- colSums(get.adjacency(unionp_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(unionp_graph, attr = "weight", sparse = F))))
# unstandardised in and out-degree
unionp_out_degree_us <- rowSums(get.adjacency(unionp_graph, attr = "weight", sparse = F))
unionp_in_degree_us <- colSums(get.adjacency(unionp_graph, attr = "weight", sparse = F))

cen.lst <- list(unionp_betweeness,unionp_eigen,unionp_out_degree,unionp_in_degree)
cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
names(cen.tmp) <- c("bet", "eigen", "out_deg", "in_deg")
print(cen.tmp, digits=3)

## Sample proportion graph (actor reports)

unionp_a_edge_list <- as.matrix(full_samp_prop %>% dplyr::select(k_ID, l_ID))
unionp_a_graph <- graph_from_edgelist(samp_edge_list)
E(unionp_a_graph)$weight <- full_samp_prop$samp_prop_a
unionp_a_betweeness <- betweenness(unionp_a_graph, weights = 1/E(unionp_a_graph)$weight)/max(betweenness(unionp_a_graph, , weights = 1/E(unionp_a_graph)$weight))
unionp_a_eigen <- eigen_centrality(unionp_a_graph, directed=TRUE)$vector
unionp_a_out_degree <- rowSums(get.adjacency(unionp_a_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(unionp_a_graph, attr = "weight", sparse = F))))
unionp_a_in_degree <- colSums(get.adjacency(unionp_a_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(unionp_a_graph, attr = "weight", sparse = F))))
# unstandardised in and out-degree
unionp_a_out_degree_us <- rowSums(get.adjacency(unionp_a_graph, attr = "weight", sparse = F))
unionp_a_in_degree_us <- colSums(get.adjacency(unionp_a_graph, attr = "weight", sparse = F))

cen.lst <- list(unionp_a_betweeness,unionp_a_eigen,unionp_a_out_degree,unionp_a_in_degree)
cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
names(cen.tmp) <- c("bet", "eigen", "out_deg", "in_deg")
print(cen.tmp, digits=3)

## Sample proportion graph (partner reports)

unionp_p_edge_list <- as.matrix(full_samp_prop %>% dplyr::select(k_ID, l_ID))
unionp_p_graph <- graph_from_edgelist(samp_edge_list)
E(unionp_p_graph)$weight <- full_samp_prop$samp_prop_p
unionp_p_betweeness <- betweenness(unionp_p_graph, weights = 1/E(unionp_p_graph)$weight)/max(betweenness(unionp_p_graph, , weights = 1/E(unionp_p_graph)$weight))
unionp_p_eigen <- eigen_centrality(unionp_p_graph, directed=TRUE)$vector
unionp_p_out_degree <- rowSums(get.adjacency(unionp_p_graph, attr = "weight", sparse = F))/(max(rowSums(get.adjacency(unionp_p_graph, attr = "weight", sparse = F))))
unionp_p_in_degree <- colSums(get.adjacency(unionp_p_graph, attr = "weight", sparse = F))/(max(colSums(get.adjacency(unionp_p_graph, attr = "weight", sparse = F))))
# unstandardised in and out-degree
unionp_p_out_degree_us <- rowSums(get.adjacency(unionp_p_graph, attr = "weight", sparse = F))
unionp_p_in_degree_us <- colSums(get.adjacency(unionp_p_graph, attr = "weight", sparse = F))

cen.lst <- list(unionp_p_betweeness,unionp_p_eigen,unionp_p_out_degree,unionp_p_in_degree)
cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
names(cen.tmp) <- c("bet", "eigen", "out_deg", "in_deg")
print(cen.tmp, digits=3)



master_posterior_df <- readRDS("master_posterior_df.rds")
sims <- 14000
master_posterior_df <- cbind(hhID = rep(1:32, sims), master_posterior_df)

summary_master_posterior_df <- master_posterior_df %>%
  group_by(hhID) %>%
  summarize(across(everything(), 
                   list(mean = mean, 
                        low = ~ quantile(.x, probs = 0.025), 
                        up = ~ quantile(.x, probs = 0.975)) ), 
            .groups = "keep") %>%
  select(-sim_mean, -sim_low, -sim_up)

#############################################################################################
# Combine centrality measures from different methods (with 95% CIs for model-based measures)
#############################################################################################

between.df <- data.frame(cbind(hhID=c(1:32),union=union_betweeness,union_a=union_a_betweeness,
                               union_p=union_p_betweeness,unionp=unionp_betweeness,
                               unionp_a=unionp_a_betweeness,unionp_p=unionp_p_betweeness,
                               agg= summary_master_posterior_df$pois_betweeness_mean,
                               agg_low = summary_master_posterior_df$pois_betweeness_low,
                               agg_up = summary_master_posterior_df$pois_betweeness_up,
                               agg_q1=summary_master_posterior_df$pois_betweeness_q1_mean,
                               agg_q1_low = summary_master_posterior_df$pois_betweeness_q1_low,
                               agg_q1_up = summary_master_posterior_df$pois_betweeness_q1_up,
                               dens= summary_master_posterior_df$samp_betweeness_mean,
                               dens_low = summary_master_posterior_df$samp_betweeness_low,
                               dens_up = summary_master_posterior_df$samp_betweeness_up,
                               size=k_size_df$k_size))

eigen.df <- data.frame(cbind(hhID=c(1:32),union=union_eigen,union_a=union_a_eigen,
                             union_p=union_p_eigen,unionp=unionp_eigen,
                             unionp_a=unionp_a_eigen,unionp_p=unionp_p_eigen,
                             agg= summary_master_posterior_df$pois_eigen_mean,
                             agg_low = summary_master_posterior_df$pois_eigen_low,
                             agg_up = summary_master_posterior_df$pois_eigen_up,
                             agg_q1= summary_master_posterior_df$pois_eigen_q1_mean,
                             agg_q1_low = summary_master_posterior_df$pois_eigen_q1_low,
                             agg_q1_up = summary_master_posterior_df$pois_eigen_q1_up,
                             dens = summary_master_posterior_df$samp_eigen_mean,
                             dens_low = summary_master_posterior_df$samp_eigen_low,
                             dens_up = summary_master_posterior_df$samp_eigen_up,
                             size=k_size_df$k_size))

outdeg.df <- data.frame(cbind(hhID=c(1:32),union=union_out_degree,union_a=union_a_out_degree,
                              union_p=union_p_out_degree,unionp=unionp_out_degree,
                              unionp_a=unionp_a_out_degree,unionp_p=unionp_p_out_degree,
                              agg= summary_master_posterior_df$pois_out_degree_mean,
                              agg_low = summary_master_posterior_df$pois_out_degree_low,
                              agg_up = summary_master_posterior_df$pois_out_degree_up,
                              agg_q1= summary_master_posterior_df$pois_out_degree_q1_mean,
                              agg_q1_low = summary_master_posterior_df$pois_out_degree_q1_low,
                              agg_q1_up = summary_master_posterior_df$pois_out_degree_q1_up,
                              dens = summary_master_posterior_df$samp_out_degree_mean,
                              dens_low = summary_master_posterior_df$samp_out_degree_low,
                              dens_up = summary_master_posterior_df$samp_out_degree_up,
                              size=k_size_df$k_size))

indeg.df <- data.frame(cbind(hhID=c(1:32),union=union_in_degree,union_a=union_a_in_degree,
                             union_p=union_p_in_degree,unionp=unionp_in_degree,
                             unionp_a=unionp_a_in_degree,unionp_p=unionp_p_in_degree,
                             agg= summary_master_posterior_df$pois_in_degree_mean,
                             agg_low = summary_master_posterior_df$pois_in_degree_low,
                             agg_up = summary_master_posterior_df$pois_in_degree_up,
                             agg_q1= summary_master_posterior_df$pois_in_degree_q1_mean,
                             agg_q1_low = summary_master_posterior_df$pois_in_degree_q1_low,
                             agg_q1_up = summary_master_posterior_df$pois_in_degree_q1_up,
                             dens = summary_master_posterior_df$samp_in_degree_mean,
                             dens_low = summary_master_posterior_df$samp_in_degree_low,
                             dens_up = summary_master_posterior_df$samp_in_degree_up,
                             size=k_size_df$k_size))

#Unstandardised in and out-degree
indeg_us.df <- data.frame(cbind(hhID=c(1:32),union=union_in_degree_us,union_a=union_a_in_degree_us,
                                union_p=union_p_in_degree_us,unionp=unionp_in_degree_us,
                                unionp_a=unionp_a_in_degree_us,unionp_p=unionp_p_in_degree_us,
                                agg= summary_master_posterior_df$pois_in_degree_us_mean,
                                agg_low = summary_master_posterior_df$pois_in_degree_us_low,
                                agg_up = summary_master_posterior_df$pois_in_degree_us_up,
                                agg_q1= summary_master_posterior_df$pois_in_degree_q1_us_mean,
                                agg_q1_low = summary_master_posterior_df$pois_in_degree_q1_us_low,
                                agg_q1_up = summary_master_posterior_df$pois_in_degree_q1_us_up,
                                dens = summary_master_posterior_df$samp_in_degree_us_mean,
                                dens_low = summary_master_posterior_df$samp_in_degree_us_low,
                                dens_up = summary_master_posterior_df$samp_in_degree_us_up,
                                size=k_size_df$k_size))

outdeg_us.df <- data.frame(cbind(hhID=c(1:32),union=union_out_degree_us,union_a=union_a_out_degree_us,
                                 union_p=union_p_out_degree_us,unionp=unionp_out_degree_us,
                                 unionp_a=unionp_a_out_degree_us,unionp_p=unionp_p_out_degree_us,
                                 agg= summary_master_posterior_df$pois_out_degree_us_mean,
                                 agg_low = summary_master_posterior_df$pois_out_degree_us_low,
                                 agg_up = summary_master_posterior_df$pois_out_degree_us_up,
                                 agg_q1= summary_master_posterior_df$pois_out_degree_q1_us_mean,
                                 agg_q1_low = summary_master_posterior_df$pois_out_degree_q1_us_low,
                                 agg_q1_up = summary_master_posterior_df$pois_out_degree_q1_us_up,
                                 dens = summary_master_posterior_df$samp_out_degree_us_mean,
                                 dens_low = summary_master_posterior_df$samp_out_degree_us_low,
                                 dens_up = summary_master_posterior_df$samp_out_degree_us_up,
                                 size=k_size_df$k_size))


#Coefficient of variation for betweenness: union vs aggregation_q1
cen.lst <- list(between.df$union,between.df$agg_q1,between.df$agg)
cen.tmp <- lapply(cen.lst, FUN=centrality_sum)
names(cen.tmp) <- c("union", "agg-q1","agg-q4")
print(cen.tmp, digits=3)

#Correlation between model-based density and aggregation eigenvector centrality by household size
cor(eigen.df$agg,eigen.df$dens)
tmp <- subset(eigen.df,size>=2 & size <=4)
nrow(tmp)
cor(tmp$agg,tmp$dens)
tmp <- subset(eigen.df,size==2)
nrow(tmp)
cor(tmp$agg,tmp$dens)

############################################################################
# Comparisions of centrality measures from different methods 
############################################################################

## Figure 1: Model-based aggregation vs density 
agg_dens_df <- rbind(cbind(subset(between.df,select=c(hhID, agg, agg_low, agg_up,
                                                      dens, dens_low, dens_up,
                                                      size)),centrality="Betweenness"),
                     cbind(subset(eigen.df,select=c(hhID, agg, agg_low, agg_up,
                                                    dens, dens_low, dens_up,
                                                    size)),centrality="Eigenvector centrality"),
                     cbind(subset(indeg.df,select=c(hhID,agg, agg_low, agg_up,
                                                    dens, dens_low, dens_up,
                                                    size)),centrality="In-degree"),
                     cbind(subset(outdeg.df,select=c(hhID,agg, agg_low, agg_up,
                                                     dens, dens_low, dens_up,
                                                     size)),centrality="Out-degree"))

agg_dens_plot <- agg_dens_df  %>%
  ggplot(aes(x = dens, y = agg, size = size)) +
  geom_point(alpha = 0.5) + facet_wrap(.~centrality) +
  theme_classic(base_size = 14) +
  labs(x = "Density", y = "Aggregation", size = "Adults in HH") +
  theme(legend.position = "bottom")
agg_dens_plot

## Figure S5: Figure 1 with credible Intervals
agg_dens_plot_credible <- agg_dens_df  %>%
  ggplot(aes(x = dens, y = agg)) +
  geom_errorbar(aes(ymin = agg_low, ymax = agg_up), size = 0.7, width = 0.03, alpha = 0.1) +
  geom_errorbar(aes(xmin = dens_low, xmax = dens_up), size = 0.5, width = 0.03, alpha = 0.1) +
  geom_point(size = 0.5) + 
  facet_wrap(.~centrality) +
  theme_classic(base_size = 14) +
  labs(x = "Density", y = "Aggregation", size = "Adults in HH") +
  theme(legend.position = "bottom")
agg_dens_plot_credible 


ggsave("centrality_plot_alt.pdf", agg_dens_plot, width = 10, height = 7)

ggsave("Figure_1_Credible.pdf", agg_dens_plot_credible, width = 10, height = 7)

## Figure S1: Model-based aggregation (q1) vs union
agg_df <- rbind(cbind(subset(between.df,select=c(hhID,agg_q1, union,size)),centrality="Betweenness"),
                cbind(subset(eigen.df,select=c(hhID,agg_q1,union,size)),centrality="Eigenvector centrality"),
                cbind(subset(indeg.df,select=c(hhID,agg_q1,union,size)),centrality="In-degree"),
                cbind(subset(outdeg.df,select=c(hhID,agg_q1,union,size)),centrality="Out-degree"))
agg_plot <- agg_df  %>%
  ggplot(aes(x = union, y = agg_q1, size = size)) +
  geom_point(alpha = 0.5) + facet_wrap(.~centrality) +
  stat_cor(method = "pearson", label.x = 0, label.y = 1, aes(label = ..r.label..),size=3) +
  theme_classic(base_size = 14) +
  labs(x = "Union", y = "Model-based aggregation (q=1)", size = "Adults in HH") +
  theme(legend.position = "bottom")
agg_plot

ggsave("Agg_cen.pdf", agg_plot, width = 10, height = 7)

## Figure S2: Model-based density vs sample proportion
# dens_cen
dens_df <- rbind(cbind(subset(between.df,select=c(hhID,dens,unionp,size)),centrality="Betweenness"),
                 cbind(subset(eigen.df,select=c(hhID,dens,unionp,size)),centrality="Eigenvector centrality"),
                 cbind(subset(indeg.df,select=c(hhID,dens,unionp,size)),centrality="In-degree"),
                 cbind(subset(outdeg.df,select=c(hhID,dens,unionp,size)),centrality="Out-degree"))
dens_plot <- dens_df  %>%
  ggplot(aes(x = unionp, y = dens, size = size)) +
  geom_point(alpha = 0.5) + facet_wrap(.~centrality) +
  stat_cor(method = "pearson", label.x = 0, label.y = 1, aes(label = ..r.label..),size=3) +
  theme_classic(base_size = 14) +
  labs(x = "Sample proportion", y = "Model-based density", size = "Adults in HH") +
  theme(legend.position = "bottom")
dens_plot

ggsave("Dens_cen.pdf", dens_plot, width = 10, height = 7)


## Figure S3: Model-based aggregation (q1) vs union for (unstandardised) degree by reporter
# agg_ap_deg
agg_ap_deg_df <- rbind(cbind(setNames(subset(indeg_us.df, select = c(hhID,agg_q1,union_a)), c("hhID", "agg_q1", "union")),centrality="In-degree (actor)"),
                       cbind(setNames(subset(indeg_us.df, select = c(hhID,agg_q1,union_p)), c("hhID", "agg_q1", "union")),centrality="In-degree (partner)"),
                       cbind(setNames(subset(outdeg_us.df, select = c(hhID,agg_q1,union_a)), c("hhID", "agg_q1", "union")),centrality="Out-degree (actor)"),
                       cbind(setNames(subset(outdeg_us.df, select = c(hhID,agg_q1,union_p)), c("hhID", "agg_q1", "union")),centrality="Out-degree (partner)"))
agg_ap_deg_plot <- agg_ap_deg_df %>%
  ggplot(aes(x = union, y = agg_q1)) +
  geom_point(alpha = 0.5) + facet_wrap(.~centrality) +
  stat_cor(method = "pearson", label.x = 1, label.y = 31, aes(label = ..r.label..),size=3) +
  theme_classic(base_size = 14) +
  labs(x = "Union", y = "Model-based aggregation (q=1)") 
agg_ap_deg_plot

ggsave("Agg_ap_deg.pdf", agg_ap_deg_plot, width = 10, height = 7)


## Figure S4: Model-based density vs sample proportion for (unstandardised) degree by reporter
# dens_ap_deg
dens_ap_deg_df <- rbind(cbind(setNames(subset(indeg_us.df, select = c(hhID,dens,unionp_a)), c("hhID", "dens", "unionp")),centrality="In-degree (actor)"),
                        cbind(setNames(subset(indeg_us.df, select = c(hhID,dens,unionp_p)), c("hhID", "dens", "unionp")),centrality="In-degree (partner)"),
                        cbind(setNames(subset(outdeg_us.df, select = c(hhID,dens,unionp_a)), c("hhID", "dens", "unionp")),centrality="Out-degree (actor)"),
                        cbind(setNames(subset(outdeg_us.df, select = c(hhID,dens,unionp_p)), c("hhID", "dens", "unionp")),centrality="Out-degree (partner)"))
dens_ap_deg_plot <- dens_ap_deg_df %>%
  ggplot(aes(x = unionp, y = dens)) +
  geom_point(alpha = 0.5) + facet_wrap(.~centrality) +
  stat_cor(method = "pearson", label.x = 1, label.y = 16, aes(label = ..r.label..),size=3) +
  theme_classic(base_size = 14) +
  labs(x = "Sample proportion", y = "Model-based density")
dens_ap_deg_plot

ggsave("Dens_ap_deg.pdf", dens_ap_deg_plot, width = 10, height = 7)

#Figure S6: Shrinkage
dens_shrink_plot <- pi %>%
  group_by(k_ID, l_ID, kl_dyad_ID, k_in_dyad) %>%
  summarise(household_pi_mean = mean(household_pi)) %>%
  left_join(full_samp_prop, by = c("k_ID", "l_ID", "kl_dyad_ID", "k_in_dyad")) %>%
  mutate(shrinkage = household_pi_mean - samp_prop) %>%
  ggplot(aes(x = kl_n, y = shrinkage)) + theme_classic(base_size = 16) +
  geom_point(size = 1.2, alpha = 0.5) +
  labs(x = "Number of observations for household dyad", 
       y = "Model prediction (density method) - Sample proportion")
dens_shrink_plot

ggsave("Dens_shrinkage.pdf", dens_shrink_plot, width = 10, height = 7)


