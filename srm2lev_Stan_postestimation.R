# Retrieves MCMC chains from Stan for calculating posterior summaries of parameters,
# VPCs and model-implied correlations

rm(list = ls())

library(dplyr)
library(tidyr)
library(coda)
library(matrixStats)
library(mvtnorm)
require(rstan)
rename <- dplyr::rename
library(posterior)


#######################################################################
#Input chains from Stan model fit and calculate posterior summaries of
#parameters and VPCs
#######################################################################

fit_keep <- readRDS("srm2lev.rds")

posterior_array <- fit_keep$draws

posterior <- apply(posterior_array, 3, as.vector, simplify = FALSE)

### Extract chains for model parameters

# Measurement model
b.cons <- posterior$'b[1]'
b.rp <- posterior$'b[2]'
sigma2.ra.1 <- (posterior$'tau_v_i_j_r[1]')^2
sigma2.rp.1 <- (posterior$'tau_v_i_j_r[2]')^2
rho.rap.1 <- posterior$'Rho_v_i_j_r[2,1]'
sigma2.rd.1 <- (posterior$'tau_v_ij_dyad_r')^2
sigma2.ra.2 <- (posterior$'tau_v_k_l_r[1]')^2
sigma2.rp.2 <- (posterior$'tau_v_k_l_r[2]')^2
rho.rap.2 <- posterior$'Rho_v_k_l_r[2,1]'
sigma2.rd.2 <- (posterior$'tau_v_kl_dyad_r')^2

# Structural model
sigma2.a.1 <- (posterior$'tau_v_i_j[1]')^2
sigma2.p.1 <- (posterior$'tau_v_i_j[2]')^2
rho.ap.1 <- posterior$'Rho_v_i_j[2,1]'
sigma2.d.1 <- (posterior$'tau_v_ij_dyad')^2
rho.dd.1 <- posterior$'Rho_v_ij_dyad[2,1]'
sigma2.a.2 <- (posterior$'tau_v_k_l[1]')^2
sigma2.p.2 <- (posterior$'tau_v_k_l[2]')^2
rho.ap.2 <- posterior$'Rho_v_k_l[2,1]'
sigma2.d.2 <- (posterior$'tau_v_kl_dyad')^2
rho.dd.2 <- posterior$'Rho_v_kl_dyad[1,2]'

par <- cbind(b.cons,b.rp,sigma2.ra.1,sigma2.rp.1,rho.rap.1,sigma2.rd.1,
             sigma2.ra.2,sigma2.rp.2,rho.rap.2,sigma2.rd.2,
             sigma2.a.1,sigma2.p.1,rho.ap.1,sigma2.d.1,rho.dd.1,
             sigma2.a.2,sigma2.p.2,rho.ap.2,sigma2.d.2,rho.dd.2)

### Calculate chains for VPCs

#Calculate VPCs for structural model with var(z) in denominator
par <- cbind(par, totvar.z=par[,"sigma2.a.1"]+par[,"sigma2.p.1"] +
               par[,"sigma2.d.1"] + 
               par[,"sigma2.a.2"] + par[,"sigma2.p.2"] + 
               par[,"sigma2.d.2"])
par <- cbind(par, VPC.z.a.1=100*par[,"sigma2.a.1"]/par[,"totvar.z"])
par <- cbind(par, VPC.z.p.1=100*par[,"sigma2.p.1"]/par[,"totvar.z"])
par <- cbind(par, VPC.z.d.1=100*par[,"sigma2.d.1"]/par[,"totvar.z"])
par <- cbind(par, VPC.z.a.2=100*par[,"sigma2.a.2"]/par[,"totvar.z"])
par <- cbind(par, VPC.z.p.2=100*par[,"sigma2.p.2"]/par[,"totvar.z"])
par <- cbind(par, VPC.z.d.2=100*par[,"sigma2.d.2"]/par[,"totvar.z"])

#Calculate VPCs for measurement model with total variance in denominator
#Distinguish total variance for actor reports (ya) and partner reports (yp)
par <- cbind(par, totvar.ya=par[,"totvar.z"] + 
               par[,"sigma2.ra.1"]+par[,"sigma2.ra.2"]+
               par[,"sigma2.rd.1"] + par[,"sigma2.rd.2"] + 1)
par <- cbind(par, totvar.yp=par[,"totvar.z"] + 
               par[,"sigma2.rp.1"]+par[,"sigma2.rp.2"]+
               par[,"sigma2.rd.1"] + par[,"sigma2.rd.2"] + 1)
par <- cbind(par, VPC.ya.ra.1=100*par[,"sigma2.ra.1"]/par[,"totvar.ya"])
par <- cbind(par, VPC.ya.ra.2=100*par[,"sigma2.ra.2"]/par[,"totvar.ya"])
par <- cbind(par, VPC.ya.rd.1=100*par[,"sigma2.rd.1"]/par[,"totvar.ya"])
par <- cbind(par, VPC.ya.rd.2=100*par[,"sigma2.rd.2"]/par[,"totvar.ya"])
par <- cbind(par, VPC.yp.rp.1=100*par[,"sigma2.rp.1"]/par[,"totvar.yp"])
par <- cbind(par, VPC.yp.rp.2=100*par[,"sigma2.rp.2"]/par[,"totvar.yp"])
par <- cbind(par, VPC.yp.rd.1=100*par[,"sigma2.rd.1"]/par[,"totvar.yp"])
par <- cbind(par, VPC.yp.rd.2=100*par[,"sigma2.rd.2"]/par[,"totvar.yp"])

#Variance due to epsilon_(i,j,m)
par <- cbind(par, VPC.ya.e=100/par[,"totvar.ya"])
par <- cbind(par, VPC.yp.e=100/par[,"totvar.yp"])
#Variance not due to z
par <- cbind(par, VPC.ya.re=100*(par[,"totvar.ya"]-par[,"totvar.z"])/
               par[,"totvar.ya"])
par <- cbind(par, VPC.yp.re=100*(par[,"totvar.yp"]-par[,"totvar.z"])/
               par[,"totvar.yp"])
#Variance due to reporter effects (i.e. not epsilon or z)
par <- cbind(par,VPC.ya.r=100*(par[,"totvar.ya"]-par[,"totvar.z"]-1)/
               par[,"totvar.ya"])
par <- cbind(par,VPC.yp.r=100*(par[,"totvar.yp"]-par[,"totvar.z"]-1)/
               par[,"totvar.yp"])
#Variance due to individual reporter effects
par <- cbind(par,VPC.ya.ri=100*(par[,"sigma2.ra.1"]+par[,"sigma2.rd.1"])/
               par[,"totvar.ya"])
par <- cbind(par,VPC.yp.ri=100*(par[,"sigma2.rp.1"]+par[,"sigma2.rd.1"])/
               par[,"totvar.yp"])
#Variance due to household reporter effects
par <- cbind(par,VPC.ya.rh=100*(par[,"sigma2.ra.2"]+par[,"sigma2.rd.2"])/
               par[,"totvar.ya"])
par <- cbind(par,VPC.yp.rh=100*(par[,"sigma2.rp.2"]+par[,"sigma2.rd.2"])/
               par[,"totvar.yp"])

### Posterior summaries for all parameters and VPCs

#Posterior means, SDs and quantiles
mean <- as.matrix(colMeans(par))
colnames(mean) <- "mean"
SD <- as.matrix(colSds(par, useNames=TRUE))
colnames(SD) <- "SD"
quantile <- colQuantiles(par, probs=c(0.025,0.975))

#Collate summary stats
results <- cbind(round(mean,4), round(quantile,4), round(SD,4))
results



#####################################################################
# Calculate model-implied correlations 
# Given in supplementary material
#####################################################################

totvar.z <- par[,"totvar.z"]
totvar.ya <- par[,"totvar.ya"]
totvar.yp <- par[,"totvar.yp"]
sigma.rap.1 <- rho.rap.1*sqrt(sigma2.ra.1)*sqrt(sigma2.rp.1)
sigma.rap.2 <- rho.rap.2*sqrt(sigma2.ra.2)*sqrt(sigma2.rp.2)
sigma.ap.1 <- rho.ap.1*sqrt(sigma2.a.1)*sqrt(sigma2.p.1)
sigma.ap.2 <- rho.ap.2*sqrt(sigma2.a.2)*sqrt(sigma2.p.2)
sigma.dd.1 <- rho.dd.1*sigma2.d.1
sigma.dd.2 <- rho.dd.2*sigma2.d.2


### Within-dyad correlations among (y_iji, y_ijj, y_jii, y_jij)

#Same directed dyad, different reporters (c1)
cor.yijj.yiji <- totvar.z/(sqrt(totvar.ya)*sqrt(totvar.yp))
#Same dyad, same reporter (c2)
cor.yjii.yiji <- (2*sigma.ap.1 + sigma.dd.1 + 2*sigma.ap.2 + sigma.dd.2 + sigma.rap.1 + sigma2.rd.1 +
                    sigma.rap.2 + sigma2.rd.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
#Same dyad, different reporters, actor reporting on each (c3)
cor.yjij.yiji <- (2*sigma.ap.1 + sigma.dd.1 + 2*sigma.ap.2 + sigma.dd.2)/totvar.ya
#Same dyad, different reporters, partner reporting on each (c3)
cor.yjii.yijj <- (2*sigma.ap.1 + sigma.dd.1 + 2*sigma.ap.2 + sigma.dd.2)/totvar.yp
c(mean=mean(cor.yijj.yiji), quantile(cor.yijj.yiji, probs=c(0.025,0.975)))
c(mean=mean(cor.yjii.yiji), quantile(cor.yjii.yiji, probs=c(0.025,0.975)))
c(mean=mean(cor.yjij.yiji), quantile(cor.yjij.yiji, probs=c(0.025,0.975)))
c(mean=mean(cor.yjii.yijj), quantile(cor.yjii.yijj, probs=c(0.025,0.975)))


### Cross-dyad correlations (dyads share 1 individual)

##Same actor (yij,yik), partners j & k from diff hhs (c4a-c6a)

#same reporter (actor) [c4a]
cor.yiji.yiki <- (sigma2.a.1 + sigma2.a.2 + sigma2.ra.1 + sigma2.ra.2)/totvar.ya
#diff reporter (partner) [c5a]
cor.yijj.yikk <- (sigma2.a.1 + sigma2.a.2)/totvar.yp
#diff reporter (actor/partner) [c6a]
cor.yiji.yikk <- (sigma2.a.1 + sigma2.a.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))

##Same actor (yij,yik), partners j & k from same hh (c4b-c6b)

#same reporter (actor) [c4b]
cor.yiji.yiki.hh <- (sigma2.a.1 + sigma2.a.2 + sigma2.ra.1 + sigma2.ra.2 +
                    sigma2.p.2 + sigma2.d.2 + sigma2.rd.2)/totvar.ya
#diff reporter (partner) [c5b]
cor.yijj.yikk.hh <- (sigma2.a.1 + sigma2.a.2 +
                    sigma2.p.2 + sigma2.d.2 + sigma2.rp.2 + sigma2.rd.2)/totvar.yp
#diff reporter (actor/partner) [c6b]
cor.yiji.yikk.hh <- (sigma2.a.1 + sigma2.a.2 +
                    sigma2.p.2 + sigma2.d.2 )/(sqrt(totvar.ya)*sqrt(totvar.yp))

#c4a
c(mean=mean(cor.yiji.yiki), quantile(cor.yiji.yiki, probs=c(0.025,0.975)))
#c4b
c(mean=mean(cor.yiji.yiki.hh), quantile(cor.yiji.yiki.hh, probs=c(0.025,0.975)))
#c5a
c(mean=mean(cor.yijj.yikk), quantile(cor.yijj.yikk, probs=c(0.025,0.975)))
#c5b
c(mean=mean(cor.yijj.yikk.hh), quantile(cor.yijj.yikk.hh, probs=c(0.025,0.975)))
#c6a
c(mean=mean(cor.yiji.yikk), quantile(cor.yiji.yikk, probs=c(0.025,0.975)))
#c6b
c(mean=mean(cor.yiji.yikk.hh), quantile(cor.yiji.yikk.hh, probs=c(0.025,0.975)))

##Same partner (yij,ykj), actors i & k from diff hhs (c7a-c9a)

#same reporter (partner) [c7a]
cor.yijj.ykjj <- (sigma2.p.1 + sigma2.p.2 + sigma2.rp.1 + sigma2.rp.2)/totvar.yp
#diff reporter (actor) [c8a]
cor.yiji.ykjk <- (sigma2.p.1 + sigma2.p.2)/totvar.ya
#diff reporter (actor/partner) [c9a]
cor.yiji.ykjj <- (sigma2.p.1 + sigma2.p.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))

##Same partner (yij,ykj), actors i & k from same hhs (c7b-c9b)

#same reporter (partner) [c7b]
cor.yijj.ykjj.hh <- (sigma2.p.1 + sigma2.p.2 + sigma2.rp.1 + sigma2.rp.2 +
                       sigma2.a.2 + sigma2.d.2 + sigma2.rd.2)/totvar.yp
#diff reporter (actor) [c8b]
cor.yiji.ykjk.hh <- (sigma2.p.1 + sigma2.p.2 +
                       sigma2.a.2 + sigma2.d.2 + sigma2.ra.2 + sigma2.rd.2)/totvar.ya
#diff reporter (actor/partner) [c9b]
cor.yiji.ykjj.hh <- (sigma2.p.1 + sigma2.p.2 +
                       sigma2.a.2 + sigma2.d.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))

#c7a
c(mean=mean(cor.yijj.ykjj), quantile(cor.yijj.ykjj, probs=c(0.025,0.975)))
#c7b
c(mean=mean(cor.yijj.ykjj.hh), quantile(cor.yijj.ykjj.hh, probs=c(0.025,0.975)))
#c8a
c(mean=mean(cor.yiji.ykjk), quantile(cor.yiji.ykjk, probs=c(0.025,0.975)))
#c8b
c(mean=mean(cor.yiji.ykjk.hh), quantile(cor.yiji.ykjk.hh, probs=c(0.025,0.975)))
#c9a
c(mean=mean(cor.yiji.ykjj), quantile(cor.yiji.ykjj, probs=c(0.025,0.975)))
#c9b
c(mean=mean(cor.yiji.ykjj.hh), quantile(cor.yiji.ykjj.hh, probs=c(0.025,0.975)))

##Same person i is actor in one and partner in other (yij,yki), j & k from diff hhs
##(c10a-c13a)

#Same reporter (actor/partner) [c10a]
cor.yiji.ykii <- (sigma.ap.1 + sigma.ap.2 + sigma.rap.1 + sigma.rap.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
#Diff. reporters (actors) [c11a]
cor.yiji.ykik <- (sigma.ap.1 + sigma.ap.2)/totvar.ya
#Diff. reporters (partners) [c12a]
cor.yijj.ykii <- (sigma.ap.1 + sigma.ap.2)/totvar.yp
#Diff. reporters (actor/partner) [c13a]
cor.yijj.ykik <- (sigma.ap.1 + sigma.ap.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))

##Same person i is actor in one and partner in other (yij,yki), j & k from same hh
##(c10b-c13b)

#Same reporter (actor/partner) [c10b]
cor.yiji.ykii.hh <- (sigma.ap.1 + sigma.ap.2 + sigma.rap.1 + sigma.rap.2 +
                       sigma.ap.2 + sigma.dd.2 + sigma2.rd.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
#Diff. reporters (actors) [c11b]
cor.yiji.ykik.hh <- (sigma.ap.1 + sigma.ap.2 +
                       sigma.ap.2 + sigma.dd.2)/totvar.ya
#Diff. reporters (partners) [c12b]
cor.yijj.ykii.hh <- (sigma.ap.1 + sigma.ap.2 +
                       sigma.ap.2 + sigma.dd.2)/totvar.yp
#Diff. reporters (actor/partner) [c13b]
cor.yijj.ykik.hh <- (sigma.ap.1 + sigma.ap.2 +
                       sigma.ap.2 + sigma.dd.2 + sigma.rap.2 + sigma2.rd.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))

#c10a
c(mean=mean(cor.yiji.ykii), quantile(cor.yiji.ykii, probs=c(0.025,0.975)))
#c10b
c(mean=mean(cor.yiji.ykii.hh), quantile(cor.yiji.ykii.hh, probs=c(0.025,0.975)))
#c11a
c(mean=mean(cor.yiji.ykik), quantile(cor.yiji.ykik, probs=c(0.025,0.975)))
#c11b
c(mean=mean(cor.yiji.ykik.hh), quantile(cor.yiji.ykik.hh, probs=c(0.025,0.975)))
#c12a
c(mean=mean(cor.yijj.ykii), quantile(cor.yijj.ykii, probs=c(0.025,0.975)))
#c12b
c(mean=mean(cor.yijj.ykii.hh), quantile(cor.yijj.ykii.hh, probs=c(0.025,0.975)))
#c13a
c(mean=mean(cor.yijj.ykik), quantile(cor.yijj.ykik, probs=c(0.025,0.975)))
#c13b
c(mean=mean(cor.yijj.ykik.hh), quantile(cor.yijj.ykik.hh, probs=c(0.025,0.975)))


### Cross-dyad correlations (dyads share household members but not individuals)

##Actors in same hh, partners in same hh (c14a-c14c)

#Reporters in diff hh (so must be actor/partner combination) [c14a]
cor.14a <- (sigma2.a.2 + sigma2.p.2 + sigma2.d.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
c(mean=mean(cor.14a), quantile(cor.14a, probs=c(0.025,0.975)))

#Reporters are actors (who are in same hh) [c14b]
cor.14b <- (sigma2.a.2 + sigma2.p.2 + sigma2.d.2 + sigma2.rd.2 + sigma2.ra.2)/totvar.ya
c(mean=mean(cor.14b), quantile(cor.14b, probs=c(0.025,0.975)))

#Reporters are partners (who are in same hh) [c14c]
cor.14c <- (sigma2.a.2 + sigma2.p.2 + sigma2.d.2 + sigma2.rd.2 + sigma2.rp.2)/totvar.yp
c(mean=mean(cor.14c), quantile(cor.14c, probs=c(0.025,0.975)))

#Reporters are actor-partner combination (who are in same hh) [c14d]
cor.14d <- (sigma2.a.2 + sigma2.p.2 + sigma2.d.2 + sigma2.rd.2 + sigma.rap.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
c(mean=mean(cor.14d), quantile(cor.14d, probs=c(0.025,0.975)))

##Actors in same hh, partners in diff hh (c15a-c15c)

#Reporters are partners (so in diff hh) [c15a]
cor.15a <- (sigma2.a.2)/totvar.yp
c(mean=mean(cor.15a), quantile(cor.15a, probs=c(0.025,0.975)))

#Reporters are actor/partner combination (so in diff hh) [c15b]
cor.15b <- (sigma2.a.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
c(mean=mean(cor.15b), quantile(cor.15b, probs=c(0.025,0.975)))

#Reporters are actors (so in same hh) [c15c]
cor.15c <- (sigma2.a.2 + sigma2.ra.2)/totvar.ya
c(mean=mean(cor.15c), quantile(cor.15c, probs=c(0.025,0.975)))

##Partners in same hh (c16a-c16c)

#Reporters are actors (so in diff hh) [c16a]
cor.16a <- (sigma2.p.2)/totvar.ya
c(mean=mean(cor.16a), quantile(cor.16a, probs=c(0.025,0.975)))

#Reporters are actor/partner combination (so in diff hh) [c16b]
cor.16b <- (sigma2.p.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
c(mean=mean(cor.16b), quantile(cor.16b, probs=c(0.025,0.975)))

#Reporters are partners (so in same hh) [c16c]
cor.16c <- (sigma2.p.2 + sigma2.rp.2)/totvar.yp
c(mean=mean(cor.16c), quantile(cor.16c, probs=c(0.025,0.975)))


##Actor in 1 dyad in same hh as partner in other dyad (c17a-c17c)

#Reporters are actors (so in diff hh) [c17a]
cor.17a <- (sigma.ap.2)/totvar.ya
c(mean=mean(cor.17a), quantile(cor.17a, probs=c(0.025,0.975)))

#Reporters are partners (so in diff hh) [c17b]
cor.17b <- (sigma.ap.2)/totvar.yp
c(mean=mean(cor.17b), quantile(cor.17b, probs=c(0.025,0.975)))

#Reporters actor/partner combination and in same hh [c17c]
cor.17c <- (sigma.ap.2 + sigma.rap.2)/(sqrt(totvar.ya)*sqrt(totvar.yp))
c(mean=mean(cor.17c), quantile(cor.17c, probs=c(0.025,0.975)))

