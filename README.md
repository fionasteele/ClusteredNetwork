This repository contains the data and R code for the article 'Multilevel modelling of double-sampled clustered social networks with individual-level data on between-cluster ties' by Fiona Steele, Justin Weltz, Eleanor A. Power and Jeremy Koster, *Journal of the Royal Statistical Society Series A*.

- **nic_alldata.csv** contains data from a network survey conducted in a rural community in Nicaragua by Jeremy Koster.  Further details can be found in: Koster, J. (2018). Family ties: the multilevel effects of households and kinship on the networks of
individuals. *Royal Society Open Science*, 5(172159).
- **srm2lev.stan** is the Stan code for fitting the multilevel social relations model to the double-sampled network
- **srm2lev_Stan.R** is the R script for data preparation and fitting the model via the rstan package
- **srm2lev_Stan_postestimation.R** is the R script for computing posterior summaries from the MCMC chains, including the model parameters, variance partitioning coefficients and model-implied correlations
- **hhnetwork.R** is the R script for deriving household networks using model-based and descriptive methods (density and aggregation approaches) and computing household centrality measures
