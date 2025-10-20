library(tidyverse)
library(sf)
library(greta)

setwd("G:/My Drive/GitHub/pest_spillover") 


# Data --------------------------------------------------------------------

# Focal plot data
df1 <-
  st_read("data/df1b_focal_peak_samples_TETURT_2012.shp") %>%
  st_drop_geometry() %>%
  mutate(plt_crp = as.factor(plt_crp))

# Neighbour plots data
df2 <-
  read_csv("C:/Users/sophi/Documents/df2_nearby_abundances_TETURT_2012.csv") %>%
  # remove neighbour plots with NA pest abundance
  # we will need to rethink this later
  # by removing them we are treating them as having zero pest abundance
  filter(
    plot_ID %in% df1$plot_ID,
    !is.na(mean_abundance_x_100)
  ) %>%
  # remove all neighbour grid with zero pest abundance
  # they do not contribute to H_grid
  filter(mean_abundance_x_100 > 0) %>%
  # convert time point to max time distances
  mutate(temp_distance = case_match(
    timepoint,
    "t0" ~ 15,
    "t1" ~ 45,
    "t2" ~ 76,
    "t3" ~ 107,
    "t4" ~ 138,
    "t5" ~ 169
  ))

# remove focal plot without any non-NA neighbour grid
df1 <-
  df1 %>%
  filter(plot_ID %in% df2$plot_ID)

df1_big <- df1
df2_big <- df2

#### optional: subset for a test-run ####
# Sample one third of focal plots
#set.seed(123)
sampled_ids <- sample(unique(df1$plot_ID), size = floor(length(unique(df1$plot_ID)) / 30))
# Subset df1 and df2
df1 <- df1 %>% filter(plot_ID %in% sampled_ids)
df2 <- df2 %>% filter(plot_ID %in% df1$plot_ID)

#### #### 


# Model -------------------------------------------------------------------

# Response variable
y <- df1$ab__100

# some indices for the model later
crop <- as.numeric(df1$plt_crp)
n_crop <- length(unique(crop))

habitat <- as.numeric(as.factor(df2$nearby_habitat))
n_habitat <- length(unique(habitat))

row_id_df1 <- as.factor(df1$plot_ID)
row_id_df2 <- as.numeric(factor(df2$plot_ID, levels = levels(row_id_df1)))

# Pest abundance
N_pest <- df2$mean_abundance_x_100
log_N_pest <- log(N_pest)

# Parameters
# most of the following are also known as "priors"
alpha <- normal(0, 1, dim = n_crop) # crop intercepts
log_beta <- normal(0, 1, dim = n_habitat) # habitat effects
beta <- exp(log_beta)
log_gamma_space <- normal(0, 1, dim = n_habitat) # spatial decaying effects
log_gamma_time <- normal(0, 1, dim = n_habitat) # temporal decaying effects
# gamma_space <- exp(log_gamma_space)
# gamma_time <- exp(log_gamma_time)

# Habitat effect
dist_space <- df2$spat_distance / 1000 # scale m to km, this will help the modelling
# dist_space_gamma <- dist_space * gamma_space[habitat]
log_dist_space <- log(dist_space)
dist_space_gamma <- exp(log_dist_space + log_gamma_space[habitat])

dist_time <- df2$temp_distance / (365 / 12) # scale days to months
# dist_time_gamma <- dist_time * gamma_time[habitat]
log_dist_time <- log(dist_time)
dist_time_gamma <- exp(log_dist_time + log_gamma_time[habitat])

# function for log sum of exponents, for efficiency, only for reference here (not run)
# https://mc-stan.org/docs/stan-users-guide/floating-point.html#log-sum-of-exponentials and

# components of log sum of exponents
spillover <- -0.5 * (dist_space_gamma^2 + dist_time_gamma^2)
v <- beta[habitat] * log_N_pest + spillover
vmax <- tapply(v, row_id_df2, "max")
exps <- exp(v - vmax[row_id_df2])
sum_exps <- tapply(exps, row_id_df2, "sum")
H <- log(sum_exps) + vmax # summed habitat effect

# offset term
offset <- log(df1$day_num / 365.25)

# linear predictor
# this is akin to the y ~ 1 + x + ... part in conventional R linear models
log_mu <- alpha[crop] + H + offset
# mu <- exp(log_mu)

# scale parameter for the negative binomial
# inv_phi <- exponential(1)
# phi <- 1 / inv_phi
log_phi <- normal(0, 1)
phi <- exp(log_phi)

# prob parameter for the negative binomial
# prob <- phi / (phi + mu)
prob <- ilogit(log_phi - log_mu)

# Likelihood (the distribution will change depending on the response variable type)
# for now, we will use the lognormal distribution
distribution(y) <- negative_binomial(phi, prob)

# Collect parameters to track into a model object,
# which will be used later to draw Bayesian posterior samples
mod <- model(
  alpha,
  log_beta,
  log_gamma_space,
  log_gamma_time,
  log_phi
)

# posterior draws
# by default, we are using the Hamiltonian Monte Carlo approach
# This is the "fitting" part, and will take a while
draws <- mcmc(mod,
              sampler = hmc(15, 20)
              )




# save outputs
# we need to save both the model object and the posterior draws
write_rds(mod, file = paste(sep = "/", localFilePathOutput, "model.rds"))
write_rds(draws, file = paste(sep = "/", localFilePathOutput, "draws.rds"))

# Diagnostics -------------------------------------------------------------

library(bayesplot)

# trace plot to assess model convergence
# we want all plots to look like "caterpillars", i.e., no trend and random
mcmc_trace(draws)

# quick look at effect sizes
# only trust this when the model has converged
#mcmc_intervals(draws)
mcmc_intervals(draws, regex_pars = "alpha|beta|gamma")
