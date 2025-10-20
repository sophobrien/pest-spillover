#Load packages etc ###
library(sf)
library(ggplot2)
library(greta)
library(patchwork)
library(tidyverse)

localFilePathData<-"data"
localFilePathOutput<-"output"

# Load files and functions ######
# load simulated landscape data
df1_sim <- st_read(file.path(localFilePathData, 'plots_sim.shp'))
df1_sim <- df1_sim[df1_sim$fcl_crp=="strawberry",] #keep just one for now

# load in results.csv
df2_sim <- read.csv(file.path(localFilePathData, 'result.csv'))
df2_sim <- df2_sim[grep("strawberry", df2_sim$focal_ID), ] #again, just keep strawberry for now

# load in real datasets, copied straight from '5. model.R' script
df1 <-
  st_read("data/df1b_focal_peak_samples_TETURT_2012.shp") %>%
  st_drop_geometry() %>%
  mutate(plt_crp = as.factor(plt_crp))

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

## Predicting with best fitting model ######
model <- read_rds(file = paste(sep="/", localFilePathOutput, "model.rds"))
draws <- read_rds(file = paste(sep="/", localFilePathOutput, "draws.rds"))

# Extract the response variable
y <- df1$ab__100

# # some indices for the model later 
df2_sim$plt_crp <- "strawberry"
crop <- as.numeric(as.factor(df2_sim$plt_crp)) #I had to fiddle with this a bit
n_crop <- length(unique(crop))
crop <- 1

habitat <- as.numeric(as.factor(df2_sim$other_habitat)) ##note the change from "nearby_habitat" to "other_habitat"
n_habitat <- length(unique(habitat))

row_id_df1_sim <- as.factor(df1_sim$focl_ID) #note typo here, better to call it focal_ID
row_id_df2_sim <- as.numeric(factor(df2_sim$focal_ID), levels = levels(row_id_df1_sim)) #again, better to call this plot_ID than focal_ID or focl_ID to make it easier to transfer code from main to simulation :)

# Pest abundance
N_pest <- df2_sim$mean_abundance_st #should this be x100?
log_N_pest <- log(N_pest)

# Reload parameters ####
alpha <- model$visible_greta_arrays$alpha
log_beta <- model$visible_greta_arrays$log_beta
beta <- exp(log_beta)
log_gamma_space <- model$visible_greta_arrays$log_gamma_space
log_gamma_time <- model$visible_greta_arrays$log_gamma_time
log_phi <- model$visible_greta_arrays$log_phi
phi <- exp(log_phi)

#Calculate spatial and temporal effects
# Habitat effect
dist_space <- df2_sim$spat_distance / 1000 # scale m to km, this will help the modelling
log_dist_space <- log(dist_space)
dist_space_gamma <- exp(log_dist_space + log_gamma_space[habitat])

df2_sim$temp_distance <- 1 #I couldn't make it zero but since it's an input to spillover below we need to do something here
dist_time <- df2_sim$temp_distance / (365 / 12) # scale days to months ##need to think about this
log_dist_time <- log(dist_time)
dist_time_gamma <- exp(log_dist_time + log_gamma_time[habitat])

# components of log sum of exponents
spillover <- -0.5 * (dist_space_gamma^2 + dist_time_gamma^2) #do we need to remove this?
v <- beta[habitat] * log_N_pest + spillover
vmax <- tapply(v, row_id_df2_sim, "max")
exps <- exp(v - vmax[row_id_df2_sim])
sum_exps <- tapply(exps, row_id_df2_sim, "sum")
H <- log(sum_exps) + vmax # summed habitat effect

# offset term
offset <- log(df1$day_num / 365.25) #not sure what we do with this, but since we take the mean when predicting I think it's ok ...

# linear predictor
# this is akin to the y ~ 1 + x + ... part in conventional R linear models
log_mu <- alpha[crop] + H + mean(offset)
# mu <- exp(log_mu)

# scale parameter for the negative binomial
# inv_phi <- exponential(1)
# phi <- 1 / inv_phi
##log_phi <- normal(0, 1) ##loaded above
##phi <- exp(log_phi) ## loaded above

# prob parameter for the negative binomial
# prob <- phi / (phi + mu)
prob <- ilogit(log_phi - log_mu)

# Likelihood (the distribution will change depending on the response variable type)
# for now, we will use the lognormal distribution
# distribution(y) <- negative_binomial(phi, prob)

pred <- calculate(prob, values = draws)

pred_summary <- apply(as.matrix(pred), 2, quantile, probs = c(0.05, 0.5, 0.95)) 

data <- rbind(df1_sim, pred_summary)

##calculate isn't working right now, so I made up some data
df1_sim$X5. <- c(12, 45,  78, 120, 95, 110, 100, 65, 110)
df1_sim$X50. <- c(95, 180, 220, 315, 240, 180, 180, 195, 285)
df1_sim$X95. <- c(380, 520,  580, 750, 620, 300, 490, 510, 680)

data <- df1_sim

### Plotting
#need a 'distance from edge' variable
edge_y <- st_coordinates(data[data$proprtn == 0.5, ])[2]

# Calculate distance as absolute difference in y-coordinates, convert to km
data$dist <- (st_coordinates(data)[,2] - edge_y) / 1000

#Use these once/if you want to manually assign colours and shapes by crop type
#colors <- c("#313695","#0072c3", "#74add1","#d6604d", "#35978f", "#a50026","#c7eae5", "#f4a582")
#shape_values <- c(20, 8,12, 18, 13, 16, 17,6)


plot <- ggplot(data=data,aes(x=dist)) +
  geom_vline(xintercept = 0) +
  geom_point(aes(y = X50.,x = dist,col=fcl_crp,shape=fcl_crp), size = 3) +
  geom_line(aes(y = X50.,x = dist,col=fcl_crp), size = 0.8) +
  labs(x = "Fruit trees to Permanently irrigated\nDistance from edge (km)",
       y = "Median pest abundance",
       col = "Focal crop", fill = "Focal crop",
       shape = "Focal crop") + 
  geom_ribbon(aes(ymin = X5., ymax = X95.,col=fcl_crp,fill=fcl_crp), alpha = 0.1) +
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 13),
        legend.position = "right",
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        plot.margin = margin(1, 1, 1, 1, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) #+
# scale_color_manual(values = colors) +
# scale_shape_manual(values = shape_values) +
# scale_fill_manual(values = colors)

plot



#This code is adapted from the possum paper if you prefer this vibe
plot1 <- ggplot(data = data, aes(x = dist)) +
  geom_rect(aes(xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf), 
            fill = "#33691E", alpha = 0.07) +
  geom_rect(aes(xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf), 
            fill = "#E6EE9C", alpha = 0.07) +
  geom_point(aes(y = X50.), size = 3) +
  geom_line(aes(y = X50.), size = 0.8) +
  geom_ribbon(aes(ymin = X5., ymax = X95.), alpha = 0.2) +
  geom_text(data=data,aes(label = paste(round(proprtn*100, 1), "%", sep = ""),
                             x = dist + 0,
                             y = X50. + 50),
            size = 3) + 
  labs(x = "Distance from habitat edge (m)",
       y = "Mean predicted pest abundance") +
  theme_bw() + 
  theme(axis.text = element_text(size = 13),
        axis.title = element_text(size = 15),
        plot.margin = margin(0.2, 0.2,0.2,0.2, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())









