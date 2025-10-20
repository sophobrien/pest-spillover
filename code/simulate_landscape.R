#packages ####
library(sf)
library(ggplot2)
library(dplyr)
library(patchwork)

localFilePathData<-"data"
localFilePathOutput<-"output"

#make grid and buffers
# Define the number of cells
num_cells_x <- 20
num_cells_y <- 60

cell_width <- 20
cell_height <- 20

width <- cell_width * num_cells_x
height <- cell_height * num_cells_y

xmin <- 0
ymin <- 0
xmax <- width
ymax <- height

# Create a grid of 20x20 cells within the specified dimensions
landscape <- st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax))
grid <- st_as_sf(st_make_grid(landscape, cellsize = c(cell_width, cell_height)))
grid$habitat <- "habitat1"
grid[1:nrow(grid)/2,]$habitat <- "habitat2"

centroids <- st_centroid(grid)
centroids$habitat <- grid$habitat
centre_line <- seq(from = 290, to = 890, by = 60)
plots_sim <- centroids[centre_line,]
n_plots <- length(plots_sim$x)
plots_sim$n <- 1:nrow(plots_sim)

ggplot()+geom_sf(data=grid,aes(fill=habitat)) + geom_sf(data=plots_sim) 
## check this and then adjust centre_line accordingly if you want more points or with different spacing







# add columns to match df2 structure
plots_sim$timepoint <- "t0"
plots_sim$nearby_habitat = character(length(n_plots))


# ,
#   spat_distance = numeric(length(n_plots)),
#   mean_abundance_x_100 = numeric(length(n_plots)),
#   num_plots_w_data = numeric(length(n_plots)),
#   temp_distance = numeric(length(n_plots))
# )



#create Habitat effect and temporal effect (copied from 5. model.R script)
dist_space <- df2$spat_distance / 1000 # scale m to km, this will help the modelling
log_dist_space <- log(dist_space)
dist_space_gamma <- exp(log_dist_space + log_gamma_space[habitat])

dist_time <- df2$temp_distance / (365 / 12) # scale days to months
log_dist_time <- log(dist_time)
dist_time_gamma <- exp(log_dist_time + log_gamma_time[habitat])

# components of log sum of exponents
spillover <- -0.5 * (dist_space_gamma^2 + dist_time_gamma^2)
v <- beta[habitat] * log_N_pest + spillover
vmax <- tapply(v, row_id_df2, "max")
exps <- exp(v - vmax[row_id_df2])
sum_exps <- tapply(exps, row_id_df2, "sum")
H <- log(sum_exps) + vmax # summed habitat effect




#outputs 
simulated_plots <- centroids_centre
simulated_plots$dist_from_edge <- ymax/2 - st_coordinates(centroids_centre)[, "Y"]

save(simulated_HabEff_list, file=paste(sep='/', localFilePathData, 'simulated_HabEff_list.rdata'))
save(simulated_plots, file=paste(sep='/', localFilePathData, 'simulated_plots.rdata'))
