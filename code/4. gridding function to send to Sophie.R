# 1. load packages #### --------------------------------------------------------

library(tidyverse)
library(sf)
library(progress)
library(purrr)
library(ggplot2)
library(data.table)
library(mapview)



# 1. load data #### ------------------------------------------------------------

setwd("~/Desktop/CORINE 2012/for TETURT/") # if using mac
lc <- st_read("landcover_TETURT_2012_500m.shp")#  CORINE landcover data

setwd("~/Desktop/RAIF/dataframes") # if using mac
plots <- st_read("plot_coordinates2012.shp") #  RAIF plot coordinates

setwd("~/Desktop/RAIF/croppests data") # if using mac
measures <- fread("measures_x_y.csv") # RAIF samples



# 1. define parameters #### ----------------------------------------------------

## parameters used when filtering RAIF data ##
years <- c(2012) # set the year

names(measures) 
predictor <- "Pest_TETURT_percent_leaves_occupied_st" # The predictor in the Bayesian model ...
#This is the RAIF measure of abundance that I standardised by crop, to deal with different measurement units on different crops

response <- "Pest_TETURT_percent_leaves_occupied_x_100" # The response in the Bayesian model ...
#This is the RAIF measure of abundance that I multiplied by 100, to make into integers

# define the non-cropping habitats where abundance will be set to NA
noncropping_habitats <- c("Other", "Crops without the taxon*", "Natural vegetation", 
                          "Complex cultivation patterns")

# name each habitat in the CORINE landcover data. This needs to match the '1. Processing the data.R' script
simplified_classes <- c(
  "1" = "Other",
  "2" = "Non-irrigated arable land",
  "3" = "Permanently irrigated land",
  "4" = "Vineyards",
  "5" = "Fruit trees and berry plantations",
  "6" = "Crops without the taxon*",
  "7" = "Complex cultivation patterns",
  "8" = "Natural vegetation")


## parameters used in the gridding functions; i.e., make_hab_eff and find_nearby_plots ##
g <- 500 # tell the make_hab_eff function what grid size is used in the CORINE landcover
s <- 10000 # tell the make_hab_eff and find_nearby_plots functions what radius (in metres) around each focal sample to operate
max_bins <- 6 # tell the find_nearby_plots function the maximum number of time slices I want it to operate over
period <- 30.436875 # tell the find_nearby_plots how large each time slice should be (in days)



# 2. process CORINE data #### --------------------------------------------------

lc$habitat <- simplified_classes[as.character(lc$U2018_CLC2)] # Assign habitat names to lc values
lc <- lc %>% select(-U2018_CLC2)

lc_crop <-  # use plots within the following coordinates
  st_crop(lc, st_bbox(c(xmin=-3.0,ymin=36.0,xmax=-7.6,ymax=38.5))) %>%  
  st_transform(crs = 32630) 
plots <- 
  plots %>% 
  st_transform(crs = 32630) %>% 
  st_intersection(lc_crop)



# 2. process RAIF plot coordinates and data #### -------------------------------

# select and rename the chosen response, predictor, and grouping variables
taxon <- measures %>%
  dplyr::select(
    plot_ID, # the ID of the plot in which the sample was taken
    crop, # the crop grown in this plot
    year, # the year the sample was taken
    day_num, # the day the sample was taken (1:365) ...
    all_of(predictor), # the abundance of the taxon standardised by all samples of that crop (my predictor variable)
    all_of(response) # the abundance of the taxon multiplied by 100 to become an integer (my response variable)
  ) %>%
  dplyr::rename( # rename the response and predictors
    abundance_st   = all_of(predictor),
    abundance_x_100 = all_of(response)
  ) %>%
  group_by(plot_ID) %>%
  filter(any(!is.na(abundance_st))) %>%
  filter(year %in% years) %>%
  ungroup()

# merge the RAIF samples with the plot data, which contains plot geometry and CORINE habitat
plots <- plots %>%
  dplyr::select(-c(crop)) %>%
  left_join(
    taxon %>% dplyr::select(plot_ID, crop, day_num, abundance_st, abundance_x_100),
    by = "plot_ID") %>% 
  arrange(day_num) %>%
  filter(!is.na(abundance_st))

# remove plots in an incorrect habitat
plots <- plots %>%
  filter(
    !(
      (habitat %in% noncropping_habitats) | # I assume plots in these habitats are invalid
        
        # the mono crop habitats
        (habitat == "Fruit trees and berry plantations" & crop != "Citrus") | 
        (habitat == "Olive groves" & crop != "Olive") | # I assume only olive plots can be in olive groves etc...
        (habitat == "Rice fields" & crop != "Rice") |
        (habitat == "Vineyards" & crop != "Wine")
    )
  )

# select only plots in the centre of the lc, so all 'focal' plots have full radii for the gridding functions
lc_crop2 <- 
  st_crop(lc, st_bbox(c(xmin=-3.2,ymin=36.2,xmax=-7.4,ymax=38.3))) %>%  
  st_transform(crs = 32630) 
focal_plots_all <-  # this is 'df1a_all_samples ... .shp' ### 
  plots %>% 
  st_transform(crs = 32630) %>% 
  st_intersection(lc_crop2) %>%
  select(-c(habitat.1)) 

# for each focal plot, select its maximum sampled abundance.  
focal_plots_peak <- focal_plots_all %>%    # this is 'df1b_focal_peak_samples ... .shp'  ###
  group_by(plot_ID) %>%
  slice_max(abundance_x_100, with_ties = TRUE) %>%     
  slice_max(day_num, with_ties = FALSE) %>%      # if there are multiple max abundances, select the sample latest in the year
  ungroup()         

# I use the gridding functions for each of the samples in focal_plots_peak. 


# optional: plotting
# Note: 'plots' contains all the samples fed into the gridding functions, ...
# which I will use to predict abundance in the focal_plots_peak samples as a function of surrounding habitats
ggplot() + geom_sf(data = lc_crop, aes(fill = habitat)) + geom_sf(data = plots, size = 1, col = "white") + geom_sf(data = focal_plots_peak)#
#geom_sf(data = st_buffer(focal_plots_peak, s), fill = "grey", alpha = 0.1) # optional buffer around each plot
# I've only defined the crops used for spider mites. Extend this when I do other crops 
crop_colors <- c("Beet" = "black", "Citrus" = "#DAA520",     "Cotton" = "#66c2a5",     "Strawberry" = "#580F41", "Wine" = "#e78ac3")
mapview(focal_plots_peak, zcol = "crop", burst = TRUE, cex = 4.5, homebutton = FALSE, col.regions = crop_colors)



# 3. the gridding functions #### -----------------------------------------------

# make_hab_eff function finds the habitat composition around each focal sample ###
# tell the function to take the geometry of each sample in focal_plots_peak ...
# to grid the landscape around it into squares with size set by 'g' ...
# to grid the landscape out to a buffer of 's' from the focal sample ...
# and take the CORINE habitat of each square, and the spatial distance of its centroid from the focal sample
make_habeff_list <- function(points, landscape, spacing = 100, buffer = 5000) {
  
  # generate grid
  lc_grid <- 
    landscape %>% 
    st_make_grid(cellsize = c(spacing, spacing), 
                 what = "centers") %>% 
    st_as_sf() %>% 
    st_join(landscape) %>% 
    filter(!is.na(habitat))
  
  # generate buffer
  lc_buffer <-
    points %>% 
    st_buffer(dist = buffer)
  
  # calculate distances
  lc_grid_within_buffer <- vector("list", length = nrow(points))
  # progress bar
  pb <- progress_bar$new(
    format = "  Calculating distances [:bar] :percent eta: :eta",
    total = nrow(points), clear = FALSE, width = 80)
  for (i in seq_along(lc_grid_within_buffer)) {
    pb$tick()
    lc_grid_within_buffer[[i]] <- 
      lc_grid %>% 
      st_intersection(lc_buffer[i, ]$geometry) %>% 
      mutate(focal_ID = points$plot_ID[i],
             spat_distance = as.numeric(st_distance(., points[i, ]))) %>% 
      dplyr :: select(focal_ID, habitat, spat_distance) %>% 
      st_drop_geometry()
  }
  
  return(lc_grid_within_buffer)
}

out <- make_habeff_list(focal_plots_peak, lc_crop, spacing = g, buffer = s) # this takes a few minutes



# Find nearby plots ###
find_binned_nearby_plots <- function(plots, max_spat = 10000, period = 30.436875, max_bins = 6) {
  plots <- st_transform(plots, 32630) 
  results <- list()
  
  # Loop through each unique plot_ID in focal_plots_peak
  for (focal_ID in unique(focal_plots_peak$plot_ID)) { 
    
    # take the rows for that plot
    focal_rows <- plots %>% filter(plot_ID == focal_ID)
    
    # take the row with max abundance and, if multiple, take the row with the largest max day_num; i.e., latest in the year
    peak_row <- focal_rows %>%
      slice_max(abundance_x_100, with_ties = TRUE) %>% # adjust the response variable here; i.e., abundance as an integer #
      slice_max(day_num, with_ties = FALSE)
    
    # note its geometry and day_num
    focal_geom <- peak_row$geometry
    focal_day  <- peak_row$day_num
    
    # calculate its spatial distances to all other samples
    spat_dist <- st_distance(focal_geom, plots$geometry) |> as.numeric()
    
    # calculate its temporal distance to all other samples
    tempor_dist <- plots$day_num - focal_day
    
    # Loop through each time slice
    for (bin in 0:(max_bins - 1)) { # creates 'max_bins' number of time slices
      center <- -bin * period  # sets the centre of each time slice going back in time 
      
      window_half <- period / 2 # sets the upper and lower bounds of each time slice using 'period'
      min_temp <- center - window_half
      max_temp <- center + window_half
      
      # In each time slice, identify samples from all nearby plots
      bin_matches <- plots %>%
        mutate(
          focal_ID = focal_ID,
          focal_day = focal_day,
          spat_distance = spat_dist,
          tempor_distance = tempor_dist,
          timepoint = paste0("t", bin)
        ) %>%
        filter( # remove samples that are too distance in space or time
          plot_ID != focal_ID,
          spat_distance <= max_spat,
          tempor_distance > min_temp,
          tempor_distance < max_temp,
          day_num >= 1
        ) %>%
        select( # in each valid nearby sample take its...
          focal_ID,
          nearby_ID = plot_ID, # ID
          nearby_habitat = habitat, # CORINE habitat
          nearby_abundance_st = abundance_st, # abundance of the taxon, using abundance standardised by crop
          spat_distance, # spatial distance to the focal sample (m)
          tempor_distance, # temporal distance to the focal sample (days)
          timepoint, # the time slice it was in
          focal_day,
          nearby_day = day_num
        )
      
      # if no nearby sample in that time slice, add placeholder row
      if (nrow(bin_matches) > 0) {
        results[[length(results) + 1]] <- bin_matches
      } else {
        empty_row <- tibble(
          focal_ID = focal_ID,
          nearby_ID = NA_character_,
          nearby_habitat = NA_character_,
          nearby_abundance_st = NA_real_,
          spat_distance = NA_real_,
          tempor_distance = NA_real_,
          timepoint = paste0("t", bin),
          focal_day = focal_day,
          nearby_day = NA_integer_
        )
        results[[length(results) + 1]] <- empty_row
      }
    }
  }
  
  if (length(results) == 0) {
    return(data.frame())  
  } else {
    return(bind_rows(results))
  }
}

# run the function
nearby_plots <- find_binned_nearby_plots(plots, max_spat = s, period = period, max_bins = max_bins)
nearby_plots <- nearby_plots %>% 
  st_drop_geometry() %>% 
  arrange(focal_ID)


'# optional: check the functions ran as intended ###
length(unique(focal_plots_peak$plot_ID))
length(unique(nearby_plots$focal_ID))
# check the find_nearby_plots function identified the same day_num as focal_plots_peak
temp <- nearby_plots %>% 
  group_by(focal_ID) %>%
  slice(1) %>% 
  select(focal_ID, focal_day) %>% 
  st_drop_geometry()
temp2 <- focal_plots_peak %>% 
  st_drop_geometry() %>%
  select(plot_ID, day_num)
temp <- temp2 %>%
  left_join(
    temp2 %>% dplyr :: select(plot_ID, day_num),
    by = "plot_ID"
  )
all(temp$day_num.x == temp$day_num.y)'



# 4. For each focal sample, calculate abundance in each nearby habitat in each time slice #### ---------------------------------

grids <- do.call(rbind, out)
grids <- grids %>% rename(nearby_habitat = habitat)

# # for each focal sample, I use samples from nearby plots to calculate average abundance in each nearby habitat in each time slice
# Note, a warning appears when I include levels of plot-timepoint with no nearby sample. That's okay.
options(scipen = 999)
landcover_taxon <- nearby_plots %>% 
  dplyr :: select( -c(nearby_ID, spat_distance, focal_day, nearby_day)) %>% 
  group_by(focal_ID, timepoint, nearby_habitat) %>% # for each focal plot, time slice, and habitat ...
  summarise(mean_abundance_st = mean(nearby_abundance_st, na.rm = TRUE), # calculate the mean abundance of nearby samples
            num_plots_w_data = sum(!is.na(nearby_abundance_st)),
            min_tempor_dist = min(tempor_distance, na.rm = TRUE),
            max_tempor_dist = max(tempor_distance, na.rm = TRUE)) %>%
  ungroup()

# optional: check all plots in nearby plots are in grids, and visa versa. These functions shouldn't change the data frames at all
'nearby_plots_sub <- nearby_plots %>% 
  filter(focal_ID %in% grids$focal_ID)
grids_sub <- grids %>%
  filter(focal_ID %in% nearby_plots$focal_ID)'
# optional: check the time bins were constructed correctly; i.e., no overlapping bins
'print(landcover_taxon %>% 
        select(timepoint, min_tempor_dist, max_tempor_dist) %>%
        group_by(timepoint) %>%
        summarise(min_tempor_dist = min(min_tempor_dist), max_tempor_dist = max(max_tempor_dist)))'

# extract the time points for which there is data around each plot
timeseries <- landcover_taxon %>%
  dplyr :: select(focal_ID, timepoint) %>%
  distinct()

# duplicate the grids df to contain entries for each plot *for each of its time slices*. This becomes VERY large.
grids_exp <- timeseries %>%
  group_by(focal_ID, timepoint) %>%
  left_join(grids, by = "focal_ID", relationship = "many-to-many") %>%
  ungroup()

# optional: check that grids expanded correctly. The number of levels of focal_ID-timepoint should match nrow(timeseries)
'nrow(timeseries) == n_distinct(grids_exp$focal_ID, grids_exp$timepoint)'
# optional: check that grids expanded correctly. For each focal_ID, the nearby habitat should be the same across values of timepoint
#grids_exp[c(10000, 40000, 200000),3] <- "fake" # add fake values to see if the script identifies the inconsistency. Note, this won't produce an error (FALSE) if the mutated plot has only 1 timepoint
# collapse each timepoint's habitat list to a string (preserving order by spat_distance)
'habitat_patterns <- grids_exp %>%
  arrange(focal_ID, timepoint, spat_distance) %>%
  group_by(focal_ID, timepoint) %>%
  summarise(habitat_pattern = paste(nearby_habitat, collapse = "|||"), .groups = "drop")
# compare all habitat patterns within each focal_ID
check_result <- habitat_patterns %>%
  group_by(focal_ID) %>%
  summarise(habitats_consistent = n_distinct(habitat_pattern) == 1, .groups = "drop")
# view any inconsistencies (the printed output should be empty)
check_result %>% filter(!habitats_consistent)'

# assign average abundance to each grid square
result <- grids_exp %>%     # this is 'df2_nearby_abundances ... .csv' ### 
  group_by(focal_ID, timepoint, nearby_habitat) %>% # for each focal sample, time slice, and habitat
  left_join(landcover_taxon %>% # assign the average abundance to each grid square
              dplyr :: select(focal_ID, timepoint, nearby_habitat, 
                              mean_abundance_st, num_plots_w_data),
            by = c("focal_ID", "timepoint", "nearby_habitat")) %>%
  ungroup() %>%
  relocate(num_plots_w_data, .after = spat_distance) %>%
  relocate(mean_abundance_st, .after = spat_distance)


# optional: check I used enough data
'hist(
  landcover_taxon$num_plots_w_data,
  main = "The number of samples used to estimate abundance of the taxon in a nearby habitat, using a 10 km radius and time-periods of one month",
  xlab = "Number of other samples used for the estimate (cropped to smaller values of x)",
  ylab = "Number of nearby habitats estimated",
  breaks = seq(0, max(landcover_taxon$num_plots_w_data), by = 1),   # finer bins of width 1 from 0 to 50
  xlim = c(0, 40)              # zoom into x < 50
  #col = "lightblue",             # optional: add color
  #border = "white"               # optional: cleaner look
)'

# Calculate the proportion of cropping habitats without pest abundance data
'na_proportions <-  result %>%
  group_by(focal_ID, timepoint) %>%
  summarise(
    total_rows = n(),
    nonvalues_in_cropping_habitats_count = sum(is.na(mean_abundance_st) & 
                                                 !(nearby_habitat %in% noncropping_habitats)),
    nonvalues_in_cropping_habitats_proportion = nonvalues_in_cropping_habitats_count / total_rows
  ) %>%
  ungroup() %>%
  dplyr :: select(-total_rows, -nonvalues_in_cropping_habitats_count)

hist(
  na_proportions$nonvalues_in_cropping_habitats_proportion,
  main = "Proportion of the landscape around each plot that inappropriately lacks a pest estimate",
  xlab = "Proportion of grid squares with NA in habitats that could host the pest, but for which there were no nearby samples at that timepoint",
  ylab = "Number of plot-timepoint levels",
  breaks = pretty(na_proportions$nonvalues_in_cropping_habitats_proportion, n = 20)
)'



# 5. rename and save files #### ------------------------------------------------

plots <- plots %>% rename(plot_habitat = habitat, plot_crop = crop)
focal_plots_peak <- focal_plots_peak %>% rename(plot_habitat = habitat, plot_crop = crop)
result <- result %>% rename(plot_ID = focal_ID)

setdiff(unique(focal_plots_peak$plot_ID), unique(result$plot_ID)) # final check. These should match

setwd("~/Desktop/for Hao Ran/integers and standardised")
st_write(plots, "df1a_all_samples_TETURT_2012.shp")
st_write(focal_plots_peak, "df1b_focal_peak_samples_TETURT_2012.shp")
fwrite(result, "df2_nearby_abundances_TETURT_2012.csv", row.names = FALSE)

'print(nrow(result))
summary(landcover_taxon$num_plots_w_data)
table(landcover_taxon$num_plots_w_data)
summary(na_proportions$nonvalues_in_cropping_habitats_proportion)
'