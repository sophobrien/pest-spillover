# packages


# load simulated landscape data
plots_sim <- st_read(file.path(localFilePathData, 'plots_sim.shp'))
plots_sim <- plots_sim[plots_sim$fcl_crp=="strawberry",] #keep just one for now

# load in results.csv
df2_sim <- read.csv(file.path(localFilePathData, 'result.csv'))
df2_sim <- results[grep("strawberry", results$focal_ID), ] #again, just keep strawberry for now

#now use results

#or maybe results is what we need for H?
