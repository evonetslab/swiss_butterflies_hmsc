library(tidyr)
library(dplyr)
library(tibble)
library(here)

# Load predictions
pred_current = read.csv(here('hmsc/output/pred_all_mean_current_non_spat_no_hpc.csv'))

# Load coords
load("~/OneDrive - Sveriges lantbruksuniversitet/Archivos de Mariana Pires Braga - EvonetsLab/Projects/SwissLeps/HMSC/data/Compiled_data/Data_all_v6.RData")

coords <- data$pred_data$coordinates |> as.data.frame()

# Check lengths
head(coords)
nrow(coords)

head(pred_current)
nrow(pred_current)

# Even if nrows do not add, do trial by combining 
# OVERLAY
species_matrix = read.csv(here('interaction/data/Swiss_metaweb_gen_relaxed.csv')) 
species_matrix = read.csv(here('interaction/data/Swiss_web_gen_strict.csv')) |> 
butterfly_names[butterfly_names %in% colnames(pred_current)] |> as.data.frame() |> rownames_to_column("X")

pred_coords <- cbind(coords[1:nrow(pred_current), ], pred_current) 

pred_current <- pred_coords

# For current data

range_butterfly = {}
range_hosts = {}
overlap_host = {}
overlap_all = {}
plant_names = colnames(species_matrix)
butterfly_names = rownames(species_matrix)
# plant_names = plant_names[plant_names %in% colnames(pred_current)] #filter to taxa with range predicted data
# butterfly_names = butterfly_names[butterfly_names %in% colnames(pred_current)] #filter to taxa with range predicted data


# Get a list of the 9 window positions we are interested in for each butterfly cell
offsets <- expand.grid(dx = -1:1, dy = -1:1)        # 3x3 window incl. the cell itself
# For every cell, look up the row number of each neighbour
nb_idx  <- sapply(seq_len(nrow(offsets)), function(k)
  match(paste(ix + offsets$dx[k], iy + offsets$dy[k]), key))
# nb_idx: one row per cell, 9 columns = row numbers of itself + 8 neighbours (NA = no cell)


for (i in 1:length(butterfly_names)) {
  # Get name of butterfly and list of hosts
  butterfly_name = butterfly_names[i]
  print(paste0("Calculating range of ", butterfly_name))
  host_names = plant_names[which(species_matrix[butterfly_name, plant_names] == 1)]
  # extract ranges of hosts
  pred_current_host = as.matrix(pred_current[,colnames(pred_current) %in% host_names])
  pred_current_all = as.matrix(pred_current[,colnames(pred_current) %in% plant_names])
  # Aggregate probs for hosts and all plants in one column
  if (ncol(pred_current_host) >= 2) {
    pred_current_host = apply(pred_current_host, 1, function(x) 1-prod(1-x))
  }
  pred_current_all = round(apply(pred_current_all, 1, function(x) 1-prod(1-x)),5)
  # Sum all cells
  range_butterfly[i] = sum(pred_current[,colnames(pred_current)==butterfly_names[i]])
  range_hosts[i] = sum(pred_current_host)
  overlap_host[i] = sum(pred_current[,colnames(pred_current)==butterfly_names[i]] * pred_current_host)
  overlap_all[i] = sum(pred_current[,colnames(pred_current)==butterfly_names[i]] * pred_current_all)
  # recalculate range overlap considering the butterflies can move in adjacent cells (3x3km)
  range_butterfly_movement = sum()
}

#collect results
range_current_df = data.frame(Species = butterfly_names,
                              Range = range_butterfly,
                              Range_hosts = range_hosts,
                              Overlap_hosts = overlap_host,
                              Overlap_any_plant = overlap_all)


