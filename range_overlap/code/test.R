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
