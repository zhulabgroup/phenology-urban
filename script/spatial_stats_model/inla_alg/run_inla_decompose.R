################################## package loading ##################################
library(zhulabtools)
load_packages(c("here", "rgbif", "ggplot2", "sf","sp",
                "glue", "tidyverse", "broom","lme4", "viridis",
                "broom.mixed", "coda", "patchwork", "terra", "stats",
                "foreach", "doParallel"))
select <- dplyr::select
## Rscript.r
options(inla.call = "inla")
library(INLA)

################################## parameter loading ##################################
source(here("script/spatial_stats_model/prepare_model_input.R"))
source(here("script/spatial_stats_model/inla_alg/alg_sp_inla_M1.R"))

output_root <- here("data/proc/model_output/final_models_clean_outlier")
tree_dir <- "~/lab-data/datasets/vegetation/StreetTrees/cleaned_ps_input/"
rds_files <- list.files(tree_dir, pattern = "\\.rds$", full.names = TRUE)
cities <- gsub("\\.rds$", "", basename(rds_files))

################################## run different preseason model ##################################

r_output_dir_decompose <- paste0(output_root, "/inla_decompose/")
if (!dir.exists(r_output_dir_decompose)) {
  dir.create(r_output_dir_decompose, recursive = TRUE)
}

for (city in cities) {
  for (phe_type in c("SOS", "EOS")) {
    model_input_all <- prepare_data(city, source = "Grid", taxa_col= "canonicalname", phe_type = phe_type)
    run_inla_species_M1(model_input_all, r_output_dir_decompose, phe_type, city, n_cores = 20)
  }
}

