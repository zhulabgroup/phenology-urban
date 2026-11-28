####################### INLA model results tidy #######################

tree_dir <- "~/lab-data/datasets/vegetation/StreetTrees/cleaned_ps_input/"
rds_files <- list.files(tree_dir, pattern = "\\.rds$", full.names = TRUE)
cities <- gsub("\\.rds$", "", basename(rds_files))
phe_types <- c("SOS_04", "SOS_06", "EOS_04", "EOS_06")

prepare_coef_summary <- function(r_output_dir, phe_type, on_error = NULL){
  summary_path <- file.path(r_output_dir, paste0(phe_type, "_summary.rds"))
  if (file.exists(summary_path)){
    message(paste0("Existing: ", summary_path))
    return(NULL)
  }
  pattern = paste0(phe_type,"\\.rds$")
  files <- list.files(r_output_dir, pattern = pattern, full.names = TRUE)
  coef_summary <- data.frame()
  failed <- FALSE
  # for one genus
  for (file in files) {
    message(paste0("Processing file: ", file))
    result <- tryCatch({
      model_data <- readRDS(file)
      fix_effect <- model_data$fix_effect
      if (!is.data.frame(fix_effect) ||
          !all(c("Factor", "Sig", "Estimate") %in% names(fix_effect))) {
        stop("Missing or invalid fix_effect")
      }
      fix_effect
    }, error = function(e) {
      failed <<- TRUE
      if (is.null(on_error)) warning(file, ": ", conditionMessage(e)) else on_error(file, e)
      NULL
    })
    coef_summary <- dplyr::bind_rows(coef_summary, result)
  }
  if (!nrow(coef_summary)) return(coef_summary)
  coef_summary <- coef_summary %>%
    mutate(SigAlpha = ifelse(Sig == "*", 1, 0.2)) %>%
    mutate(Color = ifelse(Estimate >0, "#0D0887FF" , "#FCA636FF"))
  if (!failed && !file.exists(summary_path)) write_rds(coef_summary, summary_path)
  return(coef_summary)
}

for (city in cities) {  #, 51
  message(paste0("Processing city: ", city))
  r_output_dir <- paste0("~/phenology-urban/data/proc/model_output/final_models_clean_outlier/inla_pre60/spatial_spde/", city, "/canonicalname/")
  for (phe_type in c("SOS", "EOS")){
    prepare_coef_summary(r_output_dir, phe_type)
  }
}

plot_coef_sp_city <- function(r_output_dir, phe_type){
  coef_summary <- read_rds(paste0(r_output_dir, phe_type, "_summary.rds"))
  p_coef <-  ggplot(coef_summary, aes(x = factor(Factor, levels = rev(Factor)), 
                                      y = Estimate,
                                      colour = Color)) +
    geom_point(aes(alpha = SigAlpha), position = position_dodge(w = 0.5), size = 3) +
    geom_errorbar(aes(ymin = Lower, ymax = Upper, alpha = SigAlpha), 
                  position = position_dodge(w = 0.5), 
                  width = 0.2) +
    geom_hline(yintercept = 0, linetype = 2) +
    labs(x = NULL, y = "Estimate") +
    coord_flip() +
    scale_alpha_identity() +
    scale_color_identity() +
    theme(legend.position = "right") +
    geom_text(aes(label = Sig, y = Upper + 0.05  ), hjust = -0.5, show.legend = FALSE) +
    geom_text(aes(label = Estimate, y = Estimate  ), vjust = -0.7, show.legend = FALSE, size = 3) +
    guides(alpha = "none") +
    # add title
    ggtitle(bquote(beta[Temp]~"for"~.(phe_type))) +
    theme_minimal()
  
  return(list(
    coef_summary_plot = p_coef
  ))
}


city = "Albuquerque"
r_output_dir <- paste0("~/phenology-urban/data/proc/model_output/final_models_clean_outlier/inla/spatial_spde/", city, "/canonicalname/")
plots_coef <- list()
assess_species <- data.frame()
for (phe_type in phe_types) {
  p1 <- plot_coef_sp_city(r_output_dir, phe_type)
  plots_coef[[phe_type]] <- p1$coef_summary_plot
  assess_species <- rbind(assess_species, p1$assess)
}
wrap_plots(plots_coef, ncol = 2)


############################### MCMC model result #########################

tree_dir <- "~/lab-data/datasets/vegetation/StreetTrees/cleaned_ps_input/"
rds_files <- list.files(tree_dir, pattern = "\\.rds$", full.names = TRUE)
cities <- gsub("\\.rds$", "", basename(rds_files))
phe_types <- c("SOS", "EOS")

prepare_coef_summary_mcmc <- function(r_output_dir, phe_type){
  files <- list.files(r_output_dir, pattern = paste0(phe_type, "\\.rds$"), full.names = TRUE)
  combined_param_data <- purrr::map(files, function(file) {
    model_data <- readRDS(file)
    genus <- sub(paste0("(.*?)_", phe_type, "\\.rds"), "\\1", basename(file))
    ggmcmc::ggs(model_data$samples) |>
      dplyr::filter(stringr::str_starts(Parameter, stringr::fixed("temp"))) |>
      dplyr::rename(ParameterOriginal = Parameter) |>
      dplyr::mutate(
        Parameter = genus,
        converge  = model_data$converge
        # waic = model_data$WAIC$WAIC,
        # milk = model_data$mean_logml
      )
  }) |>
    bind_rows()
  
  # Summarize
  summary_data <- combined_param_data |>
    group_by(Parameter) |>
    summarise(
      Estimate = median(value, na.rm = TRUE),
      Lower = quantile(value, 0.025, na.rm = TRUE),
      Upper = quantile(value, 0.975, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      # waic = first(waic),
      converge = first(converge),
      # milk = first(milk),
      .groups = "drop"
    ) |>
    mutate(Factor= Parameter,
      Sig = ifelse(Upper * Lower > 0, "*", ""),
           SigAlpha = ifelse(Sig == "*", 1, 0.2),
           Color = ifelse(Estimate >0, "#0D0887FF" , "#FCA636FF")) 
  write_rds(summary_data, paste0(r_output_dir, phe_type, "_summary.rds"))
}
  
for (city in cities[39]) { 
  message(paste0("Processing city: ", city))
  r_output_dir <- paste0("~/phenology-urban/data/proc/model_output/final_models_clean_outlier/mcmc/spatial_mat/", city, "/canonicalname/")
  for (phe_type in c("EOS")){
    prepare_coef_summary_mcmc(r_output_dir, phe_type)
  }
}
