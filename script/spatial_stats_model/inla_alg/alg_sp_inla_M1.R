# ============================================================================
# M1: Spatial-temporal temperature decomposition in R-INLA / SPDE
# Based on alg_sp_inla(2).R
#
# temp_spatial_i  = mean_t(temp_it) - city_mean_temperature
# temp_temporal_it = temp_it - mean_t(temp_it)
#
# The SPDE spatial field and IID year intercept remain in the model.
# prcp and srad are kept as original, non-decomposed covariates (minimal M1).
#
# Outputs are kept SEPARATE from M0:
#   <r_output_dir>/spatial_spde_M1/<city>/canonicalname/
#
# IMPORTANT: An 'id' must identify the SAME fixed tree or climate pixel across
# years. If each year has a different id, use a persistent climate-pixel id.
# For best results, climate_reference should cover the same complete set of
# years for every site, including sites with missing phenology observations.
# ============================================================================

# ------------------------------- Utilities ----------------------------------
# Identify temperature, precipitation and radiation from prepare_data() output.
# If several seasonal columns are present, prefer the season matching phe_type:
# SOS -> winter/SOS; EOS -> summer/EOS. Never silently pick an ambiguous column.
.m1_resolve_col <- function(dat, col = NULL, prefix, phe_type = NULL) {
  if (!is.null(col)) {
    if (length(col) != 1L || is.na(col) || !col %in% names(dat)) {
      stop("Column specified for ", prefix, " not found: ", paste(col, collapse = ", "))
    }
    if (!is.numeric(dat[[col]])) stop("Column must be numeric: ", col)
    return(col)
  }

  candidates <- grep(paste0("^", prefix, "($|_)"), names(dat), value = TRUE)
  candidates <- setdiff(candidates, paste0(prefix,
    c("_spatial", "_temporal", "_mean", "_year", "_yearly")))

  if (length(candidates) > 1L && !is.null(phe_type)) {
    season_tokens <- if (grepl("^SOS", phe_type, ignore.case = TRUE)) {
      c("winter", "sos")
    } else if (grepl("^EOS", phe_type, ignore.case = TRUE)) {
      c("summer", "eos")
    } else {
      character()
    }
    if (length(season_tokens)) {
      seasonal <- candidates[vapply(candidates, function(x) {
        any(vapply(season_tokens, function(token) {
          grepl(paste0("(^|_)", token, "($|_)"), x, ignore.case = TRUE)
        }, logical(1)))
      }, logical(1))]
      if (length(seasonal) == 1L) candidates <- seasonal
    }
  }

  if (length(candidates) != 1L) {
    stop("Cannot uniquely identify '", prefix, "' for ", phe_type,
         ". Matching columns: ",
         if (length(candidates)) paste(candidates, collapse = ", ") else "<none>",
         ". Keep one matching column in prepare_data(), or pass '",
         prefix, "_col' explicitly.")
  }
  if (!is.numeric(dat[[candidates]])) {
    stop("Detected ", prefix, " column is not numeric: ", candidates)
  }
  candidates
}

.m1_prepare_city <- function(model_input_all, climate_reference,
                             site_col, temp_col, min_climate_years) {
  if (inherits(model_input_all, "sf")) {
    model_input_all <- sf::st_drop_geometry(model_input_all)
  }
  model_input_all <- as.data.frame(model_input_all)

  if (is.null(climate_reference)) {
    climate_reference <- model_input_all
  } else if (inherits(climate_reference, "sf")) {
    climate_reference <- sf::st_drop_geometry(climate_reference)
  }
  climate_reference <- as.data.frame(climate_reference)

  needed_ref <- c(site_col, "year", temp_col)
  missing_ref <- setdiff(needed_ref, names(climate_reference))
  if (length(missing_ref)) {
    stop("climate_reference is missing: ", paste(missing_ref, collapse = ", "))
  }
  if (!is.numeric(climate_reference[[temp_col]])) {
    stop("Temperature column must be numeric: ", temp_col)
  }

  ref <- data.frame(
    site_key = as.character(climate_reference[[site_col]]),
    year_key = as.character(climate_reference$year),
    temperature = climate_reference[[temp_col]],
    stringsAsFactors = FALSE
  )
  ref <- ref[!is.na(ref$site_key) & nzchar(ref$site_key) &
               !is.na(ref$year_key) & is.finite(ref$temperature), , drop = FALSE]
  if (!nrow(ref)) stop("No valid site-year temperature observations in reference.")

  # Average repeated measurements per site/year FIRST. This makes a site-year
  # contribute once, even if the raw dataset has replicated entries.
  site_year <- dplyr::summarise(
    dplyr::group_by(ref, site_key, year_key),
    temp_year = mean(temperature), .groups = "drop"
  )
  temp_reference <- dplyr::summarise(
    dplyr::group_by(site_year, site_key),
    temp_mean = mean(temp_year),
    n_climate_years = dplyr::n(),
    .groups = "drop"
  )

  # Do not mistake a one-year observation for a long-term climate normal.
  keep_reference <- temp_reference[
    temp_reference$n_climate_years >= min_climate_years, , drop = FALSE]
  if (!nrow(keep_reference)) {
    stop("No locations have at least ", min_climate_years,
         " climate years. Check whether '", site_col,
         "' is a persistent site/pixel identifier, or supply climate_reference.")
  }

  # Equal weight per LOCATION, not per tree-year row, for intercept centering.
  city_temp_center <- mean(keep_reference$temp_mean)
  keep_reference$temp_spatial <- keep_reference$temp_mean - city_temp_center

  model_input_all$site_key <- as.character(model_input_all[[site_col]])
  model_input_all <- dplyr::left_join(
    model_input_all, keep_reference, by = "site_key"
  )
  rows_before <- nrow(model_input_all)
  model_input_all <- model_input_all[
    is.finite(model_input_all$temp_spatial) &
      is.finite(model_input_all[[temp_col]]), , drop = FALSE]
  rows_removed <- rows_before - nrow(model_input_all)

  model_input_all$temp_temporal <-
    model_input_all[[temp_col]] - model_input_all$temp_mean
  years <- sort(unique(as.character(model_input_all$year)))
  model_input_all$year_idx <- match(as.character(model_input_all$year), years)

  if (!nrow(model_input_all)) stop("No model rows left after climate matching.")
  if (length(years) < 2L) {
    stop("At least two different years are required to estimate temporal sensitivity.")
  }
  if (any(!is.finite(model_input_all$temp_temporal)) ||
      anyNA(model_input_all$year_idx)) {
    stop("Missing temporal temperature or year indices after matching.")
  }

  list(
    data = model_input_all,
    reference = keep_reference,
    site_year = site_year,
    city_temp_center = city_temp_center,
    year_levels = years,
    rows_removed = rows_removed,
    sites_in_reference = nrow(keep_reference),
    sites_one_year = sum(temp_reference$n_climate_years < min_climate_years)
  )
}

# ------------------------- Fit one species in M1 -----------------------------
.m1_fit_one_species <- function(species, species_data, folder_path,
                                phe_metric, phe_type, city,
                                temp_col, prcp_col, srad_col,
                                min_obs, city_temp_center, overwrite) {
  species_clean <- gsub("[/\\\\:*?\"<>|]", "_",
                        gsub(" ", "_", species, fixed = TRUE))
  model_path <- file.path(folder_path,
                          paste0(species_clean, "_", phe_type, ".rds"))
  status_row <- function(st, msg = NA_character_) {
    data.frame(species = species, status = st, error = msg,
               stringsAsFactors = FALSE)
  }

  tryCatch({
    if (file.exists(model_path) && !overwrite) {
      status_row("already_exists")
    } else if (sum(is.finite(species_data[[phe_metric]])) < min_obs) {
      status_row("insufficient_data")
    } else {
      # Preserve the original response IQR filter.
      x <- species_data[[phe_metric]]
      q <- stats::quantile(x, c(.25, .75), na.rm = TRUE)
      iqr <- diff(q)
      species_data <- species_data[
        is.finite(x) & x >= q[1] - 1.5 * iqr &
          x <= q[2] + 1.5 * iqr &
          is.finite(species_data[[prcp_col]]) &
          is.finite(species_data[[srad_col]]) &
          is.finite(species_data$lon) &
          is.finite(species_data$lat), , drop = FALSE]

      if (nrow(species_data) < min_obs) {
        status_row("insufficient_data")
      } else {
        # Preserve geographic coordinates; store projected coordinates
        # separately rather than overwriting longitude/latitude.
        pts <- sf::st_as_sf(species_data, coords = c("lon", "lat"),
                            crs = 4326, remove = FALSE)
        pts <- sf::st_transform(pts, 5070)
        coord <- sf::st_coordinates(pts)
        species_data$x_5070 <- coord[, 1]
        species_data$y_5070 <- coord[, 2]
        coord <- as.matrix(species_data[, c("x_5070", "y_5070")])
        storage.mode(coord) <- "double"

        if (nrow(unique(as.data.frame(coord))) < 3L ||
            diff(range(coord[, 1])) <= 0 ||
            diff(range(coord[, 2])) <= 0) {
          stop("Insufficient distinct 2D locations for SPDE mesh.")
        }

        # In-sample prediction, as in original code.
        prediction <- species_data
        coorp <- coord

        # ------------------ Mesh / SPDE: original settings ------------------
        domain <- INLA::inla.nonconvex.hull(
          coord, concave = -0.07, convex = -0.05,
          resolution = c(100, 100)
        )
        xrange <- diff(range(coord[, 1]))
        yrange <- diff(range(coord[, 2]))
        diag_len <- sqrt(xrange^2 + yrange^2)
        mesh <- INLA::inla.mesh.2d(
          boundary = domain, loc = coord,
          max.edge = c(diag_len / 10, diag_len / 3),
          cutoff = min(xrange, yrange) / 100
        )
        spde <- INLA::inla.spde2.matern(mesh = mesh, alpha = 2, constr = TRUE)
        A.phe <- INLA::inla.spde.make.A(mesh = mesh, loc = coord)
        A.phe.p <- INLA::inla.spde.make.A(mesh = mesh, loc = coorp)
        s.index <- INLA::inla.spde.make.index(
          name = "spatial.field", n.spde = spde$n.spde
        )

        # ----------------------------- Stacks -------------------------------
        stk.e <- INLA::inla.stack(
          tag = "est",
          data = list(y = species_data[[phe_metric]]),
          A = list(1, A.phe),
          effects = list(
            data.frame(
              Intercept = rep(1, nrow(species_data)),
              temp_spatial = species_data$temp_spatial,
              temp_temporal = species_data$temp_temporal,
              prcp = species_data[[prcp_col]],
              srad = species_data[[srad_col]],
              year_idx = species_data$year_idx
            ),
            s.index
          )
        )

        stk.p <- INLA::inla.stack(
          tag = "pred",
          data = list(y = rep(NA_real_, nrow(prediction))),
          A = list(1, A.phe.p),
          effects = list(
            data.frame(
              Intercept = rep(1, nrow(prediction)),
              temp_spatial = prediction$temp_spatial,
              temp_temporal = prediction$temp_temporal,
              prcp = prediction[[prcp_col]],
              srad = prediction[[srad_col]],
              year_idx = prediction$year_idx
            ),
            s.index
          )
        )
        stk.full <- INLA::inla.stack(stk.e, stk.p)

        # ---------------------------- Fit M1 --------------------------------
        fixed.priors <- list(
          mean = list(
            Intercept = 180,
            temp_spatial = 0,
            temp_temporal = 0,
            prcp = 0,
            srad = 0
          ),
          prec = list(
            Intercept = 1 / 40^2,
            temp_spatial = 1 / 5^2,
            temp_temporal = 1 / 5^2,
            prcp = 1,
            srad = 1
          )
        )
        formula <- y ~ 0 + Intercept + temp_spatial + temp_temporal +
          prcp + srad +
          f(year_idx, model = "iid",
            hyper = list(prec = list(
              prior = "loggamma", param = c(0.01, 0.01),
              initial = 0, fixed = FALSE
            ))) +
          f(spatial.field, model = spde)

        res <- INLA::inla(
          formula, family = "gaussian",
          data = INLA::inla.stack.data(stk.full),
          control.inla = list(
            strategy = "laplace", interpolator = "gaussian",
            fast = FALSE, restart = 5
          ),
          control.fixed = fixed.priors,
          control.compute = list(cpo = TRUE, dic = TRUE, waic = TRUE),
          control.predictor = list(
            compute = TRUE, A = INLA::inla.stack.A(stk.full)
          )
        )

        # ---------------------------- Coefficients --------------------------
        cf <- res$summary.fixed
        required <- c("temp_spatial", "temp_temporal")
        if (!all(required %in% rownames(cf))) {
          stop("M1 temperature coefficients are missing in fit output.")
        }
        fix_effect_all <- data.frame(
          Factor = rownames(cf),
          Estimate = cf[, "mean"],
          SD = cf[, "sd"],
          Lower = cf[, "0.025quant"],
          Upper = cf[, "0.975quant"],
          row.names = NULL, stringsAsFactors = FALSE
        )
        fix_effect_all$Sig <- ifelse(
          fix_effect_all$Lower > 0 | fix_effect_all$Upper < 0,
          "*", ""
        )
        fix_effect_all$species <- species
        # Keep the previous plotting-compatible format in $fix_effect:
        # Factor is species; the coefficient is now explicitly temp_spatial.
        fix_effect_spatial <- fix_effect_all[
          fix_effect_all$Factor == "temp_spatial", , drop = FALSE]
        fix_effect_spatial$Factor <- species
        fix_effect_temporal <- fix_effect_all[
          fix_effect_all$Factor == "temp_temporal", , drop = FALSE]
        fix_effect_temporal$Factor <- species

        # ----------------------------- Prediction ---------------------------
        pred_index <- INLA::inla.stack.index(stk.full, tag = "pred")$data
        pred_mean <- res$summary.fitted.values[pred_index, "mean"]
        compare <- data.frame(
          Lon = prediction$lon,
          Lat = prediction$lat,
          x_5070 = prediction$x_5070,
          y_5070 = prediction$y_5070,
          year = as.character(prediction$year),
          site_key = prediction$site_key,
          value = as.numeric(pred_mean),
          variable = "pred_mean",
          true_value = prediction[[phe_metric]],
          stringsAsFactors = FALSE
        )

        year_sd <- dplyr::summarise(
          dplyr::group_by(species_data, year_idx),
          sd_temporal_within_year = stats::sd(temp_temporal),
          .groups = "drop"
        )
        diagnostic <- list(
          n_obs = nrow(species_data),
          n_sites = length(unique(species_data$site_key)),
          n_years = length(unique(species_data$year_idx)),
          min_climate_years = min(species_data$n_climate_years),
          max_climate_years = max(species_data$n_climate_years),
          sd_temp_spatial = stats::sd(species_data$temp_spatial),
          sd_temp_temporal = stats::sd(species_data$temp_temporal),
          sd_temp_temporal_within_year = year_sd,
          city_temp_center = city_temp_center
        )

        model_output <- list(
          model = "M1_spatial_temporal_decomposition",
          mesh = mesh,
          res = res,
          spde = spde,
          stk.full = stk.full,
          fix_effect = fix_effect_spatial,       # M0-style downstream compatibility
          fix_effect_spatial = fix_effect_spatial,
          fix_effect_temporal = fix_effect_temporal,
          fix_effect_all = fix_effect_all,
          compare = compare,
          diagnostic = diagnostic,
          covariate_names = list(temp = temp_col, prcp = prcp_col,
                                 srad = srad_col),
          species = species,
          city = city,
          phe_type = phe_type,
          phe_metric = phe_metric
        )
        write_rds(model_output, model_path, compress = "gz")
        message("M1 completed: ", city, " / ", species, " / ", phe_type)
        status_row("success")
      }
    }
  }, error = function(e) {
    status_row("failed", conditionMessage(e))
  })
}

# ------------------------ Main (parallel) entrypoint -------------------------
run_inla_species_M1 <- function(model_input_all, r_output_dir,
                                phe_type, city,
                                fitting_type = "doy", n_cores = 15,
                                site_col = "id",
                                temp_col = NULL, prcp_col = NULL, srad_col = NULL,
                                climate_reference = NULL,
                                min_climate_years = 2L,
                                min_obs = 30L, overwrite = FALSE) {
  for (pkg in c("INLA", "sf", "dplyr", "foreach", "doParallel")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Install the R package: ", pkg)
    }
  }
  if (inherits(model_input_all, "sf")) {
    model_input_all <- sf::st_drop_geometry(model_input_all)
  }
  model_input_all <- as.data.frame(model_input_all)
  required <- c("canonicalname", "year", "lon", "lat", site_col)
  absent <- setdiff(required, names(model_input_all))
  if (length(absent)) stop("model_input_all is missing: ", paste(absent, collapse = ", "))
  if (min_climate_years < 2L) stop("min_climate_years must be at least 2.")

  temp_col <- .m1_resolve_col(model_input_all, temp_col, "temp", phe_type)
  prcp_col <- .m1_resolve_col(model_input_all, prcp_col, "prcp", phe_type)
  srad_col <- .m1_resolve_col(model_input_all, srad_col, "srad", phe_type)
  message("M1 auto-selected covariates [", phe_type, "]: temp = ", temp_col,
          "; prcp = ", prcp_col, "; srad = ", srad_col)

  phe_metric <- if (fitting_type == "start") {
    "start"
  } else if (fitting_type == "end") {
    "end"
  } else if (grepl("^[SE]OS", phe_type)) {
    "doy"
  } else {
    "doy_diff"
  }
  if (!phe_metric %in% names(model_input_all)) {
    stop("Phenology response column not found: ", phe_metric)
  }

  # One city-level reference constructed BEFORE the species split and before
  # response-outlier filtering. Do not compute temperature normals from only
  # the retained phenology observations for each species.
  prep <- .m1_prepare_city(
    model_input_all, climate_reference = climate_reference,
    site_col = site_col, temp_col = temp_col,
    min_climate_years = as.integer(min_climate_years)
  )
  model_input_all <- prep$data
  folder_path <- file.path(r_output_dir, "spatial_spde", city,
                           "canonicalname")
  if (!dir.exists(folder_path)) {
    dir.create(folder_path, recursive = TRUE)
  }
  message("M1 ", city, ": ", nrow(model_input_all),
          " rows; ", prep$sites_in_reference,
          " reference sites; ", prep$rows_removed,
          " rows excluded (invalid/incomplete climate reference).")
  if (prep$rows_removed > 0L) {
    warning("Some rows were excluded because their site climate reference ",
            "was unavailable or had fewer than ", min_climate_years, " years.")
  }
  if (any(prep$reference$n_climate_years < length(prep$year_levels))) {
    warning("Some site climate means use fewer years than the full city ",
            "period. For comparable spatial normals, provide a complete ",
            "climate_reference with the same years at each location.")
  }

  model_split <- split(model_input_all, model_input_all$canonicalname,
                       drop = TRUE)
  if (!length(model_split)) stop("No species left to fit.")
  n_workers <- min(max(1L, as.integer(n_cores)), length(model_split))
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
             MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
             NUMEXPR_NUM_THREADS = "1")
  cl <- parallel::makeCluster(n_workers, outfile = "")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  doParallel::registerDoParallel(cl)

  `%dopar%` <- foreach::`%dopar%`
  status <- foreach::foreach(
      species = names(model_split), species_data = unname(model_split),
      .combine = rbind,
      .packages = c("INLA", "sf", "tidyverse"),
      .export = ".m1_fit_one_species",
      .inorder = FALSE
    ) %dopar% {
      Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                 MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
                 NUMEXPR_NUM_THREADS = "1")
      .m1_fit_one_species(
        species = species, species_data = species_data,
        folder_path = folder_path, phe_metric = phe_metric,
        phe_type = phe_type, city = city,
        temp_col = temp_col, prcp_col = prcp_col, srad_col = srad_col,
        min_obs = min_obs, city_temp_center = prep$city_temp_center,
        overwrite = overwrite
      )
    }
  message("M1 fitted: ", sum(status$status == "success"),
          "; existing: ", sum(status$status == "already_exists"),
          "; insufficient: ", sum(status$status == "insufficient_data"),
          "; failed: ", sum(status$status == "failed"))
  status
}

# ------------------------- Results helper and plots --------------------------
.m1_list_fits <- function(path, phe_type, recursive = FALSE) {
  if (!dir.exists(path)) stop("Directory does not exist: ", path)
  files <- list.files(path, full.names = TRUE, recursive = recursive,
                      pattern = "\\.rds$")
  files[endsWith(basename(files), paste0("_", phe_type, ".rds")) &
        !grepl("^M1_climate_reference_", basename(files))]
}

.m1_coef_table <- function(model_data, effect = c("spatial", "temporal")) {
  effect <- match.arg(effect)
  if (effect == "spatial") model_data$fix_effect_spatial
  else model_data$fix_effect_temporal
}

# --------------------------- Example usage ----------------------------------
# source("alg_sp_inla_M1.R")  # defines run_inla_species() as M1
#
# source_output_dirs <- c(Grid_early_season = "inla_decompose")
# for (source_name in names(source_output_dirs)) {
#   r_output_dir <- paste0(file.path(output_root, source_output_dirs[[source_name]]), "/")
#   for (city in cities) {
#     for (phe_type in c("SOS", "EOS")) {
#       model_input_all <- prepare_data(city, source = source_name,
#                                      taxa_col = "canonicalname", phe_type = phe_type)
#       batch_status <- run_inla_species(
#         model_input_all, r_output_dir, phe_type, city, n_cores = 1)
#       print(batch_status)
#     }
#   }
# }
#
# By default, one temp/prcp/srad column is auto-detected in model_input_all.
# When both *_winter and *_summer columns are present, SOS selects *_winter
# and EOS selects *_summer. Other ambiguities cause a descriptive error.
# To override: run_inla_species(..., temp_col="temp_winter", ...)
#
# One-city plot (model files are under a distinct M1 folder):
# city_folder <- file.path(r_output_dir, "spatial_spde_M1", city, "canonicalname")
# plot_sp <- plot_coef_sp_city(city_folder, phe_type, effect = "spatial")
# plot_tmp <- plot_coef_sp_city(city_folder, phe_type, effect = "temporal",
#                               make_spatial_maps = FALSE)
# print(plot_sp$coef_summary_plot)
# print(plot_tmp$coef_summary_plot)
#
# Read one species result:
# md <- readRDS(file.path(city_folder, "Acer_rubrum_SOS.rds"))
# md$fix_effect_spatial
# md$fix_effect_temporal
# md$diagnostic
