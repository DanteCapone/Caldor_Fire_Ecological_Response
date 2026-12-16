# Shared definitions for the separate Leptolyngbya smoke-amplification analysis.
# Run entrypoints from the project root. Raw and established processed inputs
# are read only; all new derived products use dedicated output directories.

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
})

LSA_START <- as.Date("2005-01-01")
LSA_END <- as.Date("2025-12-31")
LSA_FIRE_START <- as.Date("2021-08-14")
LSA_FIRE_END <- as.Date("2021-10-21")
LSA_EVENT_END <- as.Date("2022-02-28")
LSA_MIN_INTERVAL_DAYS <- 7L
LSA_MAX_INTERVAL_DAYS <- 60L
LSA_SMOKE_COVERAGE_MIN <- 0.90
LSA_ANTECEDENT_LOOKBACK_DAYS <- 45L
LSA_PROCESSED_DIR <- file.path(
  "data", "processed", "leptolyngbya_smoke_amplification"
)
LSA_FIGURE_DIR <- file.path("figures", "leptolyngbya_smoke_amplification")
LSA_SEASONS <- c(
  "annual", "annual_semiannual", "calendar_month", "cubic_month"
)

dir.create(LSA_PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LSA_FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

lsa_require <- function(path) {
  if (!file.exists(path)) stop("Missing required project file: ", path)
  path
}

lsa_write_csv <- function(data, filename) {
  write_csv(data, file.path(LSA_PROCESSED_DIR, filename), na = "")
}

lsa_read_csv <- function(filename) {
  read_csv(
    lsa_require(file.path(LSA_PROCESSED_DIR, filename)),
    show_col_types = FALSE
  )
}

lsa_mean_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

lsa_collapse_dates <- function(x) {
  x <- sort(unique(as.Date(x[!is.na(x)])))
  if (length(x)) paste(x, collapse = ";") else NA_character_
}

lsa_trapezoid <- function(depth_m, concentration_per_m3) {
  keep <- is.finite(depth_m) & is.finite(concentration_per_m3)
  depth_m <- depth_m[keep]
  concentration_per_m3 <- concentration_per_m3[keep]
  if (length(depth_m) < 2L) return(NA_real_)
  order_id <- order(depth_m)
  depth_m <- depth_m[order_id]
  concentration_per_m3 <- concentration_per_m3[order_id]
  sum(
    diff(depth_m) *
      (head(concentration_per_m3, -1) + tail(concentration_per_m3, -1)) / 2
  )
}

lsa_season_features <- function(date) {
  date <- as.Date(date)
  calendar_month <- month(date)
  annual_angle <- 2 * pi * (yday(date) - 1) / 365.25
  month_centered <- (calendar_month - 6.5) / 5.5
  tibble(
    response_calendar_month = calendar_month,
    response_month_factor = factor(calendar_month, levels = 1:12),
    season_sin_annual = sin(annual_angle),
    season_cos_annual = cos(annual_angle),
    season_sin_semiannual = sin(2 * annual_angle),
    season_cos_semiannual = cos(2 * annual_angle),
    month_poly_1 = month_centered,
    month_poly_2 = month_centered^2,
    month_poly_3 = month_centered^3
  )
}

lsa_restore_season_features <- function(data, date_column = "response_date") {
  feature_names <- names(lsa_season_features(as.Date("2000-01-01")))
  data %>%
    select(-any_of(feature_names)) %>%
    bind_cols(lsa_season_features(.[[date_column]]))
}

lsa_season_terms <- function(season_id) {
  switch(
    season_id,
    annual = c("season_sin_annual", "season_cos_annual"),
    annual_semiannual = c(
      "season_sin_annual", "season_cos_annual",
      "season_sin_semiannual", "season_cos_semiannual"
    ),
    calendar_month = "response_month_factor",
    cubic_month = c("month_poly_1", "month_poly_2", "month_poly_3"),
    stop("Unknown seasonal formulation: ", season_id)
  )
}

lsa_season_complexity <- function(season_id) {
  switch(
    season_id,
    annual = 2L,
    cubic_month = 3L,
    annual_semiannual = 4L,
    calendar_month = 11L,
    99L
  )
}

lsa_aicc <- function(log_likelihood, parameter_count, n) {
  aic <- -2 * log_likelihood + 2 * parameter_count
  correction <- if (n > parameter_count + 1L) {
    2 * parameter_count * (parameter_count + 1L) /
      (n - parameter_count - 1L)
  } else {
    Inf
  }
  aic + correction
}

lsa_scale_spec <- function(x) {
  center <- mean(x, na.rm = TRUE)
  spread <- sd(x, na.rm = TRUE)
  if (!is.finite(spread) || spread <= 0) spread <- 1
  list(center = center, spread = spread)
}

lsa_apply_scale <- function(x, specification) {
  (x - specification$center) / specification$spread
}

# A dynamic hurdle model. The occurrence component retains positive-to-zero
# transitions. Conditional positive magnitude is evaluated as either lognormal
# or Gamma. Environmental terms enter both components so unconditional
# abundance can be calculated coherently.
lsa_fit_hurdle <- function(
    data, season_id, predictors = character(), interactions = character(),
    positive_family = c("lognormal", "gamma"),
    minimum_rows = 40L, minimum_positive = 15L, minimum_zero = 15L) {
  positive_family <- match.arg(positive_family)
  base_needed <- c(
    "response_value_t", "response_value_t1", "interval_days",
    "response_year", lsa_season_terms(season_id), predictors
  )
  fit_data <- data %>%
    filter(if_all(all_of(base_needed), ~ !is.na(.x))) %>%
    mutate(
      detected_t = as.integer(response_value_t > 0),
      detected_t1 = as.integer(response_value_t1 > 0),
      log1p_y_t = log1p(response_value_t),
      log_interval_days = log(interval_days)
    )

  positive_n <- sum(fit_data$detected_t1 == 1L)
  zero_n <- sum(fit_data$detected_t1 == 0L)
  if (nrow(fit_data) < minimum_rows || positive_n < minimum_positive ||
      zero_n < minimum_zero) {
    return(NULL)
  }

  variables_to_scale <- unique(c(
    "log1p_y_t", "log_interval_days", predictors
  ))
  scaling <- map(fit_data[variables_to_scale], lsa_scale_spec)
  for (variable in variables_to_scale) {
    fit_data[[paste0(variable, "_z")]] <- lsa_apply_scale(
      fit_data[[variable]], scaling[[variable]]
    )
  }

  predictor_terms <- if (length(predictors)) paste0(predictors, "_z") else character()
  interaction_terms <- if (length(interactions)) {
    map_chr(interactions, function(interaction) {
      pieces <- str_split(interaction, ":", simplify = TRUE)
      if (ncol(pieces) != 2L) stop("Interactions must be supplied as x:y.")
      paste0(pieces[1], "_z:", pieces[2], "_z")
    })
  } else character()
  shared_terms <- c(
    "log_interval_days_z", lsa_season_terms(season_id),
    predictor_terms, interaction_terms
  )
  occurrence_formula <- reformulate(
    c("detected_t", shared_terms), response = "detected_t1"
  )
  magnitude_response <- if (positive_family == "lognormal") {
    "log_response_value_t1"
  } else {
    "response_value_t1"
  }
  magnitude_formula <- reformulate(
    c("log1p_y_t_z", shared_terms), response = magnitude_response
  )

  occurrence <- suppressWarnings(tryCatch(
    glm(occurrence_formula, data = fit_data, family = binomial()),
    error = function(error) NULL
  ))
  positive_data <- fit_data %>%
    filter(detected_t1 == 1L) %>%
    mutate(log_response_value_t1 = log(response_value_t1))
  magnitude <- tryCatch({
    if (positive_family == "lognormal") {
      lm(magnitude_formula, data = positive_data)
    } else {
      glm(magnitude_formula, data = positive_data, family = Gamma(link = "log"))
    }
  }, error = function(error) NULL)
  if (is.null(occurrence) || is.null(magnitude)) return(NULL)
  if (any(!is.finite(coef(occurrence))) || any(!is.finite(coef(magnitude)))) {
    return(NULL)
  }

  occurrence_probability <- pmin(
    pmax(fitted(occurrence), 1e-10), 1 - 1e-10
  )
  occurrence_log_likelihood <- sum(dbinom(
    fit_data$detected_t1, size = 1,
    prob = occurrence_probability, log = TRUE
  ))
  if (positive_family == "lognormal") {
    magnitude_sigma <- summary(magnitude)$sigma
    magnitude_dispersion <- magnitude_sigma^2
    magnitude_log_likelihood <- sum(dlnorm(
      positive_data$response_value_t1,
      meanlog = fitted(magnitude), sdlog = magnitude_sigma, log = TRUE
    ))
  } else {
    magnitude_sigma <- NA_real_
    magnitude_dispersion <- summary(magnitude)$dispersion
    gamma_shape <- 1 / magnitude_dispersion
    magnitude_log_likelihood <- sum(dgamma(
      positive_data$response_value_t1,
      shape = gamma_shape,
      scale = fitted(magnitude) / gamma_shape,
      log = TRUE
    ))
  }
  parameter_count <- length(coef(occurrence)) +
    length(coef(magnitude)) + 1L
  joint_log_likelihood <- occurrence_log_likelihood + magnitude_log_likelihood

  list(
    occurrence = occurrence,
    magnitude = magnitude,
    data = fit_data,
    positive_data = positive_data,
    scaling = scaling,
    predictors = predictors,
    interactions = interactions,
    season_id = season_id,
    positive_family = positive_family,
    occurrence_formula = occurrence_formula,
    magnitude_formula = magnitude_formula,
    occurrence_log_likelihood = occurrence_log_likelihood,
    magnitude_log_likelihood = magnitude_log_likelihood,
    joint_log_likelihood = joint_log_likelihood,
    parameter_count = parameter_count,
    aic = -2 * joint_log_likelihood + 2 * parameter_count,
    aicc = lsa_aicc(joint_log_likelihood, parameter_count, nrow(fit_data)),
    magnitude_sigma = magnitude_sigma,
    magnitude_dispersion = magnitude_dispersion
  )
}

lsa_prepare_hurdle_newdata <- function(model, newdata) {
  out <- newdata %>%
    mutate(
      detected_t = as.integer(response_value_t > 0),
      log1p_y_t = log1p(response_value_t),
      log_interval_days = log(interval_days)
    )
  for (variable in names(model$scaling)) {
    out[[paste0(variable, "_z")]] <- lsa_apply_scale(
      out[[variable]], model$scaling[[variable]]
    )
  }
  out
}

lsa_predict_hurdle <- function(model, newdata) {
  prepared <- lsa_prepare_hurdle_newdata(model, newdata)
  detection_probability <- as.numeric(predict(
    model$occurrence, newdata = prepared, type = "response"
  ))
  magnitude_linear_predictor <- if (model$positive_family == "lognormal") {
    as.numeric(predict(model$magnitude, newdata = prepared))
  } else {
    as.numeric(predict(model$magnitude, newdata = prepared, type = "link"))
  }
  detection_probability <- pmin(pmax(detection_probability, 1e-10), 1 - 1e-10)
  if (model$positive_family == "lognormal") {
    positive_meanlog <- magnitude_linear_predictor
    positive_expected <- exp(
      positive_meanlog + 0.5 * model$magnitude_sigma^2
    )
  } else {
    positive_meanlog <- NA_real_
    positive_expected <- exp(magnitude_linear_predictor)
  }
  bind_cols(
    newdata,
    tibble(
      detection_probability,
      positive_meanlog,
      magnitude_linear_predictor,
      positive_expected,
      unconditional_expected = detection_probability * positive_expected
    )
  )
}

lsa_hurdle_log_score <- function(model, newdata) {
  prediction <- lsa_predict_hurdle(model, newdata)
  detected <- as.integer(prediction$response_value_t1 > 0)
  if_else(
    detected == 0L,
    log1p(-prediction$detection_probability),
    log(prediction$detection_probability) +
      if (model$positive_family == "lognormal") {
        dlnorm(
          prediction$response_value_t1,
          meanlog = prediction$positive_meanlog,
          sdlog = model$magnitude_sigma,
          log = TRUE
        )
      } else {
        gamma_shape <- 1 / model$magnitude_dispersion
        dgamma(
          prediction$response_value_t1,
          shape = gamma_shape,
          scale = prediction$positive_expected / gamma_shape,
          log = TRUE
        )
      }
  )
}

lsa_hurdle_summary <- function(model, model_id, analysis_block) {
  if (is.null(model)) {
    return(tibble(
      analysis_block, model_id, season_id = NA_character_,
      positive_family = NA_character_,
      n_transitions = 0L, n_positive_responses = 0L,
      n_zero_responses = 0L, parameter_count = NA_integer_,
      joint_log_likelihood = NA_real_, aic = NA_real_, aicc = NA_real_,
      occurrence_converged = FALSE, occurrence_separation_warning = NA,
      magnitude_sigma = NA_real_, magnitude_dispersion = NA_real_
    ))
  }
  occurrence_summary <- summary(model$occurrence)$coefficients
  tibble(
    analysis_block, model_id, season_id = model$season_id,
    positive_family = model$positive_family,
    n_transitions = nrow(model$data),
    n_positive_responses = nrow(model$positive_data),
    n_zero_responses = nrow(model$data) - nrow(model$positive_data),
    parameter_count = model$parameter_count,
    joint_log_likelihood = model$joint_log_likelihood,
    aic = model$aic,
    aicc = model$aicc,
    occurrence_converged = model$occurrence$converged,
    occurrence_separation_warning =
      max(abs(coef(model$occurrence)), na.rm = TRUE) > 10 ||
      max(occurrence_summary[, "Std. Error"], na.rm = TRUE) > 10,
    magnitude_sigma = model$magnitude_sigma,
    magnitude_dispersion = model$magnitude_dispersion
  )
}

lsa_cluster_vcov <- function(model, cluster) {
  if (n_distinct(cluster) < 3L) return(vcov(model))
  sandwich::vcovCL(model, cluster = cluster, type = "HC1")
}

lsa_component_coefficients <- function(
    hurdle_model, model_id, analysis_block, use_cluster = TRUE) {
  if (is.null(hurdle_model)) return(tibble())
  component_rows <- function(model, component, data) {
    covariance <- if (use_cluster) {
      lsa_cluster_vcov(model, data$response_year)
    } else {
      vcov(model)
    }
    tested <- lmtest::coeftest(model, vcov. = covariance)
    degrees_freedom <- max(n_distinct(data$response_year) - 1L, 1L)
    critical <- qt(0.975, degrees_freedom)
    tibble(
      analysis_block,
      model_id,
      season_id = hurdle_model$season_id,
      component,
      term = rownames(tested),
      estimate = tested[, 1],
      robust_std_error = tested[, 2],
      statistic = estimate / robust_std_error,
      p_value = 2 * pt(-abs(statistic), degrees_freedom),
      robust_df = degrees_freedom,
      conf_low = estimate - critical * robust_std_error,
      conf_high = estimate + critical * robust_std_error,
      n_transitions = nrow(data),
      endpoint_years = n_distinct(data$response_year)
    )
  }
  bind_rows(
    component_rows(
      hurdle_model$occurrence, "detection_logit", hurdle_model$data
    ),
    component_rows(
      hurdle_model$magnitude, "positive_log_magnitude",
      hurdle_model$positive_data
    )
  )
}

lsa_safe_chol <- function(covariance) {
  covariance <- (covariance + t(covariance)) / 2
  decomposition <- eigen(covariance, symmetric = TRUE)
  scale <- max(abs(decomposition$values), 1)
  # Cluster-robust covariance estimates can be numerically indefinite when
  # endpoint years are sparse. Project only the non-positive numerical tail to
  # a small positive floor, preserving eigenvectors and all supported variance.
  safe_values <- pmax(decomposition$values, scale * 1e-8)
  diag(sqrt(safe_values), nrow = length(safe_values)) %*%
    t(decomposition$vectors)
}

lsa_draw_coefficients <- function(model, covariance, n_draws) {
  beta <- coef(model)
  keep <- is.finite(beta)
  beta <- beta[keep]
  covariance <- covariance[keep, keep, drop = FALSE]
  draws <- matrix(rnorm(n_draws * length(beta)), nrow = n_draws) %*%
    lsa_safe_chol(covariance)
  sweep(draws, 2, beta, "+")
}

lsa_duration_above <- function(date, value, threshold) {
  date <- as.Date(date)
  if (length(threshold) == 1L) threshold <- rep(threshold, length(value))
  keep <- is.finite(value) & is.finite(threshold) & !is.na(date)
  date <- date[keep]
  value <- value[keep] - threshold[keep]
  if (length(value) < 2L) return(NA_real_)
  order_id <- order(date)
  date <- date[order_id]
  value <- value[order_id]
  total <- 0
  for (index in seq_len(length(value) - 1L)) {
    days <- as.numeric(date[index + 1L] - date[index])
    first_value <- value[index]
    second_value <- value[index + 1L]
    if (first_value >= 0 && second_value >= 0) {
      total <- total + days
    } else if ((first_value >= 0) != (second_value >= 0)) {
      crossing_fraction <- (0 - first_value) /
        (second_value - first_value)
      above_fraction <- if (first_value >= 0) {
        crossing_fraction
      } else {
        1 - crossing_fraction
      }
      total <- total + days * pmin(pmax(above_fraction, 0), 1)
    }
  }
  total
}

lsa_trajectory_metrics <- function(date, value, threshold) {
  date <- as.Date(date)
  if (length(threshold) == 1L) threshold <- rep(threshold, length(value))
  order_id <- order(date)
  date <- date[order_id]
  value <- value[order_id]
  threshold <- threshold[order_id]
  tibble(
    peak_inventory = max(value, na.rm = TRUE),
    time_integrated_inventory = sum(
      diff(as.numeric(date)) *
        (head(value, -1) + tail(value, -1)) / 2,
      na.rm = TRUE
    ),
    duration_above_threshold_days = lsa_duration_above(
      date, value, threshold
    )
  )
}
