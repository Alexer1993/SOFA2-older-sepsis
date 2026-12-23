set.seed(2026)

project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
mimic_path <- file.path(Sys.getenv("SOFA2_ORIGINAL_INPUTS",project_root), "data", "processed", "SOFA2_latest_sofa_with_outcomes.rds")
eicu_path <- file.path(Sys.getenv("SOFA2_ORIGINAL_INPUTS",project_root), "data", "processed", "eicu_external_prediction_cleaned.rds")
out_dir <- file.path(project_root, "outputs", "internal_part3_prediction_performance")
table_dir <- file.path(out_dir, "tables")
figure_dir <- file.path(out_dir, "figures")
model_dir <- file.path(out_dir, "models")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("dplyr", "ggplot2", "survival", "yaml")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

parse_time <- function(x) {
  if (inherits(x, "POSIXct")) return(x)
  x <- as.character(x)
  x[trimws(x) %in% c("", "NA", "NaN", "NULL", "NaT")] <- NA_character_
  as.POSIXct(x, tz = "UTC", tryFormats = c(
    "%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M",
    "%Y-%m-%dT%H:%M:%SZ", "%Y/%m/%d %H:%M:%S",
    "%Y/%m/%d %H:%M", "%Y-%m-%d", "%Y/%m/%d"
  ))
}

to_num <- function(x) suppressWarnings(as.numeric(x))

to_binary <- function(x) {
  if (is.numeric(x) || is.integer(x)) return(as.integer(x > 0))
  z <- tolower(trimws(as.character(x)))
  as.integer(z %in% c("1", "yes", "y", "true", "t", "male", "m"))
}

mode_value <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  names(sort(table(x), decreasing = TRUE))[1]
}

make_factor <- function(x) {
  f <- factor(x)
  if (anyNA(f)) {
    f <- addNA(f)
    levels(f)[is.na(levels(f))] <- "Missing"
  }
  droplevels(f)
}

collapse_source <- function(x) {
  z <- tolower(trimws(enc2utf8(as.character(x))))
  out <- rep("Other/undetermined", length(z))
  out[grepl("pulmonary|lung|respir|pneumonia|肺", z)] <- "Pulmonary"
  out[grepl("urinary|urine|uti|renal|kidney|泌尿", z)] <- "Urinary"
  out[grepl("abdominal|abdomen|biliary|gastro|gi|intra|periton|腹腔|胆道|胃肠|intra-abdominal|hepatobiliary", z)] <- "Abdominal"
  out[grepl("bloodstream|blood stream|bacteremia|catheter|血流", z)] <- "Bloodstream"
  out[grepl("skin|soft tissue|皮肤|软组织", z)] <- "Skin/soft tissue"
  out[is.na(z) | z == ""] <- "Other/undetermined"
  factor(out, levels = c("Pulmonary", "Urinary", "Abdominal", "Bloodstream", "Skin/soft tissue", "Other/undetermined"))
}

collapse_icu_admission_source_mimic <- function(x) {
  make_factor(dplyr::case_when(
    x == "EMERGENCY ROOM" ~ "Emergency_department",
    x %in% c("PROCEDURE SITE", "PACU") ~ "Procedure_or_OR",
    x == "TRANSFER FROM HOSPITAL" ~ "Other_hospital",
    x %in% c("PHYSICIAN REFERRAL", "WALK-IN/SELF REFERRAL", "CLINIC REFERRAL") ~ "Ward_or_clinic",
    TRUE ~ "Other_unknown"
  ))
}

collapse_icu_admission_source_eicu <- function(unit_source, hosp_source) {
  src <- ifelse(!is.na(unit_source) & trimws(as.character(unit_source)) != "", as.character(unit_source), as.character(hosp_source))
  z <- tolower(trimws(src))
  make_factor(dplyr::case_when(
    grepl("emergency", z) ~ "Emergency_department",
    grepl("operating|recovery|pacu|procedure", z) ~ "Procedure_or_OR",
    grepl("other hospital", z) ~ "Other_hospital",
    grepl("floor|direct|step-down|sdu|observation|chest pain", z) ~ "Ward_or_clinic",
    TRUE ~ "Other_unknown"
  ))
}

collapse_icu_type_mimic <- function(x) {
  make_factor(dplyr::case_when(
    x %in% c("Medical Intensive Care Unit (MICU)", "Medical/Surgical Intensive Care Unit (MICU/SICU)") ~ "Medical_ICU",
    x %in% c("Cardiac Vascular Intensive Care Unit (CVICU)", "Coronary Care Unit (CCU)") ~ "Cardiovascular_ICU",
    x %in% c("Surgical Intensive Care Unit (SICU)", "Trauma SICU (TSICU)", "Neuro Surgical Intensive Care Unit (Neuro SICU)", "Surgery/Vascular/Intermediate", "Surgery/Trauma") ~ "Surgical_trauma_ICU",
    TRUE ~ "Other_ICU"
  ))
}

collapse_icu_type_eicu <- function(x) {
  z <- tolower(trimws(as.character(x)))
  make_factor(dplyr::case_when(
    grepl("micu|med-surg", z) ~ "Medical_ICU",
    grepl("cardiac|ccu|cticu|csicu|cticu", z) ~ "Cardiovascular_ICU",
    grepl("sicu|surgical|trauma|neuro", z) ~ "Surgical_trauma_ICU",
    TRUE ~ "Other_ICU"
  ))
}

fmt_p <- function(p) ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

rank_auc <- function(y, marker) {
  ok <- is.finite(y) & is.finite(marker)
  y <- y[ok]
  marker <- marker[ok]
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(marker, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

event_by_time <- function(data, time) {
  as.integer(data$event28 == 1 & data$time28 <= time)
}

predict_cox_risk <- function(fit, newdata, times) {
  bh <- survival::basehaz(fit, centered = FALSE)
  h0 <- approx(x = bh$time, y = bh$hazard, xout = times, method = "linear", rule = 2)$y
  lp <- stats::predict(fit, newdata = newdata, type = "lp", reference = "zero")
  risk <- sapply(h0, function(h) 1 - exp(-h * exp(lp)))
  risk <- pmin(pmax(risk, 0), 1)
  colnames(risk) <- paste0("t", times)
  risk
}

calc_cindex <- function(data, marker) {
  ok <- is.finite(data$time28) & is.finite(data$event28) & is.finite(marker)
  if (sum(ok) < 2 || sum(data$event28[ok] == 1) == 0) return(NA_real_)
  # Higher linear predictor means higher mortality risk and therefore shorter survival.
  as.numeric(survival::concordance(survival::Surv(time28, event28) ~ I(-marker), data = data[ok, , drop = FALSE])$concordance)
}

calc_time_auc <- function(risk_mat, data, times) {
  dplyr::bind_rows(lapply(seq_along(times), function(i) {
    y <- event_by_time(data, times[i])
    data.frame(time = times[i], AUC = rank_auc(y, risk_mat[, i]))
  }))
}

calc_brier <- function(risk_mat, data, times) {
  dplyr::bind_rows(lapply(seq_along(times), function(i) {
    y <- event_by_time(data, times[i])
    data.frame(time = times[i], brier = mean((y - risk_mat[, i])^2, na.rm = TRUE))
  }))
}

calibration_by_decile <- function(data, risk, time = 28, model_name = "model", cohort = "cohort") {
  y <- event_by_time(data, time)
  tmp <- data.frame(y = y, risk = risk) |>
    dplyr::filter(is.finite(.data$risk)) |>
    dplyr::mutate(decile = dplyr::ntile(.data$risk, 10))
  tmp |>
    dplyr::group_by(.data$decile) |>
    dplyr::summarise(
      n = dplyr::n(),
      mean_pred = mean(.data$risk, na.rm = TRUE),
      observed = mean(.data$y, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(model = model_name, cohort = cohort)
}

calibration_metrics <- function(data, risk, time = 28, model_name = "model", cohort = "cohort") {
  y <- event_by_time(data, time)
  eps <- 1e-6
  p <- pmin(pmax(risk, eps), 1 - eps)
  lp <- qlogis(p)
  ok <- is.finite(y) & is.finite(lp)
  intercept <- tryCatch(stats::coef(stats::glm(y[ok] ~ offset(lp[ok]), family = binomial()))[1], error = function(e) NA_real_)
  slope_fit <- tryCatch(stats::glm(y[ok] ~ lp[ok], family = binomial()), error = function(e) NULL)
  data.frame(
    cohort = cohort,
    model = model_name,
    time = time,
    calibration_intercept = as.numeric(intercept),
    calibration_slope = if (is.null(slope_fit)) NA_real_ else as.numeric(stats::coef(slope_fit)[2]),
    mean_predicted = mean(p[ok], na.rm = TRUE),
    observed_event_rate = mean(y[ok], na.rm = TRUE)
  )
}

calc_dca <- function(data, risk, thresholds, model_name = "model", cohort = "cohort") {
  y <- event_by_time(data, 28)
  n <- length(y)
  dplyr::bind_rows(lapply(thresholds, function(pt) {
    pred_pos <- risk >= pt
    tp <- sum(pred_pos & y == 1, na.rm = TRUE) / n
    fp <- sum(pred_pos & y == 0, na.rm = TRUE) / n
    data.frame(threshold = pt, net_benefit = tp - fp * pt / (1 - pt), model = model_name, cohort = cohort)
  }))
}

prepare_mimic <- function(path) {
  d0 <- readRDS(path)
  icu_intime <- parse_time(d0$icu_intime)
  sepsis_time <- parse_time(d0$sepsis_time)
  dod <- parse_time(d0$dod)
  death_days_dates <- as.numeric(difftime(dod, icu_intime, units = "days"))
  death_days_raw <- to_num(d0$death_days_from_icu)
  event28_raw <- suppressWarnings(as.integer(d0$icu_28d_death))
  event28_dates <- as.integer(!is.na(death_days_dates) & death_days_dates >= 0 & death_days_dates <= 28)
  event28 <- ifelse(is.na(event28_raw), event28_dates, event28_raw)
  death_days <- ifelse(!is.na(death_days_raw), death_days_raw, death_days_dates)
  lactate_raw <- to_num(d0$lactate_first)
  lactate_missing <- as.integer(is.na(lactate_raw))
  lactate_imp <- lactate_raw
  lactate_imp[is.na(lactate_imp)] <- stats::median(lactate_imp, na.rm = TRUE)
  data.frame(
    cohort = "MIMIC",
    subject_id = d0$subject_id,
    time28 = ifelse(event28 == 1, pmax(pmin(death_days, 28), 0.5), 28.001),
    event28 = event28,
    sofa = to_num(d0$sofa_dynamic24_max),
    sofa2 = to_num(d0$sofa2_dynamic24_max),
    age = to_num(d0$age),
    male = as.integer(d0$gender %in% c("M", "Male", "male", 1)),
    charlson = to_num(d0$charlson),
    infection_source = collapse_source(d0$infection_site_main_enriched),
    sepsis_onset_h = as.numeric(difftime(sepsis_time, icu_intime, units = "hours")),
    icu_admission_source = collapse_icu_admission_source_mimic(d0$admission_location),
    icu_type = collapse_icu_type_mimic(d0$careunit),
    lactate_imp = lactate_imp,
    lactate_missing = lactate_missing
  )
}

prepare_eicu <- function(path) {
  d0 <- readRDS(path)
  standard_vars <- c("cohort", "subject_id", "time28", "event28", "sofa", "sofa2", "age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type")
  if (all(standard_vars %in% names(d0))) {
    z <- d0[, standard_vars, drop = FALSE]
    z$cohort <- "eICU"
    z$infection_source <- factor(z$infection_source)
    z$icu_admission_source <- factor(z$icu_admission_source)
    z$icu_type <- factor(z$icu_type)
    return(z)
  }
  event28 <- suppressWarnings(as.integer(d0$mortality_28))
  hospital_discharge_days <- to_num(d0$hospitaldischargeoffset) / 1440
  unit_discharge_days <- to_num(d0$unitdischargeoffset) / 1440
  event_time <- ifelse(!is.na(hospital_discharge_days), hospital_discharge_days, unit_discharge_days)
  lactate_raw <- to_num(d0$lactate_first)
  lactate_missing <- as.integer(is.na(lactate_raw))
  lactate_imp <- lactate_raw
  lactate_imp[is.na(lactate_imp)] <- stats::median(lactate_imp, na.rm = TRUE)
  male <- to_binary(d0$gender)
  male[is.na(male)] <- as.integer(as.numeric(mode_value(male)))
  data.frame(
    cohort = "eICU",
    subject_id = d0$patientunitstayid,
    time28 = ifelse(event28 == 1, pmax(pmin(event_time, 28), 0.5), 28.001),
    event28 = event28,
    sofa = to_num(d0$sofa_dynamic_24h_max),
    sofa2 = to_num(d0$sofa2_dynamic_24h_max),
    age = to_num(d0$age),
    male = male,
    charlson = to_num(d0$charlson),
    infection_source = collapse_source(if ("infection_site_collapsed_final_eicu" %in% names(d0)) d0$infection_site_collapsed_final_eicu else d0$infection_site_main_final_eicu),
    sepsis_onset_h = if ("sepsis3_hr_for_window" %in% names(d0)) to_num(d0$sepsis3_hr_for_window) else to_num(d0$sepsis3_hr),
    icu_admission_source = collapse_icu_admission_source_eicu(d0$unitadmitsource, d0$hospitaladmitsource),
    icu_type = collapse_icu_type_eicu(d0$unittype),
    lactate_imp = lactate_imp,
    lactate_missing = lactate_missing
  )
}

model_defs <- list(
  SOFA = c("sofa"),
  `SOFA-2` = c("sofa2"),
  Clinical = c("age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type"),
  `SOFA + Clinical` = c("sofa", "age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type"),
  `SOFA-2 + Clinical` = c("sofa2", "age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type")
)
times <- c(1, 3, 7, 14, 28)
thresholds <- seq(0.05, 0.60, by = 0.01)

mimic <- prepare_mimic(mimic_path)
eicu <- prepare_eicu(eicu_path)

factor_vars <- c("infection_source", "icu_admission_source", "icu_type")
for (v in factor_vars) {
  mimic[[v]] <- droplevels(mimic[[v]])
  z <- as.character(eicu[[v]])
  fallback <- switch(v,
    infection_source = "Other/undetermined",
    icu_admission_source = "Other_unknown",
    icu_type = "Other_ICU"
  )
  z[is.na(z) | !(z %in% levels(mimic[[v]]))] <- fallback
  eicu[[v]] <- factor(z, levels = levels(mimic[[v]]))
}

common_vars <- unique(c("time28", "event28", unlist(model_defs)))
mimic_ana <- mimic[complete.cases(mimic[, common_vars]), , drop = FALSE]
eicu_ana <- eicu[complete.cases(eicu[, common_vars]), , drop = FALSE]

fit_model <- function(data, vars) {
  f <- as.formula(paste("survival::Surv(time28, event28) ~", paste(vars, collapse = " + ")))
  survival::coxph(f, data = data, ties = "efron", x = TRUE, y = TRUE)
}

models <- lapply(model_defs, function(vars) fit_model(mimic_ana, vars))

evaluate_models <- function(models, data, cohort_name) {
  cindex_rows <- list()
  auc_rows <- list()
  brier_rows <- list()
  cal_rows <- list()
  cal_metric_rows <- list()
  dca_rows <- list()
  risk_rows <- list()
  for (nm in names(models)) {
    fit <- models[[nm]]
    lp <- stats::predict(fit, newdata = data, type = "lp", reference = "zero")
    risk <- predict_cox_risk(fit, data, times)
    cindex_rows[[nm]] <- data.frame(cohort = cohort_name, model = nm, n = nrow(data), events = sum(data$event28 == 1), Harrell_C = calc_cindex(data, lp))
    auc_rows[[nm]] <- calc_time_auc(risk, data, times) |> dplyr::mutate(cohort = cohort_name, model = nm)
    brier_rows[[nm]] <- calc_brier(risk, data, times) |> dplyr::mutate(cohort = cohort_name, model = nm)
    risk_rows[[nm]] <- data.frame(row_id = seq_len(nrow(data)), model = nm, cohort = cohort_name, risk)
    r28 <- risk[, "t28"]
    cal_rows[[nm]] <- calibration_by_decile(data, r28, time = 28, model_name = nm, cohort = cohort_name)
    cal_metric_rows[[nm]] <- calibration_metrics(data, r28, time = 28, model_name = nm, cohort = cohort_name)
    dca_rows[[nm]] <- calc_dca(data, r28, thresholds, model_name = nm, cohort = cohort_name)
  }
  prevalence <- mean(event_by_time(data, 28) == 1)
  dca_ref <- dplyr::bind_rows(
    data.frame(cohort = cohort_name, model = "Treat all", threshold = thresholds, net_benefit = prevalence - (1 - prevalence) * thresholds / (1 - thresholds)),
    data.frame(cohort = cohort_name, model = "Treat none", threshold = thresholds, net_benefit = 0)
  )
  list(
    cindex = dplyr::bind_rows(cindex_rows),
    auc = dplyr::bind_rows(auc_rows),
    brier = dplyr::bind_rows(brier_rows),
    risk = dplyr::bind_rows(risk_rows),
    calibration = dplyr::bind_rows(cal_rows),
    calibration_metrics = dplyr::bind_rows(cal_metric_rows),
    dca = dplyr::bind_rows(dca_rows, dca_ref)
  )
}

internal <- evaluate_models(models, mimic_ana, "MIMIC")
external <- evaluate_models(models, eicu_ana, "eICU")

cindex_table <- dplyr::bind_rows(internal$cindex, external$cindex)
auc_table <- dplyr::bind_rows(internal$auc, external$auc) |> dplyr::select(.data$cohort, .data$model, .data$time, .data$AUC)
brier_table <- dplyr::bind_rows(internal$brier, external$brier) |> dplyr::select(.data$cohort, .data$model, .data$time, .data$brier)
risk_table <- dplyr::bind_rows(internal$risk, external$risk)
calibration_table <- dplyr::bind_rows(internal$calibration, external$calibration)
calibration_metrics_table <- dplyr::bind_rows(internal$calibration_metrics, external$calibration_metrics)
dca_table <- dplyr::bind_rows(internal$dca, external$dca)

summary_table <- cindex_table |>
  dplyr::left_join(auc_table |> dplyr::filter(.data$time == 28) |> dplyr::select(.data$cohort, .data$model, AUC_28d = .data$AUC), by = c("cohort", "model")) |>
  dplyr::left_join(brier_table |> dplyr::filter(.data$time == 28) |> dplyr::select(.data$cohort, .data$model, Brier_28d = .data$brier), by = c("cohort", "model")) |>
  dplyr::left_join(calibration_metrics_table |> dplyr::select(.data$cohort, .data$model, calibration_intercept, calibration_slope, mean_predicted, observed_event_rate), by = c("cohort", "model"))

cohort_summary <- dplyr::bind_rows(
  data.frame(cohort = "MIMIC", source_n = nrow(mimic), analytic_n = nrow(mimic_ana), events_28d = sum(mimic_ana$event28 == 1), event_rate_28d = mean(mimic_ana$event28 == 1), lactate_missing_rate = if ("lactate_missing" %in% names(mimic)) mean(mimic$lactate_missing == 1) else NA_real_),
  data.frame(cohort = "eICU", source_n = nrow(eicu), analytic_n = nrow(eicu_ana), events_28d = sum(eicu_ana$event28 == 1), event_rate_28d = mean(eicu_ana$event28 == 1), lactate_missing_rate = NA_real_)
)

utils::write.csv(cohort_summary, file.path(table_dir, "Table0_cohort_summary_internal_external.csv"), row.names = FALSE)
utils::write.csv(cindex_table, file.path(table_dir, "Table1_Harrell_C_index_internal_external.csv"), row.names = FALSE)
utils::write.csv(auc_table, file.path(table_dir, "Table2_time_dependent_AUC_internal_external.csv"), row.names = FALSE)
utils::write.csv(brier_table, file.path(table_dir, "Table3_Brier_score_internal_external.csv"), row.names = FALSE)
utils::write.csv(calibration_table, file.path(table_dir, "Table4_calibration_28d_deciles_internal_external.csv"), row.names = FALSE)
utils::write.csv(calibration_metrics_table, file.path(table_dir, "Table5_calibration_metrics_28d_internal_external.csv"), row.names = FALSE)
utils::write.csv(dca_table, file.path(table_dir, "Table6_DCA_28d_internal_external.csv"), row.names = FALSE)
utils::write.csv(summary_table, file.path(table_dir, "Table7_prediction_performance_summary_internal_external.csv"), row.names = FALSE)
utils::write.csv(risk_table, file.path(table_dir, "Predicted_risk_all_models_internal_external.csv"), row.names = FALSE)

plot_auc <- ggplot2::ggplot(auc_table, ggplot2::aes(x = .data$time, y = .data$AUC, color = .data$model, linetype = .data$model)) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::facet_wrap(~ cohort) +
  ggplot2::scale_x_continuous(breaks = times) +
  ggplot2::labs(x = "Days after ICU admission", y = "Time-dependent AUC", title = "Time-dependent AUC for ICU 28-day mortality prediction") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(figure_dir, "Figure1_time_dependent_AUC_internal_external.png"), plot_auc, width = 9, height = 5.5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure1_time_dependent_AUC_internal_external.pdf"), plot_auc, width = 9, height = 5.5)

plot_brier <- ggplot2::ggplot(brier_table, ggplot2::aes(x = .data$time, y = .data$brier, color = .data$model, linetype = .data$model)) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::facet_wrap(~ cohort) +
  ggplot2::scale_x_continuous(breaks = times) +
  ggplot2::labs(x = "Days after ICU admission", y = "Brier score", title = "Brier score over time") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(figure_dir, "Figure2_Brier_score_internal_external.png"), plot_brier, width = 9, height = 5.5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure2_Brier_score_internal_external.pdf"), plot_brier, width = 9, height = 5.5)

plot_cal <- ggplot2::ggplot(calibration_table, ggplot2::aes(x = .data$mean_pred, y = .data$observed, color = .data$model)) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 2, color = "gray45") +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::geom_line(linewidth = 0.7) +
  ggplot2::facet_wrap(~ cohort) +
  ggplot2::coord_equal(xlim = c(0, max(calibration_table$mean_pred, calibration_table$observed, na.rm = TRUE) * 1.05), ylim = c(0, max(calibration_table$mean_pred, calibration_table$observed, na.rm = TRUE) * 1.05)) +
  ggplot2::labs(x = "Mean predicted 28-day mortality", y = "Observed 28-day mortality", title = "Calibration curves at 28 days") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(figure_dir, "Figure3_calibration_28d_internal_external.png"), plot_cal, width = 8.5, height = 6.5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure3_calibration_28d_internal_external.pdf"), plot_cal, width = 8.5, height = 6.5)

plot_dca <- ggplot2::ggplot(dca_table, ggplot2::aes(x = .data$threshold, y = .data$net_benefit, color = .data$model, linetype = .data$model)) +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::facet_wrap(~ cohort) +
  ggplot2::labs(x = "Threshold probability", y = "Net benefit", title = "Decision curve analysis at 28 days") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(figure_dir, "Figure4_DCA_28d_internal_external.png"), plot_dca, width = 9, height = 5.8, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure4_DCA_28d_internal_external.pdf"), plot_dca, width = 9, height = 5.8)

saveRDS(
  list(
    mimic_data = mimic_ana,
    eicu_data = eicu_ana,
    model_definitions = model_defs,
    models = models,
    times = times,
    predict_cox_risk = predict_cox_risk,
    cindex_table = cindex_table,
    auc_table = auc_table,
    brier_table = brier_table,
    calibration_table = calibration_table,
    calibration_metrics_table = calibration_metrics_table,
    dca_table = dca_table,
    summary_table = summary_table
  ),
  file.path(model_dir, "Part3_prediction_performance_objects.rds")
)

manifest <- list(
  project = "SOFA2 elderly sepsis",
  analysis = "Internal and external prediction performance comparison for ICU 28-day mortality",
  created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  mimic_input = mimic_path,
  eicu_input = eicu_path,
  outcome = "ICU-admission-based 28-day mortality",
  internal_time_definition = "MIMIC uses death_days_from_icu when available; survivors are censored at 28.001 days.",
  external_time_definition = "eICU cleaned prediction dataset has 28-day mortality status but no exact death date; event time is approximated by hospitaldischargeoffset days for deaths and censored at 28.001 days for survivors.",
  eicu_cleaning = "Formal external validation uses eicu_external_prediction_cleaned.rds. Candidate covariates with missingness >30% were deleted; lactate was deleted and therefore not included in Clinical models.",
  models = names(model_defs),
  times = times,
  metrics = c("Harrell C-index", "fixed-time cumulative AUC", "Brier score", "28-day calibration by deciles and calibration slope/intercept", "28-day decision curve analysis"),
  files = list(
    cohort_summary = file.path(table_dir, "Table0_cohort_summary_internal_external.csv"),
    summary = file.path(table_dir, "Table7_prediction_performance_summary_internal_external.csv"),
    figures = figure_dir,
    objects = file.path(model_dir, "Part3_prediction_performance_objects.rds")
  )
)
yaml::write_yaml(manifest, file.path(out_dir, "internal_part3_manifest.yml"))

message("Internal and external Part 3 prediction performance analysis completed.")
message("Outputs: ", out_dir)

## P60: scaled Brier score -----------------------------------------------------
part3 <- readRDS(file.path(model_dir,"Part3_prediction_performance_objects.rds"))
brier <- part3$brier_table

null_rows <- do.call(rbind, lapply(c("MIMIC", "eICU"), function(coh) {
  dat <- if (coh == "MIMIC") part3$mimic_data else part3$eicu_data
  do.call(rbind, lapply(part3$times, function(tt) {
    y_t <- as.integer(dat$event28 == 1 & dat$time28 <= tt)
    p_null <- mean(y_t, na.rm = TRUE)
    data.frame(
      cohort = coh,
      time = tt,
      n = length(y_t),
      events_by_time = sum(y_t, na.rm = TRUE),
      null_event_rate = p_null,
      brier_null = mean((y_t - p_null)^2, na.rm = TRUE)
    )
  }))
}))

scaled_brier <- merge(brier, null_rows, by = c("cohort", "time"), all.x = TRUE)
scaled_brier$scaled_brier <- 1 - scaled_brier$brier / scaled_brier$brier_null
scaled_brier <- scaled_brier[, c("cohort", "model", "time", "n", "events_by_time", "brier", "brier_null", "scaled_brier", "null_event_rate")]
write.csv(scaled_brier, file.path(out_dir, "TableS_scaled_Brier_score_internal_external.csv"), row.names = FALSE)

scaled_brier_28 <- scaled_brier[scaled_brier$time == 28, ]
write.csv(scaled_brier_28, file.path(out_dir, "TableS_scaled_Brier_score_28d_summary.csv"), row.names = FALSE)
