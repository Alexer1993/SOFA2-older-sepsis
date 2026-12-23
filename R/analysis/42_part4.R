set.seed(2026)

project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
input_path <- file.path(Sys.getenv("SOFA2_ORIGINAL_INPUTS",project_root), "data", "processed", "SOFA2_latest_sofa_with_outcomes.rds")
out_dir <- file.path(project_root, "outputs", "internal_part4_cutoff_trajectory_subgroup_sensitivity")
table_dir <- file.path(out_dir, "tables")
figure_dir <- file.path(out_dir, "figures")
model_dir <- file.path(out_dir, "models")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("dplyr", "ggplot2", "survival", "broom", "survminer", "yaml")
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

mode_level <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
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

collapse_source <- function(x, collapsed = FALSE) {
  z <- tolower(trimws(enc2utf8(as.character(x))))
  out <- rep("Other/undetermined", length(z))
  out[grepl("pulmonary|lung|respir|pneumonia|肺", z)] <- "Pulmonary"
  out[grepl("urinary|urine|uti|renal|kidney|泌尿", z)] <- "Urinary"
  out[grepl("abdominal|abdomen|biliary|gastro|gi|intra|periton|腹腔|胆道|胃肠", z)] <- "Abdominal"
  if (!collapsed) {
    out[grepl("bloodstream|blood stream|bacteremia|catheter|血流", z)] <- "Bloodstream"
    out[grepl("skin|soft tissue|皮肤|软组织", z)] <- "Skin/soft tissue"
    lev <- c("Pulmonary", "Urinary", "Abdominal", "Bloodstream", "Skin/soft tissue", "Other/undetermined")
  } else {
    lev <- c("Pulmonary", "Urinary", "Abdominal", "Other/undetermined")
  }
  out[is.na(z) | z == ""] <- "Other/undetermined"
  factor(out, levels = lev)
}

fmt_p <- function(p) ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_ci <- function(est, lo, hi) sprintf("%.2f (%.2f-%.2f)", est, lo, hi)

d0 <- readRDS(input_path)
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

malnutrition_col <- grep("malnutrition|营养不良", names(d0), ignore.case = TRUE, value = TRUE)
malnutrition_col <- if (length(malnutrition_col) > 0) malnutrition_col[1] else NA_character_
malnutrition_vec <- if (!is.na(malnutrition_col)) to_binary(d0[[malnutrition_col]]) else rep(0L, nrow(d0))
time28_vec <- ifelse(event28 == 1, pmax(pmin(death_days, 28), 0.5), 28.001)

d <- d0 |>
  dplyr::mutate(
    time28 = time28_vec,
    event28 = event28,
    sofa2 = to_num(.data$sofa2_dynamic24_max),
    sofa2_d1 = to_num(.data$sofa2_dynamic24_max),
    sofa2_d2 = to_num(.data$sofa2_dynamic48_max),
    sofa2_d3 = to_num(.data$sofa2_dynamic72_max),
    age_m = to_num(.data$age),
    male = as.integer(.data$gender %in% c("M", "Male", "male", 1)),
    sex = factor(ifelse(.data$male == 1, "Male", "Female"), levels = c("Female", "Male")),
    charlson_m = to_num(.data$charlson),
    infection_source_m = collapse_source(.data$infection_site_main_enriched, collapsed = FALSE),
    collapsed_infection_source_m = collapse_source(.data$infection_site_main_enriched, collapsed = TRUE),
    sepsis_onset_h = as.numeric(difftime(sepsis_time, icu_intime, units = "hours")),
    icu_admission_source_m = make_factor(dplyr::case_when(
      .data$admission_location == "EMERGENCY ROOM" ~ "Emergency_department",
      .data$admission_location %in% c("PROCEDURE SITE", "PACU") ~ "Procedure_or_OR",
      .data$admission_location == "TRANSFER FROM HOSPITAL" ~ "Other_hospital",
      .data$admission_location %in% c("PHYSICIAN REFERRAL", "WALK-IN/SELF REFERRAL", "CLINIC REFERRAL") ~ "Ward_or_clinic",
      TRUE ~ "Other_unknown"
    )),
    icu_type_m = make_factor(dplyr::case_when(
      .data$careunit %in% c("Medical Intensive Care Unit (MICU)", "Medical/Surgical Intensive Care Unit (MICU/SICU)") ~ "Medical_ICU",
      .data$careunit %in% c("Cardiac Vascular Intensive Care Unit (CVICU)", "Coronary Care Unit (CCU)") ~ "Cardiovascular_ICU",
      .data$careunit %in% c("Surgical Intensive Care Unit (SICU)", "Trauma SICU (TSICU)", "Neuro Surgical Intensive Care Unit (Neuro SICU)", "Surgery/Vascular/Intermediate", "Surgery/Trauma") ~ "Surgical_trauma_ICU",
      TRUE ~ "Other_ICU"
    )),
    lactate = lactate_raw,
    lactate_imp = lactate_imp,
    lactate_missing = lactate_missing,
    malnutrition_m = malnutrition_vec,
    dementia_m = to_binary(.data$dementia),
    ckd_m = to_binary(.data$renal_disease),
    chf_m = to_binary(.data$congestive_heart_failure),
    chronic_pulm_m = to_binary(.data$chronic_pulmonary_disease),
    diabetes_m = to_binary(.data$diabetes),
    hypertension_m = to_binary(.data$hypertension),
    liver_m = as.integer(to_binary(.data$mild_liver_disease) == 1 | to_binary(.data$severe_liver_disease) == 1),
    malignancy_m = as.integer(to_binary(.data$malignant_cancer) == 1 | to_binary(.data$metastatic_solid_tumor) == 1),
    age_group = cut(.data$age_m, breaks = c(65, 75, 85, Inf), right = FALSE, labels = c("65-74", "75-84", ">=85")),
    malnutrition_group = factor(ifelse(.data$malnutrition_m == 1, "Yes", "No"), levels = c("No", "Yes")),
    dementia_group = factor(ifelse(.data$dementia_m == 1, "Yes", "No"), levels = c("No", "Yes")),
    cci_group = cut(.data$charlson_m, breaks = c(-Inf, 5, 8, Inf), labels = c("Low_2_5", "Middle_6_8", "High_ge9")),
    lactate_group = factor(ifelse(.data$lactate <= 2, "<=2", ">2"), levels = c("<=2", ">2"))
  )

q_sepsis <- stats::quantile(d$sepsis_onset_h, probs = c(1 / 3, 2 / 3), na.rm = TRUE)
d$sepsis_timing_group <- cut(d$sepsis_onset_h, breaks = c(-Inf, q_sepsis[1], q_sepsis[2], Inf), labels = c("Early", "Intermediate", "Late"))

base_covars <- c("age_m", "male", "charlson_m", "infection_source_m", "sepsis_onset_h", "icu_admission_source_m", "icu_type_m", "lactate_imp", "lactate_missing")
ana <- d |>
  dplyr::filter(!is.na(.data$time28), !is.na(.data$event28), !is.na(.data$sofa2), !is.na(.data$age_m), !is.na(.data$male), !is.na(.data$charlson_m), !is.na(.data$sepsis_onset_h))

prep <- function(data, vars) {
  z <- data[, unique(vars), drop = FALSE]
  z <- z[complete.cases(z), , drop = FALSE]
  for (nm in names(z)) {
    if (is.character(z[[nm]])) z[[nm]] <- make_factor(z[[nm]])
    if (is.factor(z[[nm]])) z[[nm]] <- droplevels(z[[nm]])
  }
  z
}

drop_bad <- function(data, vars) {
  keep <- vars
  for (v in vars) {
    if (!v %in% names(data)) keep <- setdiff(keep, v)
    else if (is.factor(data[[v]]) && nlevels(data[[v]]) < 2) keep <- setdiff(keep, v)
    else if (!is.factor(data[[v]]) && length(unique(data[[v]])) < 2) keep <- setdiff(keep, v)
  }
  keep
}

cox_fit <- function(data, exposure, covars = c()) {
  vars <- c("time28", "event28", "subject_id", exposure, covars)
  z <- prep(data, vars)
  covars2 <- drop_bad(z, covars)
  f <- as.formula(paste("survival::Surv(time28, event28) ~", paste(c(exposure, covars2, "cluster(subject_id)"), collapse = " + ")))
  survival::coxph(f, data = z, ties = "efron", x = TRUE, y = TRUE)
}

tidy_exposure <- function(fit, pattern, label, model, n, events) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) |>
    dplyr::filter(grepl(pattern, .data$term)) |>
    dplyr::transmute(
      analysis = label,
      model = model,
      term = .data$term,
      n = n,
      events = events,
      HR = .data$estimate,
      lower95 = .data$conf.low,
      upper95 = .data$conf.high,
      p = .data$p.value,
      HR_95CI = fmt_ci(.data$HR, .data$lower95, .data$upper95),
      p_text = fmt_p(.data$p)
    )
}

utils::write.csv(
  data.frame(n = nrow(ana), deaths_28d = sum(ana$event28 == 1), mortality_28d = mean(ana$event28 == 1)),
  file.path(table_dir, "Table0_analysis_population_summary.csv"),
  row.names = FALSE
)

# 1. Cutoff and risk stratification.
cut_dat <- prep(ana, c("time28", "event28", "subject_id", "sofa2", base_covars))
maxstat <- survminer::surv_cutpoint(cut_dat, time = "time28", event = "event28", variables = "sofa2", minprop = 0.10)
cutpoint_sofa2 <- as.numeric(maxstat$cutpoint["sofa2", "cutpoint"])
cut_dat$sofa2_high <- factor(ifelse(cut_dat$sofa2 > cutpoint_sofa2, "High", "Low"), levels = c("Low", "High"))
utils::write.csv(data.frame(method = "MaxStat", cutoff = cutpoint_sofa2, rule = paste0("SOFA-2 > ", cutpoint_sofa2)), file.path(table_dir, "Table1_MaxStat_SOFA2_cutoff.csv"), row.names = FALSE)
cut_summary <- cut_dat |>
  dplyr::group_by(.data$sofa2_high) |>
  dplyr::summarise(n = dplyr::n(), deaths_28d = sum(.data$event28 == 1), mortality_28d = .data$deaths_28d / .data$n, .groups = "drop")
utils::write.csv(cut_summary, file.path(table_dir, "Table2_cutoff_group_mortality.csv"), row.names = FALSE)

fit_cut_crude <- survival::coxph(survival::Surv(time28, event28) ~ sofa2_high + cluster(subject_id), data = cut_dat, ties = "efron")
fit_cut_adj <- survival::coxph(survival::Surv(time28, event28) ~ sofa2_high + age_m + male + charlson_m + infection_source_m + sepsis_onset_h + icu_admission_source_m + icu_type_m + lactate_imp + lactate_missing + cluster(subject_id), data = cut_dat, ties = "efron")
cut_results <- dplyr::bind_rows(
  tidy_exposure(fit_cut_crude, "sofa2_high", "MaxStat cutoff", "Crude", nrow(cut_dat), sum(cut_dat$event28 == 1)),
  tidy_exposure(fit_cut_adj, "sofa2_high", "MaxStat cutoff", "Model 3", nrow(cut_dat), sum(cut_dat$event28 == 1))
)
utils::write.csv(cut_results, file.path(table_dir, "Table3_cutoff_Cox_results.csv"), row.names = FALSE)

km_cut <- survival::survfit(survival::Surv(time28, event28) ~ sofa2_high, data = cut_dat)
km_sum <- summary(km_cut, times = seq(0, 28, by = 1))
km_cut_df <- data.frame(time = km_sum$time, surv = km_sum$surv, strata = sub("^sofa2_high=", "", km_sum$strata))
km_p <- 1 - pchisq(survival::survdiff(survival::Surv(time28, event28) ~ sofa2_high, data = cut_dat)$chisq, 1)
p_cut <- ggplot2::ggplot(km_cut_df, ggplot2::aes(x = .data$time, y = .data$surv, color = .data$strata)) +
  ggplot2::geom_step(linewidth = 0.9) +
  ggplot2::coord_cartesian(xlim = c(0, 28), ylim = c(0, 1)) +
  ggplot2::labs(x = "Days after ICU admission", y = "Survival probability", color = "SOFA-2 group", title = paste0("MaxStat cutoff: SOFA-2 > ", cutpoint_sofa2), subtitle = paste0("Log-rank P=", fmt_p(km_p))) +
  ggplot2::theme_classic(base_size = 12)
ggplot2::ggsave(file.path(figure_dir, "Figure1_KM_MaxStat_SOFA2_cutoff.png"), p_cut, width = 7, height = 5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure1_KM_MaxStat_SOFA2_cutoff.pdf"), p_cut, width = 7, height = 5)

# 2. Day 1-3 SOFA-2 trajectories by k-means.
traj_dat <- ana |>
  dplyr::select(subject_id, stay_id, time28, event28, sofa2, sofa2_d1, sofa2_d2, sofa2_d3, dplyr::all_of(base_covars)) |>
  dplyr::filter(!is.na(.data$sofa2_d1), !is.na(.data$sofa2_d2), !is.na(.data$sofa2_d3))
traj_scaled <- scale(traj_dat[, c("sofa2_d1", "sofa2_d2", "sofa2_d3")])
k4 <- stats::kmeans(traj_scaled, centers = 4, nstart = 100, iter.max = 100)
traj_dat$trajectory_raw <- k4$cluster
centers <- aggregate(traj_dat[, c("sofa2_d1", "sofa2_d2", "sofa2_d3")], by = list(trajectory_raw = traj_dat$trajectory_raw), FUN = mean)
centers$slope_d3_d1 <- centers$sofa2_d3 - centers$sofa2_d1
centers <- centers[order(centers$sofa2_d1, centers$sofa2_d3), ]
labels <- c("Low-stable", "Moderate-stable", "High-improving", "Persistent-high/worsening")
label_map <- setNames(labels, centers$trajectory_raw)
traj_dat$trajectory_class <- factor(label_map[as.character(traj_dat$trajectory_raw)], levels = labels)
utils::write.csv(centers, file.path(table_dir, "Table4_Kmeans_trajectory_centers_raw.csv"), row.names = FALSE)
traj_summary <- traj_dat |>
  dplyr::group_by(.data$trajectory_class) |>
  dplyr::summarise(
    n = dplyr::n(),
    deaths_28d = sum(.data$event28 == 1),
    mortality_28d = .data$deaths_28d / .data$n,
    mean_d1 = mean(.data$sofa2_d1),
    mean_d2 = mean(.data$sofa2_d2),
    mean_d3 = mean(.data$sofa2_d3),
    .groups = "drop"
  )
utils::write.csv(traj_summary, file.path(table_dir, "Table5_Kmeans_trajectory_summary.csv"), row.names = FALSE)
fit_traj <- survival::coxph(survival::Surv(time28, event28) ~ trajectory_class + age_m + male + charlson_m + infection_source_m + sepsis_onset_h + icu_admission_source_m + icu_type_m + lactate_imp + lactate_missing + cluster(subject_id), data = prep(traj_dat, c("time28", "event28", "subject_id", "trajectory_class", base_covars)), ties = "efron")
traj_results <- tidy_exposure(fit_traj, "trajectory_class", "Day1-3 SOFA-2 trajectory", "Model 3", nrow(traj_dat), sum(traj_dat$event28 == 1))
utils::write.csv(traj_results, file.path(table_dir, "Table6_Kmeans_trajectory_Cox_results.csv"), row.names = FALSE)

traj_plot <- traj_summary |>
  dplyr::select(trajectory_class, mean_d1, mean_d2, mean_d3) |>
  tidyr::pivot_longer(cols = c("mean_d1", "mean_d2", "mean_d3"), names_to = "day", values_to = "mean_sofa2") |>
  dplyr::mutate(day = as.integer(gsub("mean_d", "", .data$day)))
p_traj <- ggplot2::ggplot(traj_plot, ggplot2::aes(x = .data$day, y = .data$mean_sofa2, color = .data$trajectory_class)) +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_point(size = 2) +
  ggplot2::scale_x_continuous(breaks = 1:3) +
  ggplot2::labs(x = "ICU day", y = "Mean SOFA-2", color = "Trajectory", title = "Day 1-3 SOFA-2 trajectory phenotypes") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(figure_dir, "Figure2_Kmeans_SOFA2_trajectories.png"), p_traj, width = 7, height = 5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure2_Kmeans_SOFA2_trajectories.pdf"), p_traj, width = 7, height = 5)

# 3. Subgroup analyses.
fit_subgroup <- function(data, subgroup_var, subgroup_label, adjust_vars) {
  dat <- prep(data, c("time28", "event28", "subject_id", "sofa2", subgroup_var, adjust_vars))
  adjust_vars <- setdiff(drop_bad(dat, adjust_vars), subgroup_var)
  if (nlevels(factor(dat[[subgroup_var]])) < 2) return(NULL)
  f0 <- as.formula(paste("survival::Surv(time28, event28) ~ sofa2 +", subgroup_var, if (length(adjust_vars) > 0) paste("+", paste(adjust_vars, collapse = " + ")) else ""))
  f1 <- as.formula(paste("survival::Surv(time28, event28) ~ sofa2 *", subgroup_var, if (length(adjust_vars) > 0) paste("+", paste(adjust_vars, collapse = " + ")) else ""))
  fit0 <- survival::coxph(f0, data = dat, ties = "efron")
  fit1 <- survival::coxph(f1, data = dat, ties = "efron")
  lrt <- 2 * (as.numeric(logLik(fit1)) - as.numeric(logLik(fit0)))
  df <- attr(logLik(fit1), "df") - attr(logLik(fit0), "df")
  p_int <- pchisq(lrt, df = df, lower.tail = FALSE)
  rows <- lapply(levels(factor(dat[[subgroup_var]])), function(lv) {
    sub <- dat[dat[[subgroup_var]] == lv, , drop = FALSE]
    if (nrow(sub) < 100 || length(unique(sub$event28)) < 2) return(NULL)
    vars <- drop_bad(sub, adjust_vars)
    f <- as.formula(paste("survival::Surv(time28, event28) ~ sofa2", if (length(vars) > 0) paste("+", paste(vars, collapse = " + ")) else ""))
    fit <- survival::coxph(f, data = sub, ties = "efron")
    tr <- broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE)
    tr <- tr[tr$term == "sofa2", , drop = FALSE]
    data.frame(
      subgroup = subgroup_label,
      level = as.character(lv),
      n = nrow(sub),
      deaths = sum(sub$event28 == 1),
      mortality = mean(sub$event28 == 1),
      HR = tr$estimate,
      lower95 = tr$conf.low,
      upper95 = tr$conf.high,
      p = tr$p.value,
      p_interaction = p_int,
      HR_95CI = fmt_ci(tr$estimate, tr$conf.low, tr$conf.high),
      p_text = fmt_p(tr$p.value),
      p_interaction_text = fmt_p(p_int)
    )
  })
  dplyr::bind_rows(rows)
}

sub_specs <- list(
  age_group = list(label = "Age", adjust = setdiff(base_covars, "age_m")),
  sex = list(label = "Sex", adjust = setdiff(base_covars, "male")),
  malnutrition_group = list(label = "Malnutrition", adjust = base_covars),
  dementia_group = list(label = "Dementia", adjust = base_covars),
  cci_group = list(label = "Charlson burden", adjust = setdiff(base_covars, "charlson_m")),
  collapsed_infection_source_m = list(label = "Infection source", adjust = setdiff(base_covars, "infection_source_m")),
  sepsis_timing_group = list(label = "Sepsis timing", adjust = setdiff(base_covars, "sepsis_onset_h")),
  icu_type_m = list(label = "ICU type", adjust = setdiff(base_covars, "icu_type_m")),
  lactate_group = list(label = "Baseline lactate", adjust = setdiff(base_covars, c("lactate_imp", "lactate_missing")))
)
subgroup_df <- dplyr::bind_rows(lapply(names(sub_specs), function(v) {
  dat <- if (v == "lactate_group") ana |> dplyr::filter(!is.na(.data$lactate_group)) else ana
  fit_subgroup(dat, v, sub_specs[[v]]$label, sub_specs[[v]]$adjust)
}))
utils::write.csv(subgroup_df, file.path(table_dir, "Table7_subgroup_SOFA2_HR_results.csv"), row.names = FALSE)

subgroup_df$label <- paste(subgroup_df$subgroup, subgroup_df$level, sep = ": ")
subgroup_df$label <- factor(subgroup_df$label, levels = rev(subgroup_df$label))
p_sub <- ggplot2::ggplot(subgroup_df, ggplot2::aes(x = .data$HR, y = .data$label)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2, color = "gray45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$lower95, xmax = .data$upper95), height = 0.15, color = "#1F5FBF") +
  ggplot2::geom_point(size = 1.8, color = "#1F5FBF") +
  ggplot2::labs(x = "HR per 1-point baseline SOFA-2", y = NULL, title = "Subgroup analyses for ICU 28-day mortality") +
  ggplot2::theme_classic(base_size = 10)
ggplot2::ggsave(file.path(figure_dir, "Figure3_subgroup_forest_SOFA2.png"), p_sub, width = 8, height = 10, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure3_subgroup_forest_SOFA2.pdf"), p_sub, width = 8, height = 10)

# 4. Sensitivity analyses.
sens_rows <- list()
sens_specs <- list(
  `Primary Model 3` = list(data = ana, covars = base_covars),
  `Comorbidities instead of Charlson` = list(data = ana, covars = c("age_m", "male", "ckd_m", "chf_m", "chronic_pulm_m", "liver_m", "malignancy_m", "dementia_m", "diabetes_m", "infection_source_m", "sepsis_onset_h", "icu_admission_source_m", "icu_type_m", "lactate_imp", "lactate_missing")),
  `Complete-case lactate` = list(data = ana |> dplyr::filter(!is.na(.data$lactate)), covars = c("age_m", "male", "charlson_m", "infection_source_m", "sepsis_onset_h", "icu_admission_source_m", "icu_type_m", "lactate")),
  `Sepsis onset within 24 h` = list(data = ana |> dplyr::filter(.data$sepsis_onset_h <= 24), covars = base_covars),
  `No lactate adjustment` = list(data = ana, covars = setdiff(base_covars, c("lactate_imp", "lactate_missing")))
)
for (nm in names(sens_specs)) {
  dat <- sens_specs[[nm]]$data
  covs <- sens_specs[[nm]]$covars
  fit <- cox_fit(dat, "sofa2", covs)
  z <- prep(dat, c("time28", "event28", "subject_id", "sofa2", covs))
  sens_rows[[nm]] <- tidy_exposure(fit, "^sofa2$", "Sensitivity analysis", nm, nrow(z), sum(z$event28 == 1))
}
sens_df <- dplyr::bind_rows(sens_rows)
utils::write.csv(sens_df, file.path(table_dir, "Table8_sensitivity_SOFA2_Cox_results.csv"), row.names = FALSE)

p_sens <- ggplot2::ggplot(sens_df, ggplot2::aes(x = .data$HR, y = reorder(.data$model, .data$HR))) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2, color = "gray45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$lower95, xmax = .data$upper95), height = 0.15, color = "#1F5FBF") +
  ggplot2::geom_point(size = 2, color = "#1F5FBF") +
  ggplot2::labs(x = "HR per 1-point baseline SOFA-2", y = NULL, title = "Sensitivity analyses") +
  ggplot2::theme_classic(base_size = 12)
ggplot2::ggsave(file.path(figure_dir, "Figure4_sensitivity_forest_SOFA2.png"), p_sens, width = 7, height = 4.5, dpi = 300)
ggplot2::ggsave(file.path(figure_dir, "Figure4_sensitivity_forest_SOFA2.pdf"), p_sens, width = 7, height = 4.5)

saveRDS(
  list(
    ana = ana,
    cutoff = cutpoint_sofa2,
    maxstat = maxstat,
    kmeans_k4 = k4,
    trajectory_data = traj_dat,
    subgroup_results = subgroup_df,
    sensitivity_results = sens_df
  ),
  file.path(model_dir, "Part4_cutoff_trajectory_subgroup_sensitivity_objects.rds")
)

manifest <- list(
  project = "SOFA2 elderly sepsis",
  analysis = "Supplemental cutoff, trajectory, subgroup, and sensitivity analyses",
  created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  input = input_path,
  cohort_rows = nrow(ana),
  outcome = "ICU-admission-based 28-day mortality",
  exposure = "Baseline SOFA-2 from raw non-imputed sofa2_dynamic24_max",
  covariates = "Cleaned/imputed covariates from latest master table; lactate is median-imputed with missingness indicator for primary adjusted models.",
  trajectory_method = "K-means clustering of complete Day 1-3 SOFA-2 values into four trajectory phenotypes; this is a reproducible supplemental trajectory analysis, not the main article framework.",
  files = list(
    cutoff = file.path(table_dir, "Table1_MaxStat_SOFA2_cutoff.csv"),
    trajectory = file.path(table_dir, "Table5_Kmeans_trajectory_summary.csv"),
    subgroup = file.path(table_dir, "Table7_subgroup_SOFA2_HR_results.csv"),
    sensitivity = file.path(table_dir, "Table8_sensitivity_SOFA2_Cox_results.csv"),
    figures = figure_dir
  )
)
yaml::write_yaml(manifest, file.path(out_dir, "internal_part4_manifest.yml"))

message("Internal supplemental Part 4 analysis completed.")
message("Outputs: ", out_dir)
