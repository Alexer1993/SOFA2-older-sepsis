set.seed(2026)

input_path <- file.path(Sys.getenv("SOFA2_ORIGINAL_INPUTS","."),"data/analysis_ready_current/MIMIC_SOFA2_analysis_master_current.rds")
out_dir <- file.path(Sys.getenv("SOFA2_PROJECT_ROOT","."),"outputs/tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("dplyr", "survival", "broom")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) stop("Missing packages: ", paste(missing_packages, collapse = ", "))

to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
to_binary <- function(x) {
  if (is.numeric(x) || is.integer(x)) return(as.integer(x > 0))
  z <- tolower(trimws(as.character(x)))
  as.integer(z %in% c("1", "yes", "y", "true", "t", "male", "m"))
}
parse_time <- function(x) {
  if (inherits(x, "POSIXct")) return(x)
  as.POSIXct(as.character(x), tz = "UTC", tryFormats = c(
    "%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M",
    "%Y/%m/%d %H:%M:%S", "%Y/%m/%d %H:%M",
    "%Y-%m-%d", "%Y/%m/%d"
  ))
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
  out[grepl("pulmonary|lung|respir|pneumonia", z)] <- "Pulmonary"
  out[grepl("urinary|urine|uti|renal|kidney", z)] <- "Urinary"
  out[grepl("abdominal|abdomen|biliary|gastro|gi|intra|periton", z)] <- "Abdominal"
  out[grepl("bloodstream|blood stream|bacteremia|catheter", z)] <- "Bloodstream"
  out[grepl("skin|soft tissue", z)] <- "Skin/soft tissue"
  out[is.na(z) | z == ""] <- "Other/undetermined"
  factor(out, levels = c("Pulmonary", "Urinary", "Abdominal", "Bloodstream", "Skin/soft tissue", "Other/undetermined"))
}
fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("P<0.001")
  paste0("P=", sprintf("%.3f", p))
}
fmt_hr <- function(hr, lo, hi, p) {
  paste0(sprintf("%.2f", hr), " (", sprintf("%.2f", lo), "-", sprintf("%.2f", hi), "), ", fmt_p(p))
}

d0 <- readRDS(input_path)
icu_intime <- parse_time(d0$icu_intime)
sepsis_time <- parse_time(d0$sepsis_time)

lactate_raw <- to_num(d0$lactate_first)
lactate_missing <- as.integer(is.na(lactate_raw))
lactate_imp <- lactate_raw
lactate_imp[is.na(lactate_imp)] <- stats::median(lactate_imp, na.rm = TRUE)

event28 <- suppressWarnings(as.integer(d0$icu_28d_death))
death_days <- to_num(d0$death_days_from_icu)
time28 <- ifelse(event28 == 1 & !is.na(death_days), pmax(pmin(death_days, 28), 0.5), 28)

d <- d0 |>
  dplyr::mutate(
    time28 = time28,
    event28 = as.integer(event28 == 1),
    subject_id = .data$subject_id,
    sofa2 = to_num(.data$sofa2_dynamic24_max),
    sofa2_maxstat = factor(ifelse(.data$sofa2 > 8, "High_SOFA2_gt8", "Low_SOFA2_le8"),
                           levels = c("Low_SOFA2_le8", "High_SOFA2_gt8")),
    age_m = to_num(.data$age),
    male = as.integer(.data$gender %in% c("M", "Male", "male", 1)),
    charlson_m = to_num(.data$charlson),
    infection_source_m = collapse_source(.data$infection_site_main_enriched),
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
    lactate_imp = lactate_imp,
    lactate_missing = lactate_missing,
    ckd_m = to_binary(.data$renal_disease),
    chf_m = to_binary(.data$congestive_heart_failure),
    chronic_pulm_m = to_binary(.data$chronic_pulmonary_disease),
    liver_m = as.integer(to_binary(.data$mild_liver_disease) == 1 | to_binary(.data$severe_liver_disease) == 1),
    malignancy_m = as.integer(to_binary(.data$malignant_cancer) == 1 | to_binary(.data$metastatic_solid_tumor) == 1),
    dementia_m = to_binary(.data$dementia),
    diabetes_m = to_binary(.data$diabetes)
  )

model_covars <- list(
  `Model 1` = c(),
  `Model 2` = c("age_m", "male"),
  `Model 3` = c("age_m", "male", "charlson_m"),
  `Model 4` = c("age_m", "male", "charlson_m", "infection_source_m", "sepsis_onset_h",
                "icu_admission_source_m", "icu_type_m", "lactate_imp", "lactate_missing"),
  `Model 5` = c("age_m", "male", "ckd_m", "chf_m", "chronic_pulm_m", "liver_m",
                "malignancy_m", "dementia_m", "diabetes_m", "infection_source_m",
                "sepsis_onset_h", "icu_admission_source_m", "icu_type_m", "lactate_imp")
)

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

rows <- lapply(names(model_covars), function(model_name) {
  covars <- model_covars[[model_name]]
  z <- prep(d, c("time28", "event28", "subject_id", "sofa2_maxstat", covars))
  covars2 <- drop_bad(z, covars)
  rhs <- c("sofa2_maxstat", covars2, "cluster(subject_id)")
  fit <- survival::coxph(as.formula(paste("survival::Surv(time28, event28) ~", paste(rhs, collapse = " + "))),
                         data = z, ties = "efron")
  tb <- broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE)
  tb <- tb[grepl("^sofa2_maxstat", tb$term), , drop = FALSE]
  data.frame(
    Model = model_name,
    Exposure = "SOFA2 > 8 vs SOFA2 <= 8",
    N = nrow(z),
    Events = sum(z$event28 == 1),
    HR = tb$estimate[1],
    Lower = tb$conf.low[1],
    Upper = tb$conf.high[1],
    P = tb$p.value[1],
    Display = fmt_hr(tb$estimate[1], tb$conf.low[1], tb$conf.high[1], tb$p.value[1]),
    Covariates = paste(covars2, collapse = "; "),
    stringsAsFactors = FALSE
  )
})
tab <- dplyr::bind_rows(rows)
wide <- data.frame(
  Exposure = c("MaxStat low (SOFA2 <= 8)", "MaxStat high (SOFA2 > 8)"),
  `Model 1` = c("Ref", tab$Display[tab$Model == "Model 1"]),
  `Model 2` = c("Ref", tab$Display[tab$Model == "Model 2"]),
  `Model 3` = c("Ref", tab$Display[tab$Model == "Model 3"]),
  `Model 4` = c("Ref", tab$Display[tab$Model == "Model 4"]),
  `Model 5` = c("Ref", tab$Display[tab$Model == "Model 5"]),
  check.names = FALSE
)

utils::write.csv(tab, file.path(out_dir, "MaxStat_cutoff_Cox_Model1_5_long.csv"), row.names = FALSE)
utils::write.csv(wide, file.path(out_dir, "MaxStat_cutoff_Cox_Model1_5_wide_for_docx.csv"), row.names = FALSE)
cat(file.path(out_dir, "MaxStat_cutoff_Cox_Model1_5_wide_for_docx.csv"), "\n")
