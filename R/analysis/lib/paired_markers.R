# Shared, side-effect-free marker builders. Figures 4A and 8A and the
# corresponding paired analyses call the same functions on the same rows.
# Do not pool the complete-case AUC and Part 3 concordance predictors.
check_ids <- function(x) {
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(as.character(x))))) stop("Missing patient identifier")
}
check_population <- function(status, n, events, label) {
  if (length(status) != n || anyNA(status) || !all(status %in% 0:1) || sum(status) != events)
    stop(label, ": unexpected admissions or events. Check upstream versions before interpreting estimates.")
}
mimic_auc_markers <- function(d0) {
  check_ids(d0$subject_id)
  check_ids(d0$stay_id)
  stopifnot(length(d0$subject_id) == nrow(d0), !anyDuplicated(d0$stay_id), length(d0$stay_id) == nrow(d0))
  to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  fmt <- function(x, digits = 3) sprintf(paste0("%.", digits, "f"), x)
  fmt_p <- function(x) {
    if (is.na(x)) return("NA")
    if (x < 0.001) return("<0.001")
    sprintf("%.3f", x)
  }
  fmt_int <- function(x) formatC(as.integer(round(x)), format = "d", big.mark = ",")
  parse_time <- function(x) {
    if (inherits(x, "POSIXct")) return(x)
    as.POSIXct(as.character(x), tz = "UTC", tryFormats = c(
      "%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y/%m/%d %H:%M:%S", "%Y/%m/%d %H:%M",
      "%Y-%m-%d", "%Y/%m/%d"
    ))
  }
  collapse_source <- function(x) {
    z <- as.character(x)
    raw_levels <- c("其他类型/无法确定","肺部感染","泌尿系感染","腹腔/胆道/胃肠感染","皮肤软组织感染","血流感染","骨关节感染","中枢神经系统感染","心内膜/心血管感染","导管/装置相关感染")
    if (!all(na.omit(z) %in% raw_levels)) stop("Unknown MIMIC infection category")
    english_levels <- c(
      "Other/undetermined", "Pulmonary", "Urinary tract", "Abdominal/biliary/gastrointestinal",
      "Skin/soft tissue", "Bloodstream", "Bone/joint", "Central nervous system",
      "Endocardial/cardiovascular", "Catheter/device-related"
    )
    if (length(raw_levels) > length(english_levels)) stop("Unexpected number of infection categories")
    # Fixed bilingual labels checked against the analysis master.
    map <- stats::setNames(english_levels[seq_along(raw_levels)], raw_levels)
    path <- Sys.getenv("SOFA2_SOURCE_DICTIONARY", "")
    if (nzchar(path)) {
      dict <- read.csv(path, colClasses = "character", check.names = FALSE, fileEncoding = "UTF-8")
      stopifnot(all(c("raw_value", "label") %in% names(dict)), !anyDuplicated(dict$raw_value))
      if (!identical(unname(map), dict$label[match(raw_levels, dict$raw_value)]))
        stop("Dictionary differs from the historical Figure 4A mapping. Adjudicate before continuing.")
    }
    out <- unname(map[z])
    out[is.na(out)] <- "Other/undetermined"
    factor(out, levels = c("Pulmonary", "Urinary tract", "Abdominal/biliary/gastrointestinal",
                           "Skin/soft tissue", "Bloodstream", "Bone/joint", "Central nervous system",
                           "Endocardial/cardiovascular", "Catheter/device-related", "Other/undetermined"))
  }
  admission_source <- function(x) {
    z <- as.character(x)
    out <- ifelse((z == "EMERGENCY ROOM") %in% TRUE, "Emergency department",
           ifelse((z %in% c("PROCEDURE SITE", "PACU")) %in% TRUE, "Operating theatre/procedure",
           ifelse((z == "TRANSFER FROM HOSPITAL") %in% TRUE, "Other hospital",
           ifelse((z %in% c("PHYSICIAN REFERRAL", "WALK-IN/SELF REFERRAL", "CLINIC REFERRAL")) %in% TRUE, "Ward/clinic",
           "Other/unknown"))))
    factor(out, levels = c("Emergency department", "Operating theatre/procedure", "Other hospital", "Ward/clinic", "Other/unknown"))
  }
  icu_type <- function(x) {
    z <- as.character(x)
    out <- ifelse((z %in% c("Medical Intensive Care Unit (MICU)", "Medical/Surgical Intensive Care Unit (MICU/SICU)")) %in% TRUE, "Medical ICU",
           ifelse((z %in% c("Cardiac Vascular Intensive Care Unit (CVICU)", "Coronary Care Unit (CCU)")) %in% TRUE, "Cardiovascular ICU",
           ifelse((z %in% c("Surgical Intensive Care Unit (SICU)", "Trauma SICU (TSICU)", "Neuro Surgical Intensive Care Unit (Neuro SICU)", "Surgery/Vascular/Intermediate", "Surgery/Trauma")) %in% TRUE, "Surgical/trauma ICU",
           ifelse((grepl("Neuro", z, ignore.case = TRUE)) %in% TRUE, "Neuro ICU/intermediate",
           "Other ICU/intermediate"))))
    factor(out, levels = c("Medical ICU", "Cardiovascular ICU", "Surgical/trauma ICU", "Neuro ICU/intermediate", "Other ICU/intermediate"))
  }
  icu_in <- parse_time(d0$icu_intime)
  sepsis_time <- parse_time(d0$sepsis_time)
  event28 <- suppressWarnings(as.integer(d0$icu_28d_death == 1))
  death_days <- to_num(d0$death_days_from_icu)
  time_raw <- ifelse(event28 == 1, pmin(death_days, 28), 28)
  time_analysis <- time_raw
  time_analysis[is.na(time_analysis)] <- 28
  time_analysis[time_analysis <= 0] <- 0.5

  dat <- data.frame(
    time = to_num(time_analysis),
    time_raw = to_num(time_raw),
    status = event28,
    sofa2 = to_num(d0$sofa2_dynamic24_max),
    sofa = to_num(d0$sofa_dynamic24_max),
    age = to_num(d0$age),
    male = as.integer(d0$gender %in% c("M", "Male", "male", 1)),
    charlson = to_num(d0$charlson),
    infection_source = collapse_source(d0$infection_site_main_enriched),
    sepsis_onset_h = as.numeric(difftime(sepsis_time, icu_in, units = "hours")),
    icu_admission_source = admission_source(d0$admission_location),
    icu_type = icu_type(d0$careunit),
    lactate = to_num(d0$lactate_first),
    death_days_from_icu = death_days
  )

  vars_required <- c("time", "status", "sofa2", "sofa", "age", "male", "charlson",
                     "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type", "lactate")
  missing_counts <- vapply(dat[vars_required], function(x) sum(is.na(x)), integer(1))
  complete_idx <- stats::complete.cases(dat[, vars_required])
  cc <- dat[complete_idx, ]
  cc$status <- as.integer(cc$status == 1)
  cc$time <- pmin(pmax(cc$time, 0.5), 28)
  cc$infection_source <- droplevels(cc$infection_source)
  cc$icu_admission_source <- droplevels(cc$icu_admission_source)
  cc$icu_type <- droplevels(cc$icu_type)

  fit_sofa2 <- survival::coxph(
    survival::Surv(time, status) ~ sofa2 + age + male + charlson + infection_source +
      sepsis_onset_h + icu_admission_source + icu_type + lactate,
    data = cc, ties = "efron", x = TRUE
  )
  fit_sofa <- survival::coxph(
    survival::Surv(time, status) ~ sofa + age + male + charlson + infection_source +
      sepsis_onset_h + icu_admission_source + icu_type + lactate,
    data = cc, ties = "efron", x = TRUE
  )

  cc$lp_sofa2 <- as.numeric(stats::predict(fit_sofa2, type = "lp"))
  cc$lp_sofa <- as.numeric(stats::predict(fit_sofa, type = "lp"))
  check_population(dat$status, 12643L, 3332L, "MIMIC")
  check_population(cc$status, 9758L, 2711L, "MIMIC adjusted AUC")
  stopifnot(length(unique(d0$subject_id)) == 11138L, sum(is.na(dat$lactate)) == 2885L)
  cc$subject_id <- d0$subject_id[complete_idx]
  cc$stay_id <- d0$stay_id[complete_idx]
  list(cc = cc, dat = dat, complete_idx = complete_idx, missing_counts = missing_counts,
       fit_sofa2 = fit_sofa2, fit_sofa = fit_sofa)
}

eicu_auc_markers <- function(eicu_raw) {
  check_ids(eicu_raw$uniquepid)
  check_ids(eicu_raw$patientunitstayid)
  if (is.factor(eicu_raw$mortality_28)) stop("Check eICU endpoint coding before converting a factor.")
  stopifnot(length(eicu_raw$uniquepid) == nrow(eicu_raw), !anyDuplicated(eicu_raw$patientunitstayid))
  to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  to_binary <- function(x) {
    if (is.numeric(x) || is.integer(x)) return(as.integer(x > 0))
    z <- tolower(trimws(as.character(x)))
    out <- rep(NA_integer_, length(z))
    out[z %in% c("1", "yes", "y", "true", "t", "male", "m")] <- 1L
    out[z %in% c("0", "no", "n", "false", "f", "female", "f")] <- 0L
    out
  }
  mode_value <- function(x) {
    x <- x[!is.na(x)]
    if (!length(x)) return(NA)
    names(sort(table(x), decreasing = TRUE))[1]
  }
  make_factor <- function(x, levels = NULL) {
    x <- as.character(x)
    x[is.na(x) | trimws(x) == ""] <- "Missing"
    if (is.null(levels)) return(droplevels(factor(x)))
    factor(x, levels = levels)
  }
  collapse_source <- function(x) {
    z <- tolower(trimws(enc2utf8(as.character(x))))
    out <- rep("Other/undetermined", length(z))
    out[grepl("pulmonary|lung|respir|pneumonia", z)] <- "Pulmonary"
    out[grepl("urinary|urine|uti|renal|kidney", z)] <- "Urinary"
    out[grepl("abdominal|abdomen|biliary|gastro|gi|intra|periton", z)] <- "Abdominal"
    out[grepl("bloodstream|blood stream|bacteremia|catheter|blood", z)] <- "Bloodstream"
    out[grepl("skin|soft tissue", z)] <- "Skin/soft tissue"
    out[is.na(z) | z == ""] <- "Other/undetermined"
    factor(out, levels = c("Pulmonary", "Urinary", "Abdominal", "Bloodstream", "Skin/soft tissue", "Other/undetermined"))
  }
  collapse_icu_admission_source_eicu <- function(unit_source, hosp_source) {
    z <- tolower(paste(unit_source, hosp_source))
    out <- rep("Other_unknown", length(z))
    out[grepl("emergency|ed", z)] <- "Emergency_department"
    out[grepl("operating|or|recovery|pacu|procedure", z)] <- "Procedure_or_OR"
    out[grepl("transfer|other hospital|floor|ward", z)] <- "Other_hospital_or_ward"
    out[grepl("direct|clinic|home|office", z)] <- "Ward_or_clinic"
    factor(out, levels = c("Emergency_department", "Procedure_or_OR", "Other_hospital_or_ward", "Ward_or_clinic", "Other_unknown"))
  }
  collapse_icu_type_eicu <- function(x) {
    z <- tolower(as.character(x))
    out <- rep("Other_ICU", length(z))
    out[grepl("med|micu", z)] <- "Medical_ICU"
    out[grepl("card|ccu|cv", z)] <- "Cardiovascular_ICU"
    out[grepl("surg|trauma|neuro", z)] <- "Surgical_trauma_ICU"
    factor(out, levels = c("Medical_ICU", "Cardiovascular_ICU", "Surgical_trauma_ICU", "Other_ICU"))
  }
  prep_complete <- function(data, vars) {
    z <- data[, vars, drop = FALSE]
    z <- z[complete.cases(z), , drop = FALSE]
    for (nm in names(z)) if (is.factor(z[[nm]])) z[[nm]] <- droplevels(z[[nm]])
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

  event28 <- suppressWarnings(as.integer(eicu_raw$mortality_28))
  hospital_discharge_days <- to_num(eicu_raw$hospitaldischargeoffset) / 1440
  unit_discharge_days <- to_num(eicu_raw$unitdischargeoffset) / 1440
  event_time <- ifelse(!is.na(hospital_discharge_days), hospital_discharge_days, unit_discharge_days)
  time28 <- ifelse(event28 == 1, pmax(pmin(event_time, 28), 0.5), 28.001)
  male <- to_binary(eicu_raw$gender)
  male[is.na(male)] <- as.integer(as.numeric(mode_value(male)))

  eicu <- data.frame(
    id = eicu_raw$patientunitstayid,
    time28 = time28,
    event28 = event28,
    sofa2 = to_num(eicu_raw$sofa2_dynamic_24h_max),
    sofa = to_num(eicu_raw$sofa_dynamic_24h_max),
    sofa2_d1 = to_num(eicu_raw$sofa2_dynamic_24h_max),
    sofa2_d2 = to_num(eicu_raw$sofa2_dynamic_48h_max),
    sofa2_d3 = to_num(eicu_raw$sofa2_dynamic_72h_max),
    age = to_num(eicu_raw$age),
    male = male,
    charlson = to_num(eicu_raw$charlson),
    infection_source = collapse_source(if ("infection_site_collapsed_final_eicu" %in% names(eicu_raw)) eicu_raw$infection_site_collapsed_final_eicu else eicu_raw$infection_site_main_final_eicu),
    sepsis_onset_h = if ("sepsis3_hr_for_window" %in% names(eicu_raw)) to_num(eicu_raw$sepsis3_hr_for_window) else to_num(eicu_raw$sepsis3_hr),
    icu_admission_source = collapse_icu_admission_source_eicu(eicu_raw$unitadmitsource, eicu_raw$hospitaladmitsource),
    icu_type = collapse_icu_type_eicu(eicu_raw$unittype),
    lactate = to_num(eicu_raw$lactate_first)
  )

  covars <- c("age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type", "lactate")
  auc_vars <- c("time28", "event28", "sofa2", "sofa", covars)
  auc_data <- prep_complete(eicu, auc_vars)
  auc_covars <- drop_bad(auc_data, covars)
  fit_sofa2 <- survival::coxph(as.formula(paste("survival::Surv(time28, event28) ~", paste(c("sofa2", auc_covars), collapse = " + "))), data = auc_data, ties = "efron", x = TRUE, y = TRUE)
  fit_sofa <- survival::coxph(as.formula(paste("survival::Surv(time28, event28) ~", paste(c("sofa", auc_covars), collapse = " + "))), data = auc_data, ties = "efron", x = TRUE, y = TRUE)
  lp_sofa2 <- stats::predict(fit_sofa2, type = "lp")
  lp_sofa <- stats::predict(fit_sofa, type = "lp")
  check_population(eicu$event28, 11437L, 2124L, "eICU")
  check_population(auc_data$event28, 7468L, 1474L, "eICU adjusted AUC")
  if (!identical(auc_covars, covars)) stop("Constant covariate in eICU. Check the analysis extract.")
  eicu$uniquepid <- eicu_raw$uniquepid
  auc_data$uniquepid <- eicu_raw$uniquepid[complete.cases(eicu[, auc_vars])]
  list(eicu = eicu, auc_data = auc_data, lp_sofa2 = as.numeric(lp_sofa2), lp_sofa = as.numeric(lp_sofa),
       fit_sofa2 = fit_sofa2, fit_sofa = fit_sofa, prep_complete = prep_complete)
}

# Use the original seven-covariate fits from script 31.
part3_markers <- function(root) {
  model_defs <- list(
    SOFA = c("sofa"),
    `SOFA-2` = c("sofa2"),
    Clinical = c("age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type"),
    `SOFA + Clinical` = c("sofa", "age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type"),
    `SOFA-2 + Clinical` = c("sofa2", "age", "male", "charlson", "infection_source", "sepsis_onset_h", "icu_admission_source", "icu_type")
  )
  saved <- file.path(root,"outputs/internal_part3_prediction_performance/models/Part3_prediction_performance_objects.rds")
  if(!file.exists(saved)) stop("Run 31_part3.R first.")
  old <- readRDS(saved)
  dd <- old$mimic_data
  models <- old$models
  origin <- "saved_Part3_object"
  check_population(dd$event28, 12643L, 3332L, "Part 3")
  check_ids(dd$subject_id)
  stopifnot(length(unique(dd$subject_id)) == 11138L, length(dd$time28) == nrow(dd), all(is.finite(dd$time28)))
  wanted <- c("SOFA-2", "SOFA", "SOFA-2 + Clinical", "SOFA + Clinical")
  stopifnot(all(wanted %in% names(models)))
  formula_vars <- lapply(models[wanted], function(f) attr(stats::terms(f), "term.labels"))
  for (nm in wanted) {
    v <- formula_vars[[nm]]
    ok <- setequal(v, model_defs[[nm]]) ||
      (grepl("Clinical", nm) && setequal(v, c(model_defs[[nm]], "lactate_imp", "lactate_missing")))
    if (!ok || !isTRUE(models[[nm]]$n == nrow(dd)) || !isTRUE(models[[nm]]$nevent == 3332L)) stop("Review saved model and population: ", nm)
  }
  if (!setequal(setdiff(formula_vars[[3]], "sofa2"), setdiff(formula_vars[[4]], "sofa")))
    stop("Non-matching paired adjustments")
  if ("lactate_imp" %in% formula_vars[[3]]) stop("The archived full-cohort clinical models exclude lactate.")
  list(data = dd, models = models, origin = origin, terms = formula_vars)
}
