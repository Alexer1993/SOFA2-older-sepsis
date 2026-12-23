# Supplementary Table 4. All bootstrap draws are paired, with fixed markers.
# Run from the project root. Source this file to test the functions without reading data.
auc_cd <- function(time, status, marker, t) {
  case <- status == 1 & time <= t
  control <- time > t | (status == 0 & time >= t)
  keep <- case | control
  n1 <- sum(case)
  n0 <- sum(control)
  if (!n1 || !n0) return(NA_real_)
  ranks <- rank(marker[keep], ties.method = "average")
  (sum(ranks[case[keep]]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

draw_index <- function(groups) {
  n <- length(groups)
  unlist(groups[sample.int(n, n, replace = TRUE)], use.names = FALSE)
}

numpy_score <- function(z, horizons, B, seed, root) {
  # Original Python used factorize(sort=False). Only send temporary cluster
  # codes to the local process. Use an authorized private temp directory.
  z$id <- match(z$id, unique(z$id))
  python <- Sys.getenv("SOFA2_PYTHON", "python")
  script <- file.path(root, "R", "reviewer_analyses", "score_auc.py")
  csv <- capture.output(write.csv(z, row.names = FALSE, quote = FALSE))
  ans <- system2(python, c(shQuote(script), "--B", B, "--seed", seed, "--days", horizons),
                 stdout = TRUE, input = csv)
  if (!is.null(attr(ans, "status"))) stop("Python score-only AUC failed. See docs/paired.md")
  raw <- read.csv(text = ans, check.names = FALSE)
  stopifnot(nrow(raw) == length(horizons), all(raw$day == horizons))
  raw
}

cluster_boot <- function(dat, id, marker2, marker1, label, horizons, B,
                         seed = 20260905L, engine = "R", root = ".") {
  stopifnot(length(horizons) > 0, B >= 1, length(B) == 1, B == as.integer(B),
            all(c(id, "time", "status", marker2, marker1) %in% names(dat)))
  z <- data.frame(id = dat[[id]], time = dat$time, status = dat$status,
                  sofa2 = dat[[marker2]], sofa = dat[[marker1]])
  stopifnot(nrow(z) > 0, !anyNA(z), all(nzchar(trimws(as.character(z$id)))),
            all(z$status %in% 0:1), all(is.finite(as.matrix(z[-1]))))
  if (engine == "NumPy") {
    raw <- numpy_score(z, horizons, B, seed, root)
  } else {
    stopifnot(engine == "R")
    # Historical review_analysis.R restarted the RNG within each AUC call.
    set.seed(seed)
    groups <- split(seq_len(nrow(z)), z$id)
    calc <- function(ix) {
      vapply(horizons, function(t) c(
        auc_cd(z$time[ix], z$status[ix], z$sofa2[ix], t),
        auc_cd(z$time[ix], z$status[ix], z$sofa[ix], t)
      ), numeric(2))
    }
    obs <- calc(seq_len(nrow(z)))
    boot <- matrix(NA_real_, B, length(horizons))
    for (b in seq_len(B)) {
      a <- calc(draw_index(groups))
      boot[b, ] <- a[1, ] - a[2, ]
    }
    raw <- data.frame(day = horizons, SOFA2 = obs[1, ], SOFA = obs[2, ],
                      delta = obs[1, ] - obs[2, ],
                      lower = apply(boot, 2, quantile, .025, na.rm = TRUE, names = FALSE),
                      upper = apply(boot, 2, quantile, .975, na.rm = TRUE, names = FALSE),
                      valid = colSums(is.finite(boot)))
  }
  data.frame(cohort = label, n = nrow(z), events = sum(z$status), patients = length(unique(z$id)),
             raw, B = B, seed = seed, engine = engine, row.names = NULL)
}

cindex_pairs <- function(p3, B, seed = 20260905L) {
  d <- p3$data
  groups <- split(seq_len(nrow(d)), d$subject_id)
  models <- p3$models[names(p3$terms)]
  variants <- list(score_only = c("SOFA-2", "SOFA"),
                   adjusted_Part3 = c("SOFA-2 + Clinical", "SOFA + Clinical"))
  markers <- lapply(models, function(f) as.numeric(predict(f, newdata = d, type = "lp")))
  stopifnot(all(vapply(markers, function(v) length(v) == nrow(d) && all(is.finite(v)), logical(1))))
  ci <- function(ix, m) {
    if (!any(d$event28[ix] == 1L)) return(NA_real_)
    survival::concordance(survival::Surv(d$time28[ix], d$event28[ix]) ~ m[ix],
                          reverse = TRUE)$concordance
  }
  calc <- function(ix, nm) vapply(variants[[nm]], function(k) ci(ix, markers[[k]]), numeric(1))
  set.seed(seed)
  # One continuous stream: first 2,000 draws for score-only, next 2,000
  # for the adjusted pair.
  bs <- matrix(NA_real_, B, length(variants), dimnames = list(NULL, names(variants)))
  for (block in list("score_only", names(variants)[-1])) {
    for (b in seq_len(B)) {
      ix <- draw_index(groups)
      for (nm in block) {
        a <- calc(ix, nm)
        bs[b, nm] <- a[1] - a[2]
      }
    }
  }
  do.call(rbind, lapply(names(variants), function(nm) {
    a <- unname(calc(seq_len(nrow(d)), nm))
    q <- quantile(bs[, nm], c(.025, .975), na.rm = TRUE, names = FALSE)
    data.frame(model = nm, n = nrow(d), events = sum(d$event28), patients = length(groups),
               SOFA2 = a[1], SOFA = a[2], delta = a[1] - a[2], lower = q[1], upper = q[2],
               B = B, valid = sum(is.finite(bs[, nm])), seed = seed, origin = p3$origin,
               SOFA2_terms = paste(attr(terms(models[[variants[[nm]][1]]]), "term.labels"), collapse = " + "),
               SOFA_terms = paste(attr(terms(models[[variants[[nm]][2]]]), "term.labels"), collapse = " + "))
  }))
}

score_input <- function(m0, m) {
  d <- data.frame(subject_id = m0$subject_id, time = m$dat$time, status = m$dat$status,
                  sofa2 = m$dat$sofa2, sofa = m$dat$sofa)
  outcome <- Sys.getenv("SOFA2_SCORE_OUTCOMES", "")
  baseline <- Sys.getenv("SOFA2_SCORE_BASELINE", "")
  if (nzchar(outcome) != nzchar(baseline)) stop("Provide both historical score-only files together")
  if (nzchar(outcome)) {
    if(grepl("[.]zip$",outcome,ignore.case=TRUE)) {
      con <- unz(outcome,"sofa2_trajectory_pilot/10_patient_trajectory_assignments.csv",open="rb")
      y <- read.csv(text=rawToChar(readBin(con,'raw',n=as.integer(subset(unzip(outcome,list=TRUE),Name=='sofa2_trajectory_pilot/10_patient_trajectory_assignments.csv')$Length))),check.names=FALSE)
      close(con)
      names(y) <- sub("^\ufeff","",names(y))
    } else y <- read.csv(outcome, check.names = FALSE, fileEncoding = "UTF-8")
    x <- read.csv(baseline, check.names = FALSE, fileEncoding = "UTF-8")
    stopifnot(all(c("stay_id", "icu28_event", "icu28_time") %in% names(y)),
              all(c("stay_id", "subject_id", "sofa2_dynamic24_max", "sofa_dynamic24_max") %in% names(x)),
              is.numeric(y$icu28_time), all(is.finite(y$icu28_time)),
              !anyNA(y$stay_id), !anyNA(x$stay_id), !anyDuplicated(y$stay_id), !anyDuplicated(x$stay_id),
              nrow(y) == nrow(d), setequal(y$stay_id, m0$stay_id))
    ix <- match(y$stay_id, x$stay_id)
    im <- match(y$stay_id, m0$stay_id)
    stopifnot(!anyNA(ix), all(x$subject_id[ix] == d$subject_id[im]),
              all(x$sofa2_dynamic24_max[ix] == d$sofa2[im]), all(x$sofa_dynamic24_max[ix] == d$sofa[im]),
              all(y$icu28_event == d$status[im]))
    for (t in c(1, 3, 7, 14, 28)) {
      if (!all((y$icu28_event == 1 & y$icu28_time <= t) == (d$status[im] == 1 & d$time[im] <= t)))
        stop("Outcome disagreement at day ", t, ". Check timestamps before release.")
    }
    d <- d[im, ]
    d$time <- y$icu28_time
  } else stop("Provide both historical score input files. See REPLAY.md.")
  d
}

run_paired <- function(root = Sys.getenv("SOFA2_PROJECT_ROOT", ".")) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  source(file.path(root, "R", "analysis", "lib", "paired_markers.R"), local = TRUE)
  B <- 2000L
  horizons <- c(3, 7, 14, 21, 28)
  input <- file.path(Sys.getenv("SOFA2_ORIGINAL_INPUTS",root),"data/analysis_ready_current")
  out <- file.path(root, "outputs", "reviewer_analyses", "paired_prediction_bootstrap")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  m0 <- readRDS(file.path(input, "MIMIC_SOFA2_analysis_master_current.rds"))
  m <- mimic_auc_markers(m0)
  e <- eicu_auc_markers(readRDS(file.path(input, "eICU_SOFA2_external_validation_master_current.rds")))
  score_m <- score_input(m0, m)
  adj_m <- m$cc
  score_e <- transform(e$eicu, time = time28, status = event28)
  adj_e <- transform(e$auc_data, time = time28, status = event28, lp_sofa2 = e$lp_sofa2, lp_sofa = e$lp_sofa)
  panels <- list(MIMIC_score_only = score_m, MIMIC_adjusted = adj_m,
                 eICU_adjusted = adj_e, eICU_score_only = score_e)
  qc <- do.call(rbind, lapply(names(panels), function(nm) {
    d <- panels[[nm]]
    data.frame(cohort = nm, n = nrow(d), events = sum(d$status),
               day1_events_to_check = sum(d$status == 1 & d$time <= 1),
               lactate_NA_source = if (startsWith(nm, "MIMIC")) sum(is.na(m$dat$lactate)) else sum(is.na(e$eicu$lactate)))
  }))
  write.csv(qc, file.path(out, "paired_bootstrap_population_QC.csv"), row.names = FALSE)
  a <- list(
    cluster_boot(score_m, "subject_id", "sofa2", "sofa", "MIMIC_score_only",
                 horizons = c(3, 7, 14, 28), B = B, seed = 20260830L, engine = "NumPy", root = root),
    cluster_boot(adj_m, "subject_id", "lp_sofa2", "lp_sofa", "MIMIC_adjusted",
                 horizons = horizons, B = B, seed = 20260905L),
    cluster_boot(adj_e, "uniquepid", "lp_sofa2", "lp_sofa", "eICU_adjusted",
                 horizons = horizons, B = B, seed = 20260905L),
    cluster_boot(score_e, "uniquepid", "sofa2", "sofa", "eICU_score_only",
                 horizons = horizons, B = B, seed = 20260905L)
  )
  # Preserve the four Day 1 rows as NE. No point estimate or interval is inferred.
  auc <- do.call(rbind, lapply(a, function(d) {
    ne <- d[1, ]
    ne$day <- 1L
    ne[, c("SOFA2", "SOFA", "delta", "lower", "upper", "valid")] <- NA
    rbind(ne, d)
  }))
  auc$order_source <- ifelse(auc$cohort == "MIMIC_score_only",
    if (nzchar(Sys.getenv("SOFA2_SCORE_OUTCOMES"))) "verified_join" else "master_order_unverified", "R_split")
  write.csv(auc, file.path(out, "Supplementary_Table_4_paired_AUC_bootstrap.csv"), na = "NE", row.names = FALSE)
  p3 <- part3_markers(root)
  ci <- cindex_pairs(p3, B)
  write.csv(ci[1:2, ], file.path(out, "Supplementary_Table_4_MIMIC_paired_Cindex_bootstrap.csv"), row.names = FALSE)
  write.csv(data.frame(source = p3$origin, indicator_positive = if ("lactate_missing" %in% names(p3$data)) sum(p3$data$lactate_missing == 1) else NA_integer_,
                       indicator_present = "lactate_missing" %in% names(p3$data),
                       dictionary_supplied = nzchar(Sys.getenv("SOFA2_SOURCE_DICTIONARY"))),
            file.path(out, "Part3_provenance.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  if (any(auc$valid[auc$day > 1] != B) || any(ci$valid != B)) stop("Review non-estimable replicates")
  message("Check original aggregates, dictionary, model terms and order before release.")
}
if (sys.nframe() == 0L) run_paired()
