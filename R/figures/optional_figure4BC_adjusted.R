# Optional full-cohort refit. Does not write any input used in the manuscript figures.
project_root <- normalizePath(Sys.getenv("SOFA2_PROJECT_ROOT", "."), winslash = "/", mustWork = TRUE)
part3 <- file.path(project_root, "outputs/internal_part3_prediction_performance/models/Part3_prediction_performance_objects.rds")
if (!file.exists(part3)) stop("Run R/analysis/31_part3.R first.")
cc <- readRDS(part3)$mimic_data
stopifnot(nrow(cc) == 12643L, sum(cc$event28) == 3332L, length(unique(cc$subject_id)) == 11138L,
          all(is.finite(cc$time28)), sum(cc$lactate_missing) == 2885L)
miss <- cc$lactate_missing == 1L
cc$lactate_imp[miss] <- median(cc$lactate_imp[!miss])
cc$time <- cc$time28
cc$status <- cc$event28
covars <- c("age", "male", "charlson", "infection_source", "sepsis_onset_h",
            "icu_admission_source", "icu_type", "lactate_imp", "lactate_missing")
scores <- c("SOFA-2 + Clinical" = "sofa2", "SOFA + Clinical" = "sofa")
models <- lapply(scores, function(score) {
  f <- reformulate(c(score, covars), response = "survival::Surv(time28, event28)")
  survival::coxph(f, data = cc, ties = "efron", x = TRUE, y = TRUE, na.action = na.fail)
})
out_dir <- file.path(project_root, "outputs", "optional_figure4BC_adjusted")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
predict_risk_28 <- function(fit, data) {
  bh <- survival::basehaz(fit, centered = FALSE)
  h0 <- approx(bh$time, bh$hazard, xout = 28, method = "constant", rule = 2, f = 0)$y
  lp <- stats::predict(fit, newdata = data, type = "lp", reference = "zero")
  pmin(pmax(1 - exp(-h0 * exp(lp)), 1e-6), 1 - 1e-6)
}


risks <- lapply(models,predict_risk_28,data=cc)
pairs <- c("SOFA-2 + Clinical","SOFA + Clinical")
prev <- mean(cc$status)
make_calibration <- function(data, risk_col, model_name, groups = 10) {
  risk <- data[[risk_col]]
  br <- unique(stats::quantile(risk, probs = seq(0, 1, length.out = groups + 1), na.rm = TRUE, type = 8))
  grp <- cut(risk, breaks = br, include.lowest = TRUE, labels = FALSE)
  out <- lapply(sort(unique(grp)), function(g) {
    idx <- which(grp == g)
    sf <- survival::survfit(survival::Surv(time, status) ~ 1, data = data[idx, , drop = FALSE])
    s28 <- summary(sf, times = 28, extend = TRUE)$surv
    data.frame(
      model = model_name,
      group = g,
      n = length(idx),
      events = sum(data$status[idx] == 1),
      predicted_risk = mean(risk[idx], na.rm = TRUE),
      observed_risk = 1 - s28
    )
  })
  do.call(rbind, out)
}

calc_dca <- function(status, risk, thresholds, model_name) {
  n <- length(status)
  do.call(rbind, lapply(thresholds, function(pt) {
    pred <- risk >= pt
    tp <- sum(pred & status == 1)
    fp <- sum(pred & status == 0)
    data.frame(
      model = model_name,
      threshold = pt,
      net_benefit = tp / n - fp / n * pt / (1 - pt)
    )
  }))
}
thresholds <- seq(0.05, 0.60, by = 0.01)
prev <- mean(cc$status)

cal <- do.call(rbind,lapply(pairs,function(nm){
  tmp <- cc
  tmp$risk <- risks[[nm]]
  make_calibration(tmp,"risk",nm)
}))
dca <- rbind(calc_dca(cc$status,risks[[pairs[1]]],thresholds,pairs[1]),
             calc_dca(cc$status,risks[[pairs[2]]],thresholds,pairs[2]),
             data.frame(model="Treat all",threshold=thresholds,net_benefit=prev-(1-prev)*thresholds/(1-thresholds)),
             data.frame(model="Treat none",threshold=thresholds,net_benefit=0))
write.csv(cal,file.path(out_dir,"Figure4B_adjusted_calibration.csv"),row.names=FALSE)
write.csv(dca,file.path(out_dir,"Figure4C_adjusted_DCA.csv"),row.names=FALSE)

stopifnot(all(tapply(cal$n, cal$model, sum) == nrow(cc)),
          all(tapply(cal$events, cal$model, sum) == sum(cc$status)))
grDevices::cairo_pdf(file.path(out_dir, "Figure4BC_adjusted.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(4.6, 4.5, 3, 0.8))
cols <- c("#15679A", "#CB580D", "grey40", "black")
lim <- c(0, max(cal$predicted_risk, cal$observed_risk) * 1.05)
plot(NA, xlim = lim, ylim = lim, xlab = "Predicted 28-day mortality risk",
     ylab = "Observed 28-day mortality risk", main = "B   Adjusted calibration")
abline(0, 1, lty = 2, col = "grey60")
for (i in 1:2) {
  df <- cal[cal$model == pairs[i], ]
  lines(df$predicted_risk, df$observed_risk, type = "o", lwd = 1.8, pch = 16, col = cols[i])
}
legend("topleft", pairs, lty = 1, pch = 16, col = cols[1:2], bty = "n", cex = .8)
labels <- c(pairs, "Treat all", "Treat none")
plot(NA, xlim = range(thresholds), ylim = range(c(-.02, dca$net_benefit[dca$model %in% pairs], prev)),
     xlab = "Threshold probability", ylab = "Net benefit", main = "C   Adjusted decision curves")
for (i in seq_along(labels)) {
  df <- dca[dca$model == labels[i], ]
  lines(df$threshold, df$net_benefit, col = cols[i], lty = c(1,1,2,3)[i], lwd = 1.8)
}
legend("topright", labels, lty = c(1,1,2,3), col = cols, bty = "n", cex = .8)
dev.off()
