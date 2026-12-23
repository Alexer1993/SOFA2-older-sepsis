# Run at the project root. Uses no patient records.
source("R/reviewer_analyses/paired_prediction_bootstrap.R")
d <- data.frame(id = c(2, 2, 1, 3), time = c(3, 28, 7, 28),
                status = c(1, 0, 1, 0), a = c(8, 2, 6, 6), b = c(2, 8, 6, 6))
stopifnot(auc_cd(d$time, d$status, d$a, 28) == .875,
          auc_cd(d$time, d$status, d$b, 28) == .125,
          is.na(auc_cd(d$time, d$status, d$a, 1)))
x <- cluster_boot(d, "id", "a", "b", "test", horizons = c(3, 28), B = 80)
y <- cluster_boot(d, "id", "b", "a", "test", horizons = c(3, 28), B = 80)
z <- cluster_boot(d, "id", "a", "a", "test", horizons = 28, B = 80)
stopifnot(x$delta[2] == .75, isTRUE(all.equal(x$lower, -y$upper)),
          isTRUE(all.equal(x$upper, -y$lower)), z$delta == 0, z$lower == 0, z$upper == 0)
set.seed(11)
for (i in 1:100) {
  ix <- draw_index(split(seq_len(nrow(d)), d$id))
  stopifnot(sum(ix == 1) == sum(ix == 2))
}
if (requireNamespace("survival", quietly = TRUE)) {
  stopifnot(isTRUE(all.equal(survival::concordance(survival::Surv(d$time, d$status) ~ d$a,
                                                    reverse = TRUE)$concordance, .9)))
}
message("Synthetic paired AUC checks passed")
