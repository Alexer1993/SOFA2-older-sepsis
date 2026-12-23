# Original supplementary stability analysis (P86).
root <- normalizePath(Sys.getenv("SOFA2_PROJECT_ROOT","."),winslash="/")
out_dir <- file.path(root,"outputs/reviewer_analyses/trajectory_stability")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
part4 <- readRDS(file.path(Sys.getenv("SOFA2_ORIGINAL_INPUTS",root),"outputs/internal_part4_cutoff_trajectory_subgroup_sensitivity/models/Part4_cutoff_trajectory_subgroup_sensitivity_objects.rds"))
td <- as.data.frame(part4$trajectory_data)
ari_score <- function(a, b) {
  tab <- table(a, b)
  comb2 <- function(x) x * (x - 1) / 2
  sum_nij <- sum(comb2(tab))
  sum_ai <- sum(comb2(rowSums(tab)))
  sum_bj <- sum(comb2(colSums(tab)))
  n <- sum(tab)
  total <- comb2(n)
  expected <- sum_ai * sum_bj / total
  max_index <- 0.5 * (sum_ai + sum_bj)
  if (max_index == expected) return(NA_real_)
  (sum_nij - expected) / (max_index - expected)
}

nmi_score <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  pxy <- tab / n
  px <- rowSums(pxy)
  py <- colSums(pxy)
  nz <- pxy > 0
  mi <- sum(pxy[nz] * log(pxy[nz] / outer(px, py)[nz]))
  hx <- -sum(px[px > 0] * log(px[px > 0]))
  hy <- -sum(py[py > 0] * log(py[py > 0]))
  if ((hx + hy) == 0) return(NA_real_)
  2 * mi / (hx + hy)
}

perms <- as.matrix(expand.grid(1:4, 1:4, 1:4, 1:4))
perms <- perms[apply(perms, 1, function(z) length(unique(z)) == 4), , drop = FALSE]

align_kmeans_to_ref <- function(km, ref_centers) {
  costs <- apply(perms, 1, function(p) {
    sum((km$centers - ref_centers[p, , drop = FALSE])^2)
  })
  best <- perms[which.min(costs), ]
  aligned_cluster <- best[km$cluster]
  list(cluster = aligned_cluster, center_map = best, center_sse = min(costs))
}

## P86: K-means stability ------------------------------------------------------
x <- scale(as.matrix(td[, c("sofa2_d1", "sofa2_d2", "sofa2_d3")]))
ref_km <- part4$kmeans_k4
ref_cluster <- ref_km$cluster
ref_centers <- ref_km$centers

seeds <- 202600 + seq_len(200)
multi_seed <- do.call(rbind, lapply(seeds, function(s) {
  set.seed(s)
  km <- kmeans(x, centers = 4, nstart = 1, iter.max = 100)
  al <- align_kmeans_to_ref(km, ref_centers)
  data.frame(
    seed = s,
    n = nrow(x),
    agreement_with_reference = mean(al$cluster == ref_cluster),
    ARI = ari_score(ref_cluster, al$cluster),
    NMI = nmi_score(ref_cluster, al$cluster),
    total_withinss = km$tot.withinss,
    between_total_ratio = km$betweenss / km$totss,
    min_class_n = min(table(al$cluster)),
    max_class_n = max(table(al$cluster)),
    center_sse_to_reference = al$center_sse
  )
}))
write.csv(multi_seed, file.path(out_dir, "TableS_Kmeans_4class_multiseed_stability.csv"), row.names = FALSE)

multi_seed_metrics <- setdiff(names(multi_seed), c("seed", "n"))
multi_seed_summary <- data.frame(
  metric = multi_seed_metrics,
  mean = sapply(multi_seed[, multi_seed_metrics], mean, na.rm = TRUE),
  median = sapply(multi_seed[, multi_seed_metrics], median, na.rm = TRUE),
  q025 = sapply(multi_seed[, multi_seed_metrics], quantile, probs = 0.025, na.rm = TRUE),
  q975 = sapply(multi_seed[, multi_seed_metrics], quantile, probs = 0.975, na.rm = TRUE),
  min = sapply(multi_seed[, multi_seed_metrics], min, na.rm = TRUE),
  max = sapply(multi_seed[, multi_seed_metrics], max, na.rm = TRUE),
  row.names = NULL
)
write.csv(multi_seed_summary, file.path(out_dir, "TableS_Kmeans_4class_multiseed_stability_summary.csv"), row.names = FALSE)

set.seed(2026)
B <- 200
bootstrap <- do.call(rbind, lapply(seq_len(B), function(b) {
  idx <- sample(seq_len(nrow(x)), replace = TRUE)
  km <- kmeans(x[idx, , drop = FALSE], centers = 4, nstart = 25, iter.max = 100)
  al <- align_kmeans_to_ref(km, ref_centers)
  data.frame(
    bootstrap = b,
    n_bootstrap = length(idx),
    unique_patients = length(unique(idx)),
    agreement_with_reference_in_resample = mean(al$cluster == ref_cluster[idx]),
    ARI_in_resample = ari_score(ref_cluster[idx], al$cluster),
    NMI_in_resample = nmi_score(ref_cluster[idx], al$cluster),
    total_withinss = km$tot.withinss,
    between_total_ratio = km$betweenss / km$totss,
    min_class_n = min(table(al$cluster)),
    max_class_n = max(table(al$cluster)),
    center_sse_to_reference = al$center_sse
  )
}))
write.csv(bootstrap, file.path(out_dir, "TableS_Kmeans_4class_bootstrap_stability.csv"), row.names = FALSE)

bootstrap_metrics <- setdiff(names(bootstrap), c("bootstrap", "n_bootstrap"))
bootstrap_summary <- data.frame(
  metric = bootstrap_metrics,
  mean = sapply(bootstrap[, bootstrap_metrics], mean, na.rm = TRUE),
  median = sapply(bootstrap[, bootstrap_metrics], median, na.rm = TRUE),
  q025 = sapply(bootstrap[, bootstrap_metrics], quantile, probs = 0.025, na.rm = TRUE),
  q975 = sapply(bootstrap[, bootstrap_metrics], quantile, probs = 0.975, na.rm = TRUE),
  min = sapply(bootstrap[, bootstrap_metrics], min, na.rm = TRUE),
  max = sapply(bootstrap[, bootstrap_metrics], max, na.rm = TRUE),
  row.names = NULL
)
write.csv(bootstrap_summary, file.path(out_dir, "TableS_Kmeans_4class_bootstrap_stability_summary.csv"), row.names = FALSE)
