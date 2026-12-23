suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(survival)
  library(patchwork)
  library(scales)
  library(cluster)
  library(cowplot)
  library(grid)
})

root <- normalizePath(Sys.getenv("SOFA2_PROJECT_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
out_dir <- file.path(root, "outputs", "manuscript_figures_v3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_csv2 <- function(file) utils::read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
write_csv2 <- function(x, file) utils::write.csv(x, file, row.names = FALSE, fileEncoding = "UTF-8")

theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0, size = base_size + 2),
      axis.title = element_text(face = "bold"),
      legend.title = element_blank(),
      legend.position = "right",
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size + 1),
      plot.margin = margin(6, 6, 6, 6)
    )
}

save_fig <- function(plot, name, width = 7, height = 5, dpi = 320) {
  grDevices::png(file.path(out_dir, paste0(name, ".png")), width = width, height = height, units = "in", res = dpi, bg = "white")
  print(plot)
  grDevices::dev.off()
  ggsave(file.path(out_dir, paste0(name, ".pdf")), plot, width = width, height = height, bg = "white")
}


part4_obj <- readRDS(file.path(Sys.getenv("SOFA2_ORIGINAL_INPUTS",root),"outputs/internal_part4_cutoff_trajectory_subgroup_sensitivity/models/Part4_cutoff_trajectory_subgroup_sensitivity_objects.rds"))
# FIG S3-S6 - consensus clustering validation, modeled after reference S3-S6.
set.seed(2026)
traj_data <- part4_obj$trajectory_data %>%
  select(sofa2_d1, sofa2_d2, sofa2_d3) %>%
  filter(if_all(everything(), ~ !is.na(.)))
n_sample <- min(900, nrow(traj_data))
idx <- sample(seq_len(nrow(traj_data)), n_sample)
xmat <- scale(as.matrix(traj_data[idx, ]))
consensus_for_k <- function(k, reps = 60, p_item = 0.8) {
  n <- nrow(xmat)
  mat <- matrix(0, n, n)
  den <- matrix(0, n, n)
  for (r in seq_len(reps)) {
    ii <- sort(sample(seq_len(n), floor(p_item * n)))
    km <- kmeans(xmat[ii, , drop = FALSE], centers = k, nstart = 20, iter.max = 100)
    same <- outer(km$cluster, km$cluster, "==") * 1
    mat[ii, ii] <- mat[ii, ii] + same
    den[ii, ii] <- den[ii, ii] + 1
  }
  cm <- mat / den
  cm[is.na(cm)] <- 0
  diag(cm) <- 1
  full_km <- kmeans(xmat, centers = k, nstart = 50)
  ord <- hclust(as.dist(1 - cm), method = "average")$order
  list(k = k, cm = cm, ord = ord, cluster = full_km$cluster)
}
cons <- lapply(2:6, consensus_for_k)
saveRDS(cons, file.path(out_dir, "consensus_clustering_objects_K2_K6.rds"))
cdf_df <- bind_rows(lapply(cons, function(o) {
  vals <- o$cm[upper.tri(o$cm)]
  tibble(value = sort(vals), cdf = seq_along(vals) / length(vals), K = paste0("K=", o$k))
}))
area_df <- cdf_df %>%
  group_by(K) %>%
  summarise(area = sum(diff(value) * (head(cdf, -1) + tail(cdf, -1)) / 2), .groups = "drop") %>%
  mutate(k_num = as.integer(gsub("K=", "", K))) %>%
  arrange(k_num) %>%
  mutate(delta_area = area - lag(area))
write_csv2(area_df, file.path(out_dir, "Supplementary_Figure_6_CDF_delta_area_values.csv"))
p_s5a <- ggplot(cdf_df, aes(value, cdf, color = K)) +
  geom_line(linewidth = 0.95) +
  scale_color_brewer(palette = "Dark2") +
  labs(title = "A", x = "Consensus index", y = "CDF") +
  theme_pub()
p_s5b <- ggplot(area_df %>% filter(!is.na(delta_area)), aes(k_num, delta_area)) +
  geom_line(color = "#00A6D6", linewidth = 1) +
  geom_point(shape = 21, fill = "white", color = "black", size = 3, stroke = 1.2) +
  scale_x_continuous(breaks = 3:6) +
  labs(title = "B", x = "Number of clusters (K)", y = "Delta area") +
  theme_pub()
save_fig(p_s5a + p_s5b, "Supplementary_Figure_6_CDF_delta_area", 12, 5)
