#!/usr/bin/env Rscript

# ============================================================
# 青藏高原 AMF-植物互作网络随海拔变化分析
# 作者: GPT-5.2-Codex
# 说明:
# 1) 输入20个样带的植物-AMF关联矩阵(宽表)
# 2) 进行AMF β多样性分解、NMDS、rewiring分析
# 3) 进行bipartite网络指标分析 + r2dtable零模型对照
# 4) 进行bmotif motif与节点角色分析
# 5) 进行植物嵌套/特化贡献与motif节点频次回归
# 6) 进行motif百分位和jackknife关键AMF识别
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(betapart)
  library(bipartite)
  library(igraph)
  library(bmotif)
  library(broom)
})

# ------------------------------
# 0. 参数设置
# ------------------------------
set.seed(42)

# 你的输入文件（请按实际路径修改）
# network_data.csv 示例字段:
# plot_id, altitude, plant, amf_asv, abundance
# T1_1, 3500, Potamogeton_x, ASV001, 12
# ...
input_file <- "data/network_data.csv"
out_dir <- "results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

n_null <- 999         # 零模型重复次数
n_jackknife_motifs <- 17  # 关注的motif编号数量（按你描述）

# ------------------------------
# 1. 读入并整理数据
# ------------------------------
raw_df <- read_csv(input_file, show_col_types = FALSE) %>%
  mutate(
    plot_id = as.character(plot_id),
    altitude = as.numeric(altitude),
    plant = as.character(plant),
    amf_asv = as.character(amf_asv),
    abundance = as.numeric(abundance)
  )

# 基本检查
stopifnot(all(c("plot_id", "altitude", "plant", "amf_asv", "abundance") %in% names(raw_df)))

# 每个样带构建一个植物(行)-AMF(列)矩阵
make_incidence_matrix <- function(df_one_plot) {
  mat <- df_one_plot %>%
    group_by(plant, amf_asv) %>%
    summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = amf_asv, values_from = abundance, values_fill = 0) %>%
    as.data.frame()

  rownames(mat) <- mat$plant
  mat$plant <- NULL
  as.matrix(mat)
}

plot_list <- raw_df %>%
  group_by(plot_id, altitude) %>%
  nest() %>%
  mutate(matrix = purrr::map(data, make_incidence_matrix)) %>%
  ungroup()

# ------------------------------
# 2. AMF β多样性分解（总体 + 海拔分组）
# ------------------------------
# 构建样带 x AMF presence/absence矩阵
amf_pa_plot <- raw_df %>%
  group_by(plot_id, altitude, amf_asv) %>%
  summarise(pres = as.integer(sum(abundance, na.rm = TRUE) > 0), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = amf_asv, values_from = pres, values_fill = 0)

amf_meta <- amf_pa_plot %>% select(plot_id, altitude)
amf_pa <- amf_pa_plot %>% select(-plot_id, -altitude) %>% as.data.frame()

# betapart分解
beta_all <- betapart::beta.pair(amf_pa, index.family = "sorensen")

beta_summary <- tibble(
  metric = c("turnover_sim", "nestedness_sne", "total_sor"),
  mean_distance = c(
    mean(as.matrix(beta_all$beta.sim)[upper.tri(as.matrix(beta_all$beta.sim))]),
    mean(as.matrix(beta_all$beta.sne)[upper.tri(as.matrix(beta_all$beta.sne))]),
    mean(as.matrix(beta_all$beta.sor)[upper.tri(as.matrix(beta_all$beta.sor))])
  )
)

write_csv(beta_summary, file.path(out_dir, "beta_diversity_summary.csv"))

# 海拔分组分解（可按实际海拔层级调整）
alt_bins <- quantile(amf_meta$altitude, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
amf_meta$alt_group <- cut(amf_meta$altitude, breaks = unique(alt_bins), include.lowest = TRUE)

beta_by_alt <- amf_meta %>%
  mutate(row_id = row_number()) %>%
  group_by(alt_group) %>%
  group_modify(~{
    ids <- .x$row_id
    if (length(ids) < 2) return(tibble(turnover_sim = NA_real_, nestedness_sne = NA_real_, total_sor = NA_real_))
    sub_pa <- amf_pa[ids, , drop = FALSE]
    b <- betapart::beta.pair(sub_pa, index.family = "sorensen")
    tibble(
      turnover_sim = mean(as.matrix(b$beta.sim)[upper.tri(as.matrix(b$beta.sim))]),
      nestedness_sne = mean(as.matrix(b$beta.sne)[upper.tri(as.matrix(b$beta.sne))]),
      total_sor = mean(as.matrix(b$beta.sor)[upper.tri(as.matrix(b$beta.sor))])
    )
  }) %>%
  ungroup()

write_csv(beta_by_alt, file.path(out_dir, "beta_by_altitude_group.csv"))

# NMDS + PERMANOVA
set.seed(42)
nmds <- metaMDS(amf_pa, distance = "bray", k = 2, trymax = 100)
nmds_points <- as.data.frame(nmds$points) %>%
  setNames(c("NMDS1", "NMDS2")) %>%
  bind_cols(amf_meta)

perm <- adonis2(amf_pa ~ altitude, data = amf_meta, method = "bray", permutations = 999)

write_csv(nmds_points, file.path(out_dir, "nmds_points.csv"))
write.csv(as.data.frame(perm), file.path(out_dir, "permanova_altitude.csv"), row.names = TRUE)

# ------------------------------
# 3. 互作rewiring分析（可替换为你项目已定义方法）
# ------------------------------
# 这里给出一个基于相邻海拔样带比较的示例：
# rewiring比例 = 共享物种背景下，互作边变化数量 / 总变化边数量

calc_rewiring_between <- function(mat1, mat2) {
  p1 <- rownames(mat1); a1 <- colnames(mat1)
  p2 <- rownames(mat2); a2 <- colnames(mat2)

  common_plants <- intersect(p1, p2)
  common_amf <- intersect(a1, a2)

  if (length(common_plants) == 0 || length(common_amf) == 0) {
    return(tibble(rewiring = NA_real_, species_turnover = NA_real_, rewiring_ratio = NA_real_))
  }

  m1 <- mat1[common_plants, common_amf, drop = FALSE] > 0
  m2 <- mat2[common_plants, common_amf, drop = FALSE] > 0

  changed_links <- sum(xor(m1, m2))
  total_links_union <- sum(m1 | m2)

  rewiring_ratio <- ifelse(total_links_union == 0, NA_real_, changed_links / total_links_union)

  # 粗略定义物种周转（植物+AMF）
  species_turnover <- (length(setdiff(p1, p2)) + length(setdiff(p2, p1)) +
                         length(setdiff(a1, a2)) + length(setdiff(a2, a1))) /
    (length(union(p1, p2)) + length(union(a1, a2)))

  tibble(rewiring = changed_links, species_turnover = species_turnover, rewiring_ratio = rewiring_ratio)
}

plot_ord <- plot_list %>% arrange(altitude, plot_id)
rewiring_df <- map_dfr(1:(nrow(plot_ord)-1), function(i) {
  r <- calc_rewiring_between(plot_ord$matrix[[i]], plot_ord$matrix[[i+1]])
  r %>% mutate(
    plot1 = plot_ord$plot_id[i],
    plot2 = plot_ord$plot_id[i+1],
    alt1 = plot_ord$altitude[i],
    alt2 = plot_ord$altitude[i+1]
  )
})

write_csv(rewiring_df, file.path(out_dir, "rewiring_between_adjacent_plots.csv"))

# ------------------------------
# 4. bipartite网络指标 + r2dtable零模型
# ------------------------------
calc_network_metrics <- function(mat) {
  cwm <- networklevel(mat,
                      index = c("weighted NODF", "H2", "modularity"),
                      weighted = TRUE,
                      ISAmethod = "DormannStrauss")
  tibble(
    nestedness_wNODF = unname(cwm["weighted NODF"]),
    H2 = unname(cwm["H2"]),
    modularity = unname(cwm["modularity"])
  )
}

get_null_stats <- function(mat, n = 999) {
  obs <- calc_network_metrics(mat)

  null_mets <- map_dfr(1:n, function(i) {
    mnull <- r2dtable(1, rowSums(mat), colSums(mat))[[1]]
    calc_network_metrics(mnull)
  })

  tibble(
    obs_nestedness = obs$nestedness_wNODF,
    obs_H2 = obs$H2,
    obs_modularity = obs$modularity,
    z_nestedness = (obs$nestedness_wNODF - mean(null_mets$nestedness_wNODF, na.rm = TRUE)) / sd(null_mets$nestedness_wNODF, na.rm = TRUE),
    z_H2 = (obs$H2 - mean(null_mets$H2, na.rm = TRUE)) / sd(null_mets$H2, na.rm = TRUE),
    z_modularity = (obs$modularity - mean(null_mets$modularity, na.rm = TRUE)) / sd(null_mets$modularity, na.rm = TRUE),
    p_nestedness = mean(null_mets$nestedness_wNODF >= obs$nestedness_wNODF, na.rm = TRUE),
    p_H2 = mean(null_mets$H2 >= obs$H2, na.rm = TRUE),
    p_modularity = mean(null_mets$modularity >= obs$modularity, na.rm = TRUE)
  )
}

network_metrics <- plot_list %>%
  mutate(
    obs_metrics = map(matrix, calc_network_metrics),
    null_metrics = map(matrix, ~get_null_stats(.x, n = n_null))
  ) %>%
  unnest(obs_metrics) %>%
  unnest(null_metrics)

write_csv(network_metrics, file.path(out_dir, "network_bipartite_metrics_with_null.csv"))

# 海拔趋势检验
trend_models <- list(
  modularity_lm = lm(modularity ~ altitude, data = network_metrics),
  H2_lm = lm(H2 ~ altitude, data = network_metrics)
)

trend_summary <- bind_rows(
  tidy(trend_models$modularity_lm) %>% mutate(model = "modularity~altitude"),
  tidy(trend_models$H2_lm) %>% mutate(model = "H2~altitude")
)
write_csv(trend_summary, file.path(out_dir, "network_trend_lm_summary.csv"))

# ------------------------------
# 5. bmotif: motif频次 + 节点频次
# ------------------------------
calc_bmotif_features <- function(mat, plot_id) {
  bm <- bmotif::mcount(mat, normalise = FALSE, six_node = FALSE)
  # 节点角色频次
  # level = "both" -> 返回两侧节点(植物与AMF)在各位置的频次
  pos <- bmotif::positions(mat, level = "both", six_node = FALSE)

  motif_tbl <- as_tibble(bm) %>%
    pivot_longer(cols = everything(), names_to = "motif_id", values_to = "freq") %>%
    mutate(plot_id = plot_id)

  pos_tbl <- as_tibble(pos, rownames = "species") %>%
    pivot_longer(cols = -species, names_to = "position", values_to = "freq") %>%
    mutate(plot_id = plot_id)

  list(motif = motif_tbl, position = pos_tbl)
}

bmotif_res <- map2(plot_list$matrix, plot_list$plot_id, calc_bmotif_features)

motif_freq <- map_dfr(bmotif_res, "motif") %>%
  left_join(plot_list %>% select(plot_id, altitude), by = "plot_id")

position_freq <- map_dfr(bmotif_res, "position") %>%
  left_join(plot_list %>% select(plot_id, altitude), by = "plot_id")

write_csv(motif_freq, file.path(out_dir, "motif_frequency_by_plot.csv"))
write_csv(position_freq, file.path(out_dir, "node_position_frequency_by_plot.csv"))

# ------------------------------
# 6. 植物嵌套贡献/特化贡献 vs motif节点频次 回归
# ------------------------------
# 计算植物层面的贡献: specieslevel
calc_species_contrib <- function(mat, plot_id, altitude) {
  sp <- specieslevel(mat,
                     index = c("nestedrank", "d"),
                     level = "lower")

  tibble(
    species = rownames(sp),
    nested_contribution = sp[, "nestedrank"],
    specialization_contribution = sp[, "d"],
    plot_id = plot_id,
    altitude = altitude
  )
}

species_contrib <- pmap_dfr(
  list(plot_list$matrix, plot_list$plot_id, plot_list$altitude),
  calc_species_contrib
)

# 从position_freq中筛植物节点（按名称是否出现在植物行名判断）
plant_names <- unique(raw_df$plant)
plant_pos <- position_freq %>% filter(species %in% plant_names)

plant_pos_sum <- plant_pos %>%
  group_by(plot_id, altitude, species) %>%
  summarise(motif_node_freq_sum = sum(freq, na.rm = TRUE), .groups = "drop")

reg_df <- species_contrib %>%
  left_join(plant_pos_sum, by = c("plot_id", "altitude", "species"))

lm_nested <- lm(nested_contribution ~ motif_node_freq_sum, data = reg_df)
lm_spec <- lm(specialization_contribution ~ motif_node_freq_sum, data = reg_df)

reg_summary <- bind_rows(
  tidy(lm_nested) %>% mutate(model = "nested_contribution ~ motif_node_freq_sum"),
  tidy(lm_spec) %>% mutate(model = "specialization_contribution ~ motif_node_freq_sum")
)

write_csv(reg_df, file.path(out_dir, "plant_contribution_vs_motif_nodefreq.csv"))
write_csv(reg_summary, file.path(out_dir, "regression_plant_contribution_motif.csv"))

# ------------------------------
# 7. motif频次相对零模型百分位 + jackknife关键AMF
# ------------------------------
motif_percentile_vs_null <- function(mat, n = 999, max_motif = 17) {
  obs <- bmotif::mcount(mat, normalise = FALSE, six_node = FALSE)
  obs_vec <- as.numeric(obs)

  null_mat <- replicate(n, {
    mnull <- r2dtable(1, rowSums(mat), colSums(mat))[[1]]
    as.numeric(bmotif::mcount(mnull, normalise = FALSE, six_node = FALSE))
  })

  motif_ids <- paste0("motif_", seq_len(min(length(obs_vec), max_motif)))

  tibble(
    motif_id = motif_ids,
    obs = obs_vec[seq_along(motif_ids)],
    percentile = map_dbl(seq_along(motif_ids), ~ mean(null_mat[.x, ] <= obs_vec[.x], na.rm = TRUE) * 100)
  )
}

motif_percentile_all <- map2_dfr(plot_list$matrix, plot_list$plot_id, function(mat, pid) {
  motif_percentile_vs_null(mat, n = n_null, max_motif = n_jackknife_motifs) %>%
    mutate(plot_id = pid)
}) %>%
  left_join(plot_list %>% select(plot_id, altitude), by = "plot_id")

write_csv(motif_percentile_all, file.path(out_dir, "motif_percentile_vs_null.csv"))

# jackknife: 逐一移除每个AMF，观察motif百分位变化
jackknife_key_amf <- function(mat, n = 199, max_motif = 17) {
  amfs <- colnames(mat)
  base_pct <- motif_percentile_vs_null(mat, n = n, max_motif = max_motif) %>%
    select(motif_id, base_percentile = percentile)

  map_dfr(amfs, function(a) {
    sub_mat <- mat[, setdiff(colnames(mat), a), drop = FALSE]
    # 保证至少二维
    if (ncol(sub_mat) < 1 || nrow(sub_mat) < 1) {
      return(tibble(amf_asv = a, motif_id = NA_character_, delta_percentile = NA_real_))
    }
    sub_pct <- motif_percentile_vs_null(sub_mat, n = n, max_motif = max_motif)
    base_pct %>%
      left_join(sub_pct %>% select(motif_id, percentile), by = "motif_id") %>%
      mutate(
        amf_asv = a,
        delta_percentile = percentile - base_percentile
      ) %>%
      select(amf_asv, motif_id, delta_percentile)
  })
}

jackknife_all <- map2_dfr(plot_list$matrix, plot_list$plot_id, function(mat, pid) {
  jackknife_key_amf(mat, n = 199, max_motif = n_jackknife_motifs) %>%
    mutate(plot_id = pid)
}) %>%
  left_join(plot_list %>% select(plot_id, altitude), by = "plot_id")

# 关键AMF定义: 平均绝对影响值最大的前5%
key_amf <- jackknife_all %>%
  group_by(plot_id, altitude, amf_asv) %>%
  summarise(mean_abs_delta = mean(abs(delta_percentile), na.rm = TRUE), .groups = "drop") %>%
  group_by(plot_id) %>%
  mutate(threshold = quantile(mean_abs_delta, 0.95, na.rm = TRUE),
         is_key = mean_abs_delta >= threshold) %>%
  ungroup()

write_csv(jackknife_all, file.path(out_dir, "jackknife_motif_percentile_delta_by_amf.csv"))
write_csv(key_amf, file.path(out_dir, "key_amf_by_jackknife.csv"))

# ------------------------------
# 8. 结果可视化（示例）
# ------------------------------
p1 <- ggplot(network_metrics, aes(altitude, modularity)) +
  geom_point(size = 2) + geom_smooth(method = "lm", se = TRUE) +
  theme_bw() + labs(x = "Altitude", y = "Modularity")

ggsave(file.path(out_dir, "modularity_vs_altitude.png"), p1, width = 6, height = 4, dpi = 300)

p2 <- ggplot(network_metrics, aes(altitude, H2)) +
  geom_point(size = 2) + geom_smooth(method = "lm", se = TRUE) +
  theme_bw() + labs(x = "Altitude", y = "H2 specialization")

ggsave(file.path(out_dir, "H2_vs_altitude.png"), p2, width = 6, height = 4, dpi = 300)

message("分析完成。结果已输出至: ", normalizePath(out_dir))
