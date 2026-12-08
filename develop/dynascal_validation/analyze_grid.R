# DYNASCAL の検証: 反復シミュレーションの集計 ----------------------------------------------
# run_grid.R の結果(grid_results.rds)を条件ごとに平均して表と図にする
pacman::p_load(tidyverse)

here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace/develop/dynascal_validation"
g <- readRDS(file.path(here, "grid_results.rds"))

# 失敗した当てはめ ------------------------------------------------------------------
errors <- g$summary %>% dplyr::filter(!is.na(error)) %>% dplyr::count(system, noise, n, knots, error)

# 条件ごとの平均 --------------------------------------------------------------------
tab <- g$summary %>%
  dplyr::filter(is.na(error)) %>%
  dplyr::group_by(system, noise, n, knots) %>%
  dplyr::summarise(recall = mean(recall), recall_hull = mean(recall_hull, na.rm = TRUE),
                   type_coarse = mean(type_coarse, na.rm = TRUE),
                   J_err = stats::median(med_J_err, na.rm = TRUE),
                   spurious = mean(spurious_per_time),
                   spurious_hull = mean(spurious_hull_per_time),
                   status_ok = mean(status_ok), .groups = "drop")

# 端の時点とそれ以外 ------------------------------------------------------------------
by_end <- g$points %>%
  dplyr::mutate(end = time %in% range(time)) %>%
  dplyr::group_by(system, noise, knots, end) %>%
  dplyr::summarise(recall = mean(found), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = end, values_from = recall, names_prefix = "end_")

# 図: 誤差と見つかる割合・余分な点 ----------------------------------------------------------
long <- tab %>%
  dplyr::select(system, noise, n, knots, recall, spurious_hull) %>%
  tidyr::pivot_longer(c(recall, spurious_hull), names_to = "measure") %>%
  dplyr::mutate(measure = dplyr::recode(measure, recall = "真の特異点が見つかる割合",
                                        spurious_hull = "凸包の中の余分な点(1 時点あたり)"),
                knots = factor(knots), n = factor(n))
fig <- ggplot2::ggplot(long, ggplot2::aes(noise, value, colour = n, linetype = knots)) +
  ggplot2::geom_line() + ggplot2::geom_point(size = 0.8) +
  ggplot2::facet_grid(measure ~ system, scales = "free_y") +
  ggplot2::labs(x = "位置の誤差(全体の RMS に対する比)", y = NULL,
                colour = "人数", linetype = "時間の節点") +
  ggplot2::theme_bw(base_family = "HiraKakuProN-W3")
ggplot2::ggsave(file.path(here, "grid_summary.png"), fig, width = 13, height = 5.5, dpi = 120)
