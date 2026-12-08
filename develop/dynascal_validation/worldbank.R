# DYNASCAL の検証(実データ 2): 世界銀行の開発指標で国が動く平面 ------------------------------
# データ: World Bank, World Development Indicators(CC BY 4.0)．API から 2026-12-08 に取得
#   (data/wb_*.json)．指標は平均寿命・合計特殊出生率・乳児死亡率・都市人口の割合・
#   1 人あたり GDP(購買力平価・2021 年価格)，1990〜2020 年の 5 年おき 7 時点
# 布置: 全年をまとめて標準化し主成分分析にかけ，第 1・第 2 主成分の得点を年ごとの布置とする
#   (軸を全年で共通にするので procrustes = FALSE)
# 確かめること: (1) 布置の誤差の大きさ(時間のスプラインの残差)を人工データの誤差の軸に置く
#   (2) 時間の節点・場の節点を変えたときに特異点が残るか
pacman::p_load(tidyverse, jsonlite)

here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
devtools::load_all(here, quiet = TRUE)
source(file.path(here, "develop/dynascal_validation/evaluate.R"))   # in_hull
dd <- file.path(here, "develop/dynascal_validation/data")

# データの読み込み ------------------------------------------------------------------------
countries <- jsonlite::fromJSON(file.path(dd, "wb_countries.json"))[[2]] %>%
  dplyr::filter(region$id != "NA") %>%                    # 地域などの集計を除く
  dplyr::transmute(iso3 = id, name, region = region$value)
inds <- c(life = "SP.DYN.LE00.IN", fert = "SP.DYN.TFRT.IN", imr = "SP.DYN.IMRT.IN",
          urban = "SP.URB.TOTL.IN.ZS", gdp = "NY.GDP.PCAP.PP.KD")
read_ind <- function(code, nm) {
  x <- jsonlite::fromJSON(file.path(dd, paste0("wb_", code, ".json")))[[2]]
  tibble::tibble(iso3 = x$countryiso3code, year = as.integer(x$date), var = nm, value = x$value)
}
years <- seq(1990, 2020, by = 5)
wb <- purrr::imap_dfr(inds, read_ind) %>%
  dplyr::filter(year %in% years, iso3 %in% countries$iso3, !is.na(value)) %>%
  tidyr::pivot_wider(names_from = var, values_from = value) %>%
  tidyr::drop_na() %>%
  dplyr::group_by(iso3) %>% dplyr::filter(dplyr::n() == length(years)) %>% dplyr::ungroup() %>%
  dplyr::mutate(fert = log(fert), imr = log(imr), gdp = log(gdp))   # 比の指標は対数

# 主成分の布置(全年で共通の軸) ---------------------------------------------------------------
Z <- scale(as.matrix(wb[, names(inds)]))
pc <- stats::prcomp(Z)
wb <- wb %>% dplyr::mutate(PC1 = pc$x[, 1], PC2 = pc$x[, 2])
iso <- sort(unique(wb$iso3))
conf <- lapply(years, function(y) {
  m <- wb %>% dplyr::filter(year == y) %>% dplyr::arrange(iso3)
  matrix(c(m$PC1, m$PC2), ncol = 2, dimnames = list(m$iso3, c("PC1", "PC2")))
})

# 布置の誤差の目安: 時間のスプラインの残差の SD を全体の RMS で割る ----------------------------------
# (人工データの noise と同じ尺度．ただし実際の動きの曲がりも残差に入るので上限の目安)
rel_noise <- function(conf, tt, knots, procrustes = FALSE) {
  if (procrustes) conf <- .dyn_procrustes(conf, shift = TRUE, dilation = FALSE)
  nz <- .dyn_normalize(conf)$conf
  ts <- .dyn_time_spline(nz, tt, knots = knots)
  X <- simplify2array(nz)
  sqrt(mean((X - ts$pos)^2) * 2)    # 2 次元ぶん(人工データは各座標に noise * RMS)
}

# 当てはめと感度 ------------------------------------------------------------------------
run_settings <- function(conf, tt, settings, procrustes = FALSE) {
  purrr::pmap_dfr(settings, function(knots, knots_field, moving) {
    fit <- dynascal_mds(conf, tt, procrustes = procrustes, knots = knots,
                        knots_field = knots_field, moving = moving, trajectories = FALSE)
    S <- fit$singularities
    S$hull <- unlist(lapply(seq_along(fit$times), function(l) {
      j <- which(S$time == fit$times[l]); in_hull(fit$positions[, , l], S$x[j], S$y[j])
    }))
    Sh <- S[S$hull, ]
    tibble::tibble(knots, knots_field, moving, ok = sum(fit$index_check$status == "ok"),
                   in_hull = nrow(Sh) / length(tt), saddle = sum(Sh$type == "saddle") / length(tt),
                   stable = sum(grepl("^stable", Sh$type)) / length(tt),
                   unstable = sum(grepl("^unstable", Sh$type)) / length(tt))
  })
}
settings <- tidyr::expand_grid(knots = c(2, 3, 4), knots_field = c(4, 6), moving = FALSE)
wb_noise <- sapply(c(2, 4), function(k) rel_noise(conf, years, k))
wb_sens <- run_settings(conf, years, settings)

# 節点 2 の当てはめ(図と特異点の表) ------------------------------------------------------------
fit_wb <- dynascal_mds(conf, years, procrustes = FALSE, knots = 2)
