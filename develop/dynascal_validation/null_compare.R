# DYNASCAL: 動きのないデータとの比較(試作) ----------------------------------------------------
# 観測の布置に当てた DYNASCAL の特異点を，同じ人数・同じ時点数の「動きのないデータ」に当てた
# ときの特異点と比べる．動きのないデータの場は誤差そのもので，その零点が偽の特異点になる
# (11 節: 凸包の中に人数 4〜6 人あたり 1 個・誤差の大きさによらない)
#
# 動きのないデータの作り方(type):
#   "static": 各人を全時点の平均の位置に止め，時間のスプラインの残差と同じ大きさの誤差を足す
#   "permute": 時点の順序を並べ替える(各時点の布置の形は残り，動きのつながりだけが消える)
#
# 比べるもの:
#   全体: 時点ごとの凸包の中の特異点の数(観測と動きのないデータの分布)
#   点ごと: 観測の各特異点の近く(半径 r・規格化した単位)に，動きのないデータでも同じ型
#     (鞍点／安定／不安定)の点が出る割合＝その場所での偽の点の出やすさ
here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
source(file.path(here, "develop/dynascal_validation/evaluate.R"))   # in_hull, coarse_type

# 凸包の中かの印を特異点の表に付ける ----------------------------------------------------------------
.mark_hull <- function(fit) {
  S <- fit$singularities
  S$hull <- unlist(lapply(seq_along(fit$times), function(l) {
    j <- which(S$time == fit$times[l]); in_hull(fit$positions[, , l], S$x[j], S$y[j])
  }))
  S
}

# 動きのないデータを 1 つ作る(conf は回転をそろえたあとの布置のリスト) ------------------------------------
make_null <- function(conf, times, type = c("static", "permute"), knots = 4) {
  type <- match.arg(type)
  if (type == "permute") return(conf[sample.int(length(conf))])
  X <- simplify2array(conf)                              # n x 2 x M
  ts <- .dyn_time_spline(conf, times, knots = knots)
  sd_res <- sqrt(mean((X - ts$pos)^2))                   # 1 座標あたりの残差の SD
  mu <- apply(X, c(1, 2), mean)
  lapply(seq_along(conf), function(l) {
    Z <- mu + matrix(stats::rnorm(length(mu), 0, sd_res), nrow(mu), 2)
    dimnames(Z) <- dimnames(conf[[l]])
    Z
  })
}

# 本体 ---------------------------------------------------------------------------------------
# conf, times と dynascal_mds() の設定(...)を受け取り，観測と B 個の動きのないデータに当てる
dyn_null_compare <- function(conf, times, B = 50, type = "static", r = 0.25,
                             procrustes = TRUE, knots = 4, seed = 1, ...) {
  if (procrustes) conf <- .dyn_procrustes(conf, shift = TRUE, dilation = FALSE)
  obs <- dynascal_mds(conf, times, procrustes = FALSE, knots = knots, trajectories = FALSE, ...)
  S_obs <- .mark_hull(obs)
  S_obs <- S_obs[S_obs$inside & S_obs$hull, ]
  S_obs$coarse <- coarse_type(S_obs$type)
  set.seed(seed)
  hits <- matrix(FALSE, nrow(S_obs), B)                  # 点ごと: 近くに同じ型の偽の点が出たか
  counts <- matrix(NA_integer_, length(times), B)        # 全体: 時点ごとの凸包の中の数
  for (b in seq_len(B)) {
    nc <- make_null(conf, times, type, knots = knots)
    nf <- tryCatch(dynascal_mds(nc, times, procrustes = FALSE, knots = knots,
                                trajectories = FALSE, ...), error = function(e) NULL)
    if (is.null(nf)) next
    S0 <- .mark_hull(nf)
    S0 <- S0[S0$inside & S0$hull, ]
    counts[, b] <- as.vector(table(factor(S0$time, levels = nf$times)))
    # 動きのないデータの規格化の座標 → 観測の規格化の座標
    x0 <- (S0$x * nf$scale + nf$center[1] - obs$center[1]) / obs$scale
    y0 <- (S0$y * nf$scale + nf$center[2] - obs$center[2]) / obs$scale
    c0 <- coarse_type(S0$type)
    for (k in seq_len(nrow(S_obs))) {
      j <- S0$time == S_obs$time[k] & c0 == S_obs$coarse[k]
      hits[k, b] <- any(sqrt((x0[j] - S_obs$x[k])^2 + (y0[j] - S_obs$y[k])^2) <= r)
    }
  }
  ok <- colSums(!is.na(counts)) > 0
  n_obs <- as.vector(table(factor(S_obs$time, levels = obs$times)))
  per_time <- data.frame(time = times, observed = n_obs,
                         null_mean = rowMeans(counts[, ok, drop = FALSE]),
                         null_q05 = apply(counts[, ok, drop = FALSE], 1, stats::quantile, 0.05),
                         # 観測の数が動きのないデータ以下になる割合(小さいほど「動きのないデータより少ない」)
                         p_fewer = (1 + rowSums(counts[, ok, drop = FALSE] <= n_obs)) / (1 + sum(ok)))
  S_obs$null_rate <- rowMeans(hits[, ok, drop = FALSE])
  list(fit = obs, points = S_obs[, c("time", "x", "y", "type", "null_rate")],
       per_time = per_time, B = sum(ok), type = type, r = r)
}
