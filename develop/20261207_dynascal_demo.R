# DYNASCAL(千野・中川)の直した版を動かして目で見るためのデモ
# RStudio でプロジェクトのフォルダ(mdspace)を作業ディレクトリにして上から順に実行する
# 図: 時点ごとに，推定したベクトル場の向き(灰の矢印．長さはそろえてある)・
#     人の位置と速度(青の矢印．長さは速さに比例)・
#     特異点(記号は下の凡例)・特異点を探す円板(点線)

# ==== 準備 ====
source("develop/dynascal_port.R")                    # 移植した関数(.dyn_fit など)
source("develop/dynascal_fortran/make_input.R")      # 人工データ(make_spiral・make_duffing)

# ==== 図を描く関数 ====
# 特異点の記号と色(安定 = 青・不安定 = 赤・鞍点 = 黒・退化 = 灰)
.demo_sym <- data.frame(
  type = c("saddle", "stable_focus", "stable_node", "stable_degenerate_node",
           "unstable_focus", "unstable_node", "unstable_degenerate_node", "center", "degenerate"),
  pch  = c(4, 16, 15, 15, 1, 0, 0, 5, 8),
  col  = c("black", "blue", "blue", "blue", "red", "red", "red", "darkgreen", "gray40")
)

# f: .dyn_fit() の結果，l: 時点の番号，ngrid: 場の矢印を描く格子の細かさ
plot_dynascal_time <- function(f, l, ngrid = 15, labels = FALSE) {
  st <- f$steps[[l]]; r <- f$radius; s <- f$internal
  lim <- c(-r, r) * 1.05
  plot(NA, xlim = lim, ylim = lim, asp = 1, xlab = "", ylab = "",
       main = sprintf("t = %.2f (回転数 %d・代数和 %d・%s)", st$time, st$nrot, st$nalg, st$status))
  # 推定したベクトル場(内部の尺度で評価して規格化した座標へ戻す)
  g <- seq(-r, r, length.out = ngrid)
  gp <- expand.grid(x = g, y = g)
  vx <- .dyn_spline_eval(st$sx, gp$x * s, gp$y * s) / s
  vy <- .dyn_spline_eval(st$sy, gp$x * s, gp$y * s) / s
  # 凸包の外の外挿では値が非常に大きくなるので，場は向きだけを同じ長さで描く
  h <- 0.4 * diff(g[1:2]); vn <- sqrt(vx^2 + vy^2)
  arrows(gp$x, gp$y, gp$x + h * vx / vn, gp$y + h * vy / vn, length = 0.03, col = "gray60")
  # 特異点を探す円板
  th <- seq(0, 2 * pi, length.out = 200)
  lines(r * cos(th), r * sin(th), lty = 3)
  # 人の位置(時間のスプラインの平滑値)と速度
  px <- f$pos[, 1, l]; py <- f$pos[, 2, l]
  k <- 0.25 * r / max(sqrt(f$vel[, 1, ]^2 + f$vel[, 2, ]^2))   # 全時点でいちばん速い人を半径の 1/4 に
  arrows(px, py, px + k * f$vel[, 1, l], py + k * f$vel[, 2, l], length = 0.04, col = "blue", lwd = 1.5)
  if (labels) text(px, py, seq_along(px), col = "blue", cex = 0.8, font = 2)
  else points(px, py, pch = 20, col = "blue")
  # 特異点
  p <- st$points
  if (nrow(p)) {
    m <- match(p$type, .demo_sym$type)
    points(p$x, p$y, pch = .demo_sym$pch[m], col = .demo_sym$col[m], cex = 2, lwd = 2)
  }
  invisible(NULL)
}

# which: 描く時点の番号(既定は全部)，labels: 人を番号で描く
plot_dynascal <- function(f, ngrid = 15, which = seq_along(f$steps), labels = FALSE) {
  M <- length(which)
  nc <- ceiling(sqrt(M + 1)); nr <- ceiling((M + 1) / nc)
  op <- par(mfrow = c(nr, nc), mar = c(2, 2, 2.5, 1))
  on.exit(par(op))
  for (l in which) plot_dynascal_time(f, l, ngrid, labels)
  plot.new()                                           # 最後のコマに凡例
  legend("center", legend = .demo_sym$type, pch = .demo_sym$pch, col = .demo_sym$col,
         pt.cex = 1.5, pt.lwd = 2, bty = "n", cex = 0.9)
}

# 特異点の一覧を 1 つの表に
table_dynascal <- function(f) {
  do.call(rbind, lapply(f$steps, function(st) {
    if (!nrow(st$points)) return(NULL)
    data.frame(time = st$time, st$points[, c("type", "x", "y", "index", "inside", "trace", "det")])
  }))
}

# ==== 例 1: 線形のらせんの吸い込み(真の場 dx/dt = A x，A = [[-0.3, 1], [-1, -0.3]]) ====
# 期待: 全時点で原点に stable_focus が 1 つ・回転数 1。ヤコビアンは A そのもの
sp <- make_spiral()
fit_sp <- .dyn_fit(sp$conf, sp$tt, procrustes = FALSE)
plot_dynascal(fit_sp)
tab_sp <- table_dynascal(fit_sp)
tab_sp
fit_sp$steps[[4]]$points[, c("dfx_dx", "dfx_dy", "dfy_dx", "dfy_dy")]   # A と比べる

# ==== 例 2: Duffing(dx = y，dy = x - x^3 - 0.5 y．鞍点 1 つと吸い込み 2 つ) ====
# 観測の誤差と時点ごとの回転を足してあり，プロクラステス(重心をそろえる)と移動平均で戻す
# 期待: 中央に saddle，左右に stable_focus(縁には外挿による見かけの点が出ることがある)
du <- make_duffing()
fit_du <- .dyn_fit(du$conf, du$tt, procrustes = TRUE, shift = TRUE, moving = TRUE)
plot_dynascal(fit_du)
tab_du <- table_dynascal(fit_du)
tab_du

# ==== 例 3: 尺度を変えても同じ答えになるか ====
# 布置を 100 倍して平行移動した版と，時点ごとに回転数・特異点の数・位置のずれを比べる
# (ニュートン法は凸包の外の大きな値の近くで 1e-9 ほどの丸めの差に敏感なので，
#  回転数と代数和は同じでも，余分に見つける点が増えることがある)
fit_du100 <- .dyn_fit(lapply(du$conf, function(z) z * 100 + 5), du$tt,
                      procrustes = TRUE, shift = TRUE, moving = TRUE)
compare_fits <- function(a, b) {
  do.call(rbind, lapply(seq_along(a$steps), function(l) {
    pa <- a$steps[[l]]$points; pb <- b$steps[[l]]$points
    dmin <- vapply(seq_len(nrow(pa)), function(i)
      min(sqrt((pb$x - pa$x[i])^2 + (pb$y - pa$y[i])^2)), 0)
    data.frame(time = a$steps[[l]]$time, nrot_a = a$steps[[l]]$nrot, nrot_b = b$steps[[l]]$nrot,
               npoint_a = nrow(pa), npoint_b = nrow(pb), max_shift = max(dmin))
  }))
}
compare_fits(fit_du, fit_du100)

# ==== 例 4: Newcomb の友愛会のデータ(Year 2・17 人・15 週) ====
# Chino & Nakagawa (1990) の適用例と同じデータ(週 0〜15・週 9 は欠け)．
# 各人が他の 16 人を好きな順に 1〜16 と順位づけた行列(行が評定する人)．
# 論文は週ごとに SSA2(Guttman, 1968)を当てて布置を得てから DYNASCAL を当てた．
# ここでは代わりに，順位を対称にした (A + A')/2 に非計量 MDS(MASS::isoMDS)を当てる
# (SSA2 も isoMDS も向きは決まらないので，DYNASCAL のプロクラステスでそろえる)．
# 論文の図 5〜7 は週 0・1・15 の場
newcomb_dir <- "~/Dropbox/Labo/Study：学会発表/日本心理学会/JPA2023TWS_NetworkModeling/Newcomb_Fraternity"
nc_week <- c(0:8, 10:15)
nc_rank <- lapply(1:15, function(w)
  as.matrix(read.csv(file.path(newcomb_dir, sprintf("newfrat%02d.csv", w)), header = FALSE)[, -1]))
nc_mds <- lapply(nc_rank, function(A) MASS::isoMDS((A + t(A)) / 2, k = 2, trace = FALSE))
sapply(nc_mds, function(m) m$stress)                  # 週ごとの stress(%)
fit_nc <- .dyn_fit(lapply(nc_mds, function(m) m$points), nc_week,
                   procrustes = TRUE, shift = TRUE)
plot_dynascal(fit_nc, which = c(1, 2, 15), labels = TRUE)   # 論文の図 5〜7 にあたる週
plot_dynascal(fit_nc, labels = TRUE)                         # 全 15 週
tab_nc <- table_dynascal(fit_nc)
tab_nc

