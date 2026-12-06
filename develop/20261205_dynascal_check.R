# DYNASCAL の R 版を原版(倍精度でビルドしたデバッグ版)の中間値と照合する
# 使い方: Rscript develop/20261205_dynascal_check.R <原版の出力のあるフォルダ>
#   フォルダには inputs.rds と out_<case>_d/fort.90〜94 がある
#   (作り方は develop/dynascal_fortran/ と設計メモ_DYNASCAL_20261205.md)
source("develop/dynascal_port.R")

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args)) args[1] else "/private/tmp/claude-501/s/699210926545/scratchpad/dynascal"
inp <- readRDS(file.path(base, "inputs.rds"))

read_fort <- function(case, unit) {
  f <- file.path(base, sprintf("out_%s_d/fort.%d", case, unit))
  read.table(f, skip = if (unit == 90) 1 else 0)
}
maxdiff <- function(a, b) max(abs(a - b))

# fort.94 を時点ごと・試行ごとに読む
read_f94 <- function(case) {
  ln <- readLines(file.path(base, sprintf("out_%s_d/fort.94", case)))
  out <- list(); cur <- NULL; l <- NA
  for (x in ln) {
    w <- scan(text = x, what = "", quiet = TRUE)
    if (w[1] == "PAT") {
      l <- as.integer(w[2])
      cur <- list(itrial = as.integer(w[3]), pts = matrix(0, 0, 6), rot = NA, alg = NA)
    } else if (w[1] == "ROT") cur$rot <- as.integer(w[2])
    else if (w[1] == "ALG") {
      cur$alg <- as.integer(w[2])
      out[[l]] <- c(if (length(out) >= l) out[[l]] else list(), list(cur))
    } else cur$pts <- rbind(cur$pts, as.numeric(w[1:6]))
  }
  out
}

check_case <- function(case, procrustes, shift, moving) {
  # 原版の入力カードは小数 7 桁(F12.7)なので同じく丸める
  conf <- lapply(inp[[case]]$conf, round, 7); tt <- inp[[case]]$tt
  N <- nrow(conf[[1]]); M <- length(conf)
  # ---- 0a・0b ----
  pre <- conf
  if (procrustes) pre <- .dyn_procrustes(pre, shift = shift)
  if (moving) pre <- .dyn_moving_average(pre, tt)
  f90 <- read_fort(case, 90)               # L, I, XD, YD
  r0 <- do.call(rbind, lapply(seq_len(M), function(l) pre[[l]]))
  d0 <- maxdiff(r0, as.matrix(f90[, 3:4]))
  # ---- 1a ----
  ts <- .dyn_time_spline(pre, tt, knots = 4, degree = 3)
  f91 <- read_fort(case, 91)               # L, I, XC, YC, DX, DY(I 外側・L 内側)
  idx <- cbind(f91[, 2], f91[, 1])
  d1p <- maxdiff(cbind(ts$pos[cbind(idx[, 1], 1, idx[, 2])], ts$pos[cbind(idx[, 1], 2, idx[, 2])]),
                 as.matrix(f91[, 3:4]))
  d1v <- maxdiff(cbind(ts$vel[cbind(idx[, 1], 1, idx[, 2])], ts$vel[cbind(idx[, 1], 2, idx[, 2])]),
                 as.matrix(f91[, 5:6]))
  # ---- 1b: 格子への補間(作図装置の座標＝データ / USERX，格子は -XRUE..XRUE の 20 x 20) ----
  userx <- 8 / 16; xrue <- 8
  f92 <- read_fort(case, 92)               # L, I, J, PLX, PLY, LDOM
  f93 <- read_fort(case, 93)               # L, I, J, PLXR, PLYR
  mesh <- seq(-xrue, xrue, length.out = 20)
  d1b <- 0; dom <- 0; d1c <- 0
  st <- .dyn_new_state(); f94 <- read_f94(case); d2 <- 0; s2 <- 0L
  for (l in seq_len(M)) {
    px <- ts$pos[, 1, l] / userx; py <- ts$pos[, 2, l] / userx
    gx <- .dyn_tripck(px, py, ts$vel[, 1, l], 1L, -xrue, -xrue, xrue, xrue, 20, 20)
    gy <- .dyn_tripck(px, py, ts$vel[, 2, l], 1L, -xrue, -xrue, xrue, xrue, 20, 20)
    fl <- f92[f92[, 1] == l, ]
    ij <- as.matrix(fl[, 2:3])
    d1b <- max(d1b, maxdiff(gx$P[ij], fl[, 4]), maxdiff(gy$P[ij], fl[, 5]))
    dom <- dom + sum(gx$IDOM[ij] != fl[, 6])
    # ---- 1c: テンソル積スプライン(節点 6 x 6，3 次) ----
    sx <- .dyn_grid_spline(gx$P, gx$IDOM, mesh, mesh, -xrue, xrue, 6, 6)
    sy <- .dyn_grid_spline(gy$P, gy$IDOM, mesh, mesh, -xrue, xrue, 6, 6)
    fl3 <- f93[f93[, 1] == l, ]
    d1c <- max(d1c, maxdiff(sx$fitted[ij], fl3[, 4]), maxdiff(sy$fitted[ij], fl3[, 5]))
    # ---- 2: 特異点(原版の動きを再現する版) ----
    r2 <- .dyn_step2_compat(st, sx, sy, mesh, xrue)
    ref <- f94[[l]]
    logs <- Filter(function(z) !is.null(z$nalg), r2$log)
    if (length(logs) != length(ref)) { s2 <- s2 + 1L; next }
    for (q in seq_along(ref)) {
      a <- logs[[q]]; b <- ref[[q]]
      if (a$itrial != b$itrial || length(a$x) != nrow(b$pts) || a$nalg != b$alg ||
          (!is.na(b$rot) && a$nrot != b$rot)) { s2 <- s2 + 1L; next }
      d2 <- max(d2, maxdiff(cbind(a$x, a$y, a$d[, 1:4, drop = FALSE]), b$pts))
    }
  }
  data.frame(case = case, step0_conf = d0, step1_pos = d1p, step1_vel = d1v,
             step1b_grid = d1b, step1b_idom_mismatch = dom, step1c_smooth = d1c,
             step2_sing = d2, step2_mismatch = s2)
}

# ---- 2 だけの照合: 原版の平滑後の格子(fort.93)から係数を逆算して渡す ----
# ニュートン法は行列式が 0 に近い所を何十回も行き来することがあり，前の段の
# 1e-7 程度の丸めの差で収束と発散が入れ替わる(Duffing の時点 8)．
# ロジックの照合は原版の場そのものを使って行う
check_step2_only <- function(case, M) {
  mesh <- seq(-8, 8, length.out = 20)
  f93 <- read_fort(case, 93); f94 <- read_f94(case)
  kx <- .dyn_knots(-8, 8, 6, 3)
  B <- splines::splineDesign(kx, mesh, ord = 4, outer.ok = TRUE)
  Bp <- solve(crossprod(B), t(B))
  st <- .dyn_new_state(); bad <- 0L; dmax <- 0
  for (l in seq_len(M)) {
    fl <- f93[f93[, 1] == l, ]
    FX <- matrix(0, 20, 20); FY <- FX
    FX[as.matrix(fl[, 2:3])] <- fl[, 4]; FY[as.matrix(fl[, 2:3])] <- fl[, 5]
    mk <- function(Fm) list(coef = Bp %*% Fm %*% t(Bp), kx = kx, ky = kx, degree = 3, fitted = Fm)
    r2 <- .dyn_step2_compat(st, mk(FX), mk(FY), mesh, 8)
    logs <- Filter(function(z) !is.null(z$nalg), r2$log); ref <- f94[[l]]
    if (length(logs) != length(ref)) { bad <- bad + 1L; next }
    for (q in seq_along(ref)) {
      a <- logs[[q]]; b <- ref[[q]]
      if (a$itrial != b$itrial || length(a$x) != nrow(b$pts) || a$nalg != b$alg ||
          (!is.na(b$rot) && a$nrot != b$rot)) { bad <- bad + 1L; next }
      dmax <- max(dmax, maxdiff(cbind(a$x, a$y, a$d[, 1:4, drop = FALSE]), b$pts))
    }
  }
  data.frame(case = case, step2_only_sing = dmax, step2_only_mismatch = bad)
}

res <- rbind(
  check_case("spiral", procrustes = FALSE, shift = FALSE, moving = FALSE),
  check_case("duffing", procrustes = TRUE, shift = TRUE, moving = TRUE)
)
print(res, digits = 3)
print(rbind(check_step2_only("spiral", 7), check_step2_only("duffing", 9)), digits = 3)
