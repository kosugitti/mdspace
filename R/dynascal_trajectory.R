# DYNASCAL の軌道(原版 TRAJEC・TRAJSS・RKM4RD)(内部関数) ------------------------------
# 座標は内部の尺度(特異点を探す円板の半径 R = 8．原版の作図装置の cm と同じ枠)

# 場の 2 成分を 1 点で評価する(x 方向・y 方向の基底を 2 成分で使い回す)
.dyn_field_at <- function(sx, sy, x, y) {
  ord <- sx$degree + 1
  bx <- splines::splineDesign(sx$kx, x, ord = ord, outer.ok = TRUE)
  by <- splines::splineDesign(sx$ky, y, ord = ord, outer.ok = TRUE)
  c(sum((bx %*% sx$coef) * by), sum((bx %*% sy$coef) * by))
}

# 原版 RKM4RD: 5 段のルンゲ＝クッタ＝マーソン型(誤差の見積もりつき・刻みの自動調整)
# y0: 出発点，h: 最初の刻み(負なら時間を逆に)，xend: 積分の終わり，R: 枠 |x|,|y| <= R，
# others: 近づいたら止める特異点(2 列の行列)，eps: 相対誤差の許容，nstep: 刻みの上限，
# near: 特異点に近いとみなす距離(x・y とも)
# 返り値: 通った点(2 列の行列)
.dyn_rkm <- function(sx, sy, y0, h, xend, R, others, eps = 1e-4, nstep = 900L,
                     near = 0.1) {
  B <- matrix(c(4 / 15, 0, 0, 0, 0,
                0.1, 0.3, 0, 0, 0,
                0.103515625, 0.205078125, -0.05859375, 0, 0,
                0.109375, 0.234375, 0.15625, 0, 0,
                0.015625, 0.205078125, -0.791015625, 0.5625, 0.6328125), 5, 5)
  C <- c(-0.25, 0, -2.70061728395061728, 2.37037037037037037, 0, 1.58024691358024691)
  D <- c(0.0625, 0, 0.0578703703703703704, -0.222222222222222222, 0.25,
         -0.148148148148148148)
  out <- matrix(NA_real_, nstep + 1L, 2)
  out[1, ] <- y0
  inside <- function(p) all(abs(p) <= R)
  x <- 0; z <- y0; tt <- 0
  ymax <- pmax(abs(y0), 1)
  del <- max(abs(xend), 1) * 1e-8
  if (abs(xend - x) < abs(h)) h <- xend - x
  k <- 1L
  done <- FALSE
  for (istep in seq_len(nstep)) {
    if (!inside(z)) break
    dy <- matrix(0, 2, 6)
    dy[, 1] <- .dyn_field_at(sx, sy, z[1], z[2])
    for (nh in 1:20) {
      hsv <- h
      for (j in 1:5) {
        y <- z + h * drop(dy[, 1:j, drop = FALSE] %*% B[1:j, j])
        if (!inside(y)) return(out[seq_len(k), , drop = FALSE])
        dy[, j + 1] <- .dyn_field_at(sx, sy, y[1], y[2])
      }
      err <- h * drop(dy %*% D)
      rmax <- max(abs(err / (ymax * eps)), 1e-8)
      if (rmax < 1 || nh == 20) break
      h <- min(rmax^(-0.25), 0.9) * h
      z <- err * ((h / hsv)^4 - tt) + z
    }
    z <- h * drop(dy %*% C) + z
    x <- x + h
    tt <- 1
    if (rmax < 0.3) h <- min(rmax^(-0.25), 2) * h
    if (abs(xend - x) < abs(h)) h <- xend - x
    y <- z - err
    ymax <- pmax(abs(y), ymax)
    z <- err * ((h / hsv)^4 - tt) + z
    if (abs(xend - x) < del) {
      k <- k + 1L
      out[k, ] <- y
      break
    }
    # ほかの特異点に近づいたら，その点を含めずに止める(原版どおり)
    if (nrow(others) && any(abs(others[, 1] - y[1]) < near & abs(others[, 2] - y[2]) < near)) {
      break
    }
    k <- k + 1L
    out[k, ] <- y
    done <- istep == nstep
  }
  # 刻みの上限に達したときは最後の点を落とす(原版 KTRA = MSTEP)
  if (done) k <- k - 1L
  out[seq_len(k), , drop = FALSE]
}

# 1 時点ぶんの軌道．鞍点があれば各鞍点から 4 本(不安定な固有ベクトルの向きに時間を進めて 2 本，
# 安定な固有ベクトルの向きに時間を戻して 2 本＝分離線)．鞍点がなければ，らせん型の吸い込み・
# 湧き出しから 1 本ずつ(吸い込みは時間を戻し，湧き出しは進める)．原版 TRAJEC・TRAJSS・PLTFLD
# pts: .dyn_step2_fixed() の特異点の表(内部の尺度)
.dyn_trajectories <- function(sx, sy, pts, R, epsn = 0.1, tstep = 0.2, tend = 20000,
                              nstep = 900L) {
  res <- list()
  if (!nrow(pts)) return(res)
  P <- cbind(pts$x, pts$y)
  saddle <- which(pts$type == "saddle")
  add <- function(i, start, sgn, kind) {
    tr <- .dyn_rkm(sx, sy, start, sgn * tstep, sgn * tend, R, P[-i, , drop = FALSE],
                   nstep = nstep)
    res[[length(res) + 1L]] <<- list(from = i, kind = kind, path = tr)
  }
  if (length(saddle)) {
    for (i in saddle) {
      J <- matrix(c(pts$dfx_dx[i], pts$dfy_dx[i], pts$dfx_dy[i], pts$dfy_dy[i]), 2, 2)
      e <- eigen(J)
      v <- Re(e$vectors)
      # 向きは原版と同じく第 1 成分を正に(0 なら第 2 成分を正に)
      for (m in 1:2) {
        if (v[1, m] < 0 || (v[1, m] == 0 && v[2, m] < 0)) v[, m] <- -v[, m]
      }
      up <- which.max(Re(e$values)); dn <- which.min(Re(e$values))
      add(i, P[i, ] + epsn * v[, up], 1, "unstable")
      add(i, P[i, ] - epsn * v[, up], 1, "unstable")
      add(i, P[i, ] + epsn * v[, dn], -1, "stable")
      add(i, P[i, ] - epsn * v[, dn], -1, "stable")
    }
  } else {
    for (i in which(pts$type %in% c("stable_focus", "unstable_focus"))) {
      sgn <- if (pts$type[i] == "stable_focus") -1 else 1
      add(i, P[i, ] + c(0, epsn), sgn, if (sgn < 0) "stable" else "unstable")
    }
  }
  res
}
