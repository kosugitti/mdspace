# DYNASCAL(千野・中川)の原版 DYNASCAL.F(1990-08-13 版)を base R に移す試作
# 段ごとに原版の中間値(develop/dynascal_fortran/ の手順で作るデバッグ版)と照合する
# 原版のルーチン名をコメントに残す

# ==== 0a. 逐次の直交プロクラステス(STEP0V・PROCRS) ====
# 時点 l+1 を回転済みの時点 l に合わせる．T = U V'(鏡映も許す＝原版どおり)
# shift: 重心をそろえる(IS70)，dilation: 一様な拡大縮小(IDIL．shift のときだけ効く)
.dyn_procrustes <- function(conf, shift = FALSE, dilation = FALSE) {
  M <- length(conf)
  out <- conf
  for (l in seq_len(M - 1)) {
    B <- out[[l]]; A <- conf[[l + 1]]
    bm <- if (shift) colMeans(B) else c(0, 0)
    am <- if (shift) colMeans(A) else c(0, 0)
    B <- sweep(B, 2, bm); A <- sweep(A, 2, am)
    s <- svd(crossprod(A, B))
    Tm <- s$u %*% t(s$v)
    AT <- A %*% Tm
    dil <- 1
    if (shift && dilation) {
      trv <- sum(A^2)
      if (trv < 1e-6) stop("プロクラステスの拡大率が求まらない")
      dil <- sum(AT * B) / trv
    }
    out[[l + 1]] <- sweep(dil * AT, 2, bm, "+")
  }
  out
}

# ==== 0b. 3 点の移動平均(MOVEAV) ====
# 両端は隣の 3 点(移動平均後)を 2 次式で外へ延ばした値を足して 3 点平均
.dyn_moving_average <- function(conf, tt) {
  M <- length(conf)
  if (M < 4) stop("移動平均には 4 時点以上が要る")
  X <- simplify2array(conf)                  # N x 2 x M
  C <- X
  for (l in 2:(M - 1)) C[, , l] <- (X[, , l - 1] + X[, , l] + X[, , l + 1]) / 3
  lagr <- function(tk, t0) {                 # 3 点のラグランジュ外挿の重み
    vapply(1:3, function(j) prod((t0 - tk[-j]) / (tk[j] - tk[-j])), 0)
  }
  wl <- lagr(tt[2:4], 2 * tt[1] - tt[2])
  wr <- lagr(tt[(M - 3):(M - 1)], 2 * tt[M] - tt[M - 1])
  XL <- wl[1] * C[, , 2] + wl[2] * C[, , 3] + wl[3] * C[, , 4]
  XR <- wr[1] * C[, , M - 3] + wr[2] * C[, , M - 2] + wr[3] * C[, , M - 1]
  C[, , 1] <- (XL + X[, , 1] + X[, , 2]) / 3
  C[, , M] <- (X[, , M - 1] + X[, , M] + XR) / 3
  lapply(seq_len(M), function(l) C[, , l])
}

# ==== 1a. 時間の B スプライン(SPL1D・CFS1A・SFC1A) ====
# 人ごとに x(t)・y(t) を次数 degree の B スプライン(等間隔の節点 knots 個，
# 両端は重複)で最小二乗あてはめ．観測時点の平滑値と時間微分を返す
.dyn_time_spline <- function(conf, tt, knots = 4, degree = 3) {
  ord <- degree + 1
  inner <- seq(tt[1], tt[length(tt)], length.out = knots)
  kv <- c(rep(inner[1], degree), inner, rep(inner[knots], degree))
  B0 <- splines::splineDesign(kv, tt, ord = ord, outer.ok = TRUE)
  B1 <- splines::splineDesign(kv, tt, ord = ord, derivs = rep(1, length(tt)),
                              outer.ok = TRUE)
  if (length(tt) < ncol(B0)) stop("時点の数が時間のスプラインの母数より少ない")
  X <- simplify2array(conf)                  # N x 2 x M
  N <- dim(X)[1]; M <- dim(X)[3]
  pos <- vel <- array(0, c(N, 2, M))
  aic <- matrix(0, N, 2)
  P <- solve(crossprod(B0), t(B0))           # 最小二乗の係数を作る行列
  for (i in seq_len(N)) for (d in 1:2) {
    y <- X[i, d, ]
    cf <- P %*% y
    pos[i, d, ] <- B0 %*% cf
    vel[i, d, ] <- B1 %*% cf
    rss <- sum((y - pos[i, d, ])^2)
    aic[i, d] <- M * log(rss) + 2 * ncol(B0)   # 原版 SPOB1 の AIC
  }
  list(pos = pos, vel = vel, aic = aic)
}

# ==== 1b. 散らばった点から格子への補間(SPL2TR・TRIPCK 1981.11.25 版) ====
# 原版の算術 IF と GOTO の流れをそのまま写す(三角形の選び方が順序と同点の扱いで決まるため)

# ---- TR2IAN: 三角形分割(外周を包んでから内側へ貼る) ----
.dyn_tr2ian <- function(x, y) {
  n <- length(x)
  ip <- integer(n); iptr <- 0L; stk1 <- stk2 <- integer(0)
  ia <- 1L
  for (i in 2:n) {
    e <- x[ia] - x[i]
    if (e > 0 || (e == 0 && y[ia] - y[i] > 0)) ia <- i
  }
  ib <- ia; ip[ia] <- -1L
  xa <- x[ia]; ya <- y[ia]
  # -- 外周(ラベル 88〜180) --
  repeat {
    xb <- x[ib]; yb <- y[ib]
    ii <- which(ip == 0L)[1]
    if (is.na(ii)) break                                   # → 99
    x1 <- x[ii] - xb; y1 <- y[ii] - yb
    if (ii < n) {
      for (j in (ii + 1):n) {
        if (ip[j] != 0L) next
        x2 <- x[j] - xb; y2 <- y[j] - yb
        h <- y1 * x2; d <- x1 * y2 - h
        go160 <- FALSE
        if (abs(h) * 1e-6 >= abs(d) || d == 0) {           # 140
          e <- (x1 - x2) * x1
          if (e > 0) go160 <- TRUE
          else if (e == 0 && (y1 - y2) * y1 > 0) go160 <- TRUE
        } else if (d > 0) go160 <- TRUE
        if (go160) { ii <- j; x1 <- x2; y1 <- y2 }
      }
    }
    h <- (xa - xb) * y1; d <- (ya - yb) * x1 - h           # 165
    if (d > 0 && abs(h) * 1e-6 - d < 0) break              # 170 → 99
    ip[ii] <- ib; ib <- ii                                 # 180
  }
  # -- 三角形を貼る(ラベル 99〜920) --
  tri <- list(); L <- 0L; ii <- ii; dd <- NA_real_
  xb <- x[ib]; yb <- y[ib]
  repeat {
    x1 <- xb - xa; y1 <- ya - yb                           # 888
    L <- L + 1L; h <- 1e11
    for (i in seq_len(n)) {
      if (ip[i] < 0L) next
      d <- (x[i] - xb) * y1 + (y[i] - yb) * x1
      if (d <= 0) next
      rr <- ((x[i] - xa) * (x[i] - xb) + (y[i] - ya) * (y[i] - yb)) / d
      if (!(rr - h - 1e-4 < 0)) next
      take <- (rr - h + 1e-4 <= 0) ||
        ((x[ii] - xa) * (y[i] - ya) - (x[i] - xa) * (y[ii] - ya) < 0)
      if (take) { h <- rr; ii <- i; dd <- d }
    }
    tri[[L]] <- c(ia, ib, ii, dd)
    lab <- if (ip[ii] <= 0L) 500L
           else if (ip[ii] != ia) { if (ip[ib] != ii) 800L else 700L }
           else { if (ip[ib] != ii) 600L else 900L }
    if (lab == 500L) { ip[ii] <- ib; ib <- ii }
    else if (lab == 700L) { ip[ib] <- -1L; ib <- ii }
    else if (lab == 600L) {
      ia <- ii; xa <- x[ia]; ya <- y[ia]; ip[ia] <- -1L
      next
    } else if (lab == 800L) {
      iptr <- iptr + 1L; stk1[iptr] <- ii; stk2[iptr] <- ib
      repeat { jj <- ip[ib]; ip[ib] <- -jj; ib <- jj; if (ib == ii) break }
    } else {                                               # 900
      if (iptr <= 0L) break
      ip[ib] <- -1L; ip[ii] <- -1L
      ia <- stk1[iptr]; ib <- stk2[iptr]; iptr <- iptr - 1L
      xa <- x[ia]; ya <- y[ia]; ii <- ib
      repeat { jj <- -ip[ii]; ip[ii] <- jj; ii <- jj; if (ia == ii) break }
    }
    xb <- x[ib]; yb <- y[ib]                               # 520
  }
  m <- do.call(rbind, tri)
  list(l1 = as.integer(m[, 1]), l2 = as.integer(m[, 2]), l3 = as.integer(m[, 3]),
       d123 = m[, 4])
}

# ---- CHOLFD: 上三角のコレスキーで解く．ピボット p < eps の列 k で止まったら
#      先頭 k-1 列だけで解き直す(LS2XY・DW2LSM の使い方) ----
.dyn_cholfd <- function(A, b, eps = 1e-7) {
  n <- length(b)
  U <- matrix(0, n, n)
  solve_u <- function(k) {
    Uk <- U[seq_len(k), seq_len(k), drop = FALSE]
    backsolve(Uk, forwardsolve(t(Uk), b[seq_len(k)]))
  }
  for (k in seq_len(n)) {
    p <- A[1, 1]
    if (k > 1) {
      U[1, k] <- A[1, k] / U[1, 1]
      if (k > 2) for (j in 2:(k - 1)) {
        U[j, k] <- (A[j, k] - sum(U[seq_len(j - 1), j] * U[seq_len(j - 1), k])) / U[j, j]
      }
      p <- A[k, k] - sum(U[seq_len(k - 1), k]^2)
    }
    if (p < eps) {
      if (k - 1 < 2) stop("局所の最小二乗が解けない(近くの点が足りない)")
      return(c(solve_u(k - 1), rep(0, n - k + 1)))
    }
    U[k, k] <- sqrt(p)
  }
  solve_u(n)
}

# 重み w = exp(-5 r) / r^2(r は id 番目に近い点までの距離で割った距離)
.dyn_w <- function(dd) exp(sqrt(dd) * -5) / dd

# 2 変数の単項式(原版の並び: x, y, x^2, xy, y^2, x^3, x^2y, xy^2, y^3, ...)
.dyn_monomials <- function(xx, yy, deg, intercept) {
  out <- if (intercept) 1 else NULL
  for (d in 1:deg) for (k in 0:d) out <- c(out, xx^(d - k) * yy^k)
  out
}

# ---- DE2RIV・LS2XY: 各データ点の偏微分を近くの点の重みつき最小二乗で ----
.dyn_de2riv <- function(x, y, z, kdiff) {
  jjj <- kdiff + 1L
  id <- (jjj + 3L) * jjj %/% 2L
  n <- length(x)
  m <- min(id + jjj + 2L, n - 1L)
  F <- matrix(0, n, 9)
  for (i in seq_len(n)) {
    dd <- (x - x[i])^2 + (y - y[i])^2
    cand <- setdiff(seq_len(n), i)
    kst <- cand[order(dd[cand])][seq_len(m)]           # 同じ距離は番号の小さい順
    d2 <- 1 / dd[kst[id]]; d1 <- sqrt(d2); d3 <- d1 * d2
    A <- matrix(0, id, id); b <- numeric(id)
    for (jj in kst) {
      xx <- (x[jj] - x[i]) * d1; yy <- (y[jj] - y[i]) * d1
      bb <- .dyn_monomials(xx, yy, jjj, FALSE)[seq_len(id)]
      w <- .dyn_w(xx^2 + yy^2)
      cw <- bb * w                                     # 原版と同じ掛け算の順序
      A <- A + tcrossprod(cw, bb); b <- b + cw * (z[jj] - z[i])
    }
    cf <- .dyn_cholfd(A, b)
    F[i, 1:2] <- cf[1:2] * d1
    if (kdiff >= 2) F[i, 3:5] <- cf[3:5] * d2 * c(2, 1, 2)
    if (kdiff >= 3) F[i, 6:9] <- cf[6:9] * d3 * c(6, 2, 2, 6)
  }
  F
}

# ---- HMT3・5・7: 線分の上のエルミート多項式(係数と値) ----
.dyn_hmt3 <- function(t, f0, f1, d0, d1) {
  a1 <- d0; a3 <- (f0 - f1) * 2 + d1 + a1; a2 <- f1 - f0 - a1 - a3
  list(v = ((a3 * t + a2) * t + a1) * t + f0, a = c(a1, a2, a3))
}
.dyn_hmt5 <- function(t, f0, f1, d0, d1, dd0, dd1) {
  a1 <- d0; a2 <- 0.5 * dd0
  a5 <- 6 * (f1 - f0) - 3 * (d1 + a1) + 0.5 * dd1 - a2
  a4 <- 3 * (f0 - f1) + 2 * (a1 - a5) + d1 + a2
  a3 <- f1 - f0 - a1 - a2 - a4 - a5
  list(v = ((((a5 * t + a4) * t + a3) * t + a2) * t + a1) * t + f0,
       a = c(a1, a2, a3, a4, a5))
}
.dyn_hmt7 <- function(t, f0, f1, d0, d1, dd0, dd1, ddd0, ddd1) {
  a1 <- d0; a2 <- 0.5 * dd0; a3 <- ddd0 / 6
  p1 <- f1 - a3 - a2 - a1 - f0; p2 <- d1 - 3 * a3 - dd0 - a1; p3 <- dd1 - ddd0 - dd0
  a7 <- ddd1 / 6 - a3 - p3 - p3 + 10 * (p2 - p1 - p1)
  a6 <- 0.5 * p3 - 4 * p2 + 10 * p1 - 3 * a7
  a5 <- p2 - 4 * p1 - 3 * a7 - a6 - a6
  a4 <- p1 - a7 - a6 - a5
  list(v = ((((((a7 * t + a6) * t + a5) * t + a4) * t + a3) * t + a2) * t + a1) * t + f0,
       a = c(a1, a2, a3, a4, a5, a6, a7))
}

# ---- TRIPCK: 格子の値と印(1 = 三角形の中，2 = データ点の上，3 = 外挿) ----
.dyn_tripck <- function(x, y, z, k, xl, yl, xu, yu, mx, my, tri = NULL) {
  n <- length(x)
  id <- (k + 2L) * (k + 3L) %/% 2L
  m <- min(id + k + 3L, n)
  if (m < id) stop("点の数が足りない: N >= (KDIFF+2)(KDIFF+3)/2 が要る")
  if (is.null(tri)) tri <- .dyn_tr2ian(x, y)
  F <- .dyn_de2riv(x, y, z, k)
  P <- matrix(0, mx, my); IDOM <- matrix(0L, mx, my)
  dx <- if (mx != 1) (xu - xl) / (mx - 1) else 0
  dy <- if (my != 1) (yu - yl) / (my - 1) else 0
  xx <- xl
  for (i in seq_len(mx)) {
    yy <- yl
    for (j in seq_len(my)) {
      hit <- 0L
      for (kt in seq_along(tri$l1)) {
        n1 <- tri$l1[kt]; n2 <- tri$l2[kt]
        d12 <- (x[n2] - x[n1]) * (yy - y[n1]) - (y[n2] - y[n1]) * (xx - x[n1])
        if ((tri$d123[kt] - d12) * d12 < 0) next
        n3 <- tri$l3[kt]
        d23 <- (x[n3] - x[n2]) * (yy - y[n2]) - (y[n3] - y[n2]) * (xx - x[n2])
        if ((tri$d123[kt] - d12 - d23) * d23 < 0) next
        hit <- kt; break
      }
      if (hit == 0L) {
        # 凸包の外: 近い m 点の重みつき局所多項式で外挿(DW2LSM)
        dd <- (x - xx)^2 + (y - yy)^2
        on <- which(dd < 1e-8)
        if (length(on)) { P[i, j] <- z[on[1]]; IDOM[i, j] <- 2L }
        else {
          kst <- order(dd)[seq_len(m)]
          d1 <- sqrt(1 / dd[kst[id]])
          A <- matrix(0, id, id); b <- numeric(id)
          for (jj in kst) {
            ux <- (x[jj] - xx) * d1; uy <- (y[jj] - yy) * d1
            bb <- .dyn_monomials(ux, uy, k + 1L, TRUE)[seq_len(id)]
            w <- .dyn_w(ux^2 + uy^2)
            cw <- bb * w
            A <- A + tcrossprod(cw, bb); b <- b + cw * z[jj]
          }
          P[i, j] <- .dyn_cholfd(A, b)[1]; IDOM[i, j] <- 3L
        }
      } else {
        kt <- hit
        nn <- c(tri$l1[kt], tri$l2[kt], tri$l3[kt])
        d <- tri$d123[kt]
        n1 <- nn[1]; n2 <- nn[2]
        d12 <- (x[n2] - x[n1]) * (yy - y[n1]) - (y[n2] - y[n1]) * (xx - x[n1])
        d23 <- (x[nn[3]] - x[n2]) * (yy - y[n2]) - (y[nn[3]] - y[n2]) * (xx - x[n2])
        u <- c(d23 / d, 0, d12 / d); u[2] <- 1 - u[1] - u[3]
        X3 <- x[nn]; Y3 <- y[nn]; Z3 <- z[nn]; G <- F[nn, , drop = FALSE]
        if ((1 - u[1]) * (1 - u[2]) * (1 - u[3]) - 0.001 < 0) {
          P[i, j] <- sum(u * Z3); IDOM[i, j] <- 1L
        } else {
          s <- 0; ss <- 0
          for (ii in 1:3) {
            jj <- ii %% 3L + 1L; kk <- jj %% 3L + 1L
            ui <- u[ii]; ui1 <- 1 - ui
            ax <- (X3[kk] - X3[jj]) * ui1; ay <- (Y3[kk] - Y3[jj]) * ui1
            f0 <- f1 <- f2 <- f3 <- numeric(2)
            kv <- c(jj, kk)
            for (nn2 in 1:2) {
              kq <- kv[nn2]
              bx <- X3[ii] - X3[kq]; by <- Y3[ii] - Y3[kq]
              bxx <- bx * bx; byy <- by * by
              A1 <- (ax * bx + ay * by) / (bxx + byy)
              B1 <- (ax * by - ay * bx) / (bxx + byy)
              g10k <- bx * G[kq, 1] + by * G[kq, 2]; g10i <- bx * G[ii, 1] + by * G[ii, 2]
              g01k <- by * G[kq, 1] - bx * G[kq, 2]; g01i <- by * G[ii, 1] - bx * G[ii, 2]
              if (k == 1L) {
                h <- .dyn_hmt3(ui, Z3[kq], Z3[ii], g10k, g10i)
                f0[nn2] <- h$v
                g10 <- h$a[1]                        # 原版 HMT3D1(0.)
                g01 <- ui1 * g01k + ui * g01i
              } else {
                bxy <- bx * by
                g20k <- bxx * G[kq, 3] + 2 * bxy * G[kq, 4] + byy * G[kq, 5]
                g20i <- bxx * G[ii, 3] + 2 * bxy * G[ii, 4] + byy * G[ii, 5]
                g11k <- bxy * (G[kq, 3] - G[kq, 5]) + (byy - bxx) * G[kq, 4]
                g11i <- bxy * (G[ii, 3] - G[ii, 5]) + (byy - bxx) * G[ii, 4]
                g02k <- byy * G[kq, 3] - 2 * bxy * G[kq, 4] + bxx * G[kq, 5]
                g02i <- byy * G[ii, 3] - 2 * bxy * G[ii, 4] + bxx * G[ii, 5]
                if (k == 2L) {
                  h <- .dyn_hmt5(ui, Z3[kq], Z3[ii], g10k, g10i, g20k, g20i)
                  f0[nn2] <- h$v; g10 <- h$a[1]; g20 <- 2 * h$a[2]
                  h2 <- .dyn_hmt3(ui, g01k, g01i, g11k, g11i)
                  g01 <- h2$v; g11 <- h2$a[1]
                  g02 <- ui1 * g02k + ui * g02i
                } else {
                  bxxx <- bxx * bx; bxxy <- bxx * by; bxyy <- bxy * by; byyy <- byy * by
                  g <- function(r) G[r, 6:9]
                  gk <- g(kq); gi <- g(ii)
                  g30 <- function(q) bxxx * q[1] + 3 * bxxy * q[2] + 3 * bxyy * q[3] + byyy * q[4]
                  g21 <- function(q) bxxy * q[1] + (2 * bxyy - bxxx) * q[2] - bxyy * q[4] - (2 * bxxy - byyy) * q[3]
                  g12 <- function(q) bxyy * q[1] - (2 * bxxy - byyy) * q[2] + bxxy * q[4] - (2 * bxyy - bxxx) * q[3]
                  g03 <- function(q) byyy * q[1] - 3 * bxyy * q[2] + 3 * bxxy * q[3] - bxxx * q[4]
                  h <- .dyn_hmt7(ui, Z3[kq], Z3[ii], g10k, g10i, g20k, g20i, g30(gk), g30(gi))
                  f0[nn2] <- h$v; g10 <- h$a[1]; g20 <- 2 * h$a[2]; g30v <- 6 * h$a[3]
                  h2 <- .dyn_hmt5(ui, g01k, g01i, g11k, g11i, g21(gk), g21(gi))
                  g01 <- h2$v; g11 <- h2$a[1]; g21v <- 2 * h2$a[2]
                  h3 <- .dyn_hmt3(ui, g02k, g02i, g12(gk), g12(gi))
                  g02 <- h3$v; g12v <- h3$a[1]
                  g03v <- ui1 * g03(gk) + ui * g03(gi)
                  f3[nn2] <- A1^3 * g30v + 3 * A1^2 * B1 * g21v + 3 * A1 * B1^2 * g12v + B1^3 * g03v
                }
                f2[nn2] <- A1 * A1 * g20 + 2 * A1 * B1 * g11 + B1 * B1 * g02
              }
              f1[nn2] <- A1 * g10 + B1 * g01
            }
            tq <- u[kk] / ui1
            if (k == 1L) { uu <- ui^2; v <- .dyn_hmt3(tq, f0[1], f0[2], f1[1], f1[2])$v }
            else if (k == 2L) { uu <- ui^3; v <- .dyn_hmt5(tq, f0[1], f0[2], f1[1], f1[2], f2[1], f2[2])$v }
            else { uu <- ui^4; v <- .dyn_hmt7(tq, f0[1], f0[2], f1[1], f1[2], f2[1], f2[2], f3[1], f3[2])$v }
            s <- s + uu * v; ss <- ss + uu
          }
          P[i, j] <- s / ss; IDOM[i, j] <- 1L
        }
      }
      yy <- yy + dy
    }
    xx <- xx + dx
  }
  list(P = P, IDOM = IDOM, tri = tri)
}

# ==== 1c. 格子の値をテンソル積 B スプラインで平滑化(SPL2BS・CFS2A・SPCA2) ====
# 重みは行(x)ごとと列(y)ごとの積: sigma_x(i) = (印の行平均)^errp * errc，w = 1/sigma^2
# 分離した重みなので C = (Bx'WxBx)^-1 Bx'Wx F Wy By (By'WyBy)^-1
.dyn_knots <- function(lo, hi, knots, degree) {
  inner <- seq(lo, hi, length.out = knots)
  c(rep(inner[1], degree), inner, rep(inner[knots], degree))
}
.dyn_grid_spline <- function(Fm, IDOM, mesh_x, mesh_y, lo, hi, knotsx, knotsy,
                             degree = 3, errc = c(1, 1), errp = c(1, 1)) {
  mx <- length(mesh_x); my <- length(mesh_y)
  sx <- (rowSums(IDOM) / mx)^errp[1] * errc[1]     # 原版は行も列も MX で割る(MX = MY)
  sy <- (colSums(IDOM) / my)^errp[2] * errc[2]
  wx <- 1 / sx^2; wy <- 1 / sy^2
  kx <- .dyn_knots(lo, hi, knotsx, degree); ky <- .dyn_knots(lo, hi, knotsy, degree)
  Bx <- splines::splineDesign(kx, mesh_x, ord = degree + 1, outer.ok = TRUE)
  By <- splines::splineDesign(ky, mesh_y, ord = degree + 1, outer.ok = TRUE)
  C <- solve(crossprod(Bx, wx * Bx), crossprod(Bx, wx * Fm) %*% (wy * By)) %*%
    solve(crossprod(By, wy * By))
  list(coef = C, kx = kx, ky = ky, degree = degree, lo = lo, hi = hi,
       fitted = Bx %*% C %*% t(By))
}
# 任意の点での値と偏微分(dx, dy は微分の階数)
.dyn_spline_eval <- function(sp, x, y, dx = 0L, dy = 0L) {
  ord <- sp$degree + 1
  bx <- splines::splineDesign(sp$kx, x, ord = ord, derivs = rep(dx, length(x)), outer.ok = TRUE)
  by <- splines::splineDesign(sp$ky, y, ord = ord, derivs = rep(dy, length(y)), outer.ok = TRUE)
  rowSums((bx %*% sp$coef) * by)
}

# ==== 2. 特異点の探索(STEP2V)：原版の動きをそのまま再現する照合用の版 ====
# 原版は作業用の配列を呼び出しの間で共有し，前の中身を読む(下の不具合 2・3)．
# 照合のため，その配列を環境 st に持たせて書き換えの順序ごと写す．
# 公開する版では直す(下の 2' 節の .dyn_step2_fixed)．原版の不具合:
#   1. ALGSUM は最初の鞍点で RETURN し，代数和を最後まで数えない
#   2. 候補の組が空のとき DELCOO が前回の件数 JLAST を返し，古い解の一覧を使い回す
#   3. 候補の組の番号 LH を CANNEW・ROTFLD が作業場所として上書きする
#   4. 円周の最後の区間(352 度 → 1 度)は角度が逆向きで，根の向きの判定で DX(42) を読む

.dyn_new_state <- function() {
  st <- new.env()
  for (v in c("x1", "y1", "x1h", "y1h", "uy")) assign(v, numeric(200), st)
  for (v in c("lh", "jh", "kh", "jhh", "khh")) assign(v, integer(200), st)
  st$jlast <- 0L; st$nrot <- 0L
  st
}

# 原版 POLART(PI = 3.1415927)
.dyn_polart <- function(x0, y0) {
  pi7 <- 3.1415927
  if (abs(x0) < 1e-6) return(if (y0 < 0) 3 * pi7 / 2 else pi7 / 2)
  th <- atan(y0 / x0)
  if (y0 > 0) return(if (x0 > 0) th else th + pi7)
  if (x0 < 0) th + pi7 else 2 * pi7 + th
}

# 原版 SORT(シェルの方法．同じ値の並びも原版どおり)
.dyn_shell_sort <- function(dist) {
  nel <- length(dist); index <- seq_len(nel); m <- nel
  repeat {
    m <- m %/% 2L
    if (m == 0L) break
    kk <- nel - m; j <- 1L
    repeat {
      i <- j
      repeat {
        ipm <- i + m
        if (dist[index[i]] > dist[index[ipm]]) {
          ll <- index[i]; index[i] <- index[ipm]; index[ipm] <- ll
          i <- i - m
          if (i >= 1L) next
        }
        break
      }
      j <- j + 1L
      if (j > kk) break
    }
  }
  index
}

# 原版 DELCOO(配列 xv・yv の先頭 n 個から，前の点と eps 以内の点を消す．
# 消す番号を st[[lhn]] に書く．n = 1 のときは JLAST を更新しない)
.dyn_delcoo <- function(st, xv, yv, n, eps, lhn) {
  if (n == 1L) return(1L)
  if (n >= 2L) {
    X <- st[[xv]]; Y <- st[[yv]]; LH <- st[[lhn]]
    for (i in 1:(n - 1L)) {
      if (i == 1L) st$jlast <- n
      jl <- st$jlast; jf <- i + 1L; l <- 0L
      if (jf > jl) next
      for (j in jf:jl) {
        if (sqrt((X[i] - X[j])^2 + (Y[i] - Y[j])^2) > eps) next
        l <- l + 1L; LH[l] <- j
      }
      if (l == 0L) next
      for (k in seq_len(l)) {
        kf <- LH[k] - k + 1L; kl <- jl - k
        if (kf > kl) next
        for (kk in kf:kl) { X[kk] <- X[kk + 1L]; Y[kk] <- Y[kk + 1L] }
      }
      st$jlast <- jl - l
    }
    st[[xv]] <- X; st[[yv]] <- Y; st[[lhn]] <- LH
  }
  st$jlast                                        # n = 0 なら前回の値(不具合 2)
}

# 平滑後の場の値と偏微分(原版 PARTDR)
.dyn_partdr <- function(sx, sy, x, y) {
  c(fx = .dyn_spline_eval(sx, x, y, 1L, 0L), fy = .dyn_spline_eval(sx, x, y, 0L, 1L),
    gx = .dyn_spline_eval(sy, x, y, 1L, 0L), gy = .dyn_spline_eval(sy, x, y, 0L, 1L),
    f = .dyn_spline_eval(sx, x, y), g = .dyn_spline_eval(sy, x, y))
}

# 特異点の型(原版 PATSIN．閾値 1e-6)
.dyn_patsin <- function(d) {
  tr <- d[["fx"]] + d[["gy"]]; det <- d[["fx"]] * d[["gy"]] - d[["fy"]] * d[["gx"]]
  dis <- tr^2 - 4 * det
  if (abs(det) < 1e-6) return("??")
  if (det <= 0) return("SADDLE")
  if (abs(tr) < 1e-6) return("CENTER")
  if (tr <= 0) {
    if (abs(dis) < 1e-6) return("INFOCUS")
    return(if (dis <= 0) "SINK" else "INNODE")
  }
  if (abs(dis) < 1e-6) return("OTFOCUS")
  if (dis <= 0) "SOURCE" else "OTNODE"
}

# 原版 CANNEW(候補 ncan 個から 2 次元ニュートン法．枠 |x|,|y| < R の外へ出るか
# 収束しないものを消し，DELCOO で近いものをまとめる)
.dyn_cannew <- function(st, ncan, mesh_x, mesh_y, sx, sy, eps, itmax, xrue, yrue) {
  ll <- 0L
  if (ncan >= 1L) for (l in seq_len(ncan)) {
    x0 <- mesh_x[st$jh_[l]]; y0 <- mesh_y[st$kh_[l]]; itr <- 0L; ok <- FALSE
    repeat {
      if (!(abs(x0) < xrue && abs(y0) < yrue)) break
      d <- .dyn_partdr(sx, sy, x0, y0)
      u <- d[["fx"]] * d[["gy"]] - d[["gx"]] * d[["fy"]]
      if (abs(u) < 1e-6) break
      st$x1[l] <- x0 + (d[["fy"]] * d[["g"]] - d[["gy"]] * d[["f"]]) / u
      st$y1[l] <- y0 + (d[["gx"]] * d[["f"]] - d[["fx"]] * d[["g"]]) / u
      if (sqrt((x0 - st$x1[l])^2 + (y0 - st$y1[l])^2) < eps) { ok <- TRUE; break }
      x0 <- st$x1[l]; y0 <- st$y1[l]; itr <- itr + 1L
      if (itr >= itmax) break
    }
    if (!ok) { ll <- ll + 1L; st$lh[ll] <- l }
  }
  if (ll == 0L) ncanr <- ncan
  else {
    ncanr <- ncan - ll
    if (ncanr == 0L) return(0L)
    for (k in seq_len(ll)) {
      ifa <- st$lh[k] - k + 1L; ila <- ncan - k
      if (ila < ifa) next
      for (i in ifa:ila) {
        st$jh_[i] <- st$jh_[i + 1L]; st$kh_[i] <- st$kh_[i + 1L]
        st$x1[i] <- st$x1[i + 1L]; st$y1[i] <- st$y1[i + 1L]
      }
    }
  }
  .dyn_delcoo(st, "x1", "y1", ncanr, eps, "lh")
}

# 原版 BRENTR(円周の上で vx = 0 の角度を探す)
.dyn_brentr <- function(sx, a0, b0, fa, fb, eps, maxit, xrue) {
  fval <- function(th) .dyn_spline_eval(sx, xrue * cos(th), xrue * sin(th))
  a <- a0; b <- b0; n <- 2L; heps <- abs(eps * 0.005); amach <- 1e-6
  fail <- list(icon = 30000L)
  lab <- 10L; c <- fc <- NA
  repeat {
    if (lab == 10L) {
      if (fa * fb <= 0) { lab <- 50L; next }
      if (abs(fb) > abs(fa)) { t <- a; a <- b; b <- t; t <- fa; fa <- fb; fb <- t }
      nm <- min(max(maxit %/% 4L, 8L), 50L)
      h <- (a - b) / (nm - 1)
      if (h == 0) return(fail)
      lab <- 120L
      for (nn in 3:nm) {
        if (abs(fb) < heps) { lab <- 110L; break }
        n <- nn; a <- b + h; fa <- fval(a)
        if (fa * fb <= 0) { lab <- 50L; break }
        b <- a; fb <- fa
      }
      if (lab == 120L) return(fail)
      next
    }
    if (lab == 40L) { lab <- if (fb * fc <= 0) 60L else 50L; next }
    if (lab == 50L) { c <- a; fc <- fa; lab <- 60L; next }
    if (lab == 60L) {
      if (abs(fb) > abs(fc)) { a <- b; b <- c; c <- a; fa <- fb; fb <- fc; fc <- fa }
      t <- (c - b) * 0.5; del <- max(abs(b) * amach, heps)
      if (fb == 0 || abs(t) < del) { lab <- 110L; next }
      if (abs(fa) > abs(fb)) {
        r3 <- fb / fa
        if (a == c) { p <- (b - a) * r3; q <- 1 - r3 }
        else {
          r1 <- fa / fc; r2 <- fb / fc
          p <- ((c - b) * (r1 - r2) * r1 + (b - a) * (1 - r2)) * r3
          q <- (1 - r1) * (1 - r2) * (1 - r3)
        }
        if (!(abs(p) > abs(t * q * 1.5))) {
          t <- p / q
          if (abs(t) < del) t <- if (c - b >= 0) del else -del
        }
      }
      a <- b; b <- t + b; fa <- fb; fb <- fval(b)
      n <- n + 1L
      if (n <= maxit) { lab <- 40L; next }
      return(list(icon = 20000L, x = b, fx = fb))
    }
    if (lab == 110L) return(list(icon = 0L, x = b, fx = fb))
  }
}

# 原版 ROTFLD(円周に沿った場の回転数．根は x1h・y1h に書く)
.dyn_rotfld <- function(st, xc, yc, dxc, sx, sy, eps, xrue) {
  ic <- length(xc) - 1L; ll <- 0L; lhh <- integer(0)
  for (i in seq_len(ic)) {
    r <- .dyn_brentr(sx, .dyn_polart(xc[i], yc[i]), .dyn_polart(xc[i + 1L], yc[i + 1L]),
                     dxc[i], dxc[i + 1L], eps, 800L, xrue)
    if (r$icon != 0L && r$icon != 20000L) { ll <- ll + 1L; lhh[ll] <- i; next }
    st$x1h[i] <- xrue * cos(r$x); st$y1h[i] <- xrue * sin(r$x)
  }
  if (ll == 0L) id <- ic
  else {
    id <- ic - ll
    if (id == 0L) return(NULL)                    # 原版は ILL = 2 で NROT を更新しない
    for (k in seq_len(ll)) {
      ifa <- lhh[k] - k + 1L; ila <- ic - k
      if (ila < ifa) next
      for (i in ifa:ila) { st$x1h[i] <- st$x1h[i + 1L]; st$y1h[i] <- st$y1h[i + 1L] }
    }
  }
  icr <- .dyn_delcoo(st, "x1h", "y1h", id, eps, "lh")
  l <- 0L
  for (i in seq_len(icr)) {
    st$uy[i] <- .dyn_spline_eval(sy, st$x1h[i], st$y1h[i])
    if (st$uy[i] > 0) next
    l <- l + 1L; st$lh[l] <- i
  }
  icrr <- icr - l
  if (l != 0L) {
    if (icrr == 0L) { st$nrot <- 0L; return(NULL) }
    for (k in seq_len(l)) {
      ifa <- st$lh[k] - k + 1L; ila <- icr - k
      if (ifa > ila) next
      for (i in ifa:ila) { st$x1h[i] <- st$x1h[i + 1L]; st$y1h[i] <- st$y1h[i + 1L] }
    }
  }
  dxx <- c(dxc, rep(0, 10))                       # 原版は DX(42) を読む(不具合 4)
  th1 <- vapply(seq_len(ic), function(j) .dyn_polart(xc[j], yc[j]), 0)
  th2 <- vapply(seq_len(ic), function(j) .dyn_polart(xc[j + 1L], yc[j + 1L]), 0)
  nq <- 0L; np <- 0L
  for (i in seq_len(icrr)) {
    th <- .dyn_polart(st$x1h[i], st$y1h[i])
    j <- which(th >= th1 & th < th2)[1]
    if (is.na(j)) j <- ic + 1L
    if (dxx[j] <= 0 || dxx[j + 1L] >= 0) np <- np + 1L else nq <- nq + 1L
  }
  st$nrot <- nq - np
  NULL
}

# 原版 ALGSUM(fixed = FALSE なら最初の鞍点で止まる不具合をそのまま)
.dyn_algsum <- function(pat, x, y, xrue, fixed = FALSE) {
  nalg <- 0L
  for (i in seq_along(pat)) {
    if (sqrt(x[i]^2 + y[i]^2) >= xrue) next
    if (pat[i] == "SADDLE") { nalg <- nalg - 1L; if (!fixed) return(nalg) }
    else nalg <- nalg + 1L
  }
  nalg
}

# 原版 CALCCL(角度 1, 10, ..., 361 度．PI = 3.1415)
.dyn_circle <- function(xrue, step = 9L) {
  th <- seq(1, 361, by = step) * 3.1415 / 180
  list(x = xrue * cos(th), y = xrue * sin(th))
}

# 1 時点ぶんの STEP2V(照合用．st は時点をまたいで持ち越す)
.dyn_step2_compat <- function(st, sx, sy, mesh, xrue, eps = 0.001, itmax = 200L,
                              lcls = 15L) {
  mx <- length(mesh); my <- length(mesh)
  # FNDCAN: |v| の小さい格子点 60 個を 15 個ずつの組に
  fx <- sx$fitted; fy <- sy$fitted
  fn <- numeric(mx * my)
  for (j in seq_len(mx)) for (k in seq_len(my)) fn[(j - 1L) * my + k] <- sqrt(fx[j, k]^2 + fy[j, k]^2)
  idx <- .dyn_shell_sort(fn)
  nth <- 60L
  for (i in seq_len(nth)) {
    st$lh[i] <- (i - 1L) %/% 15L + 1L
    st$jh[i] <- (idx[i] - 1L) %/% my + 1L; st$kh[i] <- (idx[i] - 1L) %% my + 1L
  }
  cc <- .dyn_circle(xrue)
  dxc <- .dyn_spline_eval(sx, cc$x, cc$y)
  log <- list(); itrial <- 0L; jcls <- 1L; ncanfh <- 0L
  repeat {
    if (jcls > lcls) return(list(log = log, status = "not_found"))
    jj <- jcls                                     # NCLL はどの組も 15 なので空の組も選ばれる
    ii <- 0L; st$jh_ <- integer(200); st$kh_ <- integer(200)
    for (i in seq_len(nth)) {
      if (st$lh[i] != jj) next
      ii <- ii + 1L; st$jh_[ii] <- st$jh[i]; st$kh_[ii] <- st$kh[i]
    }
    ncanf <- .dyn_cannew(st, ii, mesh, mesh, sx, sy, eps, itmax, xrue, xrue)
    if (ncanf == 0L) { jcls <- jcls + 1L; next }
    if (itrial != 0L) {
      for (i in seq_len(ncanfh)) { st$x1[i + ncanf] <- st$x1h[i]; st$y1[i + ncanf] <- st$y1h[i] }
      ncanf <- .dyn_delcoo(st, "x1", "y1", ncanf + ncanfh, eps, "jhh")
    }
    pts <- lapply(seq_len(ncanf), function(i) .dyn_partdr(sx, sy, st$x1[i], st$y1[i]))
    pat <- vapply(pts, .dyn_patsin, "")
    rec <- list(itrial = itrial, x = st$x1[seq_len(ncanf)], y = st$y1[seq_len(ncanf)],
                d = do.call(rbind, pts), pat = pat)
    if (any(pat == "??")) { log[[length(log) + 1L]] <- rec; return(list(log = log, status = "degenerate")) }
    if (itrial == 0L) .dyn_rotfld(st, cc$x, cc$y, dxc, sx, sy, eps, xrue)
    rec$nrot <- if (itrial == 0L) st$nrot else NA
    rec$nalg <- .dyn_algsum(pat, rec$x, rec$y, xrue, fixed = FALSE)
    log[[length(log) + 1L]] <- rec
    if (st$nrot == rec$nalg) return(list(log = log, status = "ok"))
    jcls <- jcls + 1L; itrial <- itrial + 1L; ncanfh <- ncanf
    st$x1h[seq_len(ncanf)] <- st$x1[seq_len(ncanf)]; st$y1h[seq_len(ncanf)] <- st$y1[seq_len(ncanf)]
  }
}

# ==== 2'. 特異点の探索：原版の不具合を直した版(公開する形) ====
# 直したところ(設計メモ 7 節の番号):
#   1. 指数の代数和は円板の中の特異点を最後まで数える
#   2. 候補の組は 60 個を 15 個ずつに分けた 4 組だけを順に試す(空の組は作らない)
#   3. 組の番号は作業場所と分ける(上書きしない)
#   4. 円周に沿った場の回転数は，場の向きの角度の変化を円周に沿って足し上げて求める
#      (ブレント法で vx = 0 の根を探す方法をやめる．隣の点で角度が 90 度以上
#       飛ぶときは刻みを細かくし直す)
#   5. 行列式がほぼ 0 の特異点は型を「退化」とし，結果は出す(先生 12/6)．
#      その指数は小さな円での回転数で数える(非退化の点の指数は det の符号)

# 円周に沿った場の回転数(中心 (x0, y0)，半径 r)
.dyn_winding <- function(sx, sy, x0, y0, r, n = 360L, nmax = 23040L) {
  repeat {
    th <- seq(0, 2 * pi, length.out = n + 1L)
    px <- x0 + r * cos(th); py <- y0 + r * sin(th)
    ang <- atan2(.dyn_spline_eval(sy, px, py), .dyn_spline_eval(sx, px, py))
    d <- diff(ang)
    d <- d - 2 * pi * round(d / (2 * pi))           # (-pi, pi] へ
    if (max(abs(d)) < pi / 2 || n >= nmax) break
    n <- n * 2L
  }
  as.integer(round(sum(d) / (2 * pi)))
}

# 特異点の型(PATSIN と同じ分け方．退化は "degenerate")
.dyn_type <- function(d, tol = 1e-6) {
  p <- .dyn_patsin(d)
  c(SADDLE = "saddle", CENTER = "center", SINK = "stable_focus", INNODE = "stable_node",
    INFOCUS = "stable_degenerate_node", SOURCE = "unstable_focus", OTNODE = "unstable_node",
    OTFOCUS = "unstable_degenerate_node", "??" = "degenerate")[[p]]
}

# 2 次元ニュートン法(CANNEW と同じ止め方．枠の外・|det| < 1e-6・itmax で失敗)
.dyn_newton <- function(sx, sy, x0, y0, R, eps, itmax) {
  for (itr in seq_len(itmax)) {
    if (!(abs(x0) < R && abs(y0) < R)) return(NULL)
    d <- .dyn_partdr(sx, sy, x0, y0)
    u <- d[["fx"]] * d[["gy"]] - d[["gx"]] * d[["fy"]]
    if (abs(u) < 1e-6) return(NULL)
    x1 <- x0 + (d[["fy"]] * d[["g"]] - d[["gy"]] * d[["f"]]) / u
    y1 <- y0 + (d[["gx"]] * d[["f"]] - d[["fx"]] * d[["g"]]) / u
    if (sqrt((x0 - x1)^2 + (y0 - y1)^2) < eps) return(c(x1, y1))
    x0 <- x1; y0 <- y1
  }
  NULL
}

# 1 時点ぶんの特異点の探索(直した版)．座標は内部の尺度(円板の半径 R)
.dyn_step2_fixed <- function(sx, sy, mesh, R, eps = 0.001, itmax = 200L,
                             ncand = 60L, csize = 15L, det_tol = 1e-6) {
  mx <- length(mesh); my <- length(mesh)
  # 候補: |v| の小さい格子点 ncand 個を csize 個ずつの組に(同じ値は格子の番号の順)
  fn <- sqrt(sx$fitted^2 + sy$fitted^2)
  ord <- order(as.vector(t(fn)))[seq_len(min(ncand, mx * my))]
  jj <- (ord - 1L) %/% my + 1L; kk <- (ord - 1L) %% my + 1L
  cls <- (seq_along(ord) - 1L) %/% csize + 1L
  nrot <- .dyn_winding(sx, sy, 0, 0, R)
  h <- diff(mesh[1:2])
  sol <- matrix(0, 0, 2); status <- "not_found"; ntrial <- 0L
  for (k in seq_len(max(cls))) {
    ntrial <- k
    for (i in which(cls == k)) {
      p <- .dyn_newton(sx, sy, mesh[jj[i]], mesh[kk[i]], R, eps, itmax)
      if (is.null(p)) next
      if (nrow(sol) && any(sqrt((sol[, 1] - p[1])^2 + (sol[, 2] - p[2])^2) <= eps)) next
      sol <- rbind(sol, p)
    }
    if (!nrow(sol)) next
    inside <- sqrt(rowSums(sol^2)) < R
    if (!any(inside)) { if (nrot == 0L) { status <- "ok"; break } else next }
    S <- sol[inside, , drop = FALSE]
    D <- t(vapply(seq_len(nrow(S)), function(i) .dyn_partdr(sx, sy, S[i, 1], S[i, 2]), numeric(6)))
    det <- D[, "fx"] * D[, "gy"] - D[, "fy"] * D[, "gx"]
    idx <- as.integer(sign(det))
    for (i in which(abs(det) < det_tol)) {          # 退化した点は小さな円の回転数で
      dm <- if (nrow(S) > 1) min(sqrt(rowSums(sweep(S[-i, , drop = FALSE], 2, S[i, ])^2))) else Inf
      idx[i] <- .dyn_winding(sx, sy, S[i, 1], S[i, 2], min(h / 2, dm / 2))
    }
    if (sum(idx) == nrot) { status <- "ok"; break }
    status <- "mismatch"
  }
  if (!nrow(sol)) return(list(points = data.frame(x = numeric(0), y = numeric(0)),
                               nrot = nrot, nalg = 0L, ntrial = ntrial, status = status))
  D <- t(vapply(seq_len(nrow(sol)), function(i) .dyn_partdr(sx, sy, sol[i, 1], sol[i, 2]), numeric(6)))
  det <- D[, "fx"] * D[, "gy"] - D[, "fy"] * D[, "gx"]
  type <- vapply(seq_len(nrow(D)), function(i) .dyn_type(D[i, ], det_tol), "")
  index <- as.integer(sign(det)); index[abs(det) < det_tol] <- NA
  inside <- sqrt(rowSums(sol^2)) < R
  for (i in which(abs(det) < det_tol)) {
    dm <- if (nrow(sol) > 1) min(sqrt(rowSums(sweep(sol[-i, , drop = FALSE], 2, sol[i, ])^2))) else Inf
    index[i] <- .dyn_winding(sx, sy, sol[i, 1], sol[i, 2], min(h / 2, dm / 2))
  }
  pts <- data.frame(x = sol[, 1], y = sol[, 2], type = type, index = index, inside = inside,
                    dfx_dx = D[, "fx"], dfx_dy = D[, "fy"], dfy_dx = D[, "gx"], dfy_dy = D[, "gy"],
                    trace = D[, "fx"] + D[, "gy"], det = det, row.names = NULL)
  list(points = pts, nrot = nrot, nalg = sum(index[inside]), ntrial = ntrial, status = status)
}

# ==== 規格化と通しの流れ(直した版) ====
# 全時点・全員の重心を原点に，原点からの距離の二乗平均の平方根を 1 に(全時点で共通の係数)
.dyn_normalize <- function(conf) {
  X <- do.call(rbind, conf)
  g <- colMeans(X)
  c0 <- sqrt(mean(rowSums(sweep(X, 2, g)^2)))
  list(conf = lapply(conf, function(Z) sweep(Z, 2, g) / c0), center = g, scale = c0)
}

# conf: 時点ごとの N x 2 行列のリスト，tt: 時点の値
# radius: 特異点を探す円板の半径(規格化した座標．既定は全時点で最も遠い点)
# 内部では円板の半径が 8(原版の既定の XRUE)になるよう写して原版の定数を効かせる
.dyn_fit <- function(conf, tt, procrustes = TRUE, shift = TRUE, dilation = FALSE,
                     moving = FALSE, knots = 4, mesh = 20, knots_xy = 6, kdiff = 1L,
                     radius = NULL, errc = c(1, 1), errp = c(1, 1)) {
  pre <- conf
  if (procrustes) pre <- .dyn_procrustes(pre, shift = shift, dilation = dilation)
  if (moving) pre <- .dyn_moving_average(pre, tt)
  nz <- .dyn_normalize(pre)
  ts <- .dyn_time_spline(nz$conf, tt, knots = knots, degree = 3)
  M <- length(tt)
  if (is.null(radius)) radius <- max(sqrt(ts$pos[, 1, ]^2 + ts$pos[, 2, ]^2))
  R <- 8; s <- R / radius
  grid <- seq(-R, R, length.out = mesh)
  out <- vector("list", M)
  for (l in seq_len(M)) {
    px <- ts$pos[, 1, l] * s; py <- ts$pos[, 2, l] * s
    gx <- .dyn_tripck(px, py, ts$vel[, 1, l] * s, kdiff, -R, -R, R, R, mesh, mesh)
    gy <- .dyn_tripck(px, py, ts$vel[, 2, l] * s, kdiff, -R, -R, R, R, mesh, mesh, tri = gx$tri)
    sx <- .dyn_grid_spline(gx$P, gx$IDOM, grid, grid, -R, R, knots_xy, knots_xy, 3, errc, errp)
    sy <- .dyn_grid_spline(gy$P, gy$IDOM, grid, grid, -R, R, knots_xy, knots_xy, 3, errc, errp)
    r2 <- .dyn_step2_fixed(sx, sy, grid, R)
    p <- r2$points
    p$x <- p$x / s; p$y <- p$y / s                  # 規格化した座標へ戻す(ヤコビアンは位置と速度を同じ尺度にしたので不変)
    out[[l]] <- list(time = tt[l], points = p, nrot = r2$nrot, nalg = r2$nalg,
                     ntrial = r2$ntrial, status = r2$status, sx = sx, sy = sy)
  }
  list(conf = nz$conf, pos = ts$pos, vel = ts$vel, aic = ts$aic, tt = tt,
       center = nz$center, scale = nz$scale, radius = radius, internal = s, steps = out)
}
