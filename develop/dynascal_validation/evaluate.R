# DYNASCAL の検証: 推定した特異点を真の特異点と突き合わせる --------------------------------
# procrustes = FALSE で当てるので，規格化した座標 = (生の座標 - center) / scale．
# ヤコビアンは規格化によらない(位置と速度を同じ係数で割る)ので真の J とそのまま比べる

coarse_type <- function(type) {
  ifelse(type == "saddle", "saddle",
         ifelse(grepl("^stable", type), "stable",
                ifelse(grepl("^unstable", type), "unstable", type)))
}

# 点がその時点の(平滑後の)布置の凸包の中か
in_hull <- function(P, x, y) {
  H <- P[grDevices::chull(P), , drop = FALSE]
  vapply(seq_along(x), function(j) {
    v <- sweep(H, 2, c(x[j], y[j])); w <- v[c(2:nrow(v), 1), , drop = FALSE]
    cr <- v[, 1] * w[, 2] - v[, 2] * w[, 1]
    all(cr > 0) || all(cr < 0)
  }, logical(1))
}

# 1 回の当てはめを時点ごとに評価する．match_tol は規格化した単位(全体の RMS = 1)
evaluate_fit <- function(fit, sys, match_tol = 0.25) {
  out <- list()
  S <- fit$singularities
  for (l in seq_along(fit$times)) {
    t <- fit$times[l]
    tr <- sys$sing(t)
    truth <- tr[[1]]
    truth$x <- (truth$x - fit$center[1]) / fit$scale
    truth$y <- (truth$y - fit$center[2]) / fit$scale
    truth$inside <- sqrt(truth$x^2 + truth$y^2) <= fit$radius
    P <- fit$positions[, , l]
    truth$hull <- in_hull(P, truth$x, truth$y)
    est <- S[S$time == t & S$inside, ]
    est_hull <- in_hull(P, est$x, est$y)
    used <- rep(FALSE, nrow(est))
    for (k in which(truth$inside)) {
      d <- sqrt((est$x - truth$x[k])^2 + (est$y - truth$y[k])^2)
      d[used] <- Inf
      j <- if (length(d)) which.min(d) else integer(0)
      hit <- length(j) == 1 && d[j] <= match_tol
      Jt <- tr[[2]][[k]]
      row <- data.frame(time = t, true_type = truth$type[k], in_hull = truth$hull[k], found = hit,
                        dist = if (length(j)) d[j] else NA_real_,
                        est_type = if (hit) est$type[j] else NA_character_,
                        type_exact = hit && est$type[j] == truth$type[k],
                        type_coarse = hit && coarse_type(est$type[j]) == coarse_type(truth$type[k]),
                        J_err = if (hit) max(abs(c(est$dfx_dx[j] - Jt[1, 1], est$dfx_dy[j] - Jt[1, 2],
                                                   est$dfy_dx[j] - Jt[2, 1], est$dfy_dy[j] - Jt[2, 2])))
                                else NA_real_)
      if (hit) used[j] <- TRUE
      out[[length(out) + 1]] <- row
    }
    # 真の点に当たらなかった推定の点 = 余分な点
    attr_sp <- data.frame(time = t, n_true = sum(truth$inside), n_est = nrow(est),
                          spurious = sum(!used), spurious_hull = sum(!used & est_hull),
                          status = fit$index_check$status[l])
    out[[length(out) + 1]] <- attr_sp
  }
  pts <- do.call(rbind, Filter(function(z) "found" %in% names(z), out))
  per_time <- do.call(rbind, Filter(function(z) "spurious" %in% names(z), out))
  list(points = pts, per_time = per_time)
}

# 時点をまとめた要約(1 回の当てはめにつき 1 行)
summarize_eval <- function(ev) {
  p <- ev$points; q <- ev$per_time
  data.frame(n_true = nrow(p), recall = mean(p$found),
             type_exact = if (any(p$found)) mean(p$type_exact[p$found]) else NA,
             type_coarse = if (any(p$found)) mean(p$type_coarse[p$found]) else NA,
             med_dist = if (any(p$found)) stats::median(p$dist[p$found]) else NA,
             med_J_err = if (any(p$found)) stats::median(p$J_err[p$found]) else NA,
             recall_hull = if (any(p$in_hull)) mean(p$found[p$in_hull]) else NA,
             spurious_per_time = mean(q$spurious),
             spurious_hull_per_time = mean(q$spurious_hull),
             status_ok = mean(q$status == "ok"))
}
