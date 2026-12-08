# DYNASCAL の事例: Newcomb の Year 2 の布置を全週まとめて推定し直す -------------------
# 週ごとに別々の isoMDS では布置の誤差が約 50%(設計メモ 11.2)。
# 隣の週との差に罰則をつけた順序の SMACOF で全週を同時に解き，
# 各週の当てはまり(stress-1)と時間のスプラインの残差・特異点の数がどう変わるかを見る。
# 罰則が強いほど残差は作りとして小さくなるので，stress の悪化と並べて読む。
here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
devtools::load_all(here, quiet = TRUE)
vd <- file.path(here, "develop/dynascal_validation")
source(file.path(vd, "evaluate.R"))   # in_hull

# データ -------------------------------------------------------------------------
newcomb_dir <- "~/Dropbox/Labo/Study：学会発表/日本心理学会/JPA2023TWS_NetworkModeling/Newcomb_Fraternity"
nc_week <- c(0:8, 10:15)
nc_rank <- lapply(1:15, function(w)
  as.matrix(read.csv(file.path(newcomb_dir, sprintf("newfrat%02d.csv", w)), header = FALSE)[, -1]))
nc_delta <- lapply(nc_rank, function(A) {
  D <- (A + t(A)) / 2
  diag(D) <- 0
  D
})

# 罰則つきの順序 SMACOF -------------------------------------------------------------
# 目的: sum_w sum_{i<j} (d_ij(X_w) - dhat_ij^w)^2 + lambda sum_w |X_w - X_{w-1}|^2 / dt_w
# dhat は週ごとに delta の順序への単調回帰(二次の結びは無視)，平方和 n(n-1)/2 に規格化。
.norm_dhat <- function(v, n) v * sqrt(n * (n - 1) / 2 / sum(v^2))

.dhat_ordinal <- function(d, delta) {
  o <- order(delta)
  out <- numeric(length(d))
  out[o] <- stats::isoreg(d[o])$yf
  out
}

joint_smacof <- function(delta, times, lambda = 0, ndim = 2, maxit = 2000, eps = 1e-9,
                         init = NULL) {
  W <- length(delta)
  n <- nrow(delta[[1]])
  low <- lower.tri(delta[[1]])
  dl <- lapply(delta, function(D) D[low])
  # 出発点: 全週の平均の古典的 MDS
  if (is.null(init)) {
    X0 <- stats::cmdscale(Reduce(`+`, delta) / W, k = ndim)
    init <- rep(list(X0), W)
  }
  X <- init
  # 時間の重みつきのラプラシアン(週 9 の欠けは dt = 2)
  dt <- diff(times)
  L <- matrix(0, W, W)
  for (k in seq_along(dt)) {
    a <- 1 / dt[k]
    L[k, k] <- L[k, k] + a; L[k + 1, k + 1] <- L[k + 1, k + 1] + a
    L[k, k + 1] <- L[k, k + 1] - a; L[k + 1, k] <- L[k + 1, k] - a
  }
  V <- n * diag(n) - matrix(1, n, n)
  M <- kronecker(diag(W), V) + lambda * kronecker(L, diag(n))
  Minv <- solve(M + kronecker(diag(W), matrix(1, n, n) / n))   # 週ごとの平行移動の不定を除く
  loss_old <- Inf
  for (it in seq_len(maxit)) {
    rhs <- matrix(0, n * W, ndim)
    stress <- numeric(W)
    for (w in seq_len(W)) {
      Dm <- as.matrix(stats::dist(X[[w]]))
      dhat <- .norm_dhat(.dhat_ordinal(Dm[low], dl[[w]]), n)
      stress[w] <- sum((Dm[low] - dhat)^2)
      H <- matrix(0, n, n)
      H[low] <- dhat
      H <- H + t(H)
      Bm <- -ifelse(Dm > 0, H / Dm, 0)
      diag(Bm) <- -rowSums(Bm)
      rhs[(w - 1) * n + seq_len(n), ] <- Bm %*% X[[w]]
    }
    pen <- 0
    for (k in seq_along(dt)) pen <- pen + sum((X[[k + 1]] - X[[k]])^2) / dt[k]
    loss <- sum(stress) + lambda * pen
    if (loss_old - loss < eps * loss_old) break
    loss_old <- loss
    Xs <- Minv %*% rhs
    X <- lapply(seq_len(W), function(w) Xs[(w - 1) * n + seq_len(n), , drop = FALSE])
  }
  stress1 <- sapply(seq_len(W), function(w) {
    d <- stats::dist(X[[w]])
    dhat <- .norm_dhat(.dhat_ordinal(as.vector(d), dl[[w]]), n)
    sqrt(sum((d - dhat)^2) / sum(d^2))
  })
  list(conf = X, stress1 = stress1, niter = it, loss = loss)
}

# 規格化した布置と時間のスプラインの差(worldbank.R と同じ定義) ------------------------
rel_noise <- function(conf, tt, knots, procrustes = TRUE) {
  if (procrustes) conf <- .dyn_procrustes(conf, shift = TRUE, dilation = FALSE)
  nz <- .dyn_normalize(conf)$conf
  ts <- .dyn_time_spline(nz, tt, knots = knots)
  X <- simplify2array(nz)
  sqrt(mean((X - ts$pos)^2) * 2)
}

hull_count <- function(fit) {
  S <- fit$singularities
  h <- unlist(lapply(seq_along(fit$times), function(l) {
    j <- which(S$time == fit$times[l])
    in_hull(fit$positions[, , l], S$x[j], S$y[j])
  }))
  sum(h) / length(fit$times)
}

# 比べる布置 -----------------------------------------------------------------------
if (sys.nframe() == 0L) {
  conf_list <- list(
    isoMDS = lapply(nc_delta, function(D) MASS::isoMDS(D, k = 2, trace = FALSE)$points)
  )
  stress_list <- list(isoMDS = sapply(nc_delta, function(D)
    MASS::isoMDS(D, k = 2, trace = FALSE)$stress / 100))
  lambdas <- c(0, 1, 3, 10, 30)
  for (lam in lambdas) {
    js <- joint_smacof(nc_delta, nc_week, lambda = lam)
    nm <- paste0("joint_l", lam)
    conf_list[[nm]] <- js$conf
    stress_list[[nm]] <- js$stress1
  }
  summ <- do.call(rbind, lapply(names(conf_list), function(nm) {
    cf <- conf_list[[nm]]
    data.frame(conf = nm,
               stress1 = mean(stress_list[[nm]]),
               noise_k2 = rel_noise(cf, nc_week, 2),
               noise_k4 = rel_noise(cf, nc_week, 4),
               hull_k2 = hull_count(dynascal_mds(cf, nc_week, knots = 2, trajectories = FALSE)),
               hull_k4 = hull_count(dynascal_mds(cf, nc_week, knots = 4, trajectories = FALSE)))
  }))
  saveRDS(list(summary = summ, conf = conf_list, stress = stress_list),
          file.path(vd, "newcomb_joint.rds"))
}
