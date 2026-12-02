# 等高線マップモデルの同時推定(類似度と評価から布置と誘引価を一度に推定する) ------------------------
# モデルは A7 の清書(02_研究/等高線マップモデル/メモ/20261128_同時推定モデル/)と同じ。記号は MDS 本の表記

#' Joint estimation of the configuration and the valences of a contour map model
#'
#' Estimates an MDS configuration and the valences of a contour map model
#' (Abelson, 1954-55; Kosugi & Fujihara, 2004) from dissimilarity ratings and
#' evaluations (for example, liking ratings) in one probability model, instead
#' of fixing the configuration first and placing the valences on it.
#'
#' With `tau_j` the coordinates of object `j` and
#' `delta_jk = ||tau_j - tau_k||` their distance, the dissimilarity rating
#' `d_ijk` of person `i` for the pair `(j, k)` is modelled in two levels,
#' `d_ijk ~ N(mu_jk, sigma)` and `mu_jk ~ N(alpha + beta delta_jk, sigma_mu)`,
#' where `alpha` is the additive constant (Messick & Abelson, 1956), `beta` the
#' unit of the ratings per unit of the map, and `sigma_mu` the deviation of
#' the pairs from the map. The second argument of `N()` is a standard
#' deviation. A person may rate only some of the pairs.
#'
#' The evaluation `v_ij` of person `i` for object `j` is
#' `v_ij = eta_j + sum_k omega_jk xi_ik + epsilon_ij`, where `eta_j` is the
#' valence of object `j` (free for each object), `xi_ik ~ N(0, sigma_xi)` is
#' the person's own charge on object `k`, spread to nearby objects by the
#' weights of Abelson's field `omega_jk = 1 / (1 + delta_jk^2)`
#' (`omega_jj = 1`), and `epsilon_ij ~ N(0, sigma_eps)`. Integrating out the
#' charges gives `v_i ~ N(eta, sigma_xi^2 Omega Omega + sigma_eps^2 I)`: the
#' mutual influence of the objects enters the covariance of the evaluations.
#' With `eta` free, an influence placed in the mean (`Omega eta`) could not be
#' distinguished from a different `eta`, so it is not part of the model.
#'
#' With `intercept = TRUE`, a person's overall level of liking is added,
#' `v_ij = eta_j + kappa_i + sum_k omega_jk xi_ik + epsilon_ij` with
#' `kappa_i ~ N(0, sigma_kappa)`, so that
#' `v_i ~ N(eta, sigma_kappa^2 11' + sigma_xi^2 Omega Omega + sigma_eps^2 I)`.
#' Without it, a common shift of a person's evaluations can only be taken up
#' by `sigma_xi`, because all the weights are positive. The model without
#' mutual influence (`sigma_xi = 0`) keeps the intercepts.
#'
#' The same distances enter the dissimilarities as means and the evaluations
#' as covariances, so the configuration is estimated from both. Persons in
#' `dissim` and in `ratings` need not be the same people: given the
#' parameters the two kinds of data are independent.
#'
#' Because the weights depend on the absolute size of the distances, the size
#' of the map is fixed: the configuration is centered and scaled so that the
#' mean squared distance of the objects from their centroid is 1, and `beta`
#' carries the unit of the ratings. The reach of the force is thus fixed
#' relative to the spread of the map, as in Abelson's model.
#'
#' `mu` and `xi` are integrated out analytically, so the likelihood is in
#' closed form and is maximized by [stats::optim()] (BFGS, with the analytic
#' gradient) over the
#' coordinates, `alpha`, `log(beta)` and the logarithms of the four (five
#' with `intercept = TRUE`) standard deviations (marginal maximum
#' likelihood). Without missing evaluations the
#' estimate of `eta` is the mean of each column of `ratings` (profile
#' likelihood); with missing evaluations `eta` is estimated together with the
#' other parameters, using the observed part of each person's vector. For
#' computation one object is placed at the origin, a second at distance 1 on
#' the first axis, a third in the plane of the first two axes, and so on;
#' this removes translation, rotation and size, and the likelihood does not
#' depend on the choice. For presentation the configuration is rotated to its
#' principal axes.
#'
#' The likelihood has local optima, mostly in the configuration. The model
#' without mutual influence (`sigma_xi = 0`) is fitted first from the
#' Torgerson solution of the mean dissimilarities and `nrandom` random
#' configurations; the full model is then fitted from the same starts and
#' from the solution of the model without influence, and the best is
#' returned. Comparing the two gives the likelihood ratio test of
#' `sigma_xi = 0`. Because `0` is on the boundary of the parameter space, the
#' null distribution of the statistic is the mixture
#' `1/2 chi^2_0 + 1/2 chi^2_1` (Self & Liang, 1987), and the p value is half
#' that of `chi^2_1`.
#'
#' With `hessian = TRUE`, approximate standard errors of `alpha`, `beta` and
#' the standard deviations are obtained from the Hessian of the negative log
#' likelihood (delta method for the log scale). When `sigma_xi` is close to
#' 0 the Hessian is singular and the standard errors are `NA`; use the test
#' instead. In simulations with 14 objects the maximum likelihood estimates of
#' `sigma_mu` are somewhat small and those of `alpha` and `beta` slightly
#' shifted when there is no mutual influence, because the configuration
#' absorbs part of the deviations of the pairs.
#'
#' @param dissim A data frame with one row per rating and four columns:
#'   person, first object, second object, and the rating. Columns named
#'   `person`, `object1`, `object2` and `value` are used if present; otherwise
#'   the first four columns are used in this order. Objects are given by name
#'   (matched to the column names of `ratings`) or by number.
#' @param ratings A matrix (or data frame) of evaluations with one row per
#'   person and one column per object. Column names, if any, name the objects.
#'   `NA` is allowed; each person needs at least one observed value.
#' @param ndim Number of dimensions (2 or more).
#' @param type `"dissimilarity"` (default) or `"similarity"`. Similarities
#'   are reversed as `max + min - x`.
#' @param intercept Logical; add a random intercept for each person
#'   (`sigma_kappa`) to the evaluations. The default `FALSE` is the model
#'   without it.
#' @param center Value subtracted from the evaluations so that 0 is neutral
#'   (used for the contour map; it does not change the fit).
#' @param nrandom Number of random starts in addition to the Torgerson
#'   start.
#' @param maxit,reltol Passed to [stats::optim()].
#' @param hessian Logical; compute approximate standard errors.
#' @param seed Random seed for the random starts. The state of the random
#'   number generator is restored afterwards. `NULL` uses (and advances) the
#'   current state.
#' @return An object of class `c("mdspace_contour_joint", "mdspace")` with
#'   \describe{
#'     \item{conf}{The configuration (objects x `ndim`), centered with mean
#'       squared distance 1 from the centroid and rotated to principal axes.}
#'     \item{eta}{The valences (after subtracting `center`).}
#'     \item{alpha, beta}{The additive constant and the unit of the ratings.}
#'     \item{sd}{The standard deviations `sigma`, `sigma_mu`, `sigma_xi`,
#'       `sigma_eps`, and with `intercept = TRUE` also `sigma_kappa`.}
#'     \item{omega, Sigma}{The weight matrix and the covariance matrix of the
#'       evaluations.}
#'     \item{fitted}{`alpha + beta delta_jk` for the pairs (objects x
#'       objects).}
#'     \item{loglik, loglik0}{The maximized log likelihood of the model and of
#'       the model with `sigma_xi = 0`.}
#'     \item{test}{The likelihood ratio test of `sigma_xi = 0` (`statistic`,
#'       `p_value`).}
#'     \item{se}{With `hessian = TRUE`, standard errors of `alpha`, `beta` and
#'       the standard deviations (`NULL` if the Hessian is singular).}
#'     \item{starts, best_start, converged}{The log likelihood reached from
#'       each start (the last is the start from the model without influence),
#'       which was best, and whether the optimizer reported convergence.}
#'     \item{npersons_d, npersons_v, nratings_d}{Numbers of persons and of
#'       dissimilarity ratings.}
#'     \item{intercept}{Whether person intercepts are in the model.}
#'   }
#'   `stress` is `NA` because the fit is by likelihood.
#' @references
#' Abelson, R. P. (1954-55). A technique and a model for multi-dimensional
#' attitude scaling. *Public Opinion Quarterly*, *18*(4), 405-418.
#' \doi{10.1086/266533}
#'
#' Kosugi, K., & Fujihara, T. (2004). A technique for mapping attitude by a
#' contour map model. *Behaviormetrika (Kodo Keiryogaku)*, *31*(1), 17-24.
#' (in Japanese)
#'
#' Messick, S. J., & Abelson, R. P. (1956). The additive constant problem in
#' multidimensional scaling. *Psychometrika*, *21*(1), 1-15.
#' \doi{10.1007/BF02289082}
#'
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. *Journal of the American Statistical Association*, *82*(398),
#' 605-610. \doi{10.1080/01621459.1987.10478472}
#' @seealso [contour_mds()] for the contour map on a given configuration,
#'   [plot.mdspace_contour_joint()].
#' @examples
#' set.seed(1)
#' J <- 6
#' tau <- matrix(rnorm(J * 2), J, 2)
#' delta <- as.matrix(dist(tau))
#' pairs <- t(combn(J, 2))
#' dissim <- do.call(rbind, lapply(1:60, function(i) {
#'   data.frame(person = i, object1 = pairs[, 1], object2 = pairs[, 2],
#'              value = 2 + 2 * delta[pairs] + rnorm(nrow(pairs)))
#' }))
#' Omega <- 1 / (1 + delta^2)
#' ratings <- matrix(rnorm(J, 0, 1), 60, J, byrow = TRUE) +
#'   matrix(rnorm(60 * J, 0, 0.8), 60, J) %*% Omega +
#'   matrix(rnorm(60 * J, 0, 0.5), 60, J)
#' fit <- contour_joint_mds(dissim, ratings, nrandom = 2)
#' fit
#' plot(fit)
#' @export
contour_joint_mds <- function(dissim, ratings, ndim = 2,
                              type = c("dissimilarity", "similarity"), intercept = FALSE, center = 0,
                              nrandom = 5, maxit = 5000, reltol = 1e-10,
                              hessian = TRUE, seed = 1) {
  cl <- match.call()
  type <- match.arg(type)
  if (!is.numeric(ndim) || length(ndim) != 1 || ndim < 2 || ndim != round(ndim)) {
    stop("`ndim` must be an integer of 2 or more.")
  }
  if (!is.logical(intercept) || length(intercept) != 1 || is.na(intercept)) {
    stop("`intercept` must be TRUE or FALSE.")
  }
  if (!is.numeric(center) || length(center) != 1 || is.na(center)) {
    stop("`center` must be a single number.")
  }

  # 評価: 人 x 対象の行列 ------------------------------------------------------------
  V <- if (is.data.frame(ratings)) as.matrix(ratings) else ratings
  if (!is.matrix(V) || !is.numeric(V)) {
    stop("`ratings` must be a numeric matrix with one column per object.")
  }
  J <- ncol(V)
  lab <- colnames(V)
  if (is.null(lab)) {
    lab <- as.character(seq_len(J))
  }
  colnames(V) <- lab
  if (any(rowSums(!is.na(V)) == 0)) {
    stop("Each person in `ratings` must have at least one observed value.")
  }
  if (J < ndim + 1) {
    stop(sprintf("At least %d objects are needed for %d dimensions.", ndim + 1, ndim))
  }
  V <- V - center

  # 類似度: 対ごとの人数・平均・平方和 ----------------------------------------------------
  ds <- .cj_dissim(dissim, lab, type)
  P <- ndim
  ps <- ds$stats
  seen <- unique(c(ps$j[ps$n > 0], ps$k[ps$n > 0]))
  if (length(seen) < J) {
    stop(sprintf("No dissimilarity is observed for: %s.",
                 paste(lab[setdiff(seq_len(J), seen)], collapse = ", ")))
  }
  vd <- .cj_vdata(V)
  dat <- list(J = J, P = P, ps = ps, vd = vd, intercept = intercept)

  # 出発点: Torgerson 解と乱数の布置 --------------------------------------------------
  D <- matrix(NA_real_, J, J)
  D[cbind(ps$j, ps$k)] <- ps$mean_d
  D[cbind(ps$k, ps$j)] <- ps$mean_d
  D[is.na(D)] <- mean(ps$mean_d, na.rm = TRUE)
  diag(D) <- 0
  starts <- list(.cj_torgerson(D, P))
  if (nrandom > 0) {
    if (!is.null(seed)) {
      # 呼び出し側の乱数の状態を壊さないよう，終わったら元に戻す
      old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
      on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
      set.seed(seed)
    }
    for (r in seq_len(nrandom)) {
      starts[[r + 1]] <- matrix(stats::rnorm(J * P), J, P)
    }
  }
  sdv <- stats::sd(as.vector(V), na.rm = TRUE)
  sd0 <- log(c(stats::sd(ds$value) / 2, 0.5, sdv / 2, sdv / 2))
  eta0 <- colMeans(V, na.rm = TRUE)
  if (intercept) {
    # 切片の SD の出発点: 人ごとの評価の平均のばらつき(小さすぎないよう下限をつける)
    spm <- stats::sd(rowMeans(V, na.rm = TRUE))
    sd0 <- c(sd0, log(max(if (is.finite(spm)) spm else 0, sdv / 10)))
  }
  inits <- lapply(starts, function(X) {
    c(.cj_start(X, ps, dat), sd0, if (vd$free_eta) eta0 else NULL)
  })
  ixi <- .cj_ncoord(J, P) + 5                                           # log sigma_xi の位置

  # sigma_xi = 0 のモデル -> 全体のモデル(前者の解も出発点に加える) --------------------------------
  fit_from <- function(inits, null) {
    full <- function(par) if (null) append(par, -Inf, after = ixi - 1) else par
    obj <- function(par) .cj_negll(full(par), dat)
    gr <- function(par) {
      g <- tryCatch(.cj_grad(full(par), dat), error = function(e) rep(0, length(full(par))))
      if (null) g[-ixi] else g
    }
    lapply(inits, function(p) {
      f <- stats::optim(p, obj, gr, method = "BFGS", control = list(maxit = maxit, reltol = reltol))
      if (null) f$par <- append(f$par, -Inf, after = ixi - 1)
      f
    })
  }
  fits0 <- fit_from(lapply(inits, function(p) p[-ixi]), null = TRUE)
  vals0 <- vapply(fits0, function(f) f$value, numeric(1))
  p0 <- fits0[[which.min(vals0)]]$par
  p0[ixi] <- log(sdv / 20)
  fits <- fit_from(c(inits, list(p0)), null = FALSE)
  vals <- vapply(fits, function(f) f$value, numeric(1))
  best_start <- which.min(vals)
  best <- fits[[best_start]]
  loglik <- -best$value
  loglik0 <- -min(vals0)
  lr <- max(2 * (loglik - loglik0), 0)

  # 結果を組み立てる(主軸に回す) --------------------------------------------------------
  p <- .cj_unpack(best$par, dat)
  X <- p$tau
  Vr <- svd(X)$v
  conf <- X %*% Vr
  dimnames(conf) <- list(lab, paste0("D", seq_len(P)))
  delta <- as.matrix(stats::dist(conf))
  omega <- 1 / (1 + delta^2)
  dimnames(omega) <- list(lab, lab)
  Sigma <- p$sd[["sigma_xi"]]^2 * tcrossprod(omega) + diag(p$sd[["sigma_eps"]]^2, J)
  if (intercept) {
    Sigma <- Sigma + p$sd[["sigma_kappa"]]^2
  }
  dimnames(Sigma) <- list(lab, lab)
  fitted <- p$alpha + p$beta * delta
  diag(fitted) <- NA
  dimnames(fitted) <- list(lab, lab)
  eta <- stats::setNames(if (vd$free_eta) p$eta else vd$eta, lab)

  se <- NULL
  if (hessian) {
    se <- .cj_se(best$par, dat, p)
  }
  out <- .new_mdspace("contour_joint", conf = conf,
                      niter = unname(best$counts["gradient"]), data = list(dissim = dissim, ratings = ratings),
                      call = cl, eta = eta, alpha = p$alpha, beta = p$beta, sd = p$sd,
                      omega = omega, Sigma = Sigma, fitted = fitted,
                      loglik = loglik, loglik0 = loglik0,
                      test = c(statistic = lr,
                               p_value = if (lr > 0) 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE) else 1),
                      se = se, starts = -vals, best_start = best_start,
                      converged = best$convergence == 0,
                      npersons_d = ds$npersons, npersons_v = nrow(V), nratings_d = length(ds$value),
                      intercept = intercept, center = center, type = type)
  return(out)
}

# 類似度のデータを対ごとの要約にする(内部) ----------------------------------------------
.cj_dissim <- function(dissim, lab, type) {
  if (!is.data.frame(dissim) || ncol(dissim) < 4) {
    stop("`dissim` must be a data frame with person, object1, object2 and value.")
  }
  nm <- c("person", "object1", "object2", "value")
  dd <- if (all(nm %in% names(dissim))) dissim[nm] else stats::setNames(dissim[1:4], nm)
  J <- length(lab)
  to_index <- function(x) {
    if (is.numeric(x)) {
      if (any(!x %in% seq_len(J), na.rm = TRUE)) {
        stop(sprintf("Object numbers in `dissim` must be between 1 and %d.", J))
      }
      return(as.integer(x))
    }
    k <- match(as.character(x), lab)
    if (anyNA(k[!is.na(x)])) {
      stop(sprintf("Objects in `dissim` not found in the columns of `ratings`: %s.",
                   paste(unique(as.character(x)[is.na(k) & !is.na(x)]), collapse = ", ")))
    }
    return(k)
  }
  a <- to_index(dd$object1)
  b <- to_index(dd$object2)
  val <- dd$value
  if (!is.numeric(val)) {
    stop("The ratings in `dissim` must be numeric.")
  }
  ok <- !is.na(a) & !is.na(b) & !is.na(val)
  if (any(a[ok] == b[ok])) {
    stop("`dissim` contains pairs of an object with itself.")
  }
  a <- a[ok]
  b <- b[ok]
  val <- val[ok]
  if (type == "similarity") {
    val <- max(val) + min(val) - val
  }
  j <- pmin(a, b)
  k <- pmax(a, b)
  pr <- t(utils::combn(J, 2))
  q <- match(paste(j, k), paste(pr[, 1], pr[, 2]))
  n <- tabulate(q, nbins = nrow(pr))
  f <- factor(q, levels = seq_len(nrow(pr)))
  mean_d <- as.vector(tapply(val, f, mean))
  ssw <- as.vector(tapply(val, f, function(x) sum((x - mean(x))^2)))
  ssw[is.na(ssw)] <- 0
  return(list(stats = list(j = pr[, 1], k = pr[, 2], n = n, mean_d = mean_d, ssw = ssw),
              value = val, npersons = length(unique(dd$person[ok]))))
}

# 評価のデータを欠測のパタンごとにまとめる(内部) --------------------------------------------
.cj_vdata <- function(V) {
  free_eta <- anyNA(V)
  obs <- !is.na(V)
  key <- apply(obs, 1, function(r) paste(as.integer(r), collapse = ""))
  groups <- lapply(split(seq_len(nrow(V)), key), function(rows) {
    o <- which(obs[rows[1], ])
    list(o = o, Y = V[rows, o, drop = FALSE])
  })
  eta <- colMeans(V, na.rm = TRUE)
  if (!free_eta) {
    S <- crossprod(sweep(V, 2, eta))
    groups <- list(list(o = seq_len(ncol(V)), S = S, n = nrow(V)))
  }
  return(list(free_eta = free_eta, groups = unname(groups), eta = eta))
}

# 座標の母数の数(内部): 点 1 は原点，点 2 は (1, 0, ...)，点 m (3 <= m <= P + 1) は最初の m - 1 軸，残りは自由 --
.cj_ncoord <- function(J, P) {
  m <- seq_len(J)
  return(sum(ifelse(m <= 2, 0, pmin(m - 1, P))))
}

.cj_coords <- function(u, J, P) {
  X <- matrix(0, J, P)
  X[2, 1] <- 1
  pos <- 0
  for (m in seq_len(J)[-(1:2)]) {
    k <- min(m - 1, P)
    X[m, seq_len(k)] <- u[pos + seq_len(k)]
    pos <- pos + k
  }
  X <- sweep(X, 2, colMeans(X))
  return(X * sqrt(J / sum(X^2)))
}

# 母数の並び(内部): 座標，alpha，log beta，log sigma，log sigma_mu，log sigma_xi，log sigma_eps，
#   (切片ありなら log sigma_kappa)，(評価に欠測があれば eta) ------------------------------------------
.cj_nsd <- function(dat) {
  return(4L + isTRUE(dat$intercept))
}

.cj_unpack <- function(par, dat) {
  nc <- .cj_ncoord(dat$J, dat$P)
  ns <- .cj_nsd(dat)
  s <- exp(par[nc + 2 + seq_len(ns)])
  sd <- c(sigma = s[1], sigma_mu = s[2], sigma_xi = s[3], sigma_eps = s[4])
  if (isTRUE(dat$intercept)) {
    sd <- c(sd, sigma_kappa = s[5])
  }
  out <- list(tau = .cj_coords(par[seq_len(nc)], dat$J, dat$P),
              alpha = par[nc + 1], beta = exp(par[nc + 2]), sd = sd)
  if (dat$vd$free_eta) {
    out$eta <- par[nc + 2 + ns + seq_len(dat$J)]
  }
  return(out)
}

# 評価の共分散(内部): sigma_xi^2 Omega Omega + sigma_eps^2 I(+ sigma_kappa^2 11') ------------------
.cj_vcov <- function(sg, OO, J) {
  Sig <- sg[["sigma_xi"]]^2 * OO + diag(sg[["sigma_eps"]]^2, J)
  if ("sigma_kappa" %in% names(sg)) {
    Sig <- Sig + sg[["sigma_kappa"]]^2
  }
  return(Sig)
}

# 布置から出発点の母数を作る(内部) ------------------------------------------------------
# 点 1 を原点へ，点 2 を第 1 軸の (1, 0, ...) へ(QR 分解で回す)。alpha・beta は対ごとの平均非類似度への重みつき回帰
.cj_start <- function(X, ps, dat) {
  J <- dat$J
  P <- dat$P
  X <- sweep(X, 2, X[1, ])
  # 点 2〜P+1 の並びを QR 分解して下三角の形へ回す
  A <- t(X[2:min(J, P + 1), , drop = FALSE])
  Q <- qr.Q(qr(A), complete = TRUE)
  Y <- X %*% Q
  if (Y[2, 1] < 0) Y[, 1] <- -Y[, 1]
  Y <- Y / max(Y[2, 1], 1e-6)
  u <- unlist(lapply(seq_len(J)[-(1:2)], function(m) Y[m, seq_len(min(m - 1, P))]))
  tau <- .cj_coords(u, J, P)
  dl <- as.matrix(stats::dist(tau))[cbind(ps$j, ps$k)]
  ok <- ps$n > 0
  cf <- stats::coef(stats::lm(ps$mean_d[ok] ~ dl[ok], weights = ps$n[ok]))
  b0 <- if (is.finite(cf[2]) && cf[2] > 0) cf[2] else stats::sd(ps$mean_d[ok])
  return(unname(c(u, cf[1], log(b0))))
}

.cj_torgerson <- function(D, P) {
  Z <- suppressWarnings(stats::cmdscale(D, k = P))
  Z <- matrix(Z, nrow = nrow(D))
  if (ncol(Z) < P) {
    Z <- cbind(Z, matrix(stats::rnorm(nrow(D) * (P - ncol(Z)), 0, 0.1), nrow(D)))
  }
  return(Z)
}

# 負の周辺対数尤度(内部) ---------------------------------------------------------------
.cj_negll <- function(par, dat) {
  J <- dat$J
  p <- .cj_unpack(par, dat)
  delta <- as.matrix(stats::dist(p$tau))
  ps <- dat$ps
  sg <- p$sd
  # 類似度: 対ごとに N(m 1, sigma^2 I + sigma_mu^2 11')(固有値は sigma^2 が n-1 個と sigma^2 + n sigma_mu^2)
  ok <- ps$n > 0
  n <- ps$n[ok]
  m <- p$alpha + p$beta * delta[cbind(ps$j, ps$k)][ok]
  a <- sg[["sigma"]]^2 + n * sg[["sigma_mu"]]^2
  ll <- sum(-n / 2 * log(2 * pi) - (n - 1) * log(sg[["sigma"]]) - 0.5 * log(a) -
              ps$ssw[ok] / (2 * sg[["sigma"]]^2) - n * (ps$mean_d[ok] - m)^2 / (2 * a))
  # 評価: v_i ~ N(eta, sigma_xi^2 Omega Omega + sigma_eps^2 I (+ sigma_kappa^2 11'))(欠測のパタンごとに観測した部分だけ)
  Omega <- 1 / (1 + delta^2)
  Sig <- .cj_vcov(sg, tcrossprod(Omega), J)
  if (!all(is.finite(Sig)) || !is.finite(ll)) {
    return(1e10)                                         # 数値的に壊れた点(直線探索の行き過ぎ)
  }
  for (g in dat$vd$groups) {
    R <- tryCatch(chol(Sig[g$o, g$o, drop = FALSE]), error = function(e) NULL)
    if (is.null(R)) {
      return(1e10)
    }
    if (dat$vd$free_eta) {
      E <- sweep(g$Y, 2, p$eta[g$o])
      S <- crossprod(E)
      ng <- nrow(E)
    } else {
      S <- g$S
      ng <- g$n
    }
    ll <- ll - ng * length(g$o) / 2 * log(2 * pi) - ng * sum(log(diag(R))) -
      0.5 * sum(chol2inv(R) * S)
  }
  return(-ll)
}

# 負の周辺対数尤度の勾配(内部・解析的・.cj_negll と同じ母数の並び) ------------------------------------
.cj_grad <- function(par, dat) {
  J <- dat$J
  P <- dat$P
  nc <- .cj_ncoord(J, P)
  p <- .cj_unpack(par, dat)
  tau <- p$tau
  delta <- as.matrix(stats::dist(tau))
  sg <- p$sd
  ps <- dat$ps
  # 類似度の側: 対ごとに m = alpha + beta delta，a = sigma^2 + n sigma_mu^2，r = 平均 - m
  ok <- ps$n > 0
  n <- ps$n[ok]
  jj <- ps$j[ok]
  kk <- ps$k[ok]
  dl <- delta[cbind(jj, kk)]
  a <- sg[["sigma"]]^2 + n * sg[["sigma_mu"]]^2
  r <- ps$mean_d[ok] - p$alpha - p$beta * dl
  gm <- n * r / a                                          # d ll / d m
  s1 <- sg[["sigma"]]
  s2 <- sg[["sigma_mu"]]
  g <- c(alpha = sum(gm), lbeta = p$beta * sum(gm * dl),
         lsig = s1 * sum(-(n - 1) / s1 - s1 / a + ps$ssw[ok] / s1^3 + n * r^2 * s1 / a^2),
         lsmu = s2 * sum(-n * s2 / a + n^2 * r^2 * s2 / a^2))
  Gd <- matrix(0, J, J)                                    # d ll / d delta_jk
  Gd[cbind(jj, kk)] <- p$beta * gm
  Gd <- Gd + t(Gd)
  # 評価の側: d ll = tr(G d Sigma)。欠測のパタンごとに観測した部分の G を足し込む
  Omega <- 1 / (1 + delta^2)
  OO <- tcrossprod(Omega)
  Sig <- .cj_vcov(sg, OO, J)
  G <- matrix(0, J, J)
  g_eta <- numeric(J)
  for (gr in dat$vd$groups) {
    o <- gr$o
    Si <- chol2inv(chol(Sig[o, o, drop = FALSE]))
    if (dat$vd$free_eta) {
      E <- sweep(gr$Y, 2, p$eta[o])
      S <- crossprod(E)
      ng <- nrow(E)
      g_eta[o] <- g_eta[o] + as.vector(Si %*% colSums(E))
    } else {
      S <- gr$S
      ng <- gr$n
    }
    G[o, o] <- G[o, o] + (Si %*% S %*% Si - ng * Si) / 2
  }
  g <- c(g, lsxi = 2 * sg[["sigma_xi"]]^2 * sum(G * OO), lsep = 2 * sg[["sigma_eps"]]^2 * sum(diag(G)))
  if (isTRUE(dat$intercept)) {
    g <- c(g, lskap = 2 * sg[["sigma_kappa"]]^2 * sum(G))   # d Sigma / d sigma_kappa^2 = 11'
  }
  A <- sg[["sigma_xi"]]^2 * (G %*% Omega + Omega %*% G)    # d ll / d Omega_jk(各成分を別々とみて)
  Gd <- Gd + 2 * A * (-2 * delta / (1 + delta^2)^2)        # omega_jk と omega_kj の両方が delta_jk に依る
  # delta -> tau
  W <- Gd / ifelse(delta > 0, delta, Inf)
  diag(W) <- 0
  Gt <- rowSums(W) * tau - W %*% tau
  # tau = c (X - 平均)，c = sqrt(J / S2) -> 足場の X -> 母数 u
  X <- matrix(0, J, P)
  X[2, 1] <- 1
  pos <- 0
  for (m in seq_len(J)[-(1:2)]) {
    k <- min(m - 1, P)
    X[m, seq_len(k)] <- par[pos + seq_len(k)]
    pos <- pos + k
  }
  Xc <- sweep(X, 2, colMeans(X))
  S2 <- sum(Xc^2)
  cc <- sqrt(J / S2)
  H <- cc * Gt - (cc / S2) * sum(Gt * Xc) * Xc
  GX <- sweep(H, 2, colMeans(H))
  gu <- unlist(lapply(seq_len(J)[-(1:2)], function(m) GX[m, seq_len(min(m - 1, P))]))
  out <- c(gu, g)
  if (dat$vd$free_eta) {
    out <- c(out, g_eta)
  }
  return(-unname(out))
}

# ヘッセ行列からの近似標準誤差(内部) --------------------------------------------------------
.cj_se <- function(par, dat, p) {
  H <- tryCatch(stats::optimHess(par, .cj_negll, .cj_grad, dat = dat), error = function(e) NULL)
  V <- if (is.null(H)) NULL else tryCatch(solve(H), error = function(e) NULL)
  if (is.null(V) || any(!is.finite(diag(V))) || any(diag(V) < 0)) {
    return(NULL)
  }
  nc <- .cj_ncoord(dat$J, dat$P)
  k <- 2 + .cj_nsd(dat)
  v <- sqrt(diag(V))[nc + seq_len(k)]
  est <- c(p$alpha, p$beta, p$sd)
  se <- c(v[1], est[2:k] * v[2:k])                        # log の尺度からデルタ法
  return(stats::setNames(se, c("alpha", "beta", names(p$sd))))
}

#' @export
print.mdspace_contour_joint <- function(x, digits = 4, ...) {
  NextMethod()
  cat("Persons: dissimilarities", x$npersons_d, "(ratings:", x$nratings_d, ")",
      " evaluations", x$npersons_v, "\n")
  cat("alpha:", format(round(x$alpha, digits), nsmall = digits),
      " beta:", format(round(x$beta, digits), nsmall = digits), "\n")
  cat("SD:", paste(names(x$sd), format(round(x$sd, digits), nsmall = digits), collapse = "  "), "\n")
  cat("Person intercepts:", if (isTRUE(x$intercept)) "yes (sigma_kappa)" else "no", "\n")
  cat("Log likelihood:", format(round(x$loglik, 2), nsmall = 2), "\n")
  cat(sprintf("Test of sigma_xi = 0: LR = %.2f, p = %.4f (mixture 1/2 chi2_0 + 1/2 chi2_1)\n",
              x$test[["statistic"]], x$test[["p_value"]]))
  if (!isTRUE(x$converged)) {
    cat("Note: the optimizer did not report convergence.\n")
  }
  return(invisible(x))
}

#' @export
summary.mdspace_contour_joint <- function(object, ...) {
  out <- NextMethod()
  est <- c(alpha = object$alpha, beta = object$beta, object$sd)
  par <- data.frame(parameter = names(est), estimate = unname(est),
                    se = if (is.null(object$se)) NA_real_ else unname(object$se[names(est)]))
  out$extra <- list(
    "Parameters (SE from the Hessian; NA when it is singular)" = par,
    "Valences (eta)" = data.frame(object = names(object$eta), eta = unname(object$eta)),
    "Test of sigma_xi = 0" = data.frame(loglik = object$loglik, loglik0 = object$loglik0,
                                        statistic = object$test[["statistic"]],
                                        p_value = object$test[["p_value"]])
  )
  return(out)
}

#' Plot a jointly estimated contour map model
#'
#' Draws the common field of the valences `eta` over the estimated
#' configuration, `V(P) = sum_j eta_j / (1 + d(P, tau_j)^2)`, as a contour map
#' or a valence surface (see [plot.mdspace_contour()]).
#'
#' @param x An object of class `mdspace_contour_joint`.
#' @param ... Passed to [plot.mdspace_contour()] (for example `type`, `dims`,
#'   `nlevels`).
#' @return The grid (`x`, `y`, `z`), invisibly.
#' @export
plot.mdspace_contour_joint <- function(x, ...) {
  cm <- contour_mds(x$conf, x$eta)
  return(plot(cm, ...))
}
