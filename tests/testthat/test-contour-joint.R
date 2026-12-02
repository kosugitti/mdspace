# 等高線マップモデルの同時推定 contour_joint_mds() のテスト ------------------------------

# 小さな仮想データ(6 か所・60 人・全員が全部の対に答える) ----------------------------------
cj_data <- function(J = 6, N = 60, sig_xi = 0.8, seed = 11) {
  set.seed(seed)
  tau <- matrix(stats::rnorm(J * 2), J, 2)
  delta <- as.matrix(stats::dist(tau))
  pr <- t(utils::combn(J, 2))
  mu <- 2 + 2 * delta[pr] + stats::rnorm(nrow(pr), 0, 0.3)
  dissim <- do.call(rbind, lapply(seq_len(N), function(i) {
    data.frame(person = i, object1 = LETTERS[pr[, 1]], object2 = LETTERS[pr[, 2]],
               value = mu + stats::rnorm(nrow(pr)))
  }))
  Omega <- 1 / (1 + delta^2)
  V <- matrix(stats::rnorm(J), N, J, byrow = TRUE) +
    matrix(stats::rnorm(N * J, 0, sig_xi), N, J) %*% Omega +
    matrix(stats::rnorm(N * J, 0, 0.5), N, J)
  colnames(V) <- LETTERS[seq_len(J)]
  return(list(dissim = dissim, ratings = V, tau = tau))
}

test_that("contour_joint_mds returns a normalized configuration and the test of sigma_xi = 0", {
  d <- cj_data()
  fit <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1)
  expect_s3_class(fit, c("mdspace_contour_joint", "mdspace"))
  expect_equal(dim(fit$conf), c(6L, 2L))
  expect_equal(rownames(fit$conf), LETTERS[1:6])
  expect_equal(unname(colMeans(fit$conf)), c(0, 0), tolerance = 1e-8)
  expect_equal(mean(rowSums(fit$conf^2)), 1, tolerance = 1e-8)
  expect_gte(fit$loglik, fit$loglik0)
  expect_true(fit$test[["p_value"]] >= 0 && fit$test[["p_value"]] <= 1)
  expect_true(fit$beta > 0)
  expect_named(fit$sd, c("sigma", "sigma_mu", "sigma_xi", "sigma_eps"))
  expect_named(fit$se, c("alpha", "beta", "sigma", "sigma_mu", "sigma_xi", "sigma_eps"))
  # 評価に欠測がなければ eta は列平均
  expect_equal(unname(fit$eta), unname(colMeans(d$ratings)))
  # 地図はよく戻る
  expect_gt(cor(as.vector(stats::dist(fit$conf)), as.vector(stats::dist(d$tau))), 0.9)
})

test_that("contour_joint_mds does not depend on the order of the objects", {
  d <- cj_data()
  fit1 <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1, hessian = FALSE)
  perm <- c(4, 2, 6, 1, 5, 3)
  fit2 <- contour_joint_mds(d$dissim, d$ratings[, perm], nrandom = 1, hessian = FALSE)
  expect_equal(fit1$loglik, fit2$loglik, tolerance = 1e-5)
  expect_equal(as.matrix(stats::dist(fit1$conf))[LETTERS[1:6], LETTERS[1:6]],
               as.matrix(stats::dist(fit2$conf))[LETTERS[1:6], LETTERS[1:6]], tolerance = 1e-3)
})

test_that("similarities, object numbers and unnamed columns give the same fit", {
  d <- cj_data()
  fit1 <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1, hessian = FALSE)
  # 類似度: 一定の数から引いた値は反転すると定数のずれだけになる(alpha が吸収)
  ds <- d$dissim
  ds$value <- 20 - ds$value
  fit2 <- contour_joint_mds(ds, d$ratings, type = "similarity", nrandom = 1, hessian = FALSE)
  expect_equal(fit1$loglik, fit2$loglik, tolerance = 1e-5)
  # 対象を番号で
  dn <- d$dissim
  dn$object1 <- match(dn$object1, LETTERS)
  dn$object2 <- match(dn$object2, LETTERS)
  Vn <- unname(d$ratings)
  fit3 <- contour_joint_mds(dn, Vn, nrandom = 1, hessian = FALSE)
  expect_equal(fit1$loglik, fit3$loglik, tolerance = 1e-5)
  # 列の名前が違っていても先頭の 4 列を使う
  names(ds) <- c("id", "a", "b", "s")
  ds$s <- d$dissim$value
  fit4 <- contour_joint_mds(ds, d$ratings, nrandom = 1, hessian = FALSE)
  expect_equal(fit1$loglik, fit4$loglik, tolerance = 1e-5)
})

test_that("the likelihood with missing evaluations agrees with the profile likelihood", {
  d <- cj_data()
  fit <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1, hessian = FALSE)
  # 欠測を扱う形(eta も母数)で，同じ母数と列平均の eta を入れると同じ尤度になる
  ds <- .cj_dissim(d$dissim, LETTERS[1:6], "dissimilarity")
  dat_p <- list(J = 6, P = 2, ps = ds$stats, vd = .cj_vdata(d$ratings))
  vd_f <- .cj_vdata(d$ratings)
  vd_f$free_eta <- TRUE
  vd_f$groups <- list(list(o = 1:6, Y = d$ratings))
  dat_f <- list(J = 6, P = 2, ps = ds$stats, vd = vd_f)
  u <- .cj_start(fit$conf, ds$stats, dat_p)
  par <- c(u, log(c(1, 0.3, 0.5, 0.5)))
  expect_equal(.cj_negll(par, dat_p), .cj_negll(c(par, colMeans(d$ratings)), dat_f))
  # 欠測があっても推定できる
  V <- d$ratings
  V[c(3, 70, 150, 200)] <- NA
  fit2 <- contour_joint_mds(d$dissim, V, nrandom = 1, hessian = FALSE)
  expect_true(is.finite(fit2$loglik))
  expect_length(fit2$eta, 6)
})

test_that("contour_joint_mds works in three dimensions", {
  d <- cj_data()
  fit <- contour_joint_mds(d$dissim, d$ratings, ndim = 3, nrandom = 0, hessian = FALSE)
  expect_equal(dim(fit$conf), c(6L, 3L))
  expect_equal(mean(rowSums(fit$conf^2)), 1, tolerance = 1e-8)
  expect_equal(.cj_ncoord(6, 3), 2 + 3 * 3)
})

test_that("contour_joint_mds stops on bad input", {
  d <- cj_data()
  expect_error(contour_joint_mds(d$dissim, d$ratings, ndim = 1), "ndim")
  bad <- d$dissim
  bad$object1[1] <- "Z"
  expect_error(contour_joint_mds(bad, d$ratings), "not found")
  self <- d$dissim
  self$object2[1] <- self$object1[1]
  expect_error(contour_joint_mds(self, d$ratings), "itself")
  absent <- d$dissim[d$dissim$object1 != "F" & d$dissim$object2 != "F", ]
  expect_error(contour_joint_mds(absent, d$ratings), "No dissimilarity")
  V <- d$ratings
  V[1, ] <- NA
  expect_error(contour_joint_mds(d$dissim, V), "at least one observed")
  expect_error(contour_joint_mds(d$dissim[, 1:3], d$ratings), "data frame")
})

test_that("print, summary and plot work for contour_joint_mds", {
  d <- cj_data()
  fit <- contour_joint_mds(d$dissim, d$ratings, nrandom = 0)
  expect_output(print(fit), "Test of sigma_xi = 0")
  s <- summary(fit)
  expect_named(s$extra, c("Parameters (SE from the Hessian; NA when it is singular)",
                          "Valences (eta)", "Test of sigma_xi = 0"))
  expect_output(print(s), "Valences")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  g <- plot(fit)
  expect_equal(dim(g$z), c(101L, 101L))
  g2 <- plot(fit, type = "persp")
  expect_equal(dim(g2$z), c(41L, 41L))
})

test_that("the analytic gradient agrees with finite differences", {
  d <- cj_data()
  fd_check <- function(dat, par) {
    g <- .cj_grad(par, dat)
    fd <- vapply(seq_along(par), function(i) {
      e <- replace(numeric(length(par)), i, 1e-5)
      (.cj_negll(par + e, dat) - .cj_negll(par - e, dat)) / 2e-5
    }, numeric(1))
    max(abs(g - fd) / pmax(abs(fd), 1))
  }
  ds <- .cj_dissim(d$dissim, LETTERS[1:6], "dissimilarity")
  set.seed(3)
  for (P in 2:3) {
    dat <- list(J = 6, P = P, ps = ds$stats, vd = .cj_vdata(d$ratings))
    par <- c(stats::rnorm(.cj_ncoord(6, P)), 1.5, log(1.8), log(c(1.2, 0.4, 0.7, 0.6)))
    expect_lt(fd_check(dat, par), 1e-5)
  }
  V <- d$ratings
  V[c(3, 70, 150, 200, 260)] <- NA
  dat <- list(J = 6, P = 2, ps = ds$stats, vd = .cj_vdata(V))
  par <- c(stats::rnorm(.cj_ncoord(6, 2)), 1.5, log(1.8), log(c(1.2, 0.4, 0.7, 0.6)), stats::rnorm(6))
  expect_lt(fd_check(dat, par), 1e-5)
})

# 人ごとの切片(intercept = TRUE) --------------------------------------------------------
cj_data_int <- function(sig_kappa = 0.7, ...) {
  d <- cj_data(...)
  set.seed(29)
  d$ratings <- d$ratings + stats::rnorm(nrow(d$ratings), 0, sig_kappa)
  return(d)
}

test_that("intercept = FALSE gives the same fit as before", {
  d <- cj_data()
  fit1 <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1)
  fit2 <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1, intercept = FALSE)
  expect_equal(fit1$loglik, fit2$loglik)
  expect_equal(fit1$sd, fit2$sd)
  expect_false(fit1$intercept)
  # 母数の並びも従来のまま(切片の場所を足さない)
  ds <- .cj_dissim(d$dissim, LETTERS[1:6], "dissimilarity")
  dat_old <- list(J = 6, P = 2, ps = ds$stats, vd = .cj_vdata(d$ratings))
  dat_new <- c(dat_old, intercept = FALSE)
  par <- c(stats::rnorm(.cj_ncoord(6, 2)), 1.5, log(1.8), log(c(1.2, 0.4, 0.7, 0.6)))
  expect_equal(.cj_negll(par, dat_old), .cj_negll(par, dat_new))
  expect_equal(.cj_grad(par, dat_old), .cj_grad(par, dat_new))
})

test_that("contour_joint_mds estimates person intercepts", {
  d <- cj_data_int(N = 200)
  fit0 <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1)
  fit <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1, intercept = TRUE)
  expect_true(fit$intercept)
  expect_named(fit$sd, c("sigma", "sigma_mu", "sigma_xi", "sigma_eps", "sigma_kappa"))
  expect_named(fit$se, c("alpha", "beta", "sigma", "sigma_mu", "sigma_xi", "sigma_eps", "sigma_kappa"))
  expect_gt(fit$loglik, fit0$loglik)
  expect_equal(fit$sd[["sigma_kappa"]], 0.7, tolerance = 0.3)
  # 切片がないと，人ごとの共通のずれを sigma_xi が受け持つ
  expect_lt(fit$sd[["sigma_xi"]], fit0$sd[["sigma_xi"]])
  # 欠測がなければ eta は列平均のまま
  expect_equal(unname(fit$eta), unname(colMeans(d$ratings)))
  # Sigma に sigma_kappa^2 11' が入る
  expect_equal(unname(fit$Sigma),
               unname(fit$sd[["sigma_xi"]]^2 * tcrossprod(fit$omega) +
                        diag(fit$sd[["sigma_eps"]]^2, 6) + fit$sd[["sigma_kappa"]]^2))
  expect_output(print(fit), "sigma_kappa")
  s <- summary(fit)
  expect_true("sigma_kappa" %in% s$extra[[1]]$parameter)
  # 欠測があっても推定できる
  V <- d$ratings
  V[c(3, 70, 150, 200, 260, 900)] <- NA
  fit2 <- contour_joint_mds(d$dissim, V, nrandom = 0, hessian = FALSE, intercept = TRUE)
  expect_true(is.finite(fit2$loglik))
  expect_length(fit2$sd, 5)
  expect_error(contour_joint_mds(d$dissim, d$ratings, intercept = NA), "intercept")
})

test_that("the analytic gradient with intercepts agrees with finite differences", {
  d <- cj_data_int()
  fd_check <- function(dat, par) {
    g <- .cj_grad(par, dat)
    fd <- vapply(seq_along(par), function(i) {
      e <- replace(numeric(length(par)), i, 1e-5)
      (.cj_negll(par + e, dat) - .cj_negll(par - e, dat)) / 2e-5
    }, numeric(1))
    max(abs(g - fd) / pmax(abs(fd), 1))
  }
  ds <- .cj_dissim(d$dissim, LETTERS[1:6], "dissimilarity")
  set.seed(5)
  for (P in 2:3) {
    dat <- list(J = 6, P = P, ps = ds$stats, vd = .cj_vdata(d$ratings), intercept = TRUE)
    par <- c(stats::rnorm(.cj_ncoord(6, P)), 1.5, log(1.8), log(c(1.2, 0.4, 0.7, 0.6, 0.8)))
    expect_lt(fd_check(dat, par), 1e-5)
  }
  V <- d$ratings
  V[c(3, 70, 150, 200, 260)] <- NA
  dat <- list(J = 6, P = 2, ps = ds$stats, vd = .cj_vdata(V), intercept = TRUE)
  par <- c(stats::rnorm(.cj_ncoord(6, 2)), 1.5, log(1.8), log(c(1.2, 0.4, 0.7, 0.6, 0.8)), stats::rnorm(6))
  expect_lt(fd_check(dat, par), 1e-5)
})

test_that("the likelihood with intercepts agrees with the prototype of A7 (contour_compare.R)", {
  skip_on_cran()
  proj <- path.expand("~/Dropbox/02_研究/等高線マップモデル")
  skip_if_not(file.exists(file.path(proj, "code", "contour_compare.R")))
  env <- new.env()
  env$source <- function(file, ...) sys.source(file, envir = env)   # 試作の中の source() も env に読む
  old <- setwd(proj)
  on.exit(setwd(old), add = TRUE)
  sys.source(file.path("code", "contour_compare.R"), envir = env)
  setwd(old)
  d <- cj_data_int()
  J <- 6
  N <- nrow(d$ratings)
  pr <- env$make_pairs(J)
  q <- match(paste(d$dissim$object1, d$dissim$object2), paste(LETTERS[pr$j], LETTERS[pr$k]))
  dat_a <- list(sim = data.frame(i = d$dissim$person, q = q, d = d$dissim$value),
                v = d$ratings, pairs = pr, J = J, N = N)
  ps_a <- env$.ca_pair_stats(dat_a)
  Sv <- crossprod(sweep(d$ratings, 2, colMeans(d$ratings)))
  ds <- .cj_dissim(d$dissim, LETTERS[1:6], "dissimilarity")
  dat <- list(J = J, P = 2, ps = ds$stats, vd = .cj_vdata(d$ratings), intercept = TRUE)
  # 同じ母数で同じ値(試作の並びは sigma_eps，sigma_xi，sigma_kappa の順)
  set.seed(8)
  u <- stats::rnorm(.cj_ncoord(J, 2))
  par <- c(u, 1.5, log(1.8), log(c(1.2, 0.4, 0.7, 0.6, 0.8)))
  par_a <- c(u, 1.5, log(1.8), log(c(1.2, 0.4, 0.6, 0.7, 0.8)))
  expect_equal(.cj_negll(par, dat),
               env$.cc_negll(par_a, dat_a, ps_a, Sv, "contour", intercept = TRUE), tolerance = 1e-10)
  # 最大の対数尤度も一致する
  fa <- env$fit_joint_compare(dat_a, "contour", intercept = TRUE, nrandom = 1)
  fit <- contour_joint_mds(d$dissim, d$ratings, nrandom = 1, hessian = FALSE, intercept = TRUE)
  expect_equal(fit$loglik, fa$loglik, tolerance = 1e-5)
})
