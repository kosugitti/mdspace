# DYNASCAL(dynascal_mds)のテスト -----------------------------------------------------------
# 原版 DYNASCAL.F との段ごとの照合は develop/20261205_dynascal_check.R
# (原版のビルドが要るのでここでは行わない)．ここでは真の場が分かっている人工データで確かめる

# 線形のらせんの吸い込み dx/dt = A x(誤差なし)
dyn_spiral <- function() {
  A <- matrix(c(-0.3, -1, 1, -0.3), 2, 2)
  set.seed(1)
  r <- 3 * sqrt(stats::runif(20)); th <- stats::runif(20, 0, 2 * pi)
  X0 <- cbind(r * cos(th), r * sin(th))
  e <- eigen(A)
  expAt <- function(t) Re(e$vectors %*% diag(exp(e$values * t)) %*% solve(e$vectors))
  tt <- seq(0, 1.5, by = 0.25)
  list(conf = lapply(tt, function(t) X0 %*% t(expAt(t))), times = tt, A = A)
}

# 鞍点 1 つと吸い込み 2 つ: dx = y, dy = x - x^3 - 0.5 y．誤差と時点ごとの回転を足す
dyn_duffing <- function() {
  f <- function(p) cbind(p[, 2], p[, 1] - p[, 1]^3 - 0.5 * p[, 2])
  rk4 <- function(p, h) {
    k1 <- f(p); k2 <- f(p + h / 2 * k1); k3 <- f(p + h / 2 * k2); k4 <- f(p + h * k3)
    p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  set.seed(2)
  p <- cbind(stats::runif(25, -1.8, 1.8), stats::runif(25, -1.2, 1.2))
  tt <- seq(0, 2, by = 0.25); conf <- list(); t <- 0
  for (l in seq_along(tt)) {
    while (t < tt[l] - 1e-9) { p <- rk4(p, 0.01); t <- t + 0.01 }
    a <- stats::runif(1, -0.3, 0.3)
    R <- matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2, 2)
    conf[[l]] <- (p + matrix(stats::rnorm(50, 0, 0.02), 25, 2)) %*% R
  }
  list(conf = conf, times = tt)
}

test_that("a linear spiral sink is recovered with its Jacobian", {
  d <- dyn_spiral()
  fit <- dynascal_mds(d$conf, d$times, procrustes = FALSE)
  expect_s3_class(fit, c("mdspace_dynascal", "mdspace"), exact = TRUE)
  expect_true(all(fit$index_check$status == "ok"))
  expect_true(all(fit$index_check$rotation == 1))
  s <- fit$singularities[fit$singularities$inside, ]
  expect_equal(nrow(s), length(d$times))
  expect_true(all(s$type == "stable_focus"))
  # 規格化しても位置と速度を同じ係数で割るのでヤコビアンは A のまま
  J <- as.matrix(s[, c("dfx_dx", "dfx_dy", "dfy_dx", "dfy_dy")])
  expect_equal(unname(colMeans(J)), c(-0.3, 1, -1, -0.3), tolerance = 0.01)
  # 吸い込みは布置の重心(原点)にある
  expect_true(all(sqrt(s$x^2 + s$y^2) < 0.05))
  # 鞍点がないので，らせんから 1 本ずつ時間を戻した軌道(外へ広がる)
  expect_setequal(unique(fit$trajectories$kind), "stable")
  expect_equal(length(unique(fit$trajectories$id)), length(d$times))
})

test_that("the result does not depend on the unit or the origin of the configurations", {
  d <- dyn_spiral()
  a <- dynascal_mds(d$conf, d$times, procrustes = FALSE, trajectories = FALSE)
  b <- dynascal_mds(lapply(d$conf, function(z) z * 100 + 5), d$times, procrustes = FALSE,
                    trajectories = FALSE)
  expect_equal(a$singularities, b$singularities, tolerance = 1e-8)
  expect_equal(a$positions, b$positions, tolerance = 1e-8)
  expect_equal(b$scale, 100 * a$scale, tolerance = 1e-8)
})

test_that("a saddle and two sinks are found in the Duffing system", {
  d <- dyn_duffing()
  fit <- dynascal_mds(d$conf, d$times, moving = TRUE)
  chk <- fit$index_check
  expect_true(all(chk$status == "ok"))
  expect_equal(chk$rotation, chk$index_sum)
  s <- fit$singularities[fit$singularities$inside, ]
  # 各時点で円板の中に鞍点がある
  expect_true(all(vapply(d$times, function(t) any(s$time == t & s$type == "saddle"),
                         logical(1))))
  # 指数は鞍点 -1・ほか +1
  expect_true(all(s$index == ifelse(s$type == "saddle", -1L, 1L)))
  # 鞍点からは 4 本の分離線
  tr <- fit$trajectories
  from_saddle <- tr$from %in% which(fit$singularities$type == "saddle")
  expect_true(all(from_saddle))
  nper <- tapply(tr$id, tr$from, function(z) length(unique(z)))
  expect_true(all(nper == 4))
})

test_that("objects are matched by name", {
  d <- dyn_spiral()
  conf <- lapply(d$conf, function(z) {
    rownames(z) <- paste0("p", 1:20)
    z
  })
  a <- dynascal_mds(conf, d$times, procrustes = FALSE, trajectories = FALSE)
  shuffled <- conf
  shuffled[[3]] <- shuffled[[3]][20:1, ]
  b <- dynascal_mds(shuffled, d$times, procrustes = FALSE, trajectories = FALSE)
  expect_equal(a$singularities, b$singularities)
  expect_equal(rownames(a$conf), paste0("p", 1:20))
})

test_that("invalid input is rejected", {
  d <- dyn_spiral()
  expect_error(dynascal_mds(d$conf[[1]]), "list of configurations")
  expect_error(dynascal_mds(d$conf[1]), "at least two")
  expect_error(dynascal_mds(lapply(d$conf, function(z) cbind(z, 0))), "two-dimensional")
  bad <- d$conf; bad[[2]] <- bad[[2]][-1, ]
  expect_error(dynascal_mds(bad), "same number of objects")
  bad <- d$conf; bad[[2]][1, 1] <- NA
  expect_error(dynascal_mds(bad), "missing values")
  expect_error(dynascal_mds(d$conf, times = rev(d$times)), "strictly increasing")
  expect_error(dynascal_mds(d$conf[1:5], d$times[1:5]), "Too few time points")
  expect_error(dynascal_mds(d$conf, d$times, smoothness = 4), "smoothness")
  few <- lapply(d$conf, function(z) z[1:5, ])
  expect_error(dynascal_mds(few, d$times), "Too few objects")
})

test_that("dynascal methods: print, summary, plot", {
  d <- dyn_spiral()
  fit <- dynascal_mds(d$conf, d$times, procrustes = FALSE)
  expect_output(print(fit), "Index check: 7 of 7")
  utils::capture.output(expect_invisible(print(fit)))
  s <- summary(fit)
  expect_s3_class(s, "summary.mdspace")
  expect_output(print(s), "Singular points")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(fit))
  expect_invisible(plot(fit, time = 2, labels = FALSE))
  expect_error(plot(fit, time = 8), "indices of the time points")
})
