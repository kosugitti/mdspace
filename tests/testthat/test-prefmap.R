# prefmap_mds()(PREFMAP の 4 段階と属性の当てはめ)のテスト ------------------------

set.seed(20261220)
conf10 <- matrix(stats::rnorm(24), 12, 2, dimnames = list(LETTERS[1:12], NULL))

test_that("each phase equals a hand-made lm fit", {
  s <- stats::rnorm(12)
  d <- data.frame(s = s, x1 = conf10[, 1], x2 = conf10[, 2])
  forms <- list(vector = s ~ x1 + x2,
                circle = s ~ x1 + x2 + I(x1^2 + x2^2),
                ellipse = s ~ x1 + x2 + I(x1^2) + I(x2^2),
                general = s ~ x1 + x2 + I(x1^2) + I(x2^2) + I(x1 * x2))
  for (m in names(forms)) {
    lmf <- stats::lm(forms[[m]], data = d)
    fit <- prefmap_mds(conf10, s, model = m)
    expect_equal(unname(fit$coef[1, ]), unname(stats::coef(lmf)), tolerance = 1e-10, info = m)
    expect_equal(unname(fit$r2), summary(lmf)$r.squared, tolerance = 1e-10, info = m)
    expect_equal(unname(fit$fitted[1, ]), unname(stats::fitted(lmf)), tolerance = 1e-10)
  }
})

test_that("the vector model agrees with smacof::biplotmds and gives direction cosines", {
  skip_if_not_installed("smacof")
  ext <- data.frame(u = stats::rnorm(12), v = stats::rnorm(12))
  # biplotmds は切片なしで当てる(smacof の布置は中心化済み)ので中心化した布置で比べる
  confc <- sweep(conf10, 2, colMeans(conf10))
  obj <- structure(list(conf = confc), class = c("smacofB", "smacof"))
  bp <- smacof::biplotmds(obj, ext, scale = FALSE)
  fit <- prefmap_mds(confc, t(as.matrix(ext)), model = "vector")
  expect_equal(unname(t(fit$coef[, -1])), unname(bp$coefficients), tolerance = 1e-10)
  expect_equal(unname(fit$r2), unname(bp$R2vec), tolerance = 1e-10)
  # 単位ベクトル＝方向余弦
  expect_equal(unname(rowSums(fit$vector^2)), c(1, 1))
  # 第1次元だけで決まる属性は cos = (1, 0)
  fit1 <- prefmap_mds(conf10, 3 * conf10[, 1] + 1, model = "vector")
  expect_equal(unname(fit1$vector[1, ]), c(1, 0), tolerance = 1e-10)
  # 向きを dissimilarity にすると逆を指す
  fit2 <- prefmap_mds(conf10, 3 * conf10[, 1] + 1, model = "vector", direction = "dissimilarity")
  expect_equal(unname(fit2$vector[1, ]), c(-1, 0), tolerance = 1e-10)
})

test_that("ideal points, weights and rotations are recovered without error", {
  y <- c(0.4, -0.3)
  # 円: 好み = 5 - 2 * 距離^2
  s_c <- 5 - 2 * rowSums(sweep(conf10, 2, y)^2)
  fc <- prefmap_mds(conf10, s_c, model = "circle")
  expect_equal(unname(fc$ideal[1, ]), y, tolerance = 1e-10)
  expect_equal(unname(fc$weights[1, ]), 2, tolerance = 1e-10)
  expect_equal(unname(fc$type), "ideal")
  expect_equal(unname(fc$r2), 1)
  # 同じデータを距離の向きで読むと反理想点
  fd <- prefmap_mds(conf10, s_c, model = "circle", direction = "dissimilarity")
  expect_equal(unname(fd$type), "anti-ideal")
  expect_equal(unname(fd$weights[1, ]), -2, tolerance = 1e-10)
  # 楕円: 次元の重み (3, 0.5)
  w <- c(3, 0.5)
  s_e <- 10 - colSums(w * (t(conf10) - y)^2)
  fe <- prefmap_mds(conf10, s_e, model = "ellipse")
  expect_equal(unname(fe$ideal[1, ]), y, tolerance = 1e-10)
  expect_equal(unname(fe$weights[1, ]), w, tolerance = 1e-10)
  # 一般: 30 度回した軸に重み (3, 0.5)
  th <- pi / 6
  Rot <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
  W <- Rot %*% diag(w) %*% t(Rot)
  Z <- sweep(conf10, 2, y)
  s_g <- 10 - rowSums((Z %*% W) * Z)
  fg <- prefmap_mds(conf10, s_g, model = "general")
  expect_equal(unname(fg$ideal[1, ]), y, tolerance = 1e-10)
  expect_equal(unname(fg$weights[1, ]), w, tolerance = 1e-10)
  # 固有ベクトルは符号が不定なので |内積| で比べる
  expect_equal(unname(abs(colSums(fg$rotation[[1]] * Rot))), c(1, 1), tolerance = 1e-10)
  # 鞍点
  s_s <- conf10[, 1]^2 - conf10[, 2]^2
  expect_equal(unname(prefmap_mds(conf10, s_s, model = "ellipse")$type), "saddle")
})

test_that("R-squared is invariant and ideal points move with the configuration", {
  s <- stats::rnorm(12)
  th <- 1.1
  Rot <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
  sh <- c(2, -1)
  conf2 <- sweep(conf10 %*% Rot, 2, sh, "+")
  rownames(conf2) <- rownames(conf10)
  for (m in c("vector", "circle", "general")) {
    a <- prefmap_mds(conf10, s, model = m)
    b <- prefmap_mds(conf2, s, model = m)
    expect_equal(a$r2, b$r2, tolerance = 1e-10, info = m)
    if (m == "vector") {
      expect_equal(b$vector, a$vector %*% Rot, tolerance = 1e-10, ignore_attr = TRUE)
    } else {
      expect_equal(b$ideal, a$ideal %*% Rot + rep(sh, each = 1), tolerance = 1e-10,
                   ignore_attr = TRUE)
    }
  }
  # 楕円(段階 II)は軸に沿う重みなので回転では R^2 が変わりうるが，平行移動では変わらない
  e1 <- prefmap_mds(conf10, s, model = "ellipse")
  e2 <- prefmap_mds(sweep(conf10, 2, sh, "+"), s, model = "ellipse")
  expect_equal(e1$r2, e2$r2, tolerance = 1e-10)
})

test_that("model = 'all' gives monotone R-squared and correct F tests", {
  S <- matrix(stats::rnorm(36), 3, 12, dimnames = list(c("p", "q", "r"), LETTERS[1:12]))
  fit <- prefmap_mds(conf10, S, model = "all")
  expect_named(fit$fits, c("vector", "circle", "ellipse", "general"))
  r2 <- sapply(fit$fits, `[[`, "r2")
  expect_true(all(t(apply(r2, 1, diff)) >= -1e-12))
  # 手計算の F(人 q・ellipse vs circle)
  d <- data.frame(s = S["q", ], x1 = conf10[, 1], x2 = conf10[, 2])
  l1 <- stats::lm(s ~ x1 + x2 + I(x1^2 + x2^2), data = d)
  l2 <- stats::lm(s ~ x1 + x2 + I(x1^2) + I(x2^2), data = d)
  av <- stats::anova(l1, l2)
  row <- fit$phase_test[fit$phase_test$person == "q" &
                          fit$phase_test$test == "ellipse vs circle", ]
  expect_equal(row$F, av$F[2], tolerance = 1e-10)
  expect_equal(row$p, av$`Pr(>F)`[2], tolerance = 1e-10)
  expect_equal(nrow(fit$phase_test), 9)
  # 上の段は general の当てはめ
  expect_identical(fit$coef, fit$fits$general$coef)
})

test_that("names, missing ratings, too few objects and three dimensions", {
  s <- stats::setNames(stats::rnorm(12), LETTERS[12:1])
  a <- prefmap_mds(conf10, s, model = "circle")
  b <- prefmap_mds(conf10, s[LETTERS[1:12]], model = "circle")
  expect_equal(a$coef, b$coef)
  # NA の対象はその人だけ外す
  s2 <- s[LETTERS[1:12]]
  s2[c("B", "E")] <- NA
  f <- prefmap_mds(conf10, s2, model = "circle")
  d <- data.frame(s = s2, x1 = conf10[, 1], x2 = conf10[, 2])
  lmf <- stats::lm(s ~ x1 + x2 + I(x1^2 + x2^2), data = d)
  expect_equal(unname(f$coef[1, ]), unname(stats::coef(lmf)), tolerance = 1e-10)
  expect_equal(unname(f$fits$circle$nobs), 10L)
  expect_true(all(is.na(f$residuals[1, c("B", "E")])))
  expect_false(anyNA(f$fitted))
  # general は 2 次元で 6 母数＝観測 6 では止まる
  expect_error(prefmap_mds(conf10[1:6, ], s[LETTERS[1:6]], model = "general"),
               "needs at least 7")
  s3 <- s2
  s3[c("A", "C", "D", "F", "G")] <- NA
  expect_error(prefmap_mds(conf10, s3, model = "general"), "Person '1'")
  expect_error(prefmap_mds(conf10[, 1, drop = FALSE], s, model = "vector"), "at least 2")
  # 3 次元の一般モデルで真の理想点を回復
  conf3 <- matrix(stats::rnorm(45), 15, 3)
  y <- c(0.2, -0.1, 0.3)
  s_3 <- 1 - rowSums(sweep(conf3, 2, y)^2)
  g3 <- prefmap_mds(conf3, s_3, model = "general")
  expect_equal(unname(g3$ideal[1, ]), y, tolerance = 1e-10)
  expect_equal(length(g3$coef), 10)
})

test_that("predict, print, summary and plot work", {
  S <- rbind(pref = 10 - rowSums(sweep(conf10, 2, c(0.5, -0.5))^2),
             attr = 2 * conf10[, 1])
  fit <- prefmap_mds(conf10, S, model = "all")
  expect_equal(predict(fit), t(fit$fitted))
  P <- matrix(c(0.5, -0.5, 0, 0), 2, byrow = TRUE)
  pr <- predict(fit, P, model = "circle")
  expect_equal(unname(pr[1, "pref"]), 10, tolerance = 1e-10)
  expect_error(predict(prefmap_mds(conf10, S, model = "vector"), P, model = "circle"),
               "was not fitted")
  expect_output(print(fit), "Model: all")
  s <- summary(fit)
  expect_output(print(s), "Phase tests")
  expect_output(print(s), "cos_D1")
  expect_output(print(s), "ideal_D1")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(fit))
  expect_invisible(plot(fit, model = "vector"))
  expect_invisible(plot(fit, model = "vector", person = "attr"))
  expect_invisible(plot(fit, model = "ellipse", person = 1))
  expect_error(plot(fit, dims = c(1, 3)), "two dimensions")
})
