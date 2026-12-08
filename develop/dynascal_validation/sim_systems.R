# DYNASCAL の検証: 真の場が分かっている力学系とデータの生成 -------------------------------
# 各系は f(p, t)(n × 2 の位置 → 速度)と，時刻 t の真の特異点(位置・型・ヤコビアン)を返す関数を持つ

# 系の定義 ---------------------------------------------------------------------
lin_sys <- function(name, A, region) {
  list(name = name, region = region,
       f = function(p, t) p %*% t(A),
       sing = function(t) {
         list(data.frame(x = 0, y = 0, type = classify_J(A)), list(A))
       })
}

# 型を原版と同じ規則(トレース・行列式・判別式)で
classify_J <- function(J) {
  tr <- sum(diag(J)); dt <- det(J); disc <- tr^2 - 4 * dt
  if (dt < 0) return("saddle")
  if (abs(tr) < 1e-12) return("center")
  s <- if (tr < 0) "stable" else "unstable"
  if (disc < 0) paste0(s, "_focus") else paste0(s, "_node")
}

systems <- list(
  # 線形 4 種(特異点は原点に 1 つ)
  lin_sys("node", diag(c(-0.4, -1.0)), c(-2, 2, -2, 2)),
  lin_sys("saddle", diag(c(0.6, -0.6)), c(-1, 1, -2, 2)),
  lin_sys("spiral", matrix(c(-0.3, -1, 1, -0.3), 2), c(-2, 2, -2, 2)),
  lin_sys("center", matrix(c(0, -1, 1, 0), 2), c(-2, 2, -2, 2)),
  # Duffing: 鞍点 1 つ・らせん型の吸い込み 2 つ
  list(name = "duffing", region = c(-1.8, 1.8, -1.2, 1.2),
       f = function(p, t) cbind(p[, 2], p[, 1] - p[, 1]^3 - 0.5 * p[, 2]),
       sing = function(t) {
         J <- function(x) matrix(c(0, 1 - 3 * x^2, 1, -0.5), 2)
         xs <- c(0, -1, 1)
         Js <- lapply(xs, J)
         list(data.frame(x = xs, y = 0, type = vapply(Js, classify_J, "")), Js)
       }),
  # Van der Pol(mu = 1): 原点はらせん型の湧き出し・周りに極限周期軌道
  list(name = "vanderpol", region = c(-2.5, 2.5, -2.5, 2.5),
       f = function(p, t) cbind(p[, 2], (1 - p[, 1]^2) * p[, 2] - p[, 1]),
       sing = function(t) {
         J <- matrix(c(0, -1, 1, 1), 2)
         list(data.frame(x = 0, y = 0, type = classify_J(J)), list(J))
       }),
  # 熊手型の分岐: x' = mu(t) x - x^3，y' = -0.3 y，mu(t) = -0.5 + t
  # mu < 0 は吸い込み 1 つ，mu > 0 で原点が鞍点になり ±sqrt(mu) に吸い込みが 2 つ生まれる
  list(name = "pitchfork", region = c(-1.5, 1.5, -2, 2),
       f = function(p, t) cbind((-0.5 + t) * p[, 1] - p[, 1]^3, -0.3 * p[, 2]),
       sing = function(t) {
         mu <- -0.5 + t
         J0 <- diag(c(mu, -0.3))
         if (mu <= 0) return(list(data.frame(x = 0, y = 0, type = classify_J(J0)), list(J0)))
         Jn <- diag(c(-2 * mu, -0.3))
         list(data.frame(x = c(0, -sqrt(mu), sqrt(mu)), y = 0,
                         type = c(classify_J(J0), classify_J(Jn), classify_J(Jn))),
              list(J0, Jn, Jn))
       })
)
names(systems) <- vapply(systems, `[[`, "", "name")

# データの生成 ------------------------------------------------------------------
# n 人を領域に一様に置き，RK4(刻み 0.01)で動かして times の位置を取る．
# noise は全時点の布置の RMS に対する比で，位置に正規の誤差を足す
simulate_system <- function(sys, n = 25, times = seq(0, 2, by = 0.25), noise = 0, seed = 1) {
  set.seed(seed)
  r <- sys$region
  p <- cbind(stats::runif(n, r[1], r[2]), stats::runif(n, r[3], r[4]))
  rk4 <- function(p, t, h) {
    k1 <- sys$f(p, t); k2 <- sys$f(p + h / 2 * k1, t + h / 2)
    k3 <- sys$f(p + h / 2 * k2, t + h / 2); k4 <- sys$f(p + h * k3, t + h)
    p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  conf <- vector("list", length(times)); t <- times[1]
  for (l in seq_along(times)) {
    while (t < times[l] - 1e-9) { p <- rk4(p, t, 0.01); t <- t + 0.01 }
    conf[[l]] <- p
  }
  rms <- sqrt(mean(do.call(rbind, lapply(conf, function(z) rowSums(sweep(z, 2, colMeans(z))^2)))))
  if (noise > 0) conf <- lapply(conf, function(z) z + matrix(stats::rnorm(2 * n, 0, noise * rms), n, 2))
  list(conf = conf, times = times)
}
