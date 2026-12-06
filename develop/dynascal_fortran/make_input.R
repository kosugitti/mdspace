# 原版 DYNASCAL.F の入力カードを書く関数と，照合用の人工データ
# 使い方: Rscript make_input.R <出力先のフォルダ>

# ---- 入力カードを書く ----
# conf: 時点ごとの N x 2 行列のリスト，tt: 時点の値
# opt: 原版の整数の母数(名前つき)，geom: XRUE など
write_dynascal_deck <- function(conf, tt, file, title = "TEST",
                                opt = list(), geom = list()) {
  N <- nrow(conf[[1]]); M <- length(conf)
  o <- list(ITMAX = 0, KNOTS = 4, KNOTSX = 6, KNOTSY = 6, MX = 20, MY = 20,
            KDIFF = 1, KDEGR = 3, IPLTON = 0, IAXIS = 0, ICOOR = 0, IOU = 5,
            IOUT = 6, IFD1 = 0, IFD2 = 0, IFD3 = 0, IPROCR = 0, NSTEP = 0,
            ITRAJ = 0, IMOVE = 0, LPOUT = 0, IS70 = 0, IDIL = 0, MAXSUP = 0)
  o[names(opt)] <- opt
  g <- list(XRUE = 8, YRUE = 8, HORI = 16, VERT = 16, SHRINK = 1,
            ERCX = 1, ERCY = 1, ERPX = 1, ERPY = 1, XAMAX = 4)
  g[names(geom)] <- geom
  i4 <- function(v) paste(sprintf("%4d", as.integer(v)), collapse = "")
  f8 <- function(v) paste(sprintf("%8.3f", v), collapse = "")
  ints <- c(N, M, unlist(o))
  lines <- c(
    sprintf("%4d%s", 1, title),
    i4(ints[1:11]), i4(ints[12:22]), i4(ints[23:26]),
    paste0(paste(sprintf("%10.7f", c(0, 0)), collapse = ""),
           paste(sprintf("%10.3f", c(0, 0, 1)), collapse = "")),
    f8(unlist(g[c("XRUE", "YRUE", "HORI", "VERT")])),
    f8(unlist(g[c("SHRINK", "ERCX", "ERCY", "ERPX", "ERPY", "XAMAX")]))
  )
  for (l in 1:M) lines <- c(lines, sprintf("TIME %d", l), "SUB")
  # RFMT は 40A4 を 20A4 で読むので 2 行
  lines <- c(lines, "(I4,2F12.7)", "")
  for (l in 1:M) {
    lines <- c(lines, sprintf("%4d", l),
               sprintf("%4d%12.7f%12.7f", 1:N, conf[[l]][, 1], conf[[l]][, 2]))
  }
  tl <- split(tt, ceiling(seq_along(tt) / 5))
  lines <- c(lines,
             vapply(tl, function(v) paste(sprintf("%8.4f", v), collapse = ""), ""),
             i4(rep(15, M)), "   0")
  writeLines(lines, file)
  invisible(file)
}

# ---- 人工データ ----
# (1) 線形のらせんの吸い込み(厳密解)
make_spiral <- function() {
  A <- matrix(c(-0.3, -1, 1, -0.3), 2, 2)
  set.seed(1)
  N <- 20; tt <- seq(0, 1.5, by = 0.25)
  r <- 3 * sqrt(runif(N)); th <- runif(N, 0, 2 * pi)
  X0 <- cbind(r * cos(th), r * sin(th))
  ev <- eigen(A)
  expAt <- function(t) Re(ev$vectors %*% diag(exp(ev$values * t)) %*% solve(ev$vectors))
  list(conf = lapply(tt, function(t) X0 %*% t(expAt(t))), tt = tt)
}

# (2) 鞍点 1 つと吸い込み 2 つ: dx = y, dy = x - x^3 - 0.5 y
#     観測の誤差と時点ごとの回転を足す(プロクラステスで戻す)
make_duffing <- function(N = 25, tt = seq(0, 2, by = 0.25), sd = 0.02) {
  f <- function(p) cbind(p[, 2], p[, 1] - p[, 1]^3 - 0.5 * p[, 2])
  rk4 <- function(p, h) {
    k1 <- f(p); k2 <- f(p + h / 2 * k1); k3 <- f(p + h / 2 * k2); k4 <- f(p + h * k3)
    p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  set.seed(2)
  p <- cbind(runif(N, -1.8, 1.8), runif(N, -1.2, 1.2))
  h <- 0.01; conf <- list(); t <- 0
  for (l in seq_along(tt)) {
    while (t < tt[l] - 1e-9) { p <- rk4(p, h); t <- t + h }
    a <- runif(1, -0.3, 0.3)
    R <- matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2, 2)
    conf[[l]] <- (p + matrix(rnorm(2 * N, 0, sd), N, 2)) %*% R
  }
  list(conf = conf, tt = tt)
}

# ---- 書き出し ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1) {
  s <- make_spiral()
  write_dynascal_deck(s$conf, s$tt, file.path(args[1], "spiral.in"), "SPIRAL SINK")
  d <- make_duffing()
  write_dynascal_deck(d$conf, d$tt, file.path(args[1], "duffing.in"), "DUFFING",
                      opt = list(IPROCR = 1, IMOVE = 1, IS70 = 1))
  saveRDS(list(spiral = s, duffing = d), file.path(args[1], "inputs.rds"))
}
