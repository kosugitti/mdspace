# DYNASCAL の直した版(.dyn_step2_fixed・.dyn_fit)を確かめる
# 使い方: Rscript develop/20261207_dynascal_fixed_check.R <原版の出力のあるフォルダ>
#   (1) 原版の平滑後の場(fort.93)に原版どおりの版と直した版を当てて特異点を並べる
#   (2) 規格化つきの通しの流れ(らせん・Duffing)と，尺度を変えても答えが同じこと
source("develop/dynascal_port.R")
args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args)) args[1] else "/private/tmp/claude-501/s/699210926545/scratchpad/dynascal"
inp <- readRDS(file.path(base, "inputs.rds"))

# ---- (1) 原版の場で比べる ----
mesh <- seq(-8, 8, length.out = 20)
kx <- .dyn_knots(-8, 8, 6, 3)
B <- splines::splineDesign(kx, mesh, ord = 4, outer.ok = TRUE); Bp <- solve(crossprod(B), t(B))
for (case in c("spiral", "duffing")) {
  f93 <- read.table(file.path(base, sprintf("out_%s_d/fort.93", case)))
  M <- max(f93[, 1]); st <- .dyn_new_state()
  for (l in seq_len(M)) {
    fl <- f93[f93[, 1] == l, ]; FX <- matrix(0, 20, 20); FY <- FX
    FX[as.matrix(fl[, 2:3])] <- fl[, 4]; FY[as.matrix(fl[, 2:3])] <- fl[, 5]
    mk <- function(Fm) list(coef = Bp %*% Fm %*% t(Bp), kx = kx, ky = kx, degree = 3, fitted = Fm)
    c2 <- .dyn_step2_compat(st, mk(FX), mk(FY), mesh, 8)
    f2 <- .dyn_step2_fixed(mk(FX), mk(FY), mesh, 8)
    lc <- c2$log[[length(c2$log)]]
    cat(sprintf("%s t%d | compat %-9s nrot=%s alg=%s pts=%s | fixed %-8s nrot=%d alg=%d trial=%d: %s\n",
      case, l, c2$status, format(lc$nrot), format(lc$nalg),
      paste(sprintf("%s(%.2f,%.2f)", lc$pat, lc$x, lc$y), collapse = " "),
      f2$status, f2$nrot, f2$nalg, f2$ntrial,
      paste(sprintf("%s(%.2f,%.2f)%s", f2$points$type, f2$points$x, f2$points$y,
                    ifelse(f2$points$inside, "", "*")), collapse = " ")))
  }
}

# ---- (2) 通しの流れ ----
show <- function(f, lab) {
  cat(sprintf("== %s scale=%.3f radius=%.3f\n", lab, f$scale, f$radius))
  for (s in f$steps) cat(sprintf("t=%.2f %-8s nrot=%d alg=%d trial=%d: %s\n", s$time, s$status, s$nrot, s$nalg, s$ntrial,
    paste(sprintf("%s(%.2f,%.2f)%s", s$points$type, s$points$x, s$points$y, ifelse(s$points$inside, "", "*")), collapse = " ")))
}
f1 <- .dyn_fit(inp$spiral$conf, inp$spiral$tt, procrustes = FALSE); show(f1, "spiral")
# ヤコビアン: 規格化しても A/1 のまま(時間の単位だけ)になるか
print(round(unlist(f1$steps[[4]]$points[1, c("dfx_dx","dfx_dy","dfy_dx","dfy_dy")]), 3))
f2 <- .dyn_fit(inp$duffing$conf, inp$duffing$tt, moving = TRUE); show(f2, "duffing")
# 尺度を 100 倍しても同じ答えか
f3 <- .dyn_fit(lapply(inp$duffing$conf, function(z) z * 100 + 5), inp$duffing$tt, moving = TRUE)
cat("scale invariance:", all.equal(f2$steps[[5]]$points, f3$steps[[5]]$points), "\n")
