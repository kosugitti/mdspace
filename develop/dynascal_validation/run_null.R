# DYNASCAL の検証: 動きのないデータで余分な特異点がどれだけ出るか -------------------------------
# 真の特異点は 0 個．見つかった点はすべて余分な点
# 系: static(布置は止まっていて誤差だけで揺れる)，uniform(全員が同じ速度で平行に動く)
# 使い方: Rscript run_null.R <コア数> <出力 rds>
# (source() で読み込んだだけでは全条件は走らない．走らせるのは Rscript で起動したときだけ)

here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
devtools::load_all(here, quiet = TRUE)
source(file.path(here, "develop/dynascal_validation/sim_systems.R"))
source(file.path(here, "develop/dynascal_validation/evaluate.R"))

# 特異点のない系 ---------------------------------------------------------------------
no_sing <- function(t) list(data.frame(x = numeric(0), y = numeric(0), type = character(0)), list())
null_systems <- list(
  static = list(name = "static", region = c(-2, 2, -2, 2),
                f = function(p, t) p * 0, sing = no_sing),
  uniform = list(name = "uniform", region = c(-2, 2, -2, 2),
                 f = function(p, t) cbind(rep(0.3, nrow(p)), rep(0.1, nrow(p))), sing = no_sing)
)

# 条件の表(誤差 0 の static は速度がどこも 0 なので除く) ------------------------------------
grid <- expand.grid(system = names(null_systems), noise = c(0, 0.01, 0.02, 0.05),
                    n = c(15, 25, 50), knots = c(2, 4), rep = 1:10, stringsAsFactors = FALSE)
grid <- grid[!(grid$system == "static" & grid$noise == 0), ]

# 1 条件: 時点ごとに推定の点の数(円板の中・凸包の中)と鞍点の数 ---------------------------------
one <- function(i) {
  g <- grid[i, ]
  d <- simulate_system(null_systems[[g$system]], n = g$n, noise = g$noise, seed = 1000 * g$rep + g$n)
  fit <- tryCatch(dynascal_mds(d$conf, d$times, procrustes = FALSE, trajectories = FALSE,
                               knots = g$knots), error = function(e) conditionMessage(e))
  if (is.character(fit)) return(data.frame(g, error = fit, time = NA, n_est = NA,
                                           spurious_hull = NA, status = NA, n_saddle = NA))
  q <- evaluate_fit(fit, null_systems[[g$system]])$per_time
  S <- fit$singularities[fit$singularities$inside, ]
  data.frame(g[rep(1, nrow(q)), ], error = NA, q[, c("time", "n_est", "spurious_hull", "status")],
             n_saddle = as.vector(table(factor(S$time[S$type == "saddle"], levels = fit$times))),
             row.names = NULL)
}

# 全条件(Rscript で起動したときだけ) ---------------------------------------------------------
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  cores <- if (length(args) >= 1) as.integer(args[1]) else 1L
  out <- if (length(args) >= 2) args[2] else "null_results.rds"
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores)
  saveRDS(list(per_time = do.call(rbind, res), elapsed = Sys.time() - t0), out)
}
