# DYNASCAL の検証: 条件を組み合わせた反復シミュレーション -------------------------------
# 使い方: Rscript run_grid.R <コア数> <出力 rds>
# 条件: 系 7 × 誤差 4 × 人数 3 × 時間の節点 2 × 反復 10 = 1680 回の当てはめ
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 1L
out <- if (length(args) >= 2) args[2] else "grid_results.rds"

here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
devtools::load_all(here, quiet = TRUE)
source(file.path(here, "develop/dynascal_validation/sim_systems.R"))
source(file.path(here, "develop/dynascal_validation/evaluate.R"))

# 条件の表 -----------------------------------------------------------------------
grid <- expand.grid(system = names(systems), noise = c(0, 0.01, 0.02, 0.05),
                    n = c(15, 25, 50), knots = c(2, 4), rep = 1:10,
                    stringsAsFactors = FALSE)

# 1 条件の当てはめと評価 ---------------------------------------------------------------
one <- function(i) {
  g <- grid[i, ]
  d <- simulate_system(systems[[g$system]], n = g$n, noise = g$noise, seed = 1000 * g$rep + g$n)
  fit <- tryCatch(dynascal_mds(d$conf, d$times, procrustes = FALSE, trajectories = FALSE,
                               knots = g$knots), error = function(e) conditionMessage(e))
  if (is.character(fit)) return(list(summary = cbind(g, error = fit), points = NULL))
  ev <- evaluate_fit(fit, systems[[g$system]])
  list(summary = cbind(g, error = NA, summarize_eval(ev)),
       points = cbind(g[rep(1, nrow(ev$points)), ], ev$points, row.names = NULL),
       per_time = cbind(g[rep(1, nrow(ev$per_time)), ], ev$per_time, row.names = NULL))
}

t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores)
bind <- function(k) do.call(rbind, lapply(res, `[[`, k))
saveRDS(list(summary = bind("summary"), points = bind("points"), per_time = bind("per_time"),
             elapsed = Sys.time() - t0, session = sessionInfo()), out)
