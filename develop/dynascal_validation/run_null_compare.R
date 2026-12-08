# DYNASCAL: 動きのないデータとの比較を，答えの分かる人工データと実データ 2 つで試す ------------------
# 使い方: Rscript run_null_compare.R <コア数> <出力 rds>
# 仕事: データ 7 つ × 作り方 2 つ(static・permute)= 14．各 B = 50
# (source() で読み込んだだけでは走らない)
here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
devtools::load_all(here, quiet = TRUE)
vd <- file.path(here, "develop/dynascal_validation")
source(file.path(vd, "sim_systems.R"))
source(file.path(vd, "null_compare.R"))

# データ ---------------------------------------------------------------------------------
# 人工データ: 誤差 2%・25 人・9 時点(回転なし)．static_null は動きのない系そのもの
static_sys <- list(name = "static", region = c(-2, 2, -2, 2), f = function(p, t) p * 0,
                   sing = function(t) list(data.frame(x = numeric(0), y = numeric(0),
                                                      type = character(0)), list()))
synth <- c("spiral", "duffing", "pitchfork", "node")
datasets <- lapply(synth, function(nm) {
  d <- simulate_system(systems[[nm]], n = 25, noise = 0.02, seed = 7)
  list(name = nm, conf = d$conf, times = d$times, procrustes = FALSE, sys = systems[[nm]])
})
d <- simulate_system(static_sys, n = 25, noise = 0.02, seed = 7)
datasets[[length(datasets) + 1]] <- list(name = "static", conf = d$conf, times = d$times,
                                         procrustes = FALSE, sys = static_sys)
# Newcomb(週ごとの isoMDS)
newcomb_dir <- "~/Dropbox/Labo/Study：学会発表/日本心理学会/JPA2023TWS_NetworkModeling/Newcomb_Fraternity"
nc_conf <- lapply(1:15, function(w) {
  A <- as.matrix(utils::read.csv(file.path(newcomb_dir, sprintf("newfrat%02d.csv", w)), header = FALSE)[, -1])
  MASS::isoMDS((A + t(A)) / 2, k = 2, trace = FALSE)$points
})
datasets[[length(datasets) + 1]] <- list(name = "newcomb", conf = nc_conf, times = c(0:8, 10:15),
                                         procrustes = TRUE, sys = NULL)
# 世界銀行(worldbank.R が作った布置・リポジトリには入れていない)
wb <- readRDS(file.path(vd, "worldbank_results.rds"))
datasets[[length(datasets) + 1]] <- list(name = "worldbank", conf = wb$conf, times = wb$years,
                                         procrustes = FALSE, sys = NULL)
names(datasets) <- vapply(datasets, `[[`, "", "name")

# 観測の特異点が真の特異点か(人工データだけ) ------------------------------------------------------------
label_truth <- function(res, sys, tol = 0.25) {
  P <- res$points
  if (is.null(sys) || nrow(P) == 0) return(P)
  P$true <- vapply(seq_len(nrow(P)), function(k) {
    tr <- sys$sing(P$time[k])[[1]]
    if (nrow(tr) == 0) return(FALSE)
    tx <- (tr$x - res$fit$center[1]) / res$fit$scale
    ty <- (tr$y - res$fit$center[2]) / res$fit$scale
    any(sqrt((tx - P$x[k])^2 + (ty - P$y[k])^2) <= tol & coarse_type(tr$type) == coarse_type(P$type[k]))
  }, logical(1))
  P
}

jobs <- expand.grid(data = names(datasets), type = c("static", "permute"), stringsAsFactors = FALSE)

one <- function(i) {
  ds <- datasets[[jobs$data[i]]]
  res <- dyn_null_compare(ds$conf, ds$times, B = 50, type = jobs$type[i],
                          procrustes = ds$procrustes, knots = 2, seed = i)
  res$points <- label_truth(res, ds$sys)
  res$fit <- NULL
  c(res, data = jobs$data[i])
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  cores <- if (length(args) >= 1) as.integer(args[1]) else 1L
  out <- if (length(args) >= 2) args[2] else "null_compare_results.rds"
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores, mc.preschedule = FALSE)
  saveRDS(list(results = res, jobs = jobs, elapsed = Sys.time() - t0), out)
}
