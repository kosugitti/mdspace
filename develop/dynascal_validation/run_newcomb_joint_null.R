# Newcomb の同時推定の布置(newcomb_joint.R)を動きのないデータ(static)と比べる -------------
# 罰則 lambda = 3・10 × 時間の節点 2・4 の 4 本，各 B = 50
here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
devtools::load_all(here, quiet = TRUE)
vd <- file.path(here, "develop/dynascal_validation")
source(file.path(vd, "null_compare.R"))

nc_week <- c(0:8, 10:15)
jr <- readRDS(file.path(vd, "newcomb_joint.rds"))
jobs <- expand.grid(conf = c("joint_l3", "joint_l10"), knots = c(2, 4), stringsAsFactors = FALSE)

one <- function(i) {
  res <- dyn_null_compare(jr$conf[[jobs$conf[i]]], nc_week, B = 50, type = "static",
                          procrustes = TRUE, knots = jobs$knots[i], seed = i)
  res$fit <- NULL
  c(res, conf = jobs$conf[i], knots = jobs$knots[i])
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  cores <- if (length(args) >= 1) as.integer(args[1]) else 1L
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores, mc.preschedule = FALSE)
  saveRDS(list(results = res, jobs = jobs, elapsed = Sys.time() - t0),
          file.path(vd, "newcomb_joint_null.rds"))
}
