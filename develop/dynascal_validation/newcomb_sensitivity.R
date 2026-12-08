# DYNASCAL の検証: Newcomb の Year 2 で設定を変えたときの特異点の数 ----------------------
# 布置は週ごとの isoMDS((A + A')/2)(20261207_dynascal_demo.R の例 4 と同じ)
here <- "/Users/newton/Library/CloudStorage/Dropbox/Git/mdspace"
devtools::load_all(here, quiet = TRUE)
source(file.path(here, "develop/dynascal_validation/evaluate.R"))   # in_hull

# データ -------------------------------------------------------------------------
newcomb_dir <- "~/Dropbox/Labo/Study：学会発表/日本心理学会/JPA2023TWS_NetworkModeling/Newcomb_Fraternity"
nc_week <- c(0:8, 10:15)
nc_rank <- lapply(1:15, function(w)
  as.matrix(read.csv(file.path(newcomb_dir, sprintf("newfrat%02d.csv", w)), header = FALSE)[, -1]))
nc_conf <- lapply(nc_rank, function(A) MASS::isoMDS((A + t(A)) / 2, k = 2, trace = FALSE)$points)

# 設定の組み合わせ ---------------------------------------------------------------------
settings <- expand.grid(knots = c(2, 3, 4, 6), knots_field = c(4, 6), moving = c(FALSE, TRUE))
rows <- list()
for (i in seq_len(nrow(settings))) {
  s <- settings[i, ]
  fit <- dynascal_mds(nc_conf, nc_week, knots = s$knots, knots_field = s$knots_field,
                      moving = s$moving, trajectories = FALSE)
  S <- fit$singularities
  S$hull <- FALSE
  for (l in seq_along(fit$times)) {
    j <- which(S$time == fit$times[l])
    S$hull[j] <- in_hull(fit$positions[, , l], S$x[j], S$y[j])
  }
  Sh <- S[S$hull, ]
  rows[[i]] <- data.frame(s, ok = sum(fit$index_check$status == "ok"),
                          in_disk = sum(S$inside) / 15, in_hull = nrow(Sh) / 15,
                          saddle = sum(Sh$type == "saddle") / 15,
                          stable = sum(grepl("^stable", Sh$type)) / 15,
                          unstable = sum(grepl("^unstable", Sh$type)) / 15)
}
sens <- do.call(rbind, rows)
saveRDS(sens, file.path(here, "develop/dynascal_validation/newcomb_sensitivity.rds"))
