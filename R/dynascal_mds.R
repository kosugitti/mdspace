# DYNASCAL: Chino & Nakagawa (1990) ------------------------------------------------------

#' DYNASCAL: vector fields of change in longitudinal configurations
#'
#' Estimates, at each time point, a two-dimensional vector field (a system of
#' differential equations) that describes how the objects of a series of MDS
#' configurations move, and finds and classifies its singular points (Chino &
#' Nakagawa, 1990). It is a post-processing of configurations: apply an MDS
#' of your choice to the relationship matrix of each time point first, and
#' pass the resulting two-dimensional configurations.
#'
#' The procedure follows the original program DYNASCAL (Chino, 1983, revised
#' August 13, 1990):
#' \enumerate{
#'   \item (optional) Sequential orthogonal Procrustes rotation: each time
#'     point is rotated (and reflected if needed) to the previous rotated one,
#'     with optional shift of the centroid and uniform dilation.
#'   \item (optional) A three-point moving average over time.
#'   \item For each object and each coordinate, a cubic B-spline in time with
#'     `knots` equally spaced knots is fitted by least squares; its value and
#'     derivative at each time point give the position and the velocity.
#'     The AIC (`M log RSS + 2p`) of each fit is returned.
#'   \item At each time point, the velocities of the `n` objects are
#'     interpolated to a `grid` x `grid` lattice (triangulation, local
#'     weighted least squares for the derivatives at the objects, Hermite
#'     interpolation within triangles and weighted local polynomials outside
#'     the convex hull), and the lattice is smoothed by a tensor-product cubic
#'     B-spline with `knots_field` knots on each axis. The rows and columns
#'     with more extrapolated lattice points get less weight.
#'   \item Singular points (zeros of the field) are found by Newton's method
#'     from the 60 lattice points with the smallest speed, tried in four
#'     groups of 15, until the sum of their indices (saddle -1, others +1)
#'     within the disk equals the rotation number of the field along the
#'     circle. Each point is classified from the trace and the determinant
#'     of the Jacobian.
#'   \item (optional) Trajectories: the four separatrices of each saddle,
#'     or, when there is no saddle, one trajectory from each focus.
#' }
#'
#' The following departures from the original program are intentional.
#' The original counted the sum of indices only up to the first saddle,
#' reused stale candidate lists for empty groups, overwrote the group labels
#' of the candidates, and reversed the direction of the last arc of the
#' circle when counting the rotation; these are corrected, and the rotation
#' number is counted by accumulating the change of the direction of the field
#' along the circle. A degenerate singular point (`|det| < 1e-6`) does not
#' abandon the time point: it is reported as `"degenerate"` and its index is
#' the rotation number along a small circle around it. Finally, the original
#' estimated the field in the coordinates of the pen plotter (centimeters on
#' paper), so that the drawing settings entered the estimation. Here the
#' configurations are normalized instead: the centroid of all objects at all
#' time points is moved to the origin and they are divided by one common
#' factor so that the root mean square distance from the origin is 1 (one
#' factor for all time points, so that expansion and contraction are kept).
#' Internally the disk is mapped to the original frame (radius 8), so that
#' the constants of the original program keep their meaning. Since positions
#' and velocities are scaled by the same factor, the Jacobian, its trace and
#' its determinant do not depend on the unit of the configurations.
#'
#' The field is a function of the position only: objects at the same place at
#' the same time are assumed to move in the same way.
#'
#' @section Reading the singular points:
#' Singular points are zeros of an estimated field, and an estimated field
#' has zeros even where the true one has none. In simulations with known
#' fields (seven systems, 15 to 50 objects, nine time points):
#' \itemize{
#'   \item Without error in the configurations, the singular points, their
#'     types and their Jacobians are recovered.
#'   \item When the objects do not move and the configurations differ only by
#'     error, the field is the error itself, and one spurious singular point
#'     per four to six objects appears inside the convex hull at each time
#'     point (about half of them saddles), whatever the size of the error.
#'     The check of the rotation number against the sum of indices passes at
#'     most time points, so it does not reveal them.
#'   \item With error of a few percent of the size of the configurations,
#'     true singular points are missed and spurious ones appear, more so with
#'     more objects (the interpolation passes through every object's noisy
#'     velocity), at the first and last time points (where the derivative of
#'     the time spline is least stable), and near a bifurcation, where the
#'     field is flat.
#' }
#' Before interpreting the singular points, therefore:
#' \enumerate{
#'   \item Look at the size of the error. The residuals of the time spline
#'     give a rough upper bound: with `procrustes = FALSE` and
#'     `moving = FALSE`, they are `(conf[[l]] - center) / scale` minus
#'     `positions[, , l]`, in units of the root mean square size (1) of the
#'     normalized configurations. Separate MDS solutions at each time point
#'     can differ by much more than the change of the structure.
#'   \item Read only the singular points inside the convex hull of the objects
#'     at that time point; points outside rest on extrapolation, and the disk
#'     is common to all time points, so most of it is extrapolated when the
#'     configuration contracts. Discount the first and last time points.
#'   \item When the error is not small, use fewer knots in time (`knots = 2`
#'     or `3`) or the moving average. More knots follow the motion more
#'     closely but also follow the error.
#'   \item Keep only the singular points that stay at about the same place
#'     and of the same type when `knots`, `knots_field` and `moving` are
#'     changed, and from one time point to the next.
#' }
#'
#' @param conf A list of configurations, one per time point. Each element is
#'   an n x 2 matrix (or an `mdspace` object whose `$conf` is used) with the
#'   same n objects. When all elements have row names, they are matched by
#'   name to the first element.
#' @param times Numeric, strictly increasing values of the time points.
#'   Default `seq_along(conf)`.
#' @param procrustes Logical; apply the sequential Procrustes rotation.
#' @param shift Logical; in the Procrustes rotation, also match the
#'   centroids.
#' @param dilation Logical; in the Procrustes rotation, also apply a uniform
#'   dilation (only with `shift = TRUE`).
#' @param moving Logical; apply the three-point moving average (needs at
#'   least four time points).
#' @param knots Number of equally spaced knots, including both ends, of the
#'   cubic B-spline in time. It has `knots + 2` parameters, so at least
#'   `knots + 2` time points are needed.
#' @param grid Number of lattice points on each axis for the interpolation.
#' @param knots_field Number of knots on each axis of the tensor-product
#'   spline of the field.
#' @param smoothness Order k (1, 2 or 3) of continuity of the interpolation
#'   (C^k). It needs `n >= (k + 2)(k + 3) / 2` objects.
#' @param radius Radius of the disk in which singular points are counted, in
#'   normalized coordinates. `NULL` uses the largest distance of an object
#'   from the origin over all time points.
#' @param trajectories Logical; compute trajectories (separatrices).
#' @return An object of class `c("mdspace_dynascal", "mdspace")` with
#'   \describe{
#'     \item{conf}{The smoothed, normalized configuration at the first time
#'       point.}
#'     \item{positions, velocities}{Arrays (n x 2 x time points) of the
#'       smoothed positions and their velocities, in normalized coordinates.}
#'     \item{aic}{AIC of the time spline of each object and coordinate.}
#'     \item{times}{The time points.}
#'     \item{singularities}{A data frame of the singular points of every time
#'       point: `time`, position `x`, `y`, `type` (`"saddle"`,
#'       `"stable_focus"`, `"stable_node"`, `"stable_degenerate_node"`,
#'       `"unstable_focus"`, `"unstable_node"`,
#'       `"unstable_degenerate_node"`, `"center"` or `"degenerate"`),
#'       `index`, `inside` (within the disk), `trace`, `det` and the four
#'       partial derivatives of the field.}
#'     \item{index_check}{A data frame with one row per time point: the
#'       `rotation` number of the field along the circle, the `index_sum` of
#'       the singular points within the disk, the number of candidate
#'       `groups` tried, and `status` (`"ok"` when they agree, `"mismatch"`
#'       or `"not_found"` otherwise).}
#'     \item{trajectories}{A data frame of trajectory points: `time`, `id`,
#'       `from` (row of `singularities`), `kind` (`"unstable"`: forward in
#'       time; `"stable"`: backward in time), `x`, `y`.}
#'     \item{fields}{The estimated fields (spline coefficients, internal).}
#'     \item{center, scale}{The centroid and the factor of the normalization
#'       (normalized = (Procrustes-rotated - center) / scale).}
#'     \item{radius}{The radius of the disk.}
#'   }
#'   `stress` and `niter` are `NA`.
#' @references
#' Chino, N., & Nakagawa, M. (1990). A bifurcation model of change in group
#' structure. *The Japanese Journal of Experimental Social Psychology*,
#' *29*(3), 25-38.
#' @seealso [plot.mdspace_dynascal()]
#' @examples
#' # Objects moving along a linear spiral sink dx/dt = A x
#' A <- matrix(c(-0.3, -1, 1, -0.3), 2, 2)
#' set.seed(1)
#' r <- 3 * sqrt(runif(20)); th <- runif(20, 0, 2 * pi)
#' X0 <- cbind(r * cos(th), r * sin(th))
#' e <- eigen(A)
#' expAt <- function(t) Re(e$vectors %*% diag(exp(e$values * t)) %*% solve(e$vectors))
#' tt <- seq(0, 1.5, by = 0.25)
#' conf <- lapply(tt, function(t) X0 %*% t(expAt(t)))
#' fit <- dynascal_mds(conf, tt, procrustes = FALSE)
#' fit
#' summary(fit)
#' plot(fit, time = 1)
#' @export
dynascal_mds <- function(conf, times = NULL, procrustes = TRUE, shift = TRUE,
                         dilation = FALSE, moving = FALSE, knots = 4, grid = 20,
                         knots_field = 6, smoothness = 1, radius = NULL,
                         trajectories = TRUE) {
  cl <- match.call()
  conf <- .dyn_check_conf(conf)
  M <- length(conf)
  n <- nrow(conf[[1]])
  labels <- rownames(conf[[1]])
  if (is.null(times)) times <- seq_len(M)
  if (!is.numeric(times) || length(times) != M || anyNA(times) || any(diff(times) <= 0)) {
    stop("`times` must be strictly increasing numbers, one per configuration.", call. = FALSE)
  }
  if (!(length(knots) == 1 && knots >= 2 && knots == round(knots))) {
    stop("`knots` must be an integer of at least 2.", call. = FALSE)
  }
  if (M < knots + 2) {
    stop("Too few time points for the time spline: need at least `knots` + 2 = ",
         knots + 2, ".", call. = FALSE)
  }
  if (moving && M < 4) stop("The moving average needs at least 4 time points.", call. = FALSE)
  if (!smoothness %in% 1:3) stop("`smoothness` must be 1, 2 or 3.", call. = FALSE)
  if (n < (smoothness + 2) * (smoothness + 3) / 2) {
    stop("Too few objects: smoothness = ", smoothness, " needs at least ",
         (smoothness + 2) * (smoothness + 3) / 2, " objects.", call. = FALSE)
  }
  if (!(length(knots_field) == 1 && knots_field >= 2 && knots_field == round(knots_field))) {
    stop("`knots_field` must be an integer of at least 2.", call. = FALSE)
  }
  if (!(length(grid) == 1 && grid >= knots_field + 2 && grid == round(grid))) {
    stop("`grid` must be an integer of at least `knots_field` + 2.", call. = FALSE)
  }
  # ---- 前処理・規格化・時間のスプライン ----
  pre <- lapply(conf, unname)
  if (procrustes) pre <- .dyn_procrustes(pre, shift = shift, dilation = dilation)
  if (moving) pre <- .dyn_moving_average(pre, times)
  nz <- .dyn_normalize(pre)
  ts <- .dyn_time_spline(nz$conf, times, knots = knots, degree = 3)
  if (is.null(radius)) radius <- max(sqrt(ts$pos[, 1, ]^2 + ts$pos[, 2, ]^2))
  if (!(is.numeric(radius) && length(radius) == 1 && radius > 0)) {
    stop("`radius` must be a positive number.", call. = FALSE)
  }
  # 内部では円板の半径を原版の既定 XRUE = 8 に写す
  R <- 8
  s <- R / radius
  mesh <- seq(-R, R, length.out = grid)
  # ---- 時点ごとの場・特異点・軌道 ----
  sing <- list(); chk <- list(); trj <- list(); fields <- vector("list", M)
  nrow_sing <- 0L; ntrj <- 0L
  for (l in seq_len(M)) {
    px <- ts$pos[, 1, l] * s; py <- ts$pos[, 2, l] * s
    gx <- .dyn_tripck(px, py, ts$vel[, 1, l] * s, smoothness, -R, -R, R, R, grid, grid)
    gy <- .dyn_tripck(px, py, ts$vel[, 2, l] * s, smoothness, -R, -R, R, R, grid, grid,
                      tri = gx$tri)
    sx <- .dyn_grid_spline(gx$P, gx$IDOM, mesh, mesh, -R, R, knots_field, knots_field)
    sy <- .dyn_grid_spline(gy$P, gy$IDOM, mesh, mesh, -R, R, knots_field, knots_field)
    sx$fitted <- NULL; sy$fitted <- NULL
    fields[[l]] <- list(fx = sx, fy = sy)
    sx$fitted <- .dyn_spline_grid(sx, mesh); sy$fitted <- .dyn_spline_grid(sy, mesh)
    r2 <- .dyn_step2_fixed(sx, sy, mesh, R)
    p <- r2$points
    chk[[l]] <- data.frame(time = times[l], rotation = r2$nrot, index_sum = r2$nalg,
                           groups = r2$ntrial, status = r2$status)
    if (nrow(p)) {
      if (trajectories) {
        for (tr in .dyn_trajectories(sx, sy, p, R)) {
          ntrj <- ntrj + 1L
          trj[[ntrj]] <- data.frame(time = times[l], id = ntrj, from = nrow_sing + tr$from,
                                    kind = tr$kind, x = tr$path[, 1] / s, y = tr$path[, 2] / s)
        }
      }
      sing[[l]] <- data.frame(time = times[l], x = p$x / s, y = p$y / s, type = p$type,
                              index = p$index, inside = p$inside, trace = p$trace, det = p$det,
                              dfx_dx = p$dfx_dx, dfx_dy = p$dfx_dy, dfy_dx = p$dfy_dx,
                              dfy_dy = p$dfy_dy)
      nrow_sing <- nrow_sing + nrow(p)
    }
  }
  empty_sing <- data.frame(time = numeric(0), x = numeric(0), y = numeric(0),
                           type = character(0), index = integer(0), inside = logical(0),
                           trace = numeric(0), det = numeric(0), dfx_dx = numeric(0),
                           dfx_dy = numeric(0), dfy_dx = numeric(0), dfy_dy = numeric(0))
  singularities <- if (nrow_sing) do.call(rbind, sing) else empty_sing
  rownames(singularities) <- NULL
  trajectories_df <- if (ntrj) do.call(rbind, trj) else
    data.frame(time = numeric(0), id = integer(0), from = integer(0), kind = character(0),
               x = numeric(0), y = numeric(0))
  rownames(trajectories_df) <- NULL
  dn <- list(labels, c("x", "y"), format(times))
  pos <- ts$pos; vel <- ts$vel
  dimnames(pos) <- dn; dimnames(vel) <- dn
  aic <- ts$aic
  dimnames(aic) <- list(labels, c("x", "y"))
  conf1 <- pos[, , 1]
  out <- .new_mdspace(model = "dynascal", conf = conf1, data = conf, call = cl,
                      positions = pos, velocities = vel, aic = aic, times = times,
                      singularities = singularities, index_check = do.call(rbind, chk),
                      trajectories = trajectories_df, fields = fields,
                      center = nz$center, scale = nz$scale, radius = radius,
                      internal_scale = s,
                      settings = list(procrustes = procrustes, shift = shift,
                                      dilation = dilation, moving = moving, knots = knots,
                                      grid = grid, knots_field = knots_field,
                                      smoothness = smoothness))
  return(out)
}

# 入力の布置のリストを確かめてそろえる(内部) ----------------------------------------------
.dyn_check_conf <- function(conf) {
  if (!is.list(conf) || inherits(conf, "mdspace") || is.data.frame(conf)) {
    stop("`conf` must be a list of configurations, one per time point.", call. = FALSE)
  }
  if (length(conf) < 2) stop("`conf` needs at least two time points.", call. = FALSE)
  conf <- lapply(conf, function(z) {
    if (inherits(z, "mdspace")) z <- z$conf
    z <- as.matrix(z)
    if (!is.numeric(z) || anyNA(z)) {
      stop("Each configuration must be a numeric matrix without missing values.",
           call. = FALSE)
    }
    if (ncol(z) != 2) stop("Each configuration must be two-dimensional.", call. = FALSE)
    z
  })
  n <- vapply(conf, nrow, integer(1))
  if (any(n != n[1])) {
    stop("All configurations must have the same number of objects.", call. = FALSE)
  }
  rn <- lapply(conf, rownames)
  if (all(!vapply(rn, is.null, logical(1)))) {
    ref <- rn[[1]]
    if (anyDuplicated(ref)) stop("Object names must be unique.", call. = FALSE)
    conf <- lapply(conf, function(z) {
      if (!setequal(rownames(z), ref)) {
        stop("All configurations must contain the same objects.", call. = FALSE)
      }
      z[ref, , drop = FALSE]
    })
  } else {
    conf <- lapply(conf, function(z) {
      rownames(z) <- as.character(seq_len(nrow(z)))
      z
    })
  }
  conf
}

# 格子の上での場の値(内部) ------------------------------------------------------------------
.dyn_spline_grid <- function(sp, mesh) {
  B <- splines::splineDesign(sp$kx, mesh, ord = sp$degree + 1, outer.ok = TRUE)
  B %*% sp$coef %*% t(B)
}

# 規格化した座標の点 (x, y) での場の値(内部) -------------------------------------------------
.dyn_field_values <- function(object, l, x, y) {
  s <- object$internal_scale
  f <- object$fields[[l]]
  cbind(.dyn_spline_eval(f$fx, x * s, y * s), .dyn_spline_eval(f$fy, x * s, y * s)) / s
}

#' @export
print.mdspace_dynascal <- function(x, digits = 4, ...) {
  NextMethod()
  cat("Time points:", length(x$times), " (", paste(format(x$times), collapse = ", "), ")\n",
      sep = "")
  ok <- x$index_check$status == "ok"
  cat("Index check:", sum(ok), "of", length(ok), "time points agree\n")
  cat("Singular points within the disk:",
      paste(vapply(x$times, function(t) sum(x$singularities$time == t &
                                               x$singularities$inside), integer(1)),
            collapse = " "), "\n")
  cat("Normalization: scale", format(signif(x$scale, digits)), " disk radius",
      format(signif(x$radius, digits)), "\n")
  return(invisible(x))
}

#' @export
summary.mdspace_dynascal <- function(object, ...) {
  out <- NextMethod()
  out$extra <- list(
    "Index check (rotation along the circle vs. sum of indices within the disk)" =
      object$index_check,
    "Singular points (normalized coordinates)" =
      object$singularities[, c("time", "x", "y", "type", "index", "inside", "trace", "det")]
  )
  return(out)
}

#' Plot the vector fields estimated by DYNASCAL
#'
#' Draws, for each selected time point, the direction of the estimated field
#' on a lattice (grey arrows of equal length), the smoothed positions and
#' velocities of the objects (blue), the singular points (symbols, see the
#' legend), the trajectories (green), and the disk in which singular points
#' are counted (dotted circle).
#'
#' @param x An object of class `mdspace_dynascal`.
#' @param time Indices of the time points to draw. Default all. Several time
#'   points are drawn in panels.
#' @param field,velocity,trajectories Logical; draw the field, the velocities
#'   of the objects, and the trajectories.
#' @param labels Logical; draw the objects by their labels instead of dots.
#' @param ngrid Number of arrows of the field on each axis.
#' @param legend Logical; add a legend (in an extra panel when several time
#'   points are drawn).
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @export
plot.mdspace_dynascal <- function(x, time = NULL, field = TRUE, velocity = TRUE,
                                  trajectories = TRUE, labels = TRUE, ngrid = 15,
                                  legend = TRUE, ...) {
  M <- length(x$times)
  if (is.null(time)) time <- seq_len(M)
  if (!all(time %in% seq_len(M))) {
    stop("`time` must be indices of the time points (1 to ", M, ").", call. = FALSE)
  }
  np <- length(time) + (legend && length(time) > 1)
  if (np > 1) {
    nc <- ceiling(sqrt(np)); nr <- ceiling(np / nc)
    op <- graphics::par(mfrow = c(nr, nc), mar = c(2.5, 2.5, 2.5, 1))
    on.exit(graphics::par(op))
  }
  sym <- .dyn_symbols()
  for (l in time) {
    .dyn_plot_time(x, l, field, velocity, trajectories, labels, ngrid, sym, ...)
    if (legend && length(time) == 1) {
      graphics::legend("topright", legend = sym$type, pch = sym$pch, col = sym$col,
                       pt.lwd = 2, cex = 0.6, bg = "white")
    }
  }
  if (legend && length(time) > 1) {
    graphics::plot.new()
    graphics::legend("center", legend = sym$type, pch = sym$pch, col = sym$col,
                     pt.cex = 1.3, pt.lwd = 2, bty = "n")
  }
  return(invisible(x))
}

# 特異点の記号と色(安定 = 青・不安定 = 赤・鞍点 = 黒・退化 = 灰)(内部) -------------------
.dyn_symbols <- function() {
  data.frame(
    type = c("saddle", "stable_focus", "stable_node", "stable_degenerate_node",
             "unstable_focus", "unstable_node", "unstable_degenerate_node", "center",
             "degenerate"),
    pch = c(4, 16, 15, 15, 1, 0, 0, 5, 8),
    col = c("black", "blue", "blue", "blue", "red", "red", "red", "darkgreen", "grey40")
  )
}

# 1 時点の図(内部) ---------------------------------------------------------------------
.dyn_plot_time <- function(x, l, field, velocity, trajectories, labels, ngrid, sym, ...) {
  r <- x$radius
  lim <- c(-r, r) * 1.05
  chk <- x$index_check[l, ]
  graphics::plot(NA, xlim = lim, ylim = lim, asp = 1, xlab = "", ylab = "",
                 main = sprintf("t = %s (rotation %d, index sum %d)", format(x$times[l]),
                                chk$rotation, chk$index_sum), ...)
  if (field) {
    g <- seq(-r, r, length.out = ngrid)
    gp <- expand.grid(x = g, y = g)
    v <- .dyn_field_values(x, l, gp$x, gp$y)
    vn <- sqrt(rowSums(v^2))
    ok <- vn > 0
    h <- 0.4 * diff(g[1:2])
    graphics::arrows(gp$x[ok], gp$y[ok], gp$x[ok] + h * v[ok, 1] / vn[ok],
                     gp$y[ok] + h * v[ok, 2] / vn[ok], length = 0.03, col = "grey60")
  }
  th <- seq(0, 2 * pi, length.out = 200)
  graphics::lines(r * cos(th), r * sin(th), lty = 3)
  if (trajectories && nrow(x$trajectories)) {
    tr <- x$trajectories[x$trajectories$time == x$times[l], ]
    for (id in unique(tr$id)) {
      graphics::lines(tr$x[tr$id == id], tr$y[tr$id == id], col = "darkgreen", lwd = 1.5)
    }
  }
  px <- x$positions[, 1, l]; py <- x$positions[, 2, l]
  if (velocity) {
    vmax <- max(sqrt(x$velocities[, 1, ]^2 + x$velocities[, 2, ]^2))
    if (vmax > 0) {
      k <- 0.25 * r / vmax
      graphics::arrows(px, py, px + k * x$velocities[, 1, l], py + k * x$velocities[, 2, l],
                       length = 0.04, col = "blue", lwd = 1.5)
    }
  }
  if (labels) {
    graphics::text(px, py, x$labels, col = "blue", cex = 0.8, font = 2)
  } else {
    graphics::points(px, py, pch = 20, col = "blue")
  }
  p <- x$singularities[x$singularities$time == x$times[l], ]
  if (nrow(p)) {
    m <- match(p$type, sym$type)
    graphics::points(p$x, p$y, pch = sym$pch[m], col = sym$col[m], cex = 2, lwd = 2)
  }
  invisible(NULL)
}
