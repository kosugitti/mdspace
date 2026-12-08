# DYNASCAL: vector fields of change in longitudinal configurations

Estimates, at each time point, a two-dimensional vector field (a system
of differential equations) that describes how the objects of a series of
MDS configurations move, and finds and classifies its singular points
(Chino & Nakagawa, 1990). It is a post-processing of configurations:
apply an MDS of your choice to the relationship matrix of each time
point first, and pass the resulting two-dimensional configurations.

## Usage

``` r
dynascal_mds(
  conf,
  times = NULL,
  procrustes = TRUE,
  shift = TRUE,
  dilation = FALSE,
  moving = FALSE,
  knots = 4,
  grid = 20,
  knots_field = 6,
  smoothness = 1,
  radius = NULL,
  trajectories = TRUE
)
```

## Arguments

- conf:

  A list of configurations, one per time point. Each element is an n x 2
  matrix (or an `mdspace` object whose `$conf` is used) with the same n
  objects. When all elements have row names, they are matched by name to
  the first element.

- times:

  Numeric, strictly increasing values of the time points. Default
  `seq_along(conf)`.

- procrustes:

  Logical; apply the sequential Procrustes rotation.

- shift:

  Logical; in the Procrustes rotation, also match the centroids.

- dilation:

  Logical; in the Procrustes rotation, also apply a uniform dilation
  (only with `shift = TRUE`).

- moving:

  Logical; apply the three-point moving average (needs at least four
  time points).

- knots:

  Number of equally spaced knots, including both ends, of the cubic
  B-spline in time. It has `knots + 2` parameters, so at least
  `knots + 2` time points are needed.

- grid:

  Number of lattice points on each axis for the interpolation.

- knots_field:

  Number of knots on each axis of the tensor-product spline of the
  field.

- smoothness:

  Order k (1, 2 or 3) of continuity of the interpolation (C^k). It needs
  `n >= (k + 2)(k + 3) / 2` objects.

- radius:

  Radius of the disk in which singular points are counted, in normalized
  coordinates. `NULL` uses the largest distance of an object from the
  origin over all time points.

- trajectories:

  Logical; compute trajectories (separatrices).

## Value

An object of class `c("mdspace_dynascal", "mdspace")` with

- conf:

  The smoothed, normalized configuration at the first time point.

- positions, velocities:

  Arrays (n x 2 x time points) of the smoothed positions and their
  velocities, in normalized coordinates.

- aic:

  AIC of the time spline of each object and coordinate.

- times:

  The time points.

- singularities:

  A data frame of the singular points of every time point: `time`,
  position `x`, `y`, `type` (`"saddle"`, `"stable_focus"`,
  `"stable_node"`, `"stable_degenerate_node"`, `"unstable_focus"`,
  `"unstable_node"`, `"unstable_degenerate_node"`, `"center"` or
  `"degenerate"`), `index`, `inside` (within the disk), `trace`, `det`
  and the four partial derivatives of the field.

- index_check:

  A data frame with one row per time point: the `rotation` number of the
  field along the circle, the `index_sum` of the singular points within
  the disk, the number of candidate `groups` tried, and `status` (`"ok"`
  when they agree, `"mismatch"` or `"not_found"` otherwise).

- trajectories:

  A data frame of trajectory points: `time`, `id`, `from` (row of
  `singularities`), `kind` (`"unstable"`: forward in time; `"stable"`:
  backward in time), `x`, `y`.

- fields:

  The estimated fields (spline coefficients, internal).

- center, scale:

  The centroid and the factor of the normalization (normalized =
  (Procrustes-rotated - center) / scale).

- radius:

  The radius of the disk.

`stress` and `niter` are `NA`.

## Details

The procedure follows the original program DYNASCAL (Chino, 1983,
revised August 13, 1990):

1.  (optional) Sequential orthogonal Procrustes rotation: each time
    point is rotated (and reflected if needed) to the previous rotated
    one, with optional shift of the centroid and uniform dilation.

2.  (optional) A three-point moving average over time.

3.  For each object and each coordinate, a cubic B-spline in time with
    `knots` equally spaced knots is fitted by least squares; its value
    and derivative at each time point give the position and the
    velocity. The AIC (`M log RSS + 2p`) of each fit is returned.

4.  At each time point, the velocities of the `n` objects are
    interpolated to a `grid` x `grid` lattice (triangulation, local
    weighted least squares for the derivatives at the objects, Hermite
    interpolation within triangles and weighted local polynomials
    outside the convex hull), and the lattice is smoothed by a
    tensor-product cubic B-spline with `knots_field` knots on each axis.
    The rows and columns with more extrapolated lattice points get less
    weight.

5.  Singular points (zeros of the field) are found by Newton's method
    from the 60 lattice points with the smallest speed, tried in four
    groups of 15, until the sum of their indices (saddle -1, others +1)
    within the disk equals the rotation number of the field along the
    circle. Each point is classified from the trace and the determinant
    of the Jacobian.

6.  (optional) Trajectories: the four separatrices of each saddle, or,
    when there is no saddle, one trajectory from each focus.

The following departures from the original program are intentional. The
original counted the sum of indices only up to the first saddle, reused
stale candidate lists for empty groups, overwrote the group labels of
the candidates, and reversed the direction of the last arc of the circle
when counting the rotation; these are corrected, and the rotation number
is counted by accumulating the change of the direction of the field
along the circle. A degenerate singular point (`|det| < 1e-6`) does not
abandon the time point: it is reported as `"degenerate"` and its index
is the rotation number along a small circle around it. Finally, the
original estimated the field in the coordinates of the pen plotter
(centimeters on paper), so that the drawing settings entered the
estimation. Here the configurations are normalized instead: the centroid
of all objects at all time points is moved to the origin and they are
divided by one common factor so that the root mean square distance from
the origin is 1 (one factor for all time points, so that expansion and
contraction are kept). Internally the disk is mapped to the original
frame (radius 8), so that the constants of the original program keep
their meaning. Since positions and velocities are scaled by the same
factor, the Jacobian, its trace and its determinant do not depend on the
unit of the configurations.

The field is a function of the position only: objects at the same place
at the same time are assumed to move in the same way.

## Reading the singular points

Singular points are zeros of an estimated field, and an estimated field
has zeros even where the true one has none. In simulations with known
fields (seven systems, 15 to 50 objects, nine time points):

- Without error in the configurations, the singular points, their types
  and their Jacobians are recovered.

- When the objects do not move and the configurations differ only by
  error, the field is the error itself, and one spurious singular point
  per four to six objects appears inside the convex hull at each time
  point (about half of them saddles), whatever the size of the error.
  The check of the rotation number against the sum of indices passes at
  most time points, so it does not reveal them.

- With error of a few percent of the size of the configurations, true
  singular points are missed and spurious ones appear, more so with more
  objects (the interpolation passes through every object's noisy
  velocity), at the first and last time points (where the derivative of
  the time spline is least stable), and near a bifurcation, where the
  field is flat.

Before interpreting the singular points, therefore:

1.  Look at the size of the error. The residuals of the time spline give
    a rough upper bound: with `procrustes = FALSE` and `moving = FALSE`,
    they are `(conf[[l]] - center) / scale` minus `positions[, , l]`, in
    units of the root mean square size (1) of the normalized
    configurations. Separate MDS solutions at each time point can differ
    by much more than the change of the structure.

2.  Read only the singular points inside the convex hull of the objects
    at that time point; points outside rest on extrapolation, and the
    disk is common to all time points, so most of it is extrapolated
    when the configuration contracts. Discount the first and last time
    points.

3.  When the error is not small, use fewer knots in time (`knots = 2` or
    `3`) or the moving average. More knots follow the motion more
    closely but also follow the error.

4.  Keep only the singular points that stay at about the same place and
    of the same type when `knots`, `knots_field` and `moving` are
    changed, and from one time point to the next.

## References

Chino, N., & Nakagawa, M. (1990). A bifurcation model of change in group
structure. *The Japanese Journal of Experimental Social Psychology*,
*29*(3), 25-38.

## See also

[`plot.mdspace_dynascal()`](https://kosugitti.github.io/mdspace/reference/plot.mdspace_dynascal.md)

## Examples

``` r
# Objects moving along a linear spiral sink dx/dt = A x
A <- matrix(c(-0.3, -1, 1, -0.3), 2, 2)
set.seed(1)
r <- 3 * sqrt(runif(20)); th <- runif(20, 0, 2 * pi)
X0 <- cbind(r * cos(th), r * sin(th))
e <- eigen(A)
expAt <- function(t) Re(e$vectors %*% diag(exp(e$values * t)) %*% solve(e$vectors))
tt <- seq(0, 1.5, by = 0.25)
conf <- lapply(tt, function(t) X0 %*% t(expAt(t)))
fit <- dynascal_mds(conf, tt, procrustes = FALSE)
fit
#> mdspace: dynascal 
#> Call: dynascal_mds(conf = conf, times = tt, procrustes = FALSE)
#> Objects: 20  Dimensions: 2 
#> Time points:7 (0.00, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50)
#> Index check: 7 of 7 time points agree
#> Singular points within the disk: 1 1 1 1 1 1 1 
#> Normalization: scale 1.824  disk radius 1.615 
summary(fit)
#> mdspace: dynascal 
#> 
#> Configuration:
#>          x       y
#> 1   0.7737 -0.3698
#> 2   0.2331  0.9431
#> 3  -0.7243 -1.0465
#> 4   1.1010  1.0802
#> 5  -0.0831  0.7024
#> 6  -1.1797  0.9908
#> 7   1.5894  0.1025
#> 8  -0.9915  0.8686
#> 9   0.8877 -0.9845
#> 10 -0.2231  0.3128
#> 11 -0.7450  0.0520
#> 12 -0.5635 -0.4365
#> 13 -1.3653  0.0235
#> 14  0.3943  0.9066
#> 15  0.6708 -1.3076
#> 16 -0.5720 -1.0431
#> 17  0.3789 -1.3715
#> 18  1.2721  0.9958
#> 19 -0.1700 -1.0319
#> 20 -1.2338  0.7353
#> 
#> Index check (rotation along the circle vs. sum of indices within the disk):
#>  time rotation index_sum groups status
#>  0.00        1         1      1     ok
#>  0.25        1         1      1     ok
#>  0.50        1         1      1     ok
#>  0.75        1         1      1     ok
#>  1.00        1         1      1     ok
#>  1.25        1         1      1     ok
#>  1.50        1         1      1     ok
#> 
#> Singular points (normalized coordinates):
#>  time       x       y         type index inside   trace    det
#>  0.00 -0.0033 -0.0319 stable_focus     1   TRUE -0.5979 1.0926
#>  0.25 -0.0033 -0.0319 stable_focus     1   TRUE -0.6009 1.0901
#>  0.50 -0.0033 -0.0319 stable_focus     1   TRUE -0.5996 1.0893
#>  0.75 -0.0033 -0.0319 stable_focus     1   TRUE -0.6004 1.0901
#>  1.00 -0.0033 -0.0319 stable_focus     1   TRUE -0.5991 1.0901
#>  1.25 -0.0033 -0.0319 stable_focus     1   TRUE -0.6009 1.0907
#>  1.50 -0.0033 -0.0319 stable_focus     1   TRUE -0.5999 1.0862
plot(fit, time = 1)
```
