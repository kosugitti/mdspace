# Plot a PREFMAP model

For the vector model, draws the configuration with one arrow per person
from the centroid in the direction of the unit vector, its length
proportional to the multiple correlation R (a biplot). For the ideal
point models, draws the ideal points (filled triangle), anti-ideal
points (open triangle) and saddle points (cross) on the configuration.
With `person`, the iso-preference contours of that person's fitted
surface are drawn as well. For three or more dimensions the plane passes
through the centroid of the configuration.

## Usage

``` r
# S3 method for class 'mdspace_prefmap'
plot(
  x,
  model = NULL,
  person = NULL,
  dims = c(1, 2),
  lim = NULL,
  grid = 81,
  nlevels = 10,
  labels = TRUE,
  ...
)
```

## Arguments

- x:

  An object of class `mdspace_prefmap`.

- model:

  Which fitted model to draw. `NULL` uses the model of the fit (the
  general model for `model = "all"`).

- person:

  `NULL` (all persons) or row numbers or names of persons. When it is a
  single person, the contours of the fitted surface are drawn.

- dims:

  Two dimensions spanning the plane.

- lim:

  Range of both axes. `NULL` extends the range of the configuration (and
  of the ideal points drawn) by 30%.

- grid:

  Number of grid points on each axis for the contours.

- nlevels:

  Approximate number of contour levels.

- labels:

  Logical; draw object and person labels.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`x`, invisibly.
