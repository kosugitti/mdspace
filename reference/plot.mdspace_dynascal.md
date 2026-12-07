# Plot the vector fields estimated by DYNASCAL

Draws, for each selected time point, the direction of the estimated
field on a lattice (grey arrows of equal length), the smoothed positions
and velocities of the objects (blue), the singular points (symbols, see
the legend), the trajectories (green), and the disk in which singular
points are counted (dotted circle).

## Usage

``` r
# S3 method for class 'mdspace_dynascal'
plot(
  x,
  time = NULL,
  field = TRUE,
  velocity = TRUE,
  trajectories = TRUE,
  labels = TRUE,
  ngrid = 15,
  legend = TRUE,
  ...
)
```

## Arguments

- x:

  An object of class `mdspace_dynascal`.

- time:

  Indices of the time points to draw. Default all. Several time points
  are drawn in panels.

- field, velocity, trajectories:

  Logical; draw the field, the velocities of the objects, and the
  trajectories.

- labels:

  Logical; draw the objects by their labels instead of dots.

- ngrid:

  Number of arrows of the field on each axis.

- legend:

  Logical; add a legend (in an extra panel when several time points are
  drawn).

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`x`, invisibly.
