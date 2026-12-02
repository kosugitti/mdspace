# Plot a jointly estimated contour map model

Draws the common field of the valences `eta` over the estimated
configuration, `V(P) = sum_j eta_j / (1 + d(P, tau_j)^2)`, as a contour
map or a valence surface (see
[`plot.mdspace_contour()`](https://kosugitti.github.io/mdspace/reference/plot.mdspace_contour.md)).

## Usage

``` r
# S3 method for class 'mdspace_contour_joint'
plot(x, ...)
```

## Arguments

- x:

  An object of class `mdspace_contour_joint`.

- ...:

  Passed to
  [`plot.mdspace_contour()`](https://kosugitti.github.io/mdspace/reference/plot.mdspace_contour.md)
  (for example `type`, `dims`, `nlevels`).

## Value

The grid (`x`, `y`, `z`), invisibly.
