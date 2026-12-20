# External preference mapping (PREFMAP) and property fitting

Fits the ratings of each person (or each attribute scale) to a given MDS
configuration by least squares, as in the external analysis of
preferences of Carroll (1972). The configuration is held fixed and one
regression is solved per person. With `x_j` the coordinates of object
`j` and `s_ij` the rating of person `i`, the four phases of PREFMAP are

- `"vector"` (phase IV):

  `s_ij = a_i + b_i'x_j`. The person is a direction in the space. The
  unit vector `b_i / |b_i|` gives the direction cosines (`cos theta`)
  with the dimensions. Fitting attribute ratings this way is property
  fitting (Chang & Carroll's PROFIT).

- `"circle"` (phase III, simple unfolding):

  adds `c_i |x_j|^2`: an ideal point with circular iso-preference
  contours.

- `"ellipse"` (phase II, weighted unfolding):

  adds `c_ik x_jk^2` for each dimension: an ideal point with its own
  weights of the dimensions (ellipses along the axes).

- `"general"` (phase I, general unfolding):

  adds the cross products `x_jk x_jl`: the ellipses may be rotated, so
  each person has an ideal point, a rotation and weights.

Writing the quadratic part as `x'C_i x` with a symmetric matrix `C_i`,
the stationary point is `y_i = -C_i^{-1} b_i / 2`. The weights `w_i` are
the eigenvalues of `C_i` turned to the direction of distances (`C_i` for
`direction = "dissimilarity"`, `-C_i` for `"preference"`) and the
rotation holds the eigenvectors. When all weights are positive `y_i` is
an ideal point, when all are negative it is an anti-ideal point (the
least preferred point), and when the signs are mixed it is a saddle
point. As in the original, the signs of the weights are not constrained.

## Usage

``` r
prefmap_mds(
  conf,
  ratings,
  model = c("vector", "circle", "ellipse", "general", "all"),
  direction = c("preference", "dissimilarity"),
  normalize = FALSE
)
```

## Arguments

- conf:

  A configuration (n x p matrix, p \>= 2) or an `mdspace` object, whose
  `$conf` is used.

- ratings:

  A numeric vector of length n (one person) or a matrix with one row per
  person (or attribute) and one column per object. When both `ratings`
  and the configuration have object names, they are matched by name.

- model:

  `"vector"`, `"circle"`, `"ellipse"`, `"general"`, or `"all"` (fit all
  four and compare them).

- direction:

  `"preference"` when a larger rating means more preferred (or more of
  the attribute), `"dissimilarity"` when a larger rating means farther
  from the ideal.

- normalize:

  Logical; center the configuration and scale it so that the mean
  squared distance of the objects from their centroid is 1, as in
  [`contour_mds()`](https://kosugitti.github.io/mdspace/reference/contour_mds.md).

## Value

An object of class `c("mdspace_prefmap", "mdspace")` with

- conf:

  The configuration used (after `normalize`).

- ratings:

  The ratings (persons x objects).

- fits:

  A named list with one element per fitted model, each with `coef`
  (persons x parameters), `fitted` and `residuals` (persons x objects),
  `r2` and `multiple_r` (per person), `npar`, `nobs` (per person), and
  for `"vector"` the unit vectors `vector` (persons x p, the direction
  cosines), for the other models `ideal` (persons x p), `weights`
  (persons x p, or one column for `"circle"`), `type` (`"ideal"`,
  `"anti-ideal"`, `"saddle"` or `"degenerate"`) and, for `"general"`,
  `rotation` (a list of p x p matrices).

- coef, fitted, residuals, r2, multiple_r, vector, ideal, weights, type,
  rotation:

  Copies from `fits` for `model` (for `"all"`, the general model).

- phase_test:

  For `"all"`, a data frame of F tests per person.

- model, direction, normalize:

  The arguments.

`stress` and `niter` are `NA` because no configuration is estimated.

## Details

The four models are nested, so `model = "all"` fits all of them and
tests each phase against the next simpler one with the F test of Carroll
(1972), for each person.

The fit is metric (least squares on the ratings themselves). Ratings
that are `NA` are left out for that person. Each person needs more
observed ratings than the number of parameters of the model (for
`"general"` in two dimensions, at least 7 objects).

## References

Carroll, J. D. (1972). Individual differences and multidimensional
scaling. In R. N. Shepard, A. K. Romney, & S. B. Nerlove (Eds.),
*Multidimensional scaling: Theory and applications in the behavioral
sciences* (Vol. 1, pp. 105-155). Seminar Press.

Meulman, J., Heiser, W. J., & Carroll, J. D. (1986). *PREFMAP-3 program
description*. Bell Laboratories.

Borg, I., & Groenen, P. J. F. (2005). *Modern multidimensional scaling:
Theory and applications* (2nd ed.). Springer.

## See also

[`predict.mdspace_prefmap()`](https://kosugitti.github.io/mdspace/reference/predict.mdspace_prefmap.md),
[`plot.mdspace_prefmap()`](https://kosugitti.github.io/mdspace/reference/plot.mdspace_prefmap.md),
[`contour_mds()`](https://kosugitti.github.io/mdspace/reference/contour_mds.md)
for the contour map model on the same configuration.

## Examples

``` r
set.seed(1)
conf <- matrix(rnorm(20), 10, 2, dimnames = list(LETTERS[1:10], NULL))
# 理想点 (0.5, -0.5) を持つ人と，第1次元の向きの属性
pref <- 10 - rowSums(sweep(conf, 2, c(0.5, -0.5))^2) + rnorm(10, sd = 0.2)
attr <- 2 * conf[, 1] + rnorm(10, sd = 0.1)
fit <- prefmap_mds(conf, rbind(pref = pref, attr = attr), model = "all")
summary(fit)
#> mdspace: prefmap 
#> 
#> Configuration:
#>      [,1]    [,2]
#> A -0.6265  1.5118
#> B  0.1836  0.3898
#> C -0.8356 -0.6212
#> D  1.5953 -2.2147
#> E  0.3295  1.1249
#> F -0.8205 -0.0449
#> G  0.4874 -0.0162
#> H  0.7383  0.9438
#> I  0.5758  0.8212
#> J -0.3054  0.5939
#> 
#> Fit of the vector model:
#>  person nobs     r2      R cos_D1 cos_D2
#>    pref   10 0.0167 0.1293 -0.961 0.2767
#>    attr   10 0.9974 0.9987  1.000 0.0037
#> 
#> Fit of the circle model:
#>  person nobs     r2      R       type ideal_D1 ideal_D2       w
#>    pref   10 0.9944 0.9972      ideal   0.4313  -0.4655  1.0092
#>    attr   10 0.9977 0.9989 anti-ideal -54.1487  -0.6990 -0.0181
#> 
#> Fit of the ellipse model:
#>  person nobs     r2      R       type ideal_D1 ideal_D2      w1      w2
#>    pref   10 0.9992 0.9996      ideal   0.2687  -0.6883  1.5828  0.8401
#>    attr   10 0.9978 0.9989 anti-ideal -23.1135  -1.5786 -0.0424 -0.0109
#> 
#> Fit of the general model:
#>  person nobs     r2      R   type ideal_D1 ideal_D2     w1      w2
#>    pref   10 0.9993 0.9997  ideal   0.2820  -0.6578 1.5565  0.8688
#>    attr   10 0.9979 0.9989 saddle -10.1757   9.4056 0.0308 -0.0811
#> 
#> Phase tests (F):
#>  person               test r2_reduced r2_full df1 df2         F      p
#>    pref   circle vs vector     0.0167  0.9944   1   6 1042.2964 0.0000
#>    attr   circle vs vector     0.9974  0.9977   1   6    0.8014 0.4052
#>    pref  ellipse vs circle     0.9944  0.9992   1   5   31.2199 0.0025
#>    attr  ellipse vs circle     0.9977  0.9978   1   5    0.0186 0.8969
#>    pref general vs ellipse     0.9992  0.9993   1   4    0.4447 0.5414
#>    attr general vs ellipse     0.9978  0.9979   1   4    0.2332 0.6544
plot(fit, model = "vector")

plot(fit, model = "circle", person = "pref")
```
