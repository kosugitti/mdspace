# Joint estimation of the configuration and the valences of a contour map model

Estimates an MDS configuration and the valences of a contour map model
(Abelson, 1954-55; Kosugi & Fujihara, 2004) from dissimilarity ratings
and evaluations (for example, liking ratings) in one probability model,
instead of fixing the configuration first and placing the valences on
it.

## Usage

``` r
contour_joint_mds(
  dissim,
  ratings,
  ndim = 2,
  type = c("dissimilarity", "similarity"),
  intercept = FALSE,
  center = 0,
  nrandom = 5,
  maxit = 5000,
  reltol = 1e-10,
  hessian = TRUE,
  seed = 1
)
```

## Arguments

- dissim:

  A data frame with one row per rating and four columns: person, first
  object, second object, and the rating. Columns named `person`,
  `object1`, `object2` and `value` are used if present; otherwise the
  first four columns are used in this order. Objects are given by name
  (matched to the column names of `ratings`) or by number.

- ratings:

  A matrix (or data frame) of evaluations with one row per person and
  one column per object. Column names, if any, name the objects. `NA` is
  allowed; each person needs at least one observed value.

- ndim:

  Number of dimensions (2 or more).

- type:

  `"dissimilarity"` (default) or `"similarity"`. Similarities are
  reversed as `max + min - x`.

- intercept:

  Logical; add a random intercept for each person (`sigma_kappa`) to the
  evaluations. The default `FALSE` is the model without it.

- center:

  Value subtracted from the evaluations so that 0 is neutral (used for
  the contour map; it does not change the fit).

- nrandom:

  Number of random starts in addition to the Torgerson start.

- maxit, reltol:

  Passed to [`stats::optim()`](https://rdrr.io/r/stats/optim.html).

- hessian:

  Logical; compute approximate standard errors.

- seed:

  Random seed for the random starts. The state of the random number
  generator is restored afterwards. `NULL` uses (and advances) the
  current state.

## Value

An object of class `c("mdspace_contour_joint", "mdspace")` with

- conf:

  The configuration (objects x `ndim`), centered with mean squared
  distance 1 from the centroid and rotated to principal axes.

- eta:

  The valences (after subtracting `center`).

- alpha, beta:

  The additive constant and the unit of the ratings.

- sd:

  The standard deviations `sigma`, `sigma_mu`, `sigma_xi`, `sigma_eps`,
  and with `intercept = TRUE` also `sigma_kappa`.

- omega, Sigma:

  The weight matrix and the covariance matrix of the evaluations.

- fitted:

  `alpha + beta delta_jk` for the pairs (objects x objects).

- loglik, loglik0:

  The maximized log likelihood of the model and of the model with
  `sigma_xi = 0`.

- test:

  The likelihood ratio test of `sigma_xi = 0` (`statistic`, `p_value`).

- se:

  With `hessian = TRUE`, standard errors of `alpha`, `beta` and the
  standard deviations (`NULL` if the Hessian is singular).

- starts, best_start, converged:

  The log likelihood reached from each start (the last is the start from
  the model without influence), which was best, and whether the
  optimizer reported convergence.

- npersons_d, npersons_v, nratings_d:

  Numbers of persons and of dissimilarity ratings.

- intercept:

  Whether person intercepts are in the model.

`stress` is `NA` because the fit is by likelihood.

## Details

With `tau_j` the coordinates of object `j` and
`delta_jk = ||tau_j - tau_k||` their distance, the dissimilarity rating
`d_ijk` of person `i` for the pair `(j, k)` is modelled in two levels,
`d_ijk ~ N(mu_jk, sigma)` and
`mu_jk ~ N(alpha + beta delta_jk, sigma_mu)`, where `alpha` is the
additive constant (Messick & Abelson, 1956), `beta` the unit of the
ratings per unit of the map, and `sigma_mu` the deviation of the pairs
from the map. The second argument of `N()` is a standard deviation. A
person may rate only some of the pairs.

The evaluation `v_ij` of person `i` for object `j` is
`v_ij = eta_j + sum_k omega_jk xi_ik + epsilon_ij`, where `eta_j` is the
valence of object `j` (free for each object), `xi_ik ~ N(0, sigma_xi)`
is the person's own charge on object `k`, spread to nearby objects by
the weights of Abelson's field `omega_jk = 1 / (1 + delta_jk^2)`
(`omega_jj = 1`), and `epsilon_ij ~ N(0, sigma_eps)`. Integrating out
the charges gives
`v_i ~ N(eta, sigma_xi^2 Omega Omega + sigma_eps^2 I)`: the mutual
influence of the objects enters the covariance of the evaluations. With
`eta` free, an influence placed in the mean (`Omega eta`) could not be
distinguished from a different `eta`, so it is not part of the model.

With `intercept = TRUE`, a person's overall level of liking is added,
`v_ij = eta_j + kappa_i + sum_k omega_jk xi_ik + epsilon_ij` with
`kappa_i ~ N(0, sigma_kappa)`, so that
`v_i ~ N(eta, sigma_kappa^2 11' + sigma_xi^2 Omega Omega + sigma_eps^2 I)`.
Without it, a common shift of a person's evaluations can only be taken
up by `sigma_xi`, because all the weights are positive. The model
without mutual influence (`sigma_xi = 0`) keeps the intercepts.

The same distances enter the dissimilarities as means and the
evaluations as covariances, so the configuration is estimated from both.
Persons in `dissim` and in `ratings` need not be the same people: given
the parameters the two kinds of data are independent.

Because the weights depend on the absolute size of the distances, the
size of the map is fixed: the configuration is centered and scaled so
that the mean squared distance of the objects from their centroid is 1,
and `beta` carries the unit of the ratings. The reach of the force is
thus fixed relative to the spread of the map, as in Abelson's model.

`mu` and `xi` are integrated out analytically, so the likelihood is in
closed form and is maximized by
[`stats::optim()`](https://rdrr.io/r/stats/optim.html) (BFGS, with the
analytic gradient) over the coordinates, `alpha`, `log(beta)` and the
logarithms of the four (five with `intercept = TRUE`) standard
deviations (marginal maximum likelihood). Without missing evaluations
the estimate of `eta` is the mean of each column of `ratings` (profile
likelihood); with missing evaluations `eta` is estimated together with
the other parameters, using the observed part of each person's vector.
For computation one object is placed at the origin, a second at distance
1 on the first axis, a third in the plane of the first two axes, and so
on; this removes translation, rotation and size, and the likelihood does
not depend on the choice. For presentation the configuration is rotated
to its principal axes.

The likelihood has local optima, mostly in the configuration. The model
without mutual influence (`sigma_xi = 0`) is fitted first from the
Torgerson solution of the mean dissimilarities and `nrandom` random
configurations; the full model is then fitted from the same starts and
from the solution of the model without influence, and the best is
returned. Comparing the two gives the likelihood ratio test of
`sigma_xi = 0`. Because `0` is on the boundary of the parameter space,
the null distribution of the statistic is the mixture
`1/2 chi^2_0 + 1/2 chi^2_1` (Self & Liang, 1987), and the p value is
half that of `chi^2_1`.

With `hessian = TRUE`, approximate standard errors of `alpha`, `beta`
and the standard deviations are obtained from the Hessian of the
negative log likelihood (delta method for the log scale). When
`sigma_xi` is close to 0 the Hessian is singular and the standard errors
are `NA`; use the test instead. In simulations with 14 objects the
maximum likelihood estimates of `sigma_mu` are somewhat small and those
of `alpha` and `beta` slightly shifted when there is no mutual
influence, because the configuration absorbs part of the deviations of
the pairs.

## References

Abelson, R. P. (1954-55). A technique and a model for multi-dimensional
attitude scaling. *Public Opinion Quarterly*, *18*(4), 405-418.
[doi:10.1086/266533](https://doi.org/10.1086/266533)

Kosugi, K., & Fujihara, T. (2004). A technique for mapping attitude by a
contour map model. *Behaviormetrika (Kodo Keiryogaku)*, *31*(1), 17-24.
(in Japanese)

Messick, S. J., & Abelson, R. P. (1956). The additive constant problem
in multidimensional scaling. *Psychometrika*, *21*(1), 1-15.
[doi:10.1007/BF02289082](https://doi.org/10.1007/BF02289082)

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*,
*82*(398), 605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

## See also

[`contour_mds()`](https://kosugitti.github.io/mdspace/reference/contour_mds.md)
for the contour map on a given configuration,
[`plot.mdspace_contour_joint()`](https://kosugitti.github.io/mdspace/reference/plot.mdspace_contour_joint.md).

## Examples

``` r
set.seed(1)
J <- 6
tau <- matrix(rnorm(J * 2), J, 2)
delta <- as.matrix(dist(tau))
pairs <- t(combn(J, 2))
dissim <- do.call(rbind, lapply(1:60, function(i) {
  data.frame(person = i, object1 = pairs[, 1], object2 = pairs[, 2],
             value = 2 + 2 * delta[pairs] + rnorm(nrow(pairs)))
}))
Omega <- 1 / (1 + delta^2)
ratings <- matrix(rnorm(J, 0, 1), 60, J, byrow = TRUE) +
  matrix(rnorm(60 * J, 0, 0.8), 60, J) %*% Omega +
  matrix(rnorm(60 * J, 0, 0.5), 60, J)
fit <- contour_joint_mds(dissim, ratings, nrandom = 2)
fit
#> mdspace: contour_joint 
#> Call: contour_joint_mds(dissim = dissim, ratings = ratings, nrandom = 2)
#> Objects: 6  Dimensions: 2 
#> Iterations: 26 
#> Persons: dissimilarities 60 (ratings: 900 )  evaluations 60 
#> alpha: 1.7389  beta: 2.1799 
#> SD: sigma 1.0195  sigma_mu 0.0001  sigma_xi 0.7859  sigma_eps 0.5096 
#> Person intercepts: no 
#> Log likelihood: -1748.65 
#> Test of sigma_xi = 0: LR = 351.82, p = 0.0000 (mixture 1/2 chi2_0 + 1/2 chi2_1)
plot(fit)
```
