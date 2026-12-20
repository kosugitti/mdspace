# Predicted ratings of a PREFMAP model at given points

Predicted ratings of a PREFMAP model at given points

## Usage

``` r
# S3 method for class 'mdspace_prefmap'
predict(object, newdata = NULL, model = NULL, ...)
```

## Arguments

- object:

  An object of class `mdspace_prefmap`.

- newdata:

  A matrix of points with as many columns as the configuration. `NULL`
  returns the fitted values at the objects.

- model:

  Which fitted model to use. `NULL` uses the model of the fit (the
  general model for `model = "all"`).

- ...:

  Not used.

## Value

A matrix with one row per point and one column per person.
