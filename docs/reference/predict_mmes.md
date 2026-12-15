# Predict form of a LMM fitted with mmes

`predict` method for class `"mmes"`.

## Usage

``` r
# S3 method for class 'mmes'
predict(object, Dtable=NULL, D, levels=NULL, sed=FALSE,
  pairwise=FALSE, adjust="none", df=Inf, PEV=TRUE, VarU=TRUE, ...)
```

## Arguments

- object:

  a mixed model of class `"mmes"`

- Dtable:

  An optional table of term-level rules. With `Dtable=NULL`, the rules in
  Details are applied. To override them, edit the `Dtable` returned by a
  prediction and pass it back with the same `D`.

  `include=TRUE` matches the term to each prediction row using the variables
  it shares with `D`. With `average=TRUE` as well, the remaining variables
  are averaged. For example, with `D="entry"`, an included and averaged
  `site:entry` term contributes the mean across sites for that entry.
  `average=TRUE` alone averages the entire term. Both flags `FALSE` omit
  the term. The fitted intercept is included automatically.

  Level selections and numeric settings belong in the `levels` argument,
  not in `Dtable`. `NULL` means all factor levels and
  default numeric settings. The returned `levels` list records selections
  and resolved numeric settings and can be reused with the compact `Dtable`.
  A `levels` column in a supplied `Dtable` is rejected.

- D:

  A character string naming the variables that define the prediction
  rows, for example `"entry"` or `"site:entry"`. Alternatively, supply a
  prediction matrix directly, with one column per fitted coefficient.

- levels:

  An optional named list of settings for terms in `Dtable$term` and,
  optionally, a list named `average` for factor-wide averaging. Fixed-factor
  interactions use data cell labels, such as `"Victory:0.2"`. Structured
  random terms use fitted cell labels, such as `"CA.2011:genotype1"`.
  For an included categorical classify term, levels select prediction rows
  in the supplied order and can request fitted levels present only in `Gu`.
  For other terms, they restrict inclusion or averaging.

  A term with one numeric variable accepts a scalar, for example
  `levels=list("Env:cov"=5)`. Numeric or mixed terms also accept a named
  per-variable list, for example
  `levels=list("Env:cov"=list(Env=c("CA.2011", "CA.2012"), cov=5))`.
  Numeric settings must be finite scalar values. Use the exact term names
  in the fitted Dtable. Restrictions are term-specific: restricting `V`
  does not automatically restrict `V:N`.

  For the default grid, `levels=list(average=list(rep=NULL))` adds `rep`
  to the averaging set with equal weights. To weight a factor across all
  terms, use `levels=list(average=list(site=c(A=1, B=3)))`. Give one finite
  weight per level in factor order, followed by any additional fitted levels
  from `Gu`, or name the weights by level. Levels omitted from a named
  vector receive weight zero. Only factors outside `D` can be specified here.

- sed:

  Return standard errors of differences and their summary when `TRUE`.

- pairwise:

  `TRUE` for all pairwise differences, or a single reference prediction level.

- adjust:

  Multiplicity adjustment passed to `stats::p.adjust`.

- df:

  Degrees of freedom: `Inf`, a positive number, `"residual"`,
  `"satterthwaite"`, or `"kr"`. Small-sample methods apply only to
  fixed-effect contrasts; contrasts involving random effects remain normal-based.

- PEV:

  Logical, default `TRUE`. Return prediction-error covariance for the
  requested linear combinations as `PEV` and its diagonal as `pvals$pev`.
  When `FALSE`, omit these additional outputs; `vcov` and `std.error`
  remain available for compatibility.

- VarU:

  Logical, default `TRUE`. Return sampling covariance of the random
  contribution to each requested linear combination as `VarU`, its diagonal
  as `pvals$var.u`, and whole-predictor sampling covariance as `sampling.vcov`.
  Set `FALSE` to skip the extra relationship solves. Requires a Gaussian
  Henderson fit; use `VarU=FALSE` for PQL working-model predictions.

- ...:

  Further arguments to be passed.

## Details

**Default prediction rules.** With character `D`, `Dtable=NULL` and
`observed=FALSE`, the variables in `D` define the prediction grid. The
first variable varies fastest.

1. The averaging set contains factors in fixed or sparse terms outside `D`,
   except those with a random main effect. For example, `random=~rep` or
   `random=~vsm(ism(rep))` removes `rep` from automatic averaging, but
   `random=~site:rep` does not. Factors named in `levels$average` are added
   to the set.
2. Other factors outside `D` are ignored, including `units`. Missing-value
   terms (`mv`) are always dropped.
3. Fixed and sparse terms are always used. They are averaged over every
   factor outside `D`, even those in the ignored set. Reference levels
   absorbed in the intercept count in these averages.
4. A random term contributes only if every factor in it is in `D` or the
   averaging set. With fixed `site`, random `entry + site:entry` and
   `D="entry"`, both random terms contribute. With `D="site"`, neither does.
5. Covariates do not exclude a term. Unless overridden, covariates outside
   `D` are evaluated at their means in the retained fitting data. This
   applies to fixed and random terms, including random slopes such as
   `vsm(ism(x), ism(entry))`.
6. Factor levels receive equal weights by default. Supplied weights are
   not rescaled. A term without the weighted factor, including the intercept,
   is multiplied by the sum of its weights. Weights of `c(1, 3)` give four
   times the predictions obtained with `c(0.25, 0.75)`. A note reports any
   sum different from one.

Categorical structured random terms use their fitted covariance-coordinate
and main-effect levels to construct genetic weights, even for cells without
observations. Use an explicit `D` matrix for designs whose fitted levels
cannot be mapped to the prediction rows.

Numeric fixed terms, including factor-by-covariate interactions, use the
fitted formula and contrasts. Numeric variables default to their means in
the retained fitting data, unless overridden. With equal weights,
an averaged `Env:cov` term with one slope per
environment uses `mean(cov)/nlevels(Env)` for each slope.

Write $D=[L_b,L_u]$. The target is $t=L_b\beta+L_u u$ and its predictor is
$\hat t=L_b\hat\beta+L_u\hat u$. All prediction covariance outputs refer to
the final returned `D`, after `Dtable` and `levels` have been applied. They
have one row and column per requested prediction, not per model effect.

Let $C_0$ be the original-scale Henderson coefficient matrix,
$Q=(C_0^{-1})_{uu}$, and $B=(C_0^{-1})_{bb}$. Then

$$
\mathrm{PEV}=\operatorname{Var}(t-\hat t)=D C_0^{-1}D',
$$
$$
\mathrm{VarU}=L_u(G-Q)L_u',
$$
$$
\mathrm{sampling.vcov}=L_b B L_b'+L_u(G-Q)L_u'.
$$

The existing `vcov` equals PEV and `std.error` is its diagonal square root.
The fixed BLUE and random BLUP have zero sampling cross-covariance, but
their estimation/prediction errors generally do not. Subtracting full-target
PEV from $L_uGL_u'$ is therefore incorrect when fixed effects are included.
Fixed-only predictions have zero random `VarU`, but generally nonzero
sampling covariance and PEV. For random-only predictions,
$L_uGL_u'=\mathrm{PEV}+\mathrm{VarU}$.

Computations batch full, random-only and fixed-only contrasts through one
Henderson factorization, solving against their transposes and applying
`Cscale`. They do not use `Ci` or construct/invert observation covariance
$V$. Prior covariance products use $G_k=\Sigma_k\otimes A_k$ and sparse
relationship-precision solves. New fits retain precisions in original
level order; older ordinary fits attempt input reconstruction. Rotated
and factor-score effects are mapped to public coordinates. Direct and
matrix-free `solveOnly` fits lack the required stored coefficient system.

These are exact known-parameter covariances and plug-in approximations at
estimated variance components, omitting parameter-estimation uncertainty.
Additional matrices require quadratic storage in the prediction count.
SEDs and pairwise tests retain their PEV-based meaning.

## Value

- pvals:

  the table of predictions according to the specified arguments.

- vcov:

  Full target prediction-error covariance, always returned.

- PEV:

  Identical to `vcov` when requested; its diagonal is `pvals$pev`.

- VarU:

  Sampling covariance of the requested random contribution;
  its diagonal is `pvals$var.u`.

- sampling.vcov:

  Sampling covariance of the whole requested predictor, when `VarU=TRUE`.

- D:

  the model matrix for predictions as defined in Welham et al.(2004).

- Dtable:

  the compact table specifying included and averaged terms.

- levels:

  The named list of selections, averaging weights and resolved numeric
  settings, separate from `Dtable`. Reuse it with `levels=p$levels`.

- sed, avsed, pairwise:

  Requested standard errors of differences, their summary, and pairwise comparisons.

## References

Welham, S., Cullis, B., Gogel, B., Gilmour, A., and Thompson, R. (2004).
Prediction in linear mixed models. Australian and New Zealand Journal of
Statistics, 46, 325 - 347.

## Author

Giovanny Covarrubias-Pazaran

## See also

[`predict`](https://rdrr.io/r/stats/predict.html),
[`mmes`](https://covaruber.github.io/sommer/reference/mmes.md)

## Examples

``` r
data(DT_yatesoats, package="enhancer")
DT <- DT_yatesoats
m3 <- mmes(fixed=Y ~ V + N + V:N ,
           random = ~ B + B:MP,
           rcov=~units,
           data = DT)
#> Solver selected: ldlt
#> OpenMP available: up to 8 threads.
#> OpenMP active: parallel SLQ log-determinant probes (8 probes).
#>   Working-coordinate trust scaling applied: alpha=0.830121
#> iteration    LogLik     wall    cpu(sec)   restrained   EM weight      pivot
#>     1      -13.8039   21:18:6      0           0      1      4.81656
#>     2      -11.5674   21:18:6      0           0      0.813615      6.80191
#>     3      -11.4975   21:18:6      0           0      0.661969      6.76374
#>     4      -11.4965   21:18:6      0           0      0.538588      6.80222
#>     5      -11.4965   21:18:6      0           0      0.438203      6.807

m3 <- postPEV(m3, mode = 2)
 
## Nitrogen means average V and the V part of V:N.
nitrogen <- predict(m3, D="N")
nitrogen$Dtable
#>     type           term include average
#> 1  fixed              1    TRUE   FALSE
#> 2  fixed              V   FALSE    TRUE
#> 3  fixed              N    TRUE   FALSE
#> 4  fixed            V:N    TRUE    TRUE
#> 5 random    vsm(ism(B))   FALSE   FALSE
#> 6 random vsm(ism(B:MP))   FALSE   FALSE
nitrogen$pvals
#>       N predicted.value std.error      pev var.u
#> 0     0        79.38889  7.174711 51.47648     0
#> 0.2 0.2        98.88889  7.174711 51.47648     0
#> 0.4 0.4       114.22222  7.174711 51.47648     0
#> 0.6 0.6       123.38889  7.174711 51.47648     0
predict(m3, D="V")$pvals
predict(m3, D="N:V")$pvals

## Weight two varieties across both V and V:N.
predict(m3, D="N", levels=list(average=list(V=c(Marvellous=0.25, Victory=0.75))))$pvals
```

Use the `levels` argument to select nitrogen levels in the requested order,
without adding labels to `Dtable`:

```r
Dt <- nitrogen$Dtable

p <- predict(m3, D="N", Dtable=Dt,
             levels=list(N=c("0.6", "0.2")))
p$pvals
p$levels[["N"]]

p2 <- predict(m3, D="N", Dtable=p$Dtable, levels=p$levels)
all.equal(p$D, p2$D)
#> [1] TRUE
```

The covariance matrices are projected through the requested linear combination:

```r
p <- predict(m3, D="N", Dtable=Dt, PEV=TRUE, VarU=TRUE)
p$PEV
p$VarU
p$sampling.vcov
randomColumns <- seq.int(nrow(m3$b)+1L, nrow(m3$bu))
randomD <- p$D[,randomColumns,drop=FALSE]
full <- postVarU(m3, mode=2)
all.equal(unname(p$VarU),
          unname(as.matrix(randomD %*% full$VarU %*% t(randomD))))
```
