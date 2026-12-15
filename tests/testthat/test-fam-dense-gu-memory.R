test_that("factor analytic random effects with dense Gu preserve exact fits", {
  set.seed(15)
  n <- 18L
  data <- expand.grid(envf=factor(seq_len(4L)), id=factor(seq_len(n)),
                      rep=factor(seq_len(2L)))
  data$repf <- interaction(data$envf, data$rep, drop=TRUE)
  data$y <- rnorm(nrow(data))
  markers <- matrix(rnorm(n * 55L), n)
  relationship <- solve(tcrossprod(markers) / 55 + diag(0.5, n))
  dimnames(relationship) <- list(levels(data$id), levels(data$id))
  attr(relationship, "inverse") <- TRUE

  fit <- suppressMessages(sommer:::.mmes_dispatch(y~envf, random=~vsm(fam(envf, 1), ism(id), Gu=relationship) +
      vsm(dsm(envf), ism(repf)), rcov=~units, data=data, control=sommer:::.mmes_control_internal(solve=list(method="cholmod"), convergence=list(maxIters=2), update=list(blendWeight=20), diagnostics=list(verbose=FALSE, dateWarning=FALSE))))

  correction <- -(nrow(data)-nlevels(data$envf)) *
    (log(sd(data$y)) + log(2*pi)/2)
  expect_equal(as.numeric(fit$llik), c(-82.9235413285111, -77.0570036960967) +
                 correction,
               tolerance=1e-7)
  expect_equal(head(as.numeric(fit$bu), 4L),
               c(-0.0233242976305157, 0.305738509375516,
                 -0.140712941332944, -0.0945203121102623), tolerance=1e-7)
})
test_that("unused factor levels do not enter covariance or fixed designs", {
  set.seed(3)
  n <- 12L
  data <- expand.grid(envf=factor(1:3, levels=1:8), id=factor(seq_len(n)))
  data$y <- rnorm(nrow(data))
  relationship <- diag(n)
  dimnames(relationship) <- list(levels(data$id), levels(data$id))
  attr(relationship, "inverse") <- TRUE

  expect_equal(ncol(sommer:::rrm(data$envf, 2)$Z), 3L)
  p <- suppressMessages(sommer:::.mmes_dispatch(y~envf, random=~vsm(rrm(envf, 2), ism(id), Gu=relationship), data=data, control=sommer:::.mmes_control_internal(output=list(setup=TRUE), diagnostics=list(dateWarning=FALSE))))
  expect_equal(ncol(p$X), 3L)
  expect_equal(p$covStruct[[1]]$dim, 3L)
})
