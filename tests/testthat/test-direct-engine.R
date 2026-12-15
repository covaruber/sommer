.direct_diallel <- function(blendWeight=0, maxIters=30L, setup=FALSE,
                            stepWeight=NULL, likelihoodTol=1e-4,
                            parameterTol=1e-4){
  data(DT_mohring, envir=environment())
  dataset <- add.diallel.vars(DT_mohring, par1="Par1", par2="Par2")
  sommer:::.mmes_dispatch(Ftime~1, random=~Block+vsm(ism(overlay(Par1, Par2)))+cross.id+
    vsm(dsm(cross.type), ism(cross.id)), data=dataset,
    control=sommer:::.mmes_control_internal(formulation="direct",
      update=list(blendWeight=blendWeight),
      proposal=list(stepWeight=stepWeight),
      convergence=list(maxIters=maxIters, likelihoodTol=likelihoodTol,
        parameterTol=parameterTol),
      output=list(setup=setup),
      diagnostics=list(verbose=FALSE, dateWarning=FALSE)))
}

.direct_scalar_likelihood <- function(setup, variances, reml=TRUE){
  y <- as.numeric(setup$yvar)
  X <- as.matrix(setup$X)
  kernels <- c(lapply(setup$Z, function(z) as.matrix(tcrossprod(z))),
    list(diag(length(y))))
  V <- Reduce(`+`, Map(`*`, kernels, variances))
  Vi <- chol2inv(chol(V))
  VX <- Vi %*% X
  Q <- crossprod(X, VX)
  P <- Vi - VX %*% solve(Q, t(VX))
  -0.5 * (as.numeric(determinant(V, logarithm=TRUE)$modulus) +
    if(reml) as.numeric(determinant(Q, logarithm=TRUE)$modulus) else 0) -
    0.5 * (sum(y * (P %*% y)) + (length(y)-if(reml) ncol(X) else 0) * log(2*pi))
}

test_that("direct diallel fitting reaches the variance boundary without freezing other terms", {
  fit <- .direct_diallel()
  expect_true(fit$convergence)
  expect_lt(max(abs(fit$covParNative$estimate -
    c(1e-6, 1276.73089, 1110.99090, 66.02295, 418.47949))), 0.15)
  expect_equal(fit$covParNative$estimate[1L], 1e-6, tolerance=1e-10)
  expect_true(all(diff(as.numeric(fit$llik)) > 0))
  expect_identical(fit$engineDiagnostics$direct$stopReason, "converged")
  expect_lte(fit$engineDiagnostics$direct$finalProjectedScoreNorm,
    fit$engineDiagnostics$direct$scoreTolerance)
  expect_true(all(is.finite(fit$theta_se)))
  expect_gt(fit$covParNative$StdError[1L], 1)
  expect_lt(fit$covParNative$StdError[1L], 100)

  setup <- .direct_diallel(setup=TRUE)
  variances <- fit$covParNative$estimate
  expect_equal(tail(as.numeric(fit$llik), 1L),
    .direct_scalar_likelihood(setup, variances), tolerance=1e-8)
  expect_equal(as.numeric(tail(t(fit$monitor), 1L)), variances, tolerance=1e-10)
  expect_equal(fit$AIC, -2*tail(as.numeric(fit$llik), 1L)+
    2*sum(setup$vcParams$free))
})

test_that("Gaussian likelihood and criteria use independent estimated parameters", {
  set.seed(502)
  data <- data.frame(group=factor(rep(seq_len(8), each=5)),
    x=rep(seq(-1, 1, length.out=5), 8))
  data$y <- 3 + data$x + rep(rnorm(8), each=5) + rnorm(nrow(data), sd=.4)
  X <- model.matrix(~x, data)
  Z <- model.matrix(~0+group, data)
  n <- nrow(data)
  p <- ncol(X)

  for(objective in c("reml", "ml")){
    fits <- lapply(c("henderson", "direct"), function(formulation)
      mmes(y~x, random=~group, data=data,
        method=mmes_method(objective=objective),
        control=mmes_control(formulation=formulation,
          convergence=list(maxIters=100L, likelihoodTol=1e-9, parameterTol=1e-9),
          diagnostics=list(verbose=FALSE, dateWarning=FALSE))))
    for(fit in fits){
      variance <- fit$covParNative$estimate
      V <- variance[1L]*tcrossprod(Z) + diag(variance[2L], n)
      ViX <- solve(V, X)
      Q <- crossprod(X, ViX)
      residual <- data$y - X %*% solve(Q, crossprod(ViX, data$y))
      reml <- objective == "reml"
      likelihood <- -.5 * (as.numeric(determinant(V, logarithm=TRUE)$modulus) +
        if(reml) as.numeric(determinant(Q, logarithm=TRUE)$modulus) else 0) -
        .5 * (sum(residual * solve(V, residual)) +
          (n-if(reml) p else 0L)*log(2*pi))
      count <- 2L + if(reml) 0L else p
      expect_true(fit$convergence)
      expect_equal(as.numeric(logLik(fit)), likelihood, tolerance=1e-8)
      expect_equal(attr(logLik(fit), "df"), count)
      expect_equal(nobs(fit), n)
      expect_equal(fit$AIC, -2*likelihood + 2*count, tolerance=1e-8)
      expect_equal(fit$BIC, -2*likelihood + log(n)*count, tolerance=1e-8)
      expect_equal(AIC(fit), fit$AIC)
      expect_equal(BIC(fit), fit$BIC)
      expect_equal(AIC(fit, k=3), -2*likelihood + 3*count, tolerance=1e-8)
    }
    expect_equal(as.numeric(logLik(fits[[1L]])), as.numeric(logLik(fits[[2L]])),
      tolerance=1e-8)
    expect_equal(AIC(fits[[1L]], fits[[2L]])$AIC,
      c(fits[[1L]]$AIC, fits[[2L]]$AIC))
  }

  for(formulation in c("henderson", "direct")){
    control <- mmes_control(formulation=formulation,
      diagnostics=list(verbose=FALSE, dateWarning=FALSE))
    tied <- mmes(y~x, random=~group, data=data,
      vcc=data.frame(parameter=1:2, group=1L), control=control)
    fixed <- mmes(y~x,
      random=~vsm(ism(group), sigma2=1, fixedSigma2=TRUE),
      data=data, control=control)
    tiedFixed <- mmes(y~x,
      random=~vsm(ism(group), sigma2=1, fixedSigma2=TRUE),
      data=data, vcc=data.frame(parameter=1:2, group=1L), control=control)
    expect_equal(tied$npar, 1L)
    expect_equal(fixed$npar, 1L)
    expect_equal(tiedFixed$npar, 0L)
    expect_equal(attr(logLik(tied), "df"), 1L)
    expect_equal(attr(logLik(fixed), "df"), 1L)
    expect_equal(tied$AIC, -2*as.numeric(logLik(tied)) + 2)
    expect_equal(fixed$AIC, -2*as.numeric(logLik(fixed)) + 2)
  }
})

test_that("diagonal and factor-analytic REML criteria count covariance complexity", {
  set.seed(503)
  data <- expand.grid(env=factor(letters[1:3]), group=factor(seq_len(10)),
    replicate=seq_len(2))
  data$y <- rnorm(nrow(data))
  control <- mmes_control(convergence=list(maxIters=2L),
    output=list(covariance="none"), diagnostics=list(verbose=FALSE, dateWarning=FALSE))
  diagonal <- mmes(y~env, random=~vsm(dsm(env), ism(group)),
    data=data, control=control)
  fa <- mmes(y~env, random=~vsm(fam(env, 1L), ism(group)),
    data=data, control=control)
  expect_equal(diagonal$npar, 4L)
  expect_equal(fa$npar, 7L)
  expect_equal(diagonal$AIC + 2*as.numeric(logLik(diagonal)), 8)
  expect_equal(fa$AIC + 2*as.numeric(logLik(fa)), 14)
})

test_that("weighted Gaussian likelihoods agree across engines", {
  set.seed(504)
  data <- data.frame(group=factor(rep(seq_len(6), each=4)),
    x=rep(seq_len(4), 6))
  data$y <- data$x + rnorm(nrow(data))
  W <- diag(nrow(data)) + 0.05*tcrossprod(rep(c(1, -1), nrow(data)/2))
  for(objective in c("reml", "ml")){
    fits <- lapply(c("henderson", "direct"), function(formulation)
      mmes(y~x, random=~vsm(ism(group), sigma2=1, fixedSigma2=TRUE),
        rcov=~vsm(ism(units), sigma2=2, fixedSigma2=TRUE),
        data=data, W=W, method=mmes_method(objective=objective),
        control=mmes_control(formulation=formulation,
          diagnostics=list(verbose=FALSE, dateWarning=FALSE))))
    expect_equal(as.numeric(logLik(fits[[1L]])), as.numeric(logLik(fits[[2L]])),
      tolerance=1e-8)
    expect_equal(fits[[1L]]$AIC, fits[[2L]]$AIC, tolerance=1e-8)
  }
})

test_that("direct stopping never treats tiny updates or iteration limits as convergence", {
  limited <- .direct_diallel(maxIters=1L)
  setup <- .direct_diallel(setup=TRUE)
  initial <- vapply(setup$covStruct, function(cs) exp(cs$par[1L]), numeric(1))
  expect_false(limited$convergence)
  expect_equal(limited$covParNative$estimate, unname(initial), tolerance=1e-10)
  expect_equal(as.numeric(limited$llik), .direct_scalar_likelihood(setup, initial),
    tolerance=1e-8)
  expect_identical(limited$engineDiagnostics$direct$stopReason, "iteration-limit")

  tiny <- .direct_diallel(stepWeight=1e-7, maxIters=4L)
  expect_false(tiny$convergence)
  expect_lt(max(diff(as.numeric(tiny$llik))), 1e-4)
  expect_gt(tiny$engineDiagnostics$direct$finalProjectedScoreNorm,
    tiny$engineDiagnostics$direct$scoreTolerance)

  expect_warning(stalled <- .direct_diallel(stepWeight=1e-20),
    "Direct-engine optimization stalled.*convergence was not certified")
  expect_false(stalled$convergence)
  expect_identical(stalled$engineDiagnostics$direct$stopReason, "line-search-stalled")
  expect_equal(stalled$covPar, limited$covPar)
  expect_equal(stalled$llik, limited$llik)
})

test_that("direct likelihood line search rejects decreasing covariance updates", {
  fit <- .direct_diallel(stepWeight=100, maxIters=100L,
    likelihoodTol=1e-8, parameterTol=1e-8)
  expect_true(fit$convergence)
  expect_true(all(diff(as.numeric(fit$llik)) > 0))
  expect_lt(max(abs(fit$covParNative$estimate[-1L] -
    c(1276.7585, 1111.0853, 66.02665, 418.46485))), 0.02)

  dataset <- data.frame(y=sin(seq_len(24L)))
  backtracked <- sommer:::.mmes_dispatch(y~1, rcov=~vsm(ism(units), sigma2=0.4), data=dataset, control=sommer:::.mmes_control_internal(formulation=if(FALSE) "henderson" else "direct", proposal=list(stepWeight=100), convergence=list(maxIters=100L, likelihoodTol=1e-8, parameterTol=1e-8), diagnostics=list(verbose=FALSE, dateWarning=FALSE)))
  expect_true(backtracked$convergence)
  expect_gt(backtracked$engineDiagnostics$direct$lineSearchHalvings, 0L)
  expect_true(all(diff(as.numeric(backtracked$llik)) > 0))
  expect_equal(as.numeric(backtracked$covPar[[1L]]), var(dataset$y), tolerance=5e-5)
})

test_that("direct active-set updates retain fixed and tied covariance coordinates", {
  data(DT_example)
  fixed <- sommer:::.mmes_dispatch(Yield~Env, random=~vsm(ism(Name), sigma2=2, fixedSigma2=TRUE), rcov=~vsm(ism(units), sigma2=1, fixedSigma2=TRUE), data=DT_example, control=sommer:::.mmes_control_internal(formulation=if(FALSE) "henderson" else "direct", diagnostics=list(verbose=FALSE, dateWarning=FALSE)))
  expect_true(fixed$convergence)
  expect_equal(unname(unlist(fixed$covPar)), c(2, 1))
  expect_equal(fixed$theta_se, matrix(0, 2L, 2L))

  dataset <- DT_example
  dataset$Name2 <- dataset$Name
  tied <- sommer:::.mmes_dispatch(Yield~Env, random=~Name+Name2, data=dataset, vcc=data.frame(parameter=1:2, group=1L, scale=c(2, 1)), control=sommer:::.mmes_control_internal(formulation=if(FALSE) "henderson" else "direct", convergence=list(maxIters=100L, likelihoodTol=1e-8, parameterTol=1e-8), diagnostics=list(verbose=FALSE, dateWarning=FALSE)))
  expect_true(tied$convergence)
  expect_equal(tied$covPar[[1L]], 2*tied$covPar[[2L]], tolerance=1e-8, ignore_attr=TRUE)
  expect_equal(tied$monitor[1L, ], 2*tied$monitor[2L, ], tolerance=1e-8)
})
