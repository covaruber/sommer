test_that("progress reports iterations without changing numerical results", {
  data(DT_example)
  for(formulation in c("henderson", "direct")){
    fit <- function(verbose){
      sommer:::.mmes_dispatch(Yield~Env, random=~Name, data=DT_example,
        control=sommer:::.mmes_control_internal(formulation=formulation,
          convergence=list(maxIters=3L),
          diagnostics=list(verbose=verbose, dateWarning=FALSE)))
    }
    output <- capture.output(loud <- fit(TRUE))
    quiet <- fit(FALSE)
    expect_length(grep("^ *iter +LogLik", output), 1L)
    rows <- strsplit(trimws(grep("^ +[0-9]+ +", output, value=TRUE)), " +")
    expect_length(rows, length(loud$llik))
    expect_equal(as.numeric(vapply(rows, `[[`, character(1), 2L)),
                 as.numeric(loud$llik), tolerance=1e-6)
    expect_equal(loud[c("llik", "monitor", "theta", "bu")],
                 quiet[c("llik", "monitor", "theta", "bu")])
  }
})

test_that("Henderson progress uses public likelihood units across update routes", {
  data <- expand.grid(id=factor(seq_len(4L)), trait=factor(seq_len(3L)), rep=1:2)
  data$y <- 3 + as.integer(data$trait) + as.integer(data$id) / 2 +
    sin(seq_len(nrow(data)))
  W <- diag(seq(0.7, 1.3, length.out=nrow(data))) + 0.01
  for(objective in c("reml", "ml")){
    for(route in c("ai", "em", "pxem", "rr", "profile")){
      update <- switch(route, ai=list(blendWeight=0),
        em=list(blendWeight=1), pxem=list(recovery="pxem", blendWeight=1),
        rr=list(blendWeight=0), profile=list(commonScale="force", blendWeight=0))
      output <- capture.output(fit <- sommer:::.mmes_dispatch(y~trait,
        random=if(route == "rr") ~vsm(rrm(trait, 1L), ism(id)) else ~id,
        data=data, W=W,
        control=sommer:::.mmes_control_internal(task=list(objective=objective),
          update=update, convergence=list(maxIters=2L),
          diagnostics=list(verbose=TRUE, dateWarning=FALSE))))
      rows <- strsplit(trimws(grep("^ +[0-9]+ +", output, value=TRUE)), " +")
      expect_equal(length(rows), length(fit$llik), info=paste(objective, route))
      expect_equal(as.numeric(vapply(rows, `[[`, character(1), 2L)),
        as.numeric(fit$llik), tolerance=1e-6, info=paste(objective, route))
    }
  }
})
