gpuEngineArguments <- function(workload, solver = "cholmod", inverseMode = 0L,
                               reml = TRUE){
  setup <- sommer:::.mmes_dispatch(workload$fixed, random=workload$random, rcov=workload$rcov,
    data=workload$data,
    control=sommer:::.mmes_control_internal(solve=list(method=solver,
        blockSchur=if(solver == "cholmod") "force" else "off"),
      convergence=list(maxIters=2L),
      output=list(inverse=inverseMode, setup=TRUE),
      diagnostics=list(verbose=FALSE, dateWarning=FALSE),
      task=list(objective=if(reml) "reml" else "ml")))
  list(X = setup$X, ZI = setup$Z, Zind = setup$Zind, AiI = setup$Ai,
    y0 = setup$yvar, H = setup$W, useH = setup$useH,
    residualBlockI = setup$residualBlock, residualIndexI = setup$residualIndex,
    nIters = setup$nIters, tolParConvLL = setup$tolParConvLL,
    tolParConvNorm = setup$tolParConvNorm, tolParInv = setup$tolParInv,
    covStructI = setup$covStruct, weightEmInf = setup$blendWeight,
    weightInf = setup$stepWeight, verbose = FALSE, computeCi = inverseMode,
    solver = solver, reml = reml, responsePrepared = setup$responsePrepared,
    preparedMean = setup$preparedMean, preparedSd = setup$preparedSd,
    preparedIntercept = setup$preparedIntercept)
}

# SOMMER_TEST_CUDA controls how strict the GPU tests are:
#   "true"     - CUDA hardware is expected; parity, counters and strict mode all run.
#   "require"  - CUDA hardware is expected; the explicit-request test fails if the GPU
#                is unavailable, instead of merely checking the error text.
#   unset/other - hardware-independent checks only; GPU requests must either succeed
#                on real hardware or fail with an explicit backend error.
.gpu_test_mode <- function(){
  mode <- Sys.getenv("SOMMER_TEST_CUDA", unset = "")
  if(mode %in% c("true", "require")) mode else ""
}

test_that("unified solver preserves CPU results with GPU disabled", {
  for(structure in c("ar1", "ar2")){
    workload <- generate_mme_workload(n_ind = 6L, n_levels = 4L,
      structure = structure, relationship = "dense", seed = 37L)
    for(solver in c("ldlt", "cholmod", "pcg")){
      arguments <- gpuEngineArguments(workload, solver)
      reference <- do.call(sommer:::ai_mme_sp2, arguments)
      candidate <- do.call(sommer:::ai_mme_sp2, c(arguments, list(gpu = FALSE)))
      for(field in c("llik", "theta", "bu", "InfMat", "dLu", "theta_se", "C")){
        expect_equal(candidate[[field]], reference[[field]], tolerance = 1e-10)
      }
      expect_false(candidate$gpuDiagnostics$enabled)
      expect_equal(candidate$gpuDiagnostics$choleskyCalls, 0)
      expect_equal(candidate$gpuDiagnostics$triangularSolveCalls, 0)
      expect_equal(candidate$gpuDiagnostics$productCalls, 0)
    }
  }
})

test_that("explicit GPU requests either use CUDA or fail explicitly", {
  mode <- .gpu_test_mode()
  workload <- generate_mme_workload(n_ind = 6L, n_levels = 4L,
    structure = "ar1", relationship = "dense", seed = 40L)
  status <- sommer:::.mmes_gpu_status()
  result <- tryCatch(do.call(sommer:::ai_mme_sp2,
    c(gpuEngineArguments(workload), list(gpu = TRUE, gpuMinSize = 1L))),
    error = identity)
  if(inherits(result, "error")){
    # A failed request must explain itself; silently falling back to CPU or
    # reporting a generic error is not acceptable. Calls through mmes() add the
    # "gpu=TRUE cannot run" prefix; raw ai_mme_sp2() calls surface the native
    # backend message instead.
    expect_match(conditionMessage(result),
      "gpu=TRUE cannot run|CUDA-enabled sommer build|CUDA|cuBLAS|cuSOLVER|GPU")
    if(identical(mode, "require")){
      # Strict mode: the GPU must be usable, so this failure is a test failure.
      fail(paste("SOMMER_TEST_CUDA=require but the explicit GPU request failed:",
        conditionMessage(result)))
    }
    if(isTRUE(status$available)){
      fail("The GPU was reported available but the explicit request failed: ",
        conditionMessage(result))
    }
  }else{
    expect_true(result$gpuDiagnostics$enabled)
    expect_gt(result$gpuDiagnostics$choleskyCalls, 0)
    if(identical(mode, "require")){
      expect_gt(result$gpuDiagnostics$triangularSolveCalls, 0)
      expect_gt(result$gpuDiagnostics$productCalls, 0)
    }
  }
})

test_that("CUDA kernels match CPU fits when GPU testing is enabled", {
  skip_if(Sys.getenv("SOMMER_TEST_CUDA") != "true",
    "Set SOMMER_TEST_CUDA=true on a CUDA build with an NVIDIA GPU")
  workload <- generate_mme_workload(n_ind = 8L, n_levels = 4L,
    structure = "ar1", relationship = "dense", seed = 39L)
  for(inverseMode in c(0L, 2L)){
    arguments <- gpuEngineArguments(workload, inverseMode = inverseMode)
    reference <- do.call(sommer:::ai_mme_sp2, arguments)
    candidate <- do.call(sommer:::ai_mme_sp2,
      c(arguments, list(gpu = TRUE, gpuMinSize = 1L)))
    for(field in c("llik", "theta", "bu", "InfMat", "Ci", "uPevList")){
      expect_equal(candidate[[field]], reference[[field]], tolerance = 1e-7)
    }
    expect_gt(candidate$gpuDiagnostics$choleskyCalls, 0)
    expect_gt(candidate$gpuDiagnostics$triangularSolveCalls, 0)
    expect_gt(candidate$gpuDiagnostics$productCalls, 0)
  }
})

test_that("GPU status diagnostics keep compatible fields and add detail", {
  status <- sommer:::.mmes_gpu_status()
  for(field in c("hardware", "libraries", "compiled", "available", "reason")){
    expect_true(field %in% names(status))
  }
  expect_type(status$hardware, "logical")
  expect_type(status$available, "logical")
  expect_type(status$reason, "character")
  # compiled must be TRUE/FALSE once the native status runs; it is NA only
  # when no hardware was detected and the native call was skipped.
  if(isTRUE(status$hardware)){
    expect_type(status$compiled, "logical")
    expect_type(status$libraries, "logical")
  }
  if(isTRUE(status$available)){
    expect_true(status$compiled)
    expect_true(status$libraries)
    # A CUDA build reports the toolkit it was compiled against and the
    # libraries it loaded, with paths and versions when available.
    expect_match(status$build, "headers:")
    if(!is.na(status$libraries) && isTRUE(status$libraries)){
      expect_true(length(status$paths) >= 1L)
      expect_true(all(nzchar(status$paths)))
    }
  }
  msg <- sommer:::.mmes_gpu_message(status)
  expect_type(msg, "character")
  expect_gt(nchar(msg), 20L)
})

test_that("GPU controls honor global defaults and explicit per-fit overrides", {
  old <- options(sommer.mme.gpu = TRUE, sommer.mme.gpuMinSize = 512L)
  on.exit(options(old), add = TRUE)
  expect_true(sommer:::.mmes_control_internal()$execution$gpu)
  expect_identical(sommer:::.mmes_control_internal()$execution$gpuMinSize, 512L)
  expect_false(sommer:::.mmes_control_internal(execution=list(gpu=FALSE))$execution$gpu)
  expect_error(sommer:::.mmes_control_internal(execution=list(gpu=NA)), "TRUE/FALSE")
  expect_error(sommer:::.mmes_control_internal(execution=list(gpuMinSize=1.5)), "positive integer")
  expect_error(sommer:::.mmes_control_internal(gpu=TRUE), "unused argument")
  options(sommer.mme.gpu = FALSE)
  workload <- generate_mme_workload(n_ind = 6L, n_levels = 4L, structure = "ar1")
  fit <- sommer:::.mmes_dispatch(workload$fixed, random=workload$random, rcov=workload$rcov, data=workload$data,
    control=sommer:::.mmes_control_internal(execution=list(gpu=FALSE),
      convergence=list(maxIters=2L),
      diagnostics=list(verbose=FALSE, dateWarning=FALSE)))
  expect_false(fit$gpuDiagnostics$enabled)
  expect_identical(fit$gpuDiagnostics$minimumSize, 512L)
  expect_error(sommer:::.mmes_dispatch(workload$fixed, data=workload$data, control=sommer:::.mmes_control_internal(formulation=if(FALSE) "henderson" else "direct", execution=list(gpu=TRUE), diagnostics=list(verbose=FALSE, dateWarning=FALSE))), "execution\\$gpu")
  if(!sommer:::.mmes_gpu_status()$available){
    expect_error(sommer:::.mmes_dispatch(workload$fixed, data=workload$data, control=sommer:::.mmes_control_internal(execution=list(gpu=TRUE), diagnostics=list(verbose=FALSE, dateWarning=FALSE))), "gpu=TRUE cannot run")
  }
})

test_that("an invalid SOMMER_CUDA_HOME respects platform lookup rules", {
  # Probe the loader directly: device availability is a separate check.
  status <- sommer:::mme_gpu_runtime_status()
  skip_if_not(isTRUE(status$compiled),
    "This build has no CUDA kernels; the loader failure path is not compiled in")
  old <- Sys.getenv("SOMMER_CUDA_HOME", unset = NA_character_)
  on.exit(if(is.na(old)) Sys.unsetenv("SOMMER_CUDA_HOME") else Sys.setenv(SOMMER_CUDA_HOME = old),
    add = TRUE)
  bogus <- tempfile("sommer-bogus-cuda")
  Sys.setenv(SOMMER_CUDA_HOME = bogus)
  fresh <- sommer:::mme_gpu_runtime_status()
  if(.Platform$OS.type == "windows"){
    expect_false(fresh$libraries)
    expect_match(fresh$reason, "Cannot load")
  }else if(isTRUE(status$libraries) &&
           all(dirname(status$paths) %in% c(".", "/usr/local/cuda/lib64"))){
    # System loader (including RPATH) and standard toolkit remain usable.
    expect_true(fresh$libraries)
    expect_identical(fresh$paths, status$paths)
  }
  if(isTRUE(fresh$libraries)){
    expect_length(fresh$paths, 3L)
    expect_false(any(startsWith(fresh$paths, bogus)))
  }else{
    expect_false(fresh$available)
    expect_identical(fresh$stage, "libraries")
    expect_match(fresh$reason, "Cannot load|Missing .* symbol")
  }
})
