# Hardware-independent checks for the GPU startup message logic. These run on
# CPU-only builds and machines without NVIDIA hardware.
test_that("GPU startup messages cover every status branch", {
  message <- sommer:::.mmes_gpu_message

  # No hardware: short, actionable, does not mention CUDA libraries.
  noHardware <- message(list(hardware = FALSE, libraries = NA, compiled = NA,
    available = FALSE, reason = "No accessible NVIDIA GPU detected."))
  expect_match(noHardware, "No accessible NVIDIA GPU")
  expect_match(noHardware, "CPU")

  # Ready: tells the user how to enable the kernels.
  ready <- message(list(hardware = TRUE, libraries = TRUE, compiled = TRUE,
    available = TRUE, reason = ""))
  expect_match(ready, "ready")
  expect_match(ready, "sommer.mme.gpu")

  # Libraries missing: points at SOMMER_CUDA_HOME and keeps the native reason.
  noLibraries <- message(list(hardware = TRUE, libraries = FALSE, compiled = TRUE,
    available = FALSE, stage = "libraries",
    reason = "Cannot load CUDA runtime (cudart64_12.dll)."))
  expect_match(noLibraries, "SOMMER_CUDA_HOME")
  expect_match(noLibraries, "cudart64_12.dll")

  # CPU-only build with hardware present: explains the opt-in reinstall.
  notCompiled <- message(list(hardware = TRUE, libraries = NA, compiled = FALSE,
    available = FALSE, stage = "build",
    reason = "This sommer build has no CUDA kernels."))
  expect_match(notCompiled, "no GPU kernels")
  expect_match(notCompiled, "SOMMER_CUDA_HOME")

  # Libraries load but initialization failed: keeps the native reason.
  initFailed <- message(list(hardware = TRUE, libraries = TRUE, compiled = TRUE,
    available = FALSE, stage = "device",
    reason = "CUDA reports no accessible NVIDIA devices."))
  expect_match(initFailed, "initialization failed")
  expect_match(initFailed, "no accessible NVIDIA devices")
})

test_that("GPU status keeps its compatible fields on CPU-only machines", {
  status <- sommer:::.mmes_gpu_status()
  for(field in c("hardware", "libraries", "compiled", "available", "reason")){
    expect_true(field %in% names(status))
  }
  if(!isTRUE(status$hardware)){
    # No hardware: the native call is skipped and stays NA; never claim GPU.
    expect_false(isTRUE(status$available))
    expect_match(status$reason, "GPU|NVIDIA")
  }
  expect_type(sommer:::.mmes_gpu_message(status), "character")
})
