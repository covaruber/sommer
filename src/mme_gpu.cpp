#include "mme_gpu.h"

#ifdef SOMMER_HAVE_CUDA
// Best-effort runtime versions; a newer driver than the headers is normal,
// so these are only reported, never compared for equality.
void appendRuntimeVersions(sommer::gpu::Runtime & runtime, Rcpp::List & status){
  // Version probes dereference resolved function pointers, so they only run
  // when every library loaded and every symbol resolved.
  if(!runtime.ok()){ return; }
  try {
    int version = 0;
    if(runtime.cudaRuntimeGetVersion(&version) == cudaSuccess){
      status["runtimeVersion"] = version;
    }
    cublasHandle_t blas = nullptr;
    if(runtime.cublasCreate(&blas) == CUBLAS_STATUS_SUCCESS){
      int blasVersion = 0;
      if(runtime.cublasGetVersion(blas, &blasVersion) == CUBLAS_STATUS_SUCCESS){
        status["cublasVersion"] = blasVersion;
      }
      runtime.cublasDestroy(blas);
    }
    cusolverDnHandle_t solver = nullptr;
    if(runtime.cusolverDnCreate(&solver) == CUSOLVER_STATUS_SUCCESS){
      int solverVersion = 0;
      if(runtime.cusolverGetVersion(&solverVersion) == CUSOLVER_STATUS_SUCCESS){
        status["solverVersion"] = solverVersion;
      }
      runtime.cusolverDnDestroy(solver);
    }
  } catch(...){
    // Version reporting is diagnostic only; never fail the status call.
  }
}
#endif

// [[Rcpp::export]]
Rcpp::List mme_gpu_runtime_status(){
#ifdef SOMMER_HAVE_CUDA
  const bool compiled = true;
#else
  const bool compiled = false;
#endif
  Rcpp::List status = Rcpp::List::create(
    Rcpp::Named("compiled") = compiled,
    Rcpp::Named("libraries") = false,
    Rcpp::Named("available") = false,
    Rcpp::Named("reason") = std::string(),
    Rcpp::Named("stage") = std::string("libraries"),
    Rcpp::Named("build") = std::string(sommer::gpu::buildToolkitSummary()),
    Rcpp::Named("paths") = Rcpp::wrap(std::vector<std::string>()),
    Rcpp::Named("runtimeVersion") = NA_INTEGER,
    Rcpp::Named("cublasVersion") = NA_INTEGER,
    Rcpp::Named("solverVersion") = NA_INTEGER);
#ifdef SOMMER_HAVE_CUDA
  bool libraries = false;
  bool available = false;
  std::string reason;
  std::string stage = "libraries";
  try {
    sommer::gpu::Runtime runtime;
    libraries = true;
    status["libraries"] = libraries;
    status["paths"] = Rcpp::wrap(runtime.paths());
    if(!runtime.ok()){
      // The constructor already collected every load/symbol failure; report the
      // first one instead of probing through null function pointers.
      throw std::runtime_error(runtime.failures()[0]);
    }
    appendRuntimeVersions(runtime, status);
    stage = "device";
    int count = 0;
    const cudaError_t probeStatus = runtime.cudaGetDeviceCount(&count);
    if(probeStatus != cudaSuccess){
      reason = std::string("CUDA device query failed: ") +
        runtime.cudaGetErrorString(probeStatus);
    } else if(count < 1){
      reason = "CUDA reports no accessible NVIDIA devices; check the driver installation and CUDA_VISIBLE_DEVICES.";
    } else {
      stage = "initialization";
      sommer::gpu::DenseBackend backend(true);
      available = true;
      status["available"] = available;
    }
  } catch(const std::exception & error){
    reason = error.what();
  }
  status["stage"] = stage;
  status["reason"] = reason;
#else
  status["stage"] = std::string("build");
  status["reason"] = "This sommer build has no CUDA kernels. Reinstall with SOMMER_CUDA_HOME set to a CUDA toolkit root to enable them.";
#endif
  return status;
}
