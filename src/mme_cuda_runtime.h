#ifndef SOMMER_MME_CUDA_RUNTIME_H
#define SOMMER_MME_CUDA_RUNTIME_H

#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif
#ifdef SOMMER_HAVE_CUDA
#include <cuda_runtime_api.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#endif

// The build-time toolkit constants may reach the compiler with or without
// surrounding quotes depending on the shell and make expansion, so they are
// stringified here and work either way.
#define SOMMER_GPU_STRING_INNER(value) #value
#define SOMMER_GPU_STRING(value) SOMMER_GPU_STRING_INNER(value)

#ifndef SOMMER_CUDA_FAMILY
#define SOMMER_CUDA_FAMILY 12
#endif
#ifndef SOMMER_CUDA_HEADER_VERSION
#define SOMMER_CUDA_HEADER_VERSION 0
#endif
#ifndef SOMMER_CUBLAS_FAMILY
#define SOMMER_CUBLAS_FAMILY 12
#endif
#ifndef SOMMER_CUBLAS_VERSION
#define SOMMER_CUBLAS_VERSION ""
#endif
#ifndef SOMMER_CUSOLVER_FAMILY
#define SOMMER_CUSOLVER_FAMILY 11
#endif
#ifndef SOMMER_CUSOLVER_VERSION
#define SOMMER_CUSOLVER_VERSION ""
#endif

#define SOMMER_CUDA_FAMILY_STR SOMMER_GPU_STRING(SOMMER_CUDA_FAMILY)
#define SOMMER_CUDA_HEADER_VERSION_STR SOMMER_GPU_STRING(SOMMER_CUDA_HEADER_VERSION)
#define SOMMER_CUBLAS_FAMILY_STR SOMMER_GPU_STRING(SOMMER_CUBLAS_FAMILY)
#define SOMMER_CUBLAS_VERSION_STR SOMMER_GPU_STRING(SOMMER_CUBLAS_VERSION)
#define SOMMER_CUSOLVER_FAMILY_STR SOMMER_GPU_STRING(SOMMER_CUSOLVER_FAMILY)
#define SOMMER_CUSOLVER_VERSION_STR SOMMER_GPU_STRING(SOMMER_CUSOLVER_VERSION)

namespace sommer {
namespace gpu {

// Windows DLL names are pinned at build time from the toolkit family the
// headers reported: CUDA 13 pairs cudart/cublas suffix 13 with cusolver
// suffix 12, and CUDA 12 pairs 12 with 11, so every suffix follows its own
// compile-time constant. Without SOMMER_HAVE_CUDA the lists stay empty and
// nothing is ever loaded.
//
// Linux keeps the historical candidate lists: the system loader finds the
// unversioned or versioned soname of whichever toolkit is installed, so a
// build is never tied to one family. Pinning sonames there would load the
// wrong library on distributions or toolkits that use different numbering.
inline const std::vector<std::string> & runtimeLibraryNames(){
  static const std::vector<std::string> names = []{
#ifdef SOMMER_HAVE_CUDA
#ifdef _WIN32
    return std::vector<std::string>{"cudart64_" SOMMER_CUDA_FAMILY_STR ".dll"};
#else
    return std::vector<std::string>{"libcudart.so", "libcudart.so.12",
      "libcudart.so.13", "libcudart.so.11.0"};
#endif
#else
    return std::vector<std::string>{};
#endif
  }();
  return names;
}

inline const std::vector<std::string> & blasLibraryNames(){
  static const std::vector<std::string> names = []{
#ifdef SOMMER_HAVE_CUDA
#ifdef _WIN32
    return std::vector<std::string>{"cublas64_" SOMMER_CUBLAS_FAMILY_STR ".dll"};
#else
    return std::vector<std::string>{"libcublas.so", "libcublas.so.12",
      "libcublas.so.13", "libcublas.so.11"};
#endif
#else
    return std::vector<std::string>{};
#endif
  }();
  return names;
}

inline const std::vector<std::string> & solverLibraryNames(){
  static const std::vector<std::string> names = []{
#ifdef SOMMER_HAVE_CUDA
#ifdef _WIN32
    return std::vector<std::string>{"cusolver64_" SOMMER_CUSOLVER_FAMILY_STR ".dll"};
#else
    return std::vector<std::string>{"libcusolver.so", "libcusolver.so.11",
      "libcusolver.so.12", "libcusolver.so.10"};
#endif
#else
    return std::vector<std::string>{};
#endif
  }();
  return names;
}

// Header-pinned ABI constants for diagnostics. The runtime never compares
// these with the driver version because a newer driver is supported.
inline const char * buildToolkitSummary(){
  return "headers: CUDA " SOMMER_CUDA_HEADER_VERSION_STR ", cuBLAS " SOMMER_CUBLAS_VERSION_STR
    ", cuSOLVER " SOMMER_CUSOLVER_VERSION_STR;
}

class Library {
public:
  Library(const std::vector<std::string> & names, const std::string & label){
    names_ = names;
    label_ = label;
    if(names_.empty()){ return; }
#ifdef _WIN32
    std::vector<std::string> directories;
    const char * home = std::getenv("SOMMER_CUDA_HOME");
    if(home && *home){
      // Explicit opt-in wins: only this toolkit root is searched, so a stray
      // system-wide CUDA can never be picked up instead. bin\x64 first, then
      // bin, because CUDA 13 keeps its DLLs in bin\x64 while CUDA 12 does not.
      directories.push_back(std::string(home) + "\\bin\\x64");
      directories.push_back(std::string(home) + "\\bin");
      directories.push_back(std::string(home) + "\\lib\\x64");
      directories.push_back(std::string(home) + "\\lib");
    } else {
      // Documented fallback: CUDA_PATH, then the standard toolkit roots.
      const char * cudaPath = std::getenv("CUDA_PATH");
      if(cudaPath && *cudaPath){
        directories.push_back(std::string(cudaPath) + "\\bin\\x64");
        directories.push_back(std::string(cudaPath) + "\\bin");
      }
      directories.push_back("C:\\Program Files\\NVIDIA GPU Computing Toolkit\\CUDA\\v13\\bin\\x64");
      directories.push_back("C:\\Program Files\\NVIDIA GPU Computing Toolkit\\CUDA\\v12\\bin\\x64");
    }
    std::string failures;
    for(const std::string & directory : directories){
      for(const std::string & name : names_){
        const std::string candidate = directory.empty() ? name : directory + "\\" + name;
        // LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR resolves sibling dependencies
        // (cublasLt, cusparse, ...) from the selected directory without any
        // process-global PATH changes.
        handle_ = LoadLibraryExA(candidate.c_str(), NULL,
          LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_SYSTEM32);
        if(handle_){ selected_ = candidate; return; }
        if(!failures.empty()) failures += ", ";
        failures += candidate;
      }
    }
    failure_ = "Cannot load " + label_ + " (" + names_.front() +
      "). Tried: " + failures + ". Install the CUDA toolkit matching this sommer build and point SOMMER_CUDA_HOME at its root, or set CUDA_PATH to the toolkit directory.";
#else
    std::vector<std::string> directories{""};
    const char * home = std::getenv("SOMMER_CUDA_HOME");
    if(home && *home){
      directories.push_back(std::string(home) + "/lib64/");
      directories.push_back(std::string(home) + "/lib/");
      directories.push_back(std::string(home) + "/bin/");
    }
    // Keep the historical fallback ahead of any new search locations.
    directories.push_back("/usr/local/cuda/lib64/");
    if(!home || !*home){
      const char * cudaPath = std::getenv("CUDA_HOME");
      if(cudaPath && *cudaPath){
        directories.push_back(std::string(cudaPath) + "/lib64/");
        directories.push_back(std::string(cudaPath) + "/lib/");
      }
    }
    std::string failures;
    for(const std::string & directory : directories){
      for(const std::string & name : names_){
        handle_ = dlopen((directory + name).c_str(), RTLD_NOW | RTLD_LOCAL);
        if(handle_){ selected_ = directory + name; return; }
        if(!failures.empty()) failures += ", ";
        failures += directory + name;
      }
    }
    failure_ = "Cannot load " + label_ + " (" + names_.front() +
      "). Tried: " + failures + ". Install CUDA runtime, cuBLAS and cuSOLVER and expose their library directory through SOMMER_CUDA_HOME or the system loader path.";
#endif
  }
  ~Library(){ release(); }
  Library(const Library &) = delete;
  Library & operator=(const Library &) = delete;

  Library & operator=(Library && other) noexcept {
    release();
    handle_ = other.handle_;
    other.handle_ = nullptr;
    names_ = std::move(other.names_);
    label_ = std::move(other.label_);
    selected_ = std::move(other.selected_);
    failure_ = std::move(other.failure_);
    return *this;
  }

  void release(){
#ifdef _WIN32
    if(handle_){ FreeLibrary(handle_); handle_ = nullptr; }
#else
    if(handle_){ dlclose(handle_); handle_ = nullptr; }
#endif
    selected_.clear();
  }

  template<typename Function> Function symbol(const char * name){
#ifdef _WIN32
    const auto address = GetProcAddress(handle_, name);
#else
    void * address = dlsym(handle_, name);
#endif
    if(!address){
      throw std::runtime_error(std::string("Missing ") + label_ + " symbol " + name +
        " in " + (selected_.empty() ? "the loaded library" : selected_) +
        ". The library does not match this sommer build; use the CUDA toolkit whose headers sommer was built with.");
    }
    return reinterpret_cast<Function>(address);
  }

  const std::string & selected() const { return selected_; }
  const std::string & label() const { return label_; }
  const std::string & failure() const { return failure_; }
  bool loaded() const { return handle_ != nullptr; }

private:
#ifdef _WIN32
  HMODULE handle_ = nullptr;
#else
  void * handle_ = nullptr;
#endif
  std::vector<std::string> names_;
  std::string label_;
  std::string selected_;
  std::string failure_;
};

// Collects every failure instead of throwing on the first one, so the
// diagnostics can report exactly which library or symbol is missing. The
// library members and function pointers always exist; only the loading and
// symbol resolution are compiled in when SOMMER_HAVE_CUDA is defined.
class Runtime {
public:
  Runtime(){
#ifdef SOMMER_HAVE_CUDA
    runtimeLib = Library(runtimeLibraryNames(), "CUDA runtime");
    blasLib = Library(blasLibraryNames(), "cuBLAS");
    solverLib = Library(solverLibraryNames(), "cuSOLVER");
    // A failed load is recorded on the Library itself, not thrown, so collect
    // each one here; resolveSymbol() then skips libraries that did not load.
    if(!runtimeLib.failure().empty()) problems_.push_back(runtimeLib.failure());
    if(!blasLib.failure().empty()) problems_.push_back(blasLib.failure());
    if(!solverLib.failure().empty()) problems_.push_back(solverLib.failure());
    resolveSymbol(runtimeLib, "cudaFree", cudaFree);
    resolveSymbol(runtimeLib, "cudaMalloc", cudaMalloc);
    resolveSymbol(runtimeLib, "cudaMemcpy", cudaMemcpy);
    resolveSymbol(runtimeLib, "cudaGetErrorString", cudaGetErrorString);
    resolveSymbol(runtimeLib, "cudaGetDeviceCount", cudaGetDeviceCount);
    resolveSymbol(runtimeLib, "cudaRuntimeGetVersion", cudaRuntimeGetVersion);
    // The cuBLAS headers alias these to their _v2 exports, which is what the
    // DLL actually publishes, so the _v2 names are resolved explicitly.
    resolveSymbol(blasLib, "cublasCreate_v2", cublasCreate);
    resolveSymbol(blasLib, "cublasDestroy_v2", cublasDestroy);
    resolveSymbol(blasLib, "cublasDtrsm_v2", cublasDtrsm);
    resolveSymbol(blasLib, "cublasDgemm_v2", cublasDgemm);
    resolveSymbol(blasLib, "cublasGetVersion_v2", cublasGetVersion);
    resolveSymbol(solverLib, "cusolverDnCreate", cusolverDnCreate);
    resolveSymbol(solverLib, "cusolverDnDestroy", cusolverDnDestroy);
    resolveSymbol(solverLib, "cusolverDnDpotrf_bufferSize", cusolverDnDpotrf_bufferSize);
    resolveSymbol(solverLib, "cusolverDnDpotrf", cusolverDnDpotrf);
    resolveSymbol(solverLib, "cusolverGetVersion", cusolverGetVersion);
    if(!problems_.empty()){
      std::string message = problems_[0];
      for(std::size_t i = 1; i < problems_.size(); ++i) message += "; " + problems_[i];
      throw std::runtime_error(message);
    }
#endif
  }
  ~Runtime(){
    runtimeLib.release();
    blasLib.release();
    solverLib.release();
  }
  Runtime(const Runtime &) = delete;
  Runtime & operator=(const Runtime &) = delete;

  bool ok() const { return problems_.empty(); }
  const std::vector<std::string> & failures() const { return problems_; }
  std::vector<std::string> paths() const {
    std::vector<std::string> result;
    result.push_back(runtimeLib.selected());
    result.push_back(blasLib.selected());
    result.push_back(solverLib.selected());
    return result;
  }

#ifdef SOMMER_HAVE_CUDA
#define SOMMER_GPU_SLOT(library, name) decltype(&::name) name = nullptr;
  SOMMER_GPU_SLOT(runtimeLib, cudaFree);
  SOMMER_GPU_SLOT(runtimeLib, cudaMalloc);
  SOMMER_GPU_SLOT(runtimeLib, cudaMemcpy);
  SOMMER_GPU_SLOT(runtimeLib, cudaGetErrorString);
  SOMMER_GPU_SLOT(runtimeLib, cudaGetDeviceCount);
  SOMMER_GPU_SLOT(runtimeLib, cudaRuntimeGetVersion);
  SOMMER_GPU_SLOT(blasLib, cublasCreate);
  SOMMER_GPU_SLOT(blasLib, cublasDestroy);
  SOMMER_GPU_SLOT(blasLib, cublasDtrsm);
  SOMMER_GPU_SLOT(blasLib, cublasDgemm);
  SOMMER_GPU_SLOT(blasLib, cublasGetVersion);
  SOMMER_GPU_SLOT(solverLib, cusolverDnCreate);
  SOMMER_GPU_SLOT(solverLib, cusolverDnDestroy);
  SOMMER_GPU_SLOT(solverLib, cusolverDnDpotrf_bufferSize);
  SOMMER_GPU_SLOT(solverLib, cusolverDnDpotrf);
  SOMMER_GPU_SLOT(solverLib, cusolverGetVersion);
#undef SOMMER_GPU_SLOT
#endif

private:
  Library runtimeLib{{}, "CUDA runtime"};
  Library blasLib{{}, "cuBLAS"};
  Library solverLib{{}, "cuSOLVER"};
  std::vector<std::string> problems_;

#ifdef SOMMER_HAVE_CUDA
  template<typename Function>
  void resolveSymbol(Library & library, const char * name, Function & target){
    if(!library.loaded()){
      // The load failure is already recorded once by the constructor.
      return;
    }
    try {
      target = library.symbol<Function>(name);
    } catch(const std::exception & error){
      problems_.push_back(error.what());
    }
  }
#endif
};

}
}
#endif
