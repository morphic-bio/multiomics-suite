cmake_minimum_required(VERSION 3.19)
project(msanalysis VERSION 0.1.0 LANGUAGES C CXX)

# Native secondary-analysis layer for Multiomics Suite: library libmsanalysis and CLI
# multiomics-analyze. C++17, OpenMP; no Python or R at run time.

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(MSA_BUILD_TESTS "Build unit tests" ON)
option(MSA_NATIVE "Compile with -march=native" OFF)
option(MSA_WITH_CUDA "Build the optional RapidGLM CUDA CRT backend" OFF)
if(MSA_WITH_CUDA AND DEFINED MSA_WITH_RAPIDGLM AND NOT MSA_WITH_RAPIDGLM)
  message(FATAL_ERROR "MSA_WITH_CUDA requires MSA_WITH_RAPIDGLM")
endif()
option(MSA_WITH_RAPIDGLM "Enable differential tests through the pinned RapidGLM API" ON)
option(MSA_WITH_XGBOOST "Enable independent iterative GEX doublets with pinned native XGBoost" ON)

set(MSA_PYTHON "" CACHE FILEPATH "Python with anndata/mudata/snapatac2 for round-trip tests (comparator env only)")

set(MSA_DATA_DIR "${CMAKE_CURRENT_SOURCE_DIR}/data" CACHE PATH
    "Default location of the bundled reference data (motifs, gene sets, dialects) compiled into the CLI")
# Composed builds (the Multiomics executable) set the next four; standalone builds leave them at
# their defaults and behave as before.
option(MSA_EMBED_DATA "Compile analysis/data into the library; MSA_DATA_DIR becomes embedded:analysis/data" OFF)
option(MSA_CLI_AS_LIBRARY "Build the CLI entry point as multiomics_analyze_main in library msa_cli, not the multiomics-analyze executable" OFF)
set(MSA_SOURCE_REVISION "" CACHE STRING
    "Source revision to record instead of querying git (the builder's build-source commit)")
set(MSA_HOST_IDENTITY "" CACHE STRING
    "Executable the library is linked into, as executable;version;input_digest (recorded in build_info)")

find_package(OpenMP REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C)
find_package(ZLIB REQUIRED)
find_package(Boost REQUIRED)  # PropertyTree JSON parser; header-only.

# ---------------------------------------------------------------------------
# Sources: pins from the manifest; paths from the Multiomics sources lock, or from the manifest
# for standalone builds (cmake/ResolvedSources.cmake, docs/ANALYSIS_BUILD_INTERFACE.md).
include(cmake/ResolvedSources.cmake)

# HTSlib. With a sources lock, use the builder's one static vendored HTSlib (the same archive the
# Multiomics::RapidMACS target carries), so the link never mixes two HTSlib versions. Standalone
# builds use the system HTSlib.
if(MSA_SOURCES_JSON)
  string(JSON MSA_HTSLIB_DIR GET "${MSA_SOURCES_JSON}" htslib path)
  string(JSON MSA_HTSLIB_VERSION GET "${MSA_SOURCES_JSON}" htslib version)
  if(NOT EXISTS "${MSA_HTSLIB_DIR}/htslib/hts.h" OR NOT EXISTS "${MSA_HTSLIB_DIR}/libhts.a")
    message(FATAL_ERROR "Sources lock htslib.path must hold htslib/hts.h and a built libhts.a: ${MSA_HTSLIB_DIR}")
  endif()
  add_library(msa_htslib STATIC IMPORTED)
  set_target_properties(msa_htslib PROPERTIES IMPORTED_LOCATION "${MSA_HTSLIB_DIR}/libhts.a"
    INTERFACE_INCLUDE_DIRECTORIES "${MSA_HTSLIB_DIR}"
    INTERFACE_LINK_LIBRARIES "ZLIB::ZLIB;bz2;lzma;deflate;m;pthread")
  set(MSA_HTSLIB_LINKAGE "static ${MSA_HTSLIB_VERSION} from sources lock")
else()
  find_library(HTSLIB_LIBRARY NAMES hts REQUIRED)
  find_path(HTSLIB_INCLUDE_DIR htslib/hts.h REQUIRED)
  add_library(msa_htslib UNKNOWN IMPORTED)
  set_target_properties(msa_htslib PROPERTIES IMPORTED_LOCATION "${HTSLIB_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${HTSLIB_INCLUDE_DIR}")
  set(MSA_HTSLIB_LINKAGE "system")
endif()

# RapidMACS: link the one archive Chromap builds in its third_party/rapidmacs submodule; this layer
# never compiles a second copy. In order of precedence:
#   1. MSA_RAPIDMACS_TARGET names a target a parent build already created;
#   2. sources-lock mode: include the lock's rapidmacs_target file, which defines
#      Multiomics::RapidMACS (guarded, so a parent that defined it already is reused);
#   3. standalone: import ${RAPIDMACS_DIR}/lib/librapidmacs.a (MSA_RAPIDMACS_LIBRARY overrides it).
msa_source_pin(MSA_RAPIDMACS_PIN components rapidmacs)
msa_source_path(MSA_RAPIDMACS_PATH components rapidmacs RAPIDMACS_DIR TRUE)
msa_verify_lock_identity(components rapidmacs "${MSA_RAPIDMACS_PIN}" "${MSA_RAPIDMACS_PIN_TREE}")
msa_verify_checkout(RapidMACS "${MSA_RAPIDMACS_PATH}" "${MSA_RAPIDMACS_PIN}" "${MSA_RAPIDMACS_PIN_TREE}")
set(MSA_RAPIDMACS_REV "${MSA_RAPIDMACS_PIN}")
set(MSA_RAPIDMACS_TARGET "" CACHE STRING "Existing target for the one RapidMACS archive, created by a parent build")
if(MSA_RAPIDMACS_TARGET)
  if(NOT TARGET "${MSA_RAPIDMACS_TARGET}")
    message(FATAL_ERROR "MSA_RAPIDMACS_TARGET names no existing target: ${MSA_RAPIDMACS_TARGET}")
  endif()
  set(MSA_RAPIDMACS_LINK "${MSA_RAPIDMACS_TARGET}")
  set(MSA_RAPIDMACS_LINKAGE "parent target ${MSA_RAPIDMACS_TARGET}")
elseif(MSA_SOURCES_JSON)
  string(JSON MSA_RAPIDMACS_TARGET_FILE ERROR_VARIABLE _msa_error GET "${MSA_SOURCES_JSON}" rapidmacs_target)
  if(_msa_error OR NOT EXISTS "${MSA_RAPIDMACS_TARGET_FILE}")
    message(FATAL_ERROR "Sources lock rapidmacs_target is missing or does not exist: ${MSA_RAPIDMACS_TARGET_FILE}")
  endif()
  include("${MSA_RAPIDMACS_TARGET_FILE}")
  if(NOT TARGET Multiomics::RapidMACS)
    message(FATAL_ERROR "${MSA_RAPIDMACS_TARGET_FILE} did not define Multiomics::RapidMACS")
  endif()
  get_target_property(_msa_rapidmacs_archive Multiomics::RapidMACS IMPORTED_LOCATION)
  file(REAL_PATH "${_msa_rapidmacs_archive}" _msa_rapidmacs_archive)
  file(REAL_PATH "${MSA_RAPIDMACS_PATH}/lib/librapidmacs.a" _msa_rapidmacs_expected)
  if(NOT _msa_rapidmacs_archive STREQUAL _msa_rapidmacs_expected)
    message(FATAL_ERROR "Multiomics::RapidMACS (${_msa_rapidmacs_archive}) is not the archive of the locked "
                        "RapidMACS checkout (${_msa_rapidmacs_expected})")
  endif()
  set(MSA_RAPIDMACS_LINK Multiomics::RapidMACS)
  set(MSA_RAPIDMACS_LINKAGE "Multiomics::RapidMACS from sources lock")
else()
  set(MSA_RAPIDMACS_LIBRARY "${MSA_RAPIDMACS_PATH}/lib/librapidmacs.a" CACHE FILEPATH
      "Archive built by Chromap's librapidmacs target")
  if(NOT EXISTS "${MSA_RAPIDMACS_LIBRARY}")
    message(FATAL_ERROR "Build Chromap's librapidmacs first (${MSA_RAPIDMACS_LIBRARY}), "
                        "or supply MSA_SOURCES_LOCK or MSA_RAPIDMACS_TARGET")
  endif()
  add_library(msa_rapidmacs_archive STATIC IMPORTED)
  set_target_properties(msa_rapidmacs_archive PROPERTIES IMPORTED_LOCATION "${MSA_RAPIDMACS_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${MSA_RAPIDMACS_PATH}/include"
    INTERFACE_LINK_LIBRARIES "OpenMP::OpenMP_CXX;msa_htslib;ZLIB::ZLIB;m;pthread")
  set(MSA_RAPIDMACS_LINK msa_rapidmacs_archive)
  set(MSA_RAPIDMACS_LINKAGE "Chromap librapidmacs.a from ${MSA_RAPIDMACS_PATH_ORIGIN}")
endif()
message(STATUS "Analysis layer sources: ${MSA_SOURCE_MODE}; RapidMACS ${MSA_RAPIDMACS_REV} "
               "(${MSA_RAPIDMACS_LINKAGE}); HTSlib ${MSA_HTSLIB_LINKAGE}")

if(MSA_SOURCE_REVISION)
  # The builder verified a clean checkout; this commit covers every build source, so the binary
  # does not change with documentation-only commits.
  set(MSA_GIT_REV "${MSA_SOURCE_REVISION}")
else()
  execute_process(COMMAND git -C "${CMAKE_CURRENT_SOURCE_DIR}" rev-parse HEAD
                  OUTPUT_VARIABLE MSA_GIT_REV OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  execute_process(COMMAND git -C "${CMAKE_CURRENT_SOURCE_DIR}" status --porcelain -- .
                  OUTPUT_VARIABLE MSA_GIT_DIRTY OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(MSA_GIT_DIRTY)
    set(MSA_GIT_REV "${MSA_GIT_REV}-dirty")
  endif()
endif()

# Embedded reference data: a generated fragment of src/embedded_data.cpp that includes every file
# under data/ with the assembler's .incbin (no build path enters the object) and records each
# file's size and SHA-256, checked again at first use.
set(MSA_EFFECTIVE_DATA_DIR "${MSA_DATA_DIR}")
if(MSA_EMBED_DATA)
  set(MSA_EFFECTIVE_DATA_DIR "embedded:analysis/data")
  file(GLOB_RECURSE _msa_data_files LIST_DIRECTORIES false RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data"
       "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  list(SORT _msa_data_files)
  set(_msa_asm_template [=[
  ".section .rodata.msa_embedded_data,\"a\",@progbits\n.balign 16\n"
  ".globl @SYM@\n.hidden @SYM@\n@SYM@:\n.incbin \"@FILE@\"\n.byte 0\n.previous\n"
]=])
  set(_msa_asm "")
  set(_msa_decl "")
  set(_msa_table "")
  set(_msa_index 0)
  foreach(_msa_rel IN LISTS _msa_data_files)
    set(FILE "${CMAKE_CURRENT_SOURCE_DIR}/data/${_msa_rel}")
    string(FIND "${FILE}" "\"" _msa_quote)
    string(FIND "${FILE}" "\\" _msa_backslash)
    if(NOT _msa_quote EQUAL -1 OR NOT _msa_backslash EQUAL -1)
      message(FATAL_ERROR "Unsupported character in data file path: ${FILE}")
    endif()
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${FILE}")
    file(SHA256 "${FILE}" _msa_sha)
    file(SIZE "${FILE}" _msa_size)
    set(SYM "msa_embedded_data_${_msa_index}")
    string(CONFIGURE "${_msa_asm_template}" _msa_piece @ONLY)
    string(APPEND _msa_asm "${_msa_piece}")
    string(APPEND _msa_decl "extern \"C\" const char ${SYM}[];\n")
    string(APPEND _msa_table "    {\"embedded:analysis/data/${_msa_rel}\", ${SYM}, ${_msa_size}u, \"${_msa_sha}\"},\n")
    math(EXPR _msa_index "${_msa_index} + 1")
  endforeach()
  unset(FILE)
  unset(SYM)
  if(_msa_index EQUAL 0)
    message(FATAL_ERROR "MSA_EMBED_DATA: no files under ${CMAKE_CURRENT_SOURCE_DIR}/data")
  endif()
  set(_msa_inc "// Generated by analysis/CMakeLists.txt (MSA_EMBED_DATA); do not edit.\n__asm__(\n${_msa_asm});\n")
  string(APPEND _msa_inc "${_msa_decl}namespace {\nconst msa::EmbeddedFile kEmbedded[] = {\n${_msa_table}};\n")
  string(APPEND _msa_inc "const size_t kEmbeddedCount = sizeof(kEmbedded) / sizeof(kEmbedded[0]);\n}  // namespace\n")
  file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/generated/msa_embedded_data.inc" CONTENT "${_msa_inc}" @ONLY)
  message(STATUS "Analysis layer data: ${_msa_index} files embedded (MSA_DATA_DIR=${MSA_EFFECTIVE_DATA_DIR})")
endif()

# ---------------------------------------------------------------------------
file(GLOB MSA_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
add_library(msanalysis STATIC ${MSA_SOURCES})
target_include_directories(msanalysis PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include"
                           PRIVATE ${HDF5_C_INCLUDE_DIRS} ${Boost_INCLUDE_DIRS})
target_compile_definitions(msanalysis PRIVATE
  MSA_GIT_REVISION="${MSA_GIT_REV}"
  MSA_RAPIDMACS_REVISION="${MSA_RAPIDMACS_REV}"
  MSA_RAPIDMACS_LINKAGE="${MSA_RAPIDMACS_LINKAGE}"
  MSA_SOURCE_MODE="${MSA_SOURCE_MODE}"
  MSA_DATA_DIR="${MSA_EFFECTIVE_DATA_DIR}"
  MSA_VERSION="${PROJECT_VERSION}"
  ${HDF5_C_DEFINITIONS})
target_compile_options(msanalysis PRIVATE -Wall -Wextra -Wno-unused-parameter -Wno-sign-compare)
# Suite numerical kernels use the already pinned numerical backend even when
# optional RapidGLM tests are disabled. No Eigen/irlba include path is available.
find_package(LAPACK REQUIRED)
if(MSA_SOURCES_JSON)
  # Resolve through the parent's checked static module; never search host paths.
  find_package(LAPACKE REQUIRED)
  set(CBLAS_INCLUDE_DIR "${BLAS_INCLUDE_DIR}")
else()
  find_path(LAPACKE_INCLUDE_DIR NAMES lapacke.h REQUIRED)
  find_library(LAPACKE_LIBRARY NAMES lapacke REQUIRED)
  find_path(CBLAS_INCLUDE_DIR NAMES cblas.h HINTS "${LAPACKE_INCLUDE_DIR}"
    PATH_SUFFIXES "${CMAKE_LIBRARY_ARCHITECTURE}/openblas-pthread" "${CMAKE_LIBRARY_ARCHITECTURE}" REQUIRED)
endif()
target_include_directories(msanalysis PRIVATE "${LAPACKE_INCLUDE_DIR}" "${CBLAS_INCLUDE_DIR}")
target_link_libraries(msanalysis PRIVATE "${LAPACKE_LIBRARY}" ${LAPACK_LIBRARIES})
include(CheckCXXSourceCompiles)
include(CMakePushCheckState)
cmake_push_check_state(RESET)
set(CMAKE_REQUIRED_INCLUDES "${CBLAS_INCLUDE_DIR}")
set(CMAKE_REQUIRED_LIBRARIES ${LAPACK_LIBRARIES})
check_cxx_source_compiles("#include <cblas.h>
  int main() { openblas_set_num_threads(1); return openblas_get_num_threads() < 1 || !openblas_get_config(); }"
  MSA_OPENBLAS_CONTROL_API)
cmake_pop_check_state()
if(NOT MSA_OPENBLAS_CONTROL_API)
  message(FATAL_ERROR "Analysis numerical kernels require OpenBLAS with its CBLAS headers and thread-control API")
endif()
set_source_files_properties(src/numerics.cpp PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
if(MSA_EMBED_DATA)
  target_compile_definitions(msanalysis PRIVATE MSA_EMBEDDED_DATA=1)
  target_include_directories(msanalysis PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
endif()
if(MSA_HOST_IDENTITY)
  list(LENGTH MSA_HOST_IDENTITY _msa_host_fields)
  if(NOT _msa_host_fields EQUAL 3)
    message(FATAL_ERROR "MSA_HOST_IDENTITY must be executable;version;input_digest")
  endif()
  list(GET MSA_HOST_IDENTITY 0 _msa_host_exe)
  list(GET MSA_HOST_IDENTITY 1 _msa_host_version)
  list(GET MSA_HOST_IDENTITY 2 _msa_host_digest)
  target_compile_definitions(msanalysis PRIVATE MSA_HOST_EXECUTABLE="${_msa_host_exe}"
    MSA_HOST_VERSION="${_msa_host_version}" MSA_HOST_INPUT_DIGEST="${_msa_host_digest}")
endif()
# The translated networkanalysis Leiden algorithm evaluates a - b * c * d as the Java program does: no fused
# multiply-add, whatever the target architecture, so that its partitions do not depend on the build flags.
set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/src/leiden_reference.cpp" PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
# Preserve the former LOESS numerical kernel's unfused arithmetic.
set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/src/loess_local.cpp" PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
# Annoy's lists must be the same on every build: its single-precision arithmetic is kept in source
# order, so no multiply and add are fused, whatever -march the rest of the library is given. The
# own specialized forest has no manual SIMD distance variant.
set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/src/knn_annoy.cpp" PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
# The scanpy-style chain reproduces the Python packages' arithmetic operation by operation: no
# product and sum are fused by the compiler, whatever -march the rest of the library is given
# (pynndescent.cpp places its fused operations itself, where the package's machine code has them).
set_source_files_properties(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/numpy_random.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/src/scanpy_rna.cpp"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/scanpy_neighbors.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/src/scanpy_markers.cpp"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/pynndescent.cpp" PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
# The SnapATAC2-style chain likewise: sums and products in the order of the package's own code.
set_source_files_properties(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/snapatac2_atac.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/src/snapatac2_spectral.cpp"
  PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
# The SnapATAC2 steps after the chain (doublets with scikit-learn's mixture, marker regions, the
# two-group test, motif enrichment): the same rule.
set_source_files_properties(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/sklearn_mixture.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/src/sklearn_logistic.cpp"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/snapatac2_doublets.cpp"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/snapatac2_markers.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/src/snapatac2_motifs.cpp"
  PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
if(MSA_NATIVE)
  target_compile_options(msanalysis PRIVATE -march=native)
endif()
target_link_libraries(msanalysis PUBLIC ${MSA_RAPIDMACS_LINK} OpenMP::OpenMP_CXX
                      ${HDF5_C_LIBRARIES} ZLIB::ZLIB msa_htslib)
# Seurat .rds input (src/rds.cpp): R writes .rds files with gzip unless asked for bzip2 or xz. gzip and
# uncompressed files are read with zlib. bzip2 and xz are read when their libraries are present; they are
# the two HTSlib already brings to the link. Without them such a file is refused with a message.
find_library(MSA_BZ2_LIBRARY NAMES bz2)
find_path(MSA_BZ2_INCLUDE_DIR NAMES bzlib.h)
find_library(MSA_LZMA_LIBRARY NAMES lzma)
find_path(MSA_LZMA_INCLUDE_DIR NAMES lzma.h)
if(MSA_BZ2_LIBRARY AND MSA_BZ2_INCLUDE_DIR)
  target_compile_definitions(msanalysis PRIVATE MSA_RDS_BZIP2=1)
  target_include_directories(msanalysis PRIVATE "${MSA_BZ2_INCLUDE_DIR}")
  target_link_libraries(msanalysis PUBLIC "${MSA_BZ2_LIBRARY}")
endif()
if(MSA_LZMA_LIBRARY AND MSA_LZMA_INCLUDE_DIR)
  target_compile_definitions(msanalysis PRIVATE MSA_RDS_XZ=1)
  target_include_directories(msanalysis PRIVATE "${MSA_LZMA_INCLUDE_DIR}")
  target_link_libraries(msanalysis PUBLIC "${MSA_LZMA_LIBRARY}")
endif()
set(_msa_rds_formats "gzip, uncompressed")
if(MSA_BZ2_LIBRARY AND MSA_BZ2_INCLUDE_DIR)
  string(APPEND _msa_rds_formats ", bzip2")
endif()
if(MSA_LZMA_LIBRARY AND MSA_LZMA_INCLUDE_DIR)
  string(APPEND _msa_rds_formats ", xz")
endif()
message(STATUS "Seurat .rds input reads: ${_msa_rds_formats}")

if(MSA_WITH_XGBOOST)
  msa_source_pin(MSA_XGBOOST_PIN analysis_components xgboost)
  msa_source_path(XGBOOST_SOURCE analysis_components xgboost XGBOOST_DIR FALSE)
  msa_verify_lock_identity(analysis_components xgboost "${MSA_XGBOOST_PIN}" "${MSA_XGBOOST_PIN_TREE}")
  msa_verify_checkout(XGBoost "${XGBOOST_SOURCE}" "${MSA_XGBOOST_PIN}" "${MSA_XGBOOST_PIN_TREE}")
  string(JSON MSA_DMLC_PIN GET "${MSA_MANIFEST_JSON}" analysis_components xgboost dmlc_core_revision)
  execute_process(COMMAND git -C "${XGBOOST_SOURCE}/dmlc-core" rev-parse HEAD
                  OUTPUT_VARIABLE MSA_DMLC_REV OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
  if(NOT MSA_DMLC_REV STREQUAL MSA_DMLC_PIN)
    message(FATAL_ERROR "XGBoost dmlc-core must match manifest pin ${MSA_DMLC_PIN}")
  endif()
  set(MSA_XGBOOST_REV "${MSA_XGBOOST_PIN}")
  set(BUILD_STATIC_LIB ON CACHE BOOL "Static XGBoost" FORCE)
  set(USE_CUDA OFF CACHE BOOL "CPU-only classifier" FORCE)
  set(USE_OPENMP ON CACHE BOOL "Native OpenMP" FORCE)
  set(GOOGLE_TEST OFF CACHE BOOL "XGBoost has separate upstream tests" FORCE)
  if(NOT TARGET xgboost)
    add_subdirectory("${XGBOOST_SOURCE}" "${CMAKE_CURRENT_BINARY_DIR}/xgboost" EXCLUDE_FROM_ALL)
  endif()
  # XGBoost 1.7.6 directs its archive and CLI into the source checkout.
  # Override both target properties, including configuration-specific values,
  # so building or cleaning one consumer cannot modify another build's inputs.
  foreach(xgb_target xgboost runxgboost)
    foreach(xgb_kind ARCHIVE LIBRARY RUNTIME)
      if(xgb_kind STREQUAL "RUNTIME")
        set(xgb_output "${CMAKE_CURRENT_BINARY_DIR}/xgboost/bin")
      else()
        set(xgb_output "${CMAKE_CURRENT_BINARY_DIR}/xgboost/lib")
      endif()
      set_property(TARGET ${xgb_target} PROPERTY ${xgb_kind}_OUTPUT_DIRECTORY "${xgb_output}")
      foreach(xgb_config DEBUG RELEASE RELWITHDEBINFO MINSIZEREL ${CMAKE_CONFIGURATION_TYPES})
        string(TOUPPER "${xgb_config}" xgb_config_upper)
        set_property(TARGET ${xgb_target} PROPERTY
                     ${xgb_kind}_OUTPUT_DIRECTORY_${xgb_config_upper} "${xgb_output}")
      endforeach()
    endforeach()
  endforeach()
  target_link_libraries(msanalysis PRIVATE xgboost)
  target_compile_definitions(msanalysis PRIVATE MSA_WITH_XGBOOST=1 MSA_XGBOOST_REVISION="${MSA_XGBOOST_REV}")
endif()

if(MSA_WITH_RAPIDGLM)
  msa_source_pin(MSA_RAPIDGLM_PIN analysis_components rapidglm)
  msa_source_path(RAPIDGLM_SOURCE analysis_components rapidglm RAPIDGLM_DIR FALSE)
  msa_verify_lock_identity(analysis_components rapidglm "${MSA_RAPIDGLM_PIN}" "${MSA_RAPIDGLM_PIN_TREE}")
  # Use -DRAPIDGLM_DIR to select an isolated checkout at the pin.
  msa_verify_checkout(RapidGLM "${RAPIDGLM_SOURCE}" "${MSA_RAPIDGLM_PIN}" "${MSA_RAPIDGLM_PIN_TREE}")
  set(MSA_RAPIDGLM_REV "${MSA_RAPIDGLM_PIN}")
  string(JSON MSA_RAPIDGLM_TAG GET "${MSA_MANIFEST_JSON}" analysis_components rapidglm tag)
  if(MSA_RAPIDGLM_TAG STREQUAL "")  # a pin without a tag (null) is named by its revision alone
    set(MSA_RAPIDGLM_TAG "untagged")
  endif()
  set(RAPIDGLM_TESTS OFF CACHE BOOL "Engine tests are run in its own build" FORCE)
  set(RAPIDGLM_BENCHMARKS OFF CACHE BOOL "Engine benchmarks are external" FORCE)
  set(RAPIDGLM_LAPACK_SOLVES OFF CACHE BOOL "Use the release's portable checked solves" FORCE)
  if(MSA_WITH_CUDA)
    set(RAPIDGLM_CUDA_TRIAL ON)
    set(RAPIDGLM_CUDA_C_API ON)
  endif()
  if(NOT TARGET rapidglm)
    add_subdirectory("${RAPIDGLM_SOURCE}" "${CMAKE_CURRENT_BINARY_DIR}/rapidglm" EXCLUDE_FROM_ALL)
  endif()
  # The initial validated backend is pthread/OpenMP OpenBLAS, not its unsafe
  # serial build. Check the actual linked library, not just an environment flag.
  find_package(BLAS REQUIRED)
  include(CheckCXXSourceRuns)
  set(CMAKE_REQUIRED_LIBRARIES ${BLAS_LIBRARIES})
  check_cxx_source_runs("extern \"C\" int openblas_get_parallel();
    int main() { return openblas_get_parallel() == 0; }" MSA_THREAD_SAFE_OPENBLAS)
  unset(CMAKE_REQUIRED_LIBRARIES)
  if(NOT MSA_THREAD_SAFE_OPENBLAS)
    message(FATAL_ERROR "RapidGLM currently requires a verified pthread/OpenMP OpenBLAS build; select its BLAS/LAPACK paths explicitly")
  endif()
  target_link_libraries(msanalysis PRIVATE rapidglm)
  if(MSA_WITH_CUDA)
    if(NOT TARGET rapidglm_trial_cuda OR NOT TARGET rapidglm_cuda_newton)
      message(FATAL_ERROR "RapidGLM must be configured with CUDA CRT and CUDA Newton support")
    endif()
    target_sources(msanalysis PRIVATE "${RAPIDGLM_SOURCE}/src/gpu_trial.cpp" "${RAPIDGLM_SOURCE}/src/gpu_fit.cpp")
    target_include_directories(msanalysis PRIVATE "${RAPIDGLM_SOURCE}/benchmarks/gpu_newton")
    target_compile_definitions(msanalysis PRIVATE MSA_WITH_CUDA RAPIDGLM_CUDA_TRIAL RAPIDGLM_CUDA_C_API
                                                 RAPIDGLM_GPU_ADAPTIVE RAPIDGLM_GPU_FITS)
    target_link_libraries(msanalysis PRIVATE rapidglm_trial_cuda rapidglm_cuda_newton)
  endif()
  # Wrap the exact release's checkpoint orchestration; do not copy its engine or
  # tile serialization. This private source interface is part of our pinned contract.
  target_include_directories(msanalysis PRIVATE "${RAPIDGLM_SOURCE}/src")
  target_compile_definitions(msanalysis PRIVATE MSA_WITH_RAPIDGLM=1 MSA_RAPIDGLM_REVISION="${MSA_RAPIDGLM_REV}"
    MSA_RAPIDGLM_TAG="${MSA_RAPIDGLM_TAG}")
endif()

if(MSA_CLI_AS_LIBRARY)
  # The composed executable dispatches `multiomics analyze ...` to this entry point; the source is
  # the standalone CLI's, with main renamed, so options and outputs are the same.
  add_library(msa_cli STATIC cli/multiomics_analyze.cpp)
  target_link_libraries(msa_cli PUBLIC msanalysis)
  target_compile_definitions(msa_cli PRIVATE MSA_VERSION="${PROJECT_VERSION}" main=multiomics_analyze_main)
else()
  add_executable(multiomics-analyze cli/multiomics_analyze.cpp)
  target_link_libraries(multiomics-analyze PRIVATE msanalysis)
  target_compile_definitions(multiomics-analyze PRIVATE MSA_VERSION="${PROJECT_VERSION}")
endif()

if(MSA_BUILD_TESTS)
  enable_testing()
  add_executable(msa_doubletfinder_probe tests/doubletfinder_probe.cpp)
  target_link_libraries(msa_doubletfinder_probe PRIVATE msanalysis)
  add_executable(msa_scrublet_probe tests/scrublet_probe.cpp)
  target_link_libraries(msa_scrublet_probe PRIVATE msanalysis)
  add_executable(msa_graph_compat_probe tests/graph_compat_probe.cpp)
  target_link_libraries(msa_graph_compat_probe PRIVATE msanalysis)
  add_executable(msa_short_null_validation tests/short_null_validation.cpp)
  target_link_libraries(msa_short_null_validation PRIVATE msanalysis)
  add_executable(msa_scanpy_compat_probe tests/scanpy_compat_probe.cpp)
  target_link_libraries(msa_scanpy_compat_probe PRIVATE msanalysis)
  add_executable(msa_snapatac2_compat_probe tests/snapatac2_compat_probe.cpp)
  target_link_libraries(msa_snapatac2_compat_probe PRIVATE msanalysis)
  add_executable(msa_snapatac2_steps_probe tests/snapatac2_steps_probe.cpp)
  target_link_libraries(msa_snapatac2_steps_probe PRIVATE msanalysis)
  file(GLOB MSA_TEST_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/unit/*.cpp")
  add_executable(msa_unit_tests ${MSA_TEST_SOURCES})
  target_link_libraries(msa_unit_tests PRIVATE msanalysis)
  if(MSA_WITH_RAPIDGLM)
    target_compile_definitions(msa_unit_tests PRIVATE MSA_WITH_RAPIDGLM=1)
  endif()
  target_include_directories(msa_unit_tests PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tests/unit")
  add_test(NAME unit COMMAND msa_unit_tests)
  if(MSA_PYTHON)
    add_test(NAME per_capture_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_per_capture_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/per_capture_compat")
    add_test(NAME doubletfinder_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_doubletfinder.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/doubletfinder_compat"
                     "$<TARGET_FILE:msa_doubletfinder_probe>")
    add_test(NAME scrublet_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_scrublet_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "$<TARGET_FILE:msa_scrublet_probe>"
                     "${CMAKE_CURRENT_BINARY_DIR}/scrublet_compat")
    add_test(NAME graph_cluster_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_graph_cluster_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "$<TARGET_FILE:msa_graph_compat_probe>"
                     "${CMAKE_CURRENT_BINARY_DIR}/graph_cluster_compat")
    add_test(NAME rna_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_rna_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/rna_compat")
    add_test(NAME scanpy_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_scanpy_compat.py"
                     "$<TARGET_FILE:msa_scanpy_compat_probe>" "${CMAKE_CURRENT_BINARY_DIR}/scanpy_compat")
    add_test(NAME scanpy_run_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_scanpy_run.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/scanpy_run_compat")
    add_test(NAME snapatac2_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_snapatac2_compat.py"
                     "$<TARGET_FILE:msa_snapatac2_compat_probe>" "${CMAKE_CURRENT_BINARY_DIR}/snapatac2_compat")
    add_test(NAME snapatac2_run
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_snapatac2_run.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/snapatac2_run")
    add_test(NAME scanpy_leiden_run
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_scanpy_leiden_run.py"
                     "$<TARGET_FILE:multiomics-analyze>" "$<TARGET_FILE:msa_graph_compat_probe>"
                     "${CMAKE_CURRENT_BINARY_DIR}/scanpy_leiden_run")
    add_test(NAME snapatac2_steps
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_snapatac2_steps.py"
                     "$<TARGET_FILE:msa_snapatac2_steps_probe>" "${CMAKE_CURRENT_BINARY_DIR}/snapatac2_steps")
    add_test(NAME snapatac2_later_steps
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_snapatac2_later_steps.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/snapatac2_later_steps")
    add_test(NAME atac_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_atac_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/atac_compat")
    add_test(NAME qc_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_qc_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/qc_compat")
    add_test(NAME protein_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_protein_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/protein_compat")
    add_test(NAME protein_input_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_protein_input_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/protein_input_compat")
    add_test(NAME python_roundtrip
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_roundtrip.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/roundtrip")
    add_test(NAME report
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_report.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/report")
    add_test(NAME compatibility_spec
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_spec.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/compatibility_spec")
    add_test(NAME case_manifest
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_phase78_runner.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/case_manifest")
    add_test(NAME resolved_sources
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_resolved_sources.py"
                     "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ResolvedSources.cmake")
    add_test(NAME short_motifs
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_short_motifs.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/short_motifs")
    add_test(NAME motif_collection
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_motif_collection.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/motif_collection"
                     "${CMAKE_CURRENT_SOURCE_DIR}/data/motifs")
    add_test(NAME regulatory_perturbation
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_regulatory_perturbation.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/regulatory_perturbation")
    add_test(NAME mixscape_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_mixscape_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/mixscape_compat")
    add_test(NAME regulatory_compat
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_regulatory_compat.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/regulatory_compat")
    add_test(NAME qc_pipeline
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_qc_pipeline.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/qc_pipeline")
    add_test(NAME peak_fragment_weight
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_peak_fragment_weight.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/peak_fragment_weight")
    add_test(NAME peak_compat_signac
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_peak_compat_signac.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/peak_compat_signac")
    add_test(NAME supplied_doublets
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_supplied_doublets.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/supplied_doublets")
    add_test(NAME pool_captures
             COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_pool_captures.py"
                     "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/pool_captures")
    if(MSA_WITH_XGBOOST)
      add_test(NAME iterative_doublets
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_iterative_doublets.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/iterative_doublets")
    endif()
    if(MSA_WITH_RAPIDGLM)
      add_test(NAME atac_markers
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_atac_markers.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/atac_markers")
      add_test(NAME marker_compat
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_marker_compat.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/marker_compat")
      add_test(NAME effect_compat
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_effect_compat.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/effect_compat")
      add_test(NAME high_moi_options
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_high_moi_options.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/high_moi_options")
      add_test(NAME normalisr_association
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_normalisr.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/normalisr_association")
      add_test(NAME differential_pipeline
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_differential.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/differential_pipeline")
      add_test(NAME association_stage
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_association.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/association_stage")
      add_test(NAME association_compat
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_association_compat.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/association_compat")
  add_test(NAME association_promoters
               COMMAND "${MSA_PYTHON}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_association_promoters.py"
                       "$<TARGET_FILE:multiomics-analyze>" "${CMAKE_CURRENT_BINARY_DIR}/association_promoters")
    endif()
  endif()
endif()
