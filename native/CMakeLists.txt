cmake_minimum_required(VERSION 3.16)
project(multiomics VERSION 1.0.0 LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
foreach(required STAR_SUITE_DIR CHROMAP_SUITE_DIR HTSLIB_DIR MULTIOMICS_IDENTITY_DIR MULTIOMICS_SOURCES_LOCK
         MULTIOMICS_BUILD_SOURCE_COMMIT MULTIOMICS_VERSION MULTIOMICS_INPUT_DIGEST MULTIOMICS_HDF5_PREFIX
         MULTIOMICS_OPENBLAS_ARCHIVE MULTIOMICS_LAPACKE_ARCHIVE MULTIOMICS_LAPACKE_INCLUDE_DIR
         MULTIOMICS_FORTRAN_RUNTIME)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "${required} is required; use scripts/build_multiomics.py")
  endif()
endforeach()
set(STAR_SOURCE "${STAR_SUITE_DIR}/core/legacy/source")
set(RAPIDMACS_DIR "${CHROMAP_SUITE_DIR}/third_party/rapidmacs")
file(READ "${STAR_SOURCE}/libstar_suite.link" STAR_LINK_TEXT)
separate_arguments(STAR_LINK_ARGS UNIX_COMMAND "${STAR_LINK_TEXT}")

# There is one RapidMACS archive, built in Chromap's verified submodule.
# Analysis consumers include this generated target file after reading the lock.
add_library(Multiomics::RapidMACS STATIC IMPORTED GLOBAL)
set_target_properties(Multiomics::RapidMACS PROPERTIES
  IMPORTED_LOCATION "${RAPIDMACS_DIR}/lib/librapidmacs.a"
  INTERFACE_INCLUDE_DIRECTORIES "${RAPIDMACS_DIR}/include;${HTSLIB_DIR}")
configure_file(cmake/MultiomicsRapidMACS.cmake.in
  "${CMAKE_BINARY_DIR}/MultiomicsRapidMACS.cmake" @ONLY)

add_library(multiomics_integration STATIC
  src/atac_options.cpp src/atac_host.cpp src/atac_hooks.cpp
  src/atac_contract.cpp src/atac_peak_mex.cpp src/AtacEvidenceFromPeaks.cc
  src/CbqChromapAdapter.cpp src/open_files.cpp)
target_include_directories(multiomics_integration PUBLIC
  include "${STAR_SOURCE}/host" "${MULTIOMICS_IDENTITY_DIR}"
  "${CHROMAP_SUITE_DIR}/src" "${RAPIDMACS_DIR}/include" "${HTSLIB_DIR}")
# The moved CBQ adapter uses STAR's public input module, not its Parameters API.
set_source_files_properties(src/CbqChromapAdapter.cpp PROPERTIES
  INCLUDE_DIRECTORIES "${STAR_SOURCE}")
target_compile_options(multiomics_integration PUBLIC
  -Werror=date-time -ffile-prefix-map=${CMAKE_SOURCE_DIR}=multiomics/native
  -ffile-prefix-map=${STAR_SUITE_DIR}=star-suite
  -ffile-prefix-map=${CHROMAP_SUITE_DIR}=chromap-suite
  -ffile-prefix-map=${HTSLIB_DIR}=htslib -fopenmp)
target_link_libraries(multiomics_integration PUBLIC
  -Wl,--start-group "${STAR_SOURCE}/libstar_suite.a"
  "${CHROMAP_SUITE_DIR}/libchromap.a" Multiomics::RapidMACS
  ${STAR_LINK_ARGS} -Wl,--end-group -lbz2 -llzma -ldeflate -lm)

set(TOOLS atac_peak_mex atac_contract_runner cbq_chromap_adapter_harness
  scrna_build_atac_evidence scrna_multiome_combine scrna_compare_multiome_calls
  scrna_arc_barcode_table scrna_build_gex_evidence)
set(TOOL_SOURCES)
foreach(tool IN LISTS TOOLS)
  set(entry "${tool}_main")
  if(tool STREQUAL "cbq_chromap_adapter_harness")
    set(entry cbq_chromap_adapter_main)
  endif()
  set_source_files_properties("tools/${tool}.cpp" PROPERTIES COMPILE_DEFINITIONS "main=${entry}")
  list(APPEND TOOL_SOURCES "tools/${tool}.cpp")
endforeach()
# The analysis layer (C++17; libmsanalysis with RapidGLM and XGBoost), linked into the same
# executable as `multiomics analyze`. Its sources come from this repository; RapidMACS and HTSlib
# are the ones above (through the sources lock); HDF5, OpenBLAS, LAPACKE and the Fortran runtime are
# the builder's pinned static archives (cmake/static/Find*.cmake: nothing on the host is searched).
# Target namespaces: multiomics* here, msa*/msanalysis in the layer, and the upstream xgboost,
# objxgboost, dmlc and rapidglm targets, which are created once and excluded from `all`.
list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake/static")
set(MSA_SOURCES_LOCK "${MULTIOMICS_SOURCES_LOCK}" CACHE FILEPATH "" FORCE)
set(MSA_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(MSA_EMBED_DATA ON CACHE BOOL "" FORCE)
set(MSA_CLI_AS_LIBRARY ON CACHE BOOL "" FORCE)
set(MSA_SOURCE_REVISION "${MULTIOMICS_BUILD_SOURCE_COMMIT}" CACHE STRING "" FORCE)
set(MSA_HOST_IDENTITY "multiomics;${MULTIOMICS_VERSION};${MULTIOMICS_INPUT_DIGEST}" CACHE STRING "" FORCE)
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../analysis" "${CMAKE_BINARY_DIR}/analysis")

# The single-run command (`multiomics count`, `multiomics reference`): C++17, in native/run.
# Assay profiles are data files compiled in; their SHA-256s go into each run record.
set(MRUN_PROFILES catatac dogmaplex multifeature multiome protein)
set(MRUN_PROFILE_ENTRIES "")
foreach(profile IN LISTS MRUN_PROFILES)
  set(profile_path "${CMAKE_CURRENT_SOURCE_DIR}/run/profiles/${profile}.profile")
  file(READ "${profile_path}" profile_text)
  string(APPEND MRUN_PROFILE_ENTRIES "      {\"${profile}\", R\"MRUNPROFILE(${profile_text})MRUNPROFILE\"},\n")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${profile_path}")
endforeach()
configure_file(run/embedded_profiles.cpp.in "${CMAKE_BINARY_DIR}/mrun_embedded_profiles.cpp" @ONLY)
add_library(multiomics_run STATIC
  run/src/util.cpp run/src/json.cpp run/src/experiment.cpp run/src/reference.cpp run/src/profile.cpp
  run/src/plan.cpp run/src/runner.cpp run/src/fragments.cpp run/src/pool_fragments.cpp run/src/count.cpp run/src/screen.cpp run/src/entry.cpp
  run/src/pkg_model.cpp run/src/pkg_io.cpp run/src/package_build.cpp run/src/package.cpp run/src/guide_design.cpp
  "${CMAKE_BINARY_DIR}/mrun_embedded_profiles.cpp")
set_target_properties(multiomics_run PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
target_include_directories(multiomics_run PUBLIC run/include
  PRIVATE include "${MULTIOMICS_IDENTITY_DIR}" "${HTSLIB_DIR}" "${MULTIOMICS_HDF5_PREFIX}/include")
target_compile_options(multiomics_run PRIVATE -Werror=date-time
  -ffile-prefix-map=${CMAKE_SOURCE_DIR}=multiomics/native -ffile-prefix-map=${CMAKE_BINARY_DIR}=multiomics/build)
target_link_libraries(multiomics_run PUBLIC msanalysis "${MULTIOMICS_HDF5_PREFIX}/lib/libhdf5.a" "${HTSLIB_DIR}/libhts.a"
  -lz -lbz2 -llzma -ldeflate -ldl -lm -pthread crypto)

add_executable(multiomics src/main.cpp ${TOOL_SOURCES})
target_link_libraries(multiomics PRIVATE multiomics_integration msa_cli multiomics_run)
install(TARGETS multiomics RUNTIME DESTINATION bin)

include(CTest)
if(BUILD_TESTING)
  add_executable(atac_parser_probe ../tests/native/atac_parser_probe.cpp)
  target_link_libraries(atac_parser_probe PRIVATE multiomics_integration)
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  add_test(NAME atac_parser_parity COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_SOURCE_DIR}/../tests/test_atac_parser_parity.py" "$<TARGET_FILE:atac_parser_probe>")
  add_executable(mrun_tests run/tests/mrun_tests.cpp)
  set_target_properties(mrun_tests PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
  target_link_libraries(mrun_tests PRIVATE multiomics_run)
  add_test(NAME mrun_unit COMMAND mrun_tests)
  add_executable(peak_mex_permit_probe ../tests/native/peak_mex_permit_probe.cpp)
  target_link_libraries(peak_mex_permit_probe PRIVATE multiomics_integration)
  add_test(NAME peak_mex_permits COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_SOURCE_DIR}/../tests/test_peak_mex_permits.py" "$<TARGET_FILE:peak_mex_permit_probe>")
  # What one command writes, every command that reads it must accept.
  add_test(NAME command_files_fit_together COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_SOURCE_DIR}/../tests/test_command_files_fit_together.py" "$<TARGET_FILE:multiomics>")
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_library(mkdir_readonly_shim SHARED ../tests/native/mkdir_readonly_shim.c)
    target_link_libraries(mkdir_readonly_shim PRIVATE ${CMAKE_DL_LIBS})
    add_test(NAME readonly_directory_ancestors COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/../tests/test_readonly_directory_ancestors.py"
      "$<TARGET_FILE:multiomics>" "$<TARGET_FILE:mkdir_readonly_shim>")
  endif()
endif()
