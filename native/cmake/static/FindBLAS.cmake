# Composed build: the pinned static OpenBLAS (pthread) archive with the static Fortran
# runtime its LAPACK part needs (libgfortran, and the builder's stub archive in place of
# libquadmath). Nothing on the host is searched.
foreach(_multiomics_file IN LISTS MULTIOMICS_OPENBLAS_ARCHIVE MULTIOMICS_FORTRAN_RUNTIME)
  if(NOT EXISTS "${_multiomics_file}")
    message(FATAL_ERROR "Static BLAS input missing: ${_multiomics_file}")
  endif()
endforeach()
set(BLAS_FOUND TRUE)
set(BLAS_LINKER_FLAGS "")
set(BLAS_LIBRARIES "${MULTIOMICS_OPENBLAS_ARCHIVE};${MULTIOMICS_FORTRAN_RUNTIME};pthread;m")
get_filename_component(_multiomics_blas_dir "${MULTIOMICS_OPENBLAS_ARCHIVE}" DIRECTORY)
find_path(BLAS_INCLUDE_DIR NAMES cblas.h
  HINTS "${_multiomics_blas_dir}/../../../include" "${_multiomics_blas_dir}/../../include"
  PATH_SUFFIXES "${CMAKE_LIBRARY_ARCHITECTURE}/openblas-pthread" "${CMAKE_LIBRARY_ARCHITECTURE}"
  NO_DEFAULT_PATH REQUIRED)
if(NOT TARGET BLAS::BLAS)
  add_library(BLAS::BLAS INTERFACE IMPORTED)
  set_target_properties(BLAS::BLAS PROPERTIES INTERFACE_LINK_LIBRARIES "${BLAS_LIBRARIES}"
    INTERFACE_INCLUDE_DIRECTORIES "${BLAS_INCLUDE_DIR}")
endif()
message(STATUS "BLAS: static ${MULTIOMICS_OPENBLAS_ARCHIVE}")
