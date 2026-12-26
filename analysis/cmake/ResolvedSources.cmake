# Source resolution for the analysis layer. The interface is documented in
# docs/ANALYSIS_BUILD_INTERFACE.md.
#
# Pins (commit, tree) always come from MSA_MANIFEST, this repository's
# compatibility_manifest.json by default; a path never establishes identity.
# Local paths come from one of two places:
#   sources-lock mode   MSA_SOURCES_LOCK names the Multiomics builder's
#                       build/sources.lock.json (lock_version 1). RapidMACS, its
#                       generated CMake target and HTSlib come from the lock.
#                       Analysis components (RapidGLM, XGBoost) come from
#                       analysis_components.<name>.path in the lock when present,
#                       otherwise from -D<NAME>_DIR or a legacy manifest path.
#   manifest-path mode  MSA_SOURCES_LOCK is empty (standalone builds). Paths come
#                       from -D<NAME>_DIR, or from manifest v2 `path` fields. A v3
#                       manifest has no paths, so every -D<NAME>_DIR must be given.
set(MSA_MANIFEST "${CMAKE_CURRENT_LIST_DIR}/../../compatibility_manifest.json" CACHE FILEPATH
    "Manifest holding the component pins (commit/revision and tree)")
set(MSA_SOURCES_LOCK "" CACHE FILEPATH
    "Multiomics builder sources lock (build/sources.lock.json, lock_version 1); empty for a standalone build")
file(READ "${MSA_MANIFEST}" MSA_MANIFEST_JSON)
string(JSON MSA_MANIFEST_VERSION ERROR_VARIABLE _msa_error GET "${MSA_MANIFEST_JSON}" manifest_version)
set(MSA_SOURCES_JSON "")
if(MSA_SOURCES_LOCK)
  if(NOT EXISTS "${MSA_SOURCES_LOCK}")
    message(FATAL_ERROR "MSA_SOURCES_LOCK does not exist: ${MSA_SOURCES_LOCK}")
  endif()
  file(READ "${MSA_SOURCES_LOCK}" MSA_SOURCES_JSON)
  string(JSON MSA_LOCK_VERSION ERROR_VARIABLE _msa_error GET "${MSA_SOURCES_JSON}" lock_version)
  if(_msa_error OR NOT MSA_LOCK_VERSION STREQUAL "1")
    message(FATAL_ERROR "Unsupported sources lock (need lock_version 1): ${MSA_SOURCES_LOCK}")
  endif()
  set(MSA_SOURCE_MODE "sources-lock-v1")
else()
  # Manifest v3 carries pins only; msa_source_path then requires -D<NAME>_DIR for every component.
  set(MSA_SOURCE_MODE "manifest-paths")
endif()

# Pinned commit (legacy key: revision) and tree of <namespace>.<name> in the manifest.
# Sets <result> and <result>_TREE (empty when no tree is pinned).
function(msa_source_pin result namespace name)
  string(JSON value ERROR_VARIABLE error GET "${MSA_MANIFEST_JSON}" "${namespace}" "${name}" commit)
  if(error)
    string(JSON value ERROR_VARIABLE error GET "${MSA_MANIFEST_JSON}" "${namespace}" "${name}" revision)
  endif()
  if(error OR NOT value MATCHES "^[0-9a-f]+$")
    message(FATAL_ERROR "Manifest ${MSA_MANIFEST} has no commit for ${namespace}.${name}")
  endif()
  string(JSON tree ERROR_VARIABLE error GET "${MSA_MANIFEST_JSON}" "${namespace}" "${name}" tree)
  if(error)
    set(tree "")
  endif()
  set(${result} "${value}" PARENT_SCOPE)
  set(${result}_TREE "${tree}" PARENT_SCOPE)
endfunction()

# Local path of <namespace>.<name>; sets <result> and <result>_ORIGIN. In sources-lock
# mode a lock entry wins, and `required_in_lock` makes a missing entry fatal (components
# the builder resolves). Otherwise an explicitly set <dir_variable> wins over a manifest
# v2 path.
function(msa_source_path result namespace name dir_variable required_in_lock)
  set(value "")
  set(origin "")
  if(MSA_SOURCES_JSON)
    string(JSON value ERROR_VARIABLE error GET "${MSA_SOURCES_JSON}" "${namespace}" "${name}" path)
    if(error)
      set(value "")
      if(required_in_lock)
        message(FATAL_ERROR "Sources lock has no ${namespace}.${name}.path: ${MSA_SOURCES_LOCK}")
      endif()
    else()
      set(origin "sources lock")
    endif()
  endif()
  if(NOT value AND ${dir_variable})
    set(value "${${dir_variable}}")
    set(origin "-D${dir_variable}")
  endif()
  if(NOT value)
    string(JSON value ERROR_VARIABLE error GET "${MSA_MANIFEST_JSON}" "${namespace}" "${name}" path)
    if(error)
      set(value "")
    else()
      set(origin "manifest path")
    endif()
  endif()
  if(NOT value OR NOT IS_ABSOLUTE "${value}" OR NOT IS_DIRECTORY "${value}")
    message(FATAL_ERROR "No absolute local path for ${namespace}.${name}: set it in the sources lock, "
                        "pass -D${dir_variable}, or use a manifest v2 path (got '${value}'; manifest v3 "
                        "has no local paths, so pass -DMSA_SOURCES_LOCK=<build>/sources.lock.json or "
                        "-D${dir_variable})")
  endif()
  set(${result} "${value}" PARENT_SCOPE)
  set(${result}_ORIGIN "${origin}" PARENT_SCOPE)
endfunction()

# In sources-lock mode, the lock's portable identity of <namespace>.<name>, when it
# records one, must equal the manifest pin.
function(msa_verify_lock_identity namespace name commit tree)
  if(NOT MSA_SOURCES_JSON)
    return()
  endif()
  string(JSON lock_commit ERROR_VARIABLE error GET "${MSA_SOURCES_JSON}" "${namespace}" "${name}" commit)
  if(error)
    return()
  endif()
  string(JSON lock_tree ERROR_VARIABLE error GET "${MSA_SOURCES_JSON}" "${namespace}" "${name}" tree)
  if(error)
    set(lock_tree "")
  endif()
  if(NOT lock_commit STREQUAL commit OR (tree AND NOT lock_tree STREQUAL tree))
    message(FATAL_ERROR "Sources lock ${namespace}.${name} (${lock_commit}, tree ${lock_tree}) differs "
                        "from the manifest pin (${commit}, tree ${tree})")
  endif()
endfunction()

# Require a clean checkout at the pinned commit (and tree, when pinned). The git queries
# are read only: --no-optional-locks keeps `status` from refreshing another worktree's index.
function(msa_verify_checkout label path commit tree)
  execute_process(COMMAND git -C "${path}" rev-parse HEAD "HEAD^{tree}"
                  OUTPUT_VARIABLE ids OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
  string(REPLACE "\n" ";" ids "${ids}")
  list(GET ids 0 actual_commit)
  list(GET ids 1 actual_tree)
  execute_process(COMMAND git --no-optional-locks -C "${path}" status --porcelain --untracked-files=no
                  OUTPUT_VARIABLE dirty OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
  if(NOT actual_commit STREQUAL commit OR (tree AND NOT actual_tree STREQUAL tree) OR dirty)
    message(FATAL_ERROR "${label} at ${path} must be a clean checkout of the pinned commit ${commit} "
                        "(tree ${tree}); found ${actual_commit} (tree ${actual_tree})")
  endif()
endfunction()
