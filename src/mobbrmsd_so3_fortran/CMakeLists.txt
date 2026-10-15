cmake_minimum_required(VERSION 3.14)

# Shared utility modules from mobbrmsd_fortran (mol_block, c_matrix, f_matrix,
# Hungarian, tree) are reused verbatim; only bb_block and bb_list are replaced.
set(SO3_3D_DIR    ${CMAKE_CURRENT_SOURCE_DIR}/mobbrmsd_so3_3d)
set(FORTRAN_UTIL  ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_fortran)

set(SO3_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/mod_kinds.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/mod_params.f90
  ${FORTRAN_UTIL}/mod_group_permutation.f90
  ${FORTRAN_UTIL}/mod_mol_block.f90
  ${FORTRAN_UTIL}/mod_Hungarian.f90
  ${FORTRAN_UTIL}/mod_c_matrix.f90
  ${FORTRAN_UTIL}/mod_f_matrix.f90
  ${FORTRAN_UTIL}/mod_tree.f90
  ${SO3_3D_DIR}/mod_dimspec_functions.f90
  ${SO3_3D_DIR}/mod_rotation.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/mod_bb_block.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/mod_bb_list.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/mod_mobbrmsd_state.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/mod_mobbrmsd.f90
  ${FORTRAN_UTIL}/mod_mobbrmsd_batch_run.f90
  ${FORTRAN_UTIL}/mod_mobbrmsd_mst.f90
)

# ── double-precision library ──────────────────────────────────────────────────
set(MOD_DIR_DP ${CMAKE_CURRENT_BINARY_DIR}/mod_dp)
file(MAKE_DIRECTORY ${MOD_DIR_DP})

add_library(mobbrmsd_so3_dp STATIC ${SO3_SOURCES})
set_target_properties(mobbrmsd_so3_dp PROPERTIES
  Fortran_MODULE_DIRECTORY ${MOD_DIR_DP}
  POSITION_INDEPENDENT_CODE ON
)
target_include_directories(mobbrmsd_so3_dp PUBLIC
  $<BUILD_INTERFACE:${MOD_DIR_DP}>
)
ADDOPTS(mobbrmsd_so3_dp 3d dp 32 0 0)

# ── single-precision library ──────────────────────────────────────────────────
set(MOD_DIR_SP ${CMAKE_CURRENT_BINARY_DIR}/mod_sp)
file(MAKE_DIRECTORY ${MOD_DIR_SP})

add_library(mobbrmsd_so3_sp STATIC ${SO3_SOURCES})
set_target_properties(mobbrmsd_so3_sp PROPERTIES
  Fortran_MODULE_DIRECTORY ${MOD_DIR_SP}
  POSITION_INDEPENDENT_CODE ON
)
target_include_directories(mobbrmsd_so3_sp PUBLIC
  $<BUILD_INTERFACE:${MOD_DIR_SP}>
)
ADDOPTS(mobbrmsd_so3_sp 3d sp 32 0 0)

if(CMAKE_BUILD_TYPE MATCHES "Debug")
  add_subdirectory(test)
endif()
