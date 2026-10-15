set(SO3_DIR     ${CMAKE_CURRENT_SOURCE_DIR}/..)
set(SO3_3D_DIR  ${SO3_DIR}/mobbrmsd_so3_3d)

set(SO3_BASE_SOURCES
  ${SO3_DIR}/mod_kinds.f90
  ${SO3_DIR}/mod_params.f90
)

foreach(prec IN ITEMS ${mobbrmsd_PRECISIONS})
  set(moddir ${CMAKE_CURRENT_BINARY_DIR}/${prec})

  ADDTEST(test_rotation_so3_${prec} 3d ${prec} 32 "" "" ${moddir} ""
    ${SO3_BASE_SOURCES}
    ${SO3_3D_DIR}/mod_dimspec_functions.f90
    ${SO3_3D_DIR}/mod_rotation.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/test_rotation_so3.f90
  )
endforeach()
