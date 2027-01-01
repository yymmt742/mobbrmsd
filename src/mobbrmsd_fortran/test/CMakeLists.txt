foreach(prec IN ITEMS ${mobbrmsd_PRECISIONS})
  set(moddir ${CMAKE_CURRENT_BINARY_DIR}/${prec})
  set(sources "")
  list(APPEND sources
    ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
    )
  ADDTEST(test_quartic_${prec} xd ${prec} 32 "" "" ${moddir} ""
    ${sources}
    ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_eigh4.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/test_quartic.f90
    )
  target_include_directories(test_quartic_${prec} PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d
    )
  ADDTEST(test_group_permutation_${prec} xd ${prec} 32 "" "" ${moddir} ""
    ${sources}
    ${CMAKE_CURRENT_SOURCE_DIR}/../mod_group_permutation.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/test_group_permutation.f90
    )
  ADDTEST(test_Hungarian_${prec} xd ${prec} 32 "" "" ${moddir} ""
    ${sources}
    ${CMAKE_CURRENT_SOURCE_DIR}/../mod_Hungarian.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/test_Hungarian.f90
    )
  ADDTEST(test_tree_${prec} xd ${prec} 32 "" "" ${moddir} ""
    ${sources}
    ${CMAKE_CURRENT_SOURCE_DIR}/../mod_tree.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/test_tree.f90
    )
endforeach()

foreach(dims IN ITEMS ${mobbrmsd_DIMENTIONS})
  foreach(prec IN ITEMS ${mobbrmsd_PRECISIONS})
    set(sources "")
    set(moddir ${CMAKE_CURRENT_BINARY_DIR}/${dims}${prec})
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/../lapack/mod_mobbrmsd_lapack_routines_${prec}.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../lapack/mod_mobbrmsd_lapack.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_dimspec_functions.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
      )
    ADDTEST(test_covdot_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_covdot.f90
      )
    ADDTEST(test_gemm_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_gemm.f90
      )
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/mod_testutil.f90
      )
    ADDTEST(test_testutil_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_testutil.f90
      )
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_rotation.f90
      )
    ADDTEST(test_rotation_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_rotation.f90
      )
    if(dims STREQUAL "3d")
      ADDTEST(test_constrained_rotation_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_eigh4.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_constrained_rotation.f90
        )
      ADDTEST(test_so3_ao_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_dimspec_functions.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_eigh4.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_Hungarian.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_ao.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_ao_3d.f90
        )
      ADDTEST(test_so3_cs_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_cs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_cs_3d.f90
        )
      ADDTEST(test_so3_dfs_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_cs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_dfs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_dfs_3d.f90
        )
    endif()
    if(dims STREQUAL "2d")
      ADDTEST(test_so2_dfs_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so2_cs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so2_dfs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so2_dfs_2d.f90
        )
    endif()
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_group_permutation.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_mol_block.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_c_matrix.f90
      )
    ADDTEST(test_c_matrix_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_c_matrix.f90
      )
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_Hungarian.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_f_matrix.f90
      )
    ADDTEST(test_f_matrix_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_f_matrix.f90
      )
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_tree.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_bb_block.f90
      )
    ADDTEST(test_bb_block_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_bb_block.f90
      )
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_bb_list.f90
      )
    ADDTEST(test_bb_list_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} 4
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_bb_list.f90
      )
    if(NOT dims STREQUAL "xd")
      # mod_so_bb is common to 2d and 3d. mod_so_dimspec is the interface to the modules for each dimension.
      set(so_bb ${sources})
      if(dims STREQUAL "2d")
        list(APPEND so_bb
          ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so2_cs.f90
          ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so2_dfs.f90
          )
      else()
        list(APPEND so_bb
          ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_eigh4.f90
          ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
          ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_ao.f90
          ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_cs.f90
          ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_dfs.f90
          )
      endif()
      list(APPEND so_bb
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_so_dimspec.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so_bb.f90
        )
      set(so_list ${so_bb} ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so_list.f90)
      list(APPEND so_bb ${CMAKE_CURRENT_SOURCE_DIR}/mod_so_bb_testutil.f90)
      ADDTEST(test_so_bb_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
        ${so_bb}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so_bb.f90
        )
      # Acceptance tests of so_cuf_bb. They define the requirements, and are labeled "so_bb_acceptance".
      # "ctest -LE so_bb_acceptance" skips them, and "ctest -L so_bb_acceptance" runs only them.
      ADDTEST(test_so_bb_exact_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
        ${so_bb}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so_bb_exact.f90
        )
      set_tests_properties(test_so_bb_exact_${dims}${prec} PROPERTIES LABELS so_bb_acceptance)
      if(prec STREQUAL "dp")
        ADDTEST(test_so_bb_scaling_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir} ""
          ${so_bb}
          ${CMAKE_CURRENT_SOURCE_DIR}/test_so_bb_scaling.f90
          )
        set_tests_properties(test_so_bb_scaling_${dims}${prec} PROPERTIES LABELS so_bb_acceptance)
      endif()
      if(dims STREQUAL "3d" AND prec STREQUAL "dp")
        ADDTEST(test_so3_bb_isometryopt_${dims}${prec} ${dims} ${prec} 32 1 "" ${moddir}
          ${CMAKE_CURRENT_SOURCE_DIR}/isometryopt_nmol15.txt
          ${so_bb}
          ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_bb_isometryopt.f90
          )
        set_tests_properties(test_so3_bb_isometryopt_${dims}${prec} PROPERTIES LABELS so_bb_acceptance)
      endif()
      set(sources ${so_list})
    else()
      list(APPEND sources ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_xd/mod_so_list.f90)
    endif()
    list(APPEND sources
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_mobbrmsd_header.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_mobbrmsd_state.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_mobbrmsd.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_mobbrmsd_mst.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/../mod_mobbrmsd_batch_run.f90
      )
    ADDTEST(test_mobbrmsd_${dims}${prec} ${dims} ${prec} 32 1 1 ${moddir} 4
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_mobbrmsd.f90
      )
    ADDTEST(test_mobbrmsd_method_${dims}${prec} ${dims} ${prec} 32 1 1 ${moddir} ""
      ${sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_mobbrmsd_method.f90
      )
  endforeach()
endforeach()

