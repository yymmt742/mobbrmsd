foreach(prec IN ITEMS ${mobbrmsd_PRECISIONS})
  set(moddir ${CMAKE_CURRENT_BINARY_DIR}/${prec})
  set(sources "")
  list(APPEND sources
    ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
    )
  ADDTEST(test_quartic_${prec} xd ${prec} 32 "" "" ${moddir} ""
    ${sources}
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
    # test_so3_bb: 2D uses stub (no SO3); XD uses full SO3 DFS
    if(dims STREQUAL "2d")
      set(bb_so3_sources
        ${CMAKE_CURRENT_SOURCE_DIR}/../lapack/mod_mobbrmsd_lapack_routines_${prec}.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../lapack/mod_mobbrmsd_lapack.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_dimspec_functions.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_Hungarian.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so2_dfs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so3_bb.f90
        )
    else()
      set(bb_so3_sources
        ${CMAKE_CURRENT_SOURCE_DIR}/../lapack/mod_mobbrmsd_lapack_routines_${prec}.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../lapack/mod_mobbrmsd_lapack.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_dimspec_functions.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_group_permutation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_mol_block.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_Hungarian.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_c_matrix.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_f_matrix.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_tree.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_bb_block.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_bb_list.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_axis.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_dfs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_cs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_ao.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_bb.f90
        )
    endif()
    ADDTEST(test_so3_bb_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
      ${bb_so3_sources}
      ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_bb.f90
      )
    if(dims STREQUAL "3d")
      ADDTEST(test_constrained_rotation_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_constrained_rotation.f90
        )
      ADDTEST(test_sigma_boundary_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_sigma_boundary.f90
        )
      ADDTEST(test_so3_axis_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_axis.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_axis.f90
        )
      ADDTEST(test_so3_radius_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_axis.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_radius.f90
        )
      ADDTEST(test_gap_scaling_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_axis.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_gap_scaling.f90
        )
      ADDTEST(test_so3_dfs_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_dfs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_dfs_3d.f90
        )
      ADDTEST(test_so3_cs_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_dimspec_functions.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_cs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_cs_3d.f90
        )
      ADDTEST(test_so3_ao_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_kinds.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_params.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_${dims}/mod_dimspec_functions.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_Hungarian.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_ao.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_ao_3d.f90
        )
      ADDTEST(test_so3_bb_joint_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${bb_so3_sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_bb_joint_3ddp.f90
        )
      ADDTEST(test_so3_bb_greedy_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${bb_so3_sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_bb_greedy_3ddp.f90
        )
      ADDTEST(test_so3_bb_step_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${bb_so3_sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_bb_step_3ddp.f90
        )
      ADDTEST(test_so3_bb_cutoff_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${bb_so3_sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_so3_bb_cutoff_3ddp.f90
        )
      add_executable(bench_so3_warmstart_${dims}${prec}
        ${bb_so3_sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/bench_so3_warmstart_3ddp.f90
        )
      set_target_properties(bench_so3_warmstart_${dims}${prec} PROPERTIES
        Fortran_MODULE_DIRECTORY ${moddir}
        )
      ADDOPTS(bench_so3_warmstart_${dims}${prec} ${dims} ${prec} "" "" "")
      add_executable(bench_d_init_scaling_${dims}${prec}
        ${bb_so3_sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/bench_d_init_scaling_3ddp.f90
        )
      set_target_properties(bench_d_init_scaling_${dims}${prec} PROPERTIES
        Fortran_MODULE_DIRECTORY ${moddir}
        )
      ADDOPTS(bench_d_init_scaling_${dims}${prec} ${dims} ${prec} "" "" "")
      add_executable(bench_nm20_${dims}${prec}
        ${bb_so3_sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/bench_nm20_3ddp.f90
        )
      set_target_properties(bench_nm20_${dims}${prec} PROPERTIES
        Fortran_MODULE_DIRECTORY ${moddir}
        )
      ADDOPTS(bench_nm20_${dims}${prec} ${dims} ${prec} "" "" "")
    endif()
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
    if(dims STREQUAL "3d")
      ADDTEST(measure_sigma_K_${dims}${prec} ${dims} ${prec} 32 "" "" ${moddir} ""
        ${sources}
        ${CMAKE_CURRENT_SOURCE_DIR}/measure_sigma_K.f90
        )
    endif()
    # mod_mobbrmsd_batch_run uses mod_so3_bb; add dim-specific sources
    if(dims STREQUAL "2d")
      list(APPEND sources
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so2_dfs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_2d/mod_so3_bb.f90
        )
    elseif(dims STREQUAL "xd")
      list(APPEND sources
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_xd/mod_so3_bb.f90
        )
    else()
      list(APPEND sources
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_constrained_rotation.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_axis.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_dfs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_cs.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mobbrmsd_3d/mod_so3_ao.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/../mod_so3_bb.f90
        )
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
  endforeach()
endforeach()

