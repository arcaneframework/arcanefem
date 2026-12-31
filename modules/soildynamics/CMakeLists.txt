set(ACCELERATOR_SOURCES FemModule.cc)

add_executable(Soildynamics
  ${ACCELERATOR_SOURCES}
  main.cc
  Fem_axl.h
)

arcane_accelerator_add_source_files(${ACCELERATOR_SOURCES})
arcane_generate_axl(Fem)
arcane_add_arcane_libraries_to_target(Soildynamics)
target_include_directories(Soildynamics PUBLIC . ../fem ${CMAKE_CURRENT_BINARY_DIR})
configure_file(Soildynamics.config ${CMAKE_CURRENT_BINARY_DIR} COPYONLY)

target_link_libraries(Soildynamics PUBLIC FemUtils)

# Copy the data files in the binary directory
file(COPY "data" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the check files in the binary directory
file(COPY "check" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the inputs folder containing the arc files
file(COPY "inputs" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the mesh files into meshes directory
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/meshes)
file(COPY
  ${MSH_DIR}/semi-circle-soil.msh
  ${MSH_DIR}/semi-circle-soil-quad.msh
  ${MSH_DIR}/square_double-couple.msh
  ${MSH_DIR}/square_double-couple.quad.msh
  ${MSH_DIR}/soil_2d.msh
  ${MSH_DIR}/soil_2d.quad.msh
  ${MSH_DIR}/cube_double_couple_3d.msh
  ${MSH_DIR}/cube_double_couple_3d.hexa.msh
  DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/meshes)

enable_testing()
set(MODULE_NAME "soildynamics")

if (FEMUTILS_HAS_SOLVER_BACKEND_PETSC)
  arcanefem_add_seq_test(NAME 2d_semi-circle_const_traction
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_2D_constant_traction.txt
      -A,//fem/petsc-flags=-ksp_monitor
      inputs/constant-traction.arc)

  arcanefem_add_seq_test(NAME 2d_semi-circle_const_traction_pointbc
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_2D_constant_traction_pointbc.txt
      -A,//fem/petsc-flags=-ksp_view
      inputs/constant-traction.pointbc.arc)

  arcanefem_add_seq_test(NAME 2d_semi-circle_paraxial_pointbc
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/petsc-flags=-ksp_view
      inputs/semi-circle.paraxial.point-dirichlet.tria.arc)

  arcanefem_add_seq_test(NAME 2d_semi-circle_paraxial_pointbc_quad
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/petsc-flags=-ksp_view
      inputs/semi-circle.paraxial.point-dirichlet.quad.arc)

  arcanefem_add_seq_test(NAME 2d_semi-circle_const-traction_pointbc_rowelim
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_2D_constant_traction_pointbc.txt
      -A,//fem/petsc-flags=-ksp_view\ -ksp_monitor\ -ksp_type\ gmres\ -pc_type\ bjacobi\ -ksp_rtol\ 1e-10
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowElimination
      inputs/constant-traction.pointbc.arc)

  arcanefem_add_seq_test(NAME 2d_semi-circle_transient_traction
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_2D_transient_traction.txt
      inputs/transient-traction.arc)

  set(SOLVER_PETSC_DIRECT_CG
    -A,//fem/linear-system/@name=PetscLinearSystem
    -A,//fem/linear-system/solver=cg
    -A,//fem/linear-system/atol=1e-14
    -A,//fem/linear-system/rtol=0)

  arcanefem_add_full_test(NAME 2d_semi-circle_const_traction_pointbc_petsc-direct_rowcol
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/solution-comparison-file=check/test_2D_constant_traction_pointbc.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/constant-traction.pointbc.arc)

  arcanefem_add_full_test(NAME 2d_semi-circle_const_traction_pointbc_petsc-direct_bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_2D_constant_traction_pointbc.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/constant-traction.pointbc.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_petsc-direct_bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_results.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_petsc-direct_af-bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_results.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_petsc-direct_bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_petsc-direct_af-bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_petsc-direct_bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e12
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_displacement_results.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_petsc-direct_af-bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e12
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_displacement_results.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_petsc-direct_bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e9
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_displacement.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_petsc-direct_af-bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e9
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_displacement.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_petsc-direct_displacement_rowelim
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/double-couple[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_elimination.txt
      -A,//fem/matrix-format=BSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      -A,//fem/linear-system/solver=gmres
      -A,//fem/linear-system/atol=1e-14
      -A,//fem/linear-system/rtol=0
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_petsc-direct_displacement_rowcol
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/double-couple[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_elimination.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  if (FEMUTILS_HAS_PARALLEL_SOLVER)
    arcanefem_add_mpi_test(NAME 2d_semi-circle_const_traction
      COMMAND ./Soildynamics
      ARGS
        -A,//fem/solution-comparison-file=check/test_2D_constant_traction.txt
        inputs/constant-traction.arc)

    arcanefem_add_mpi_test(NAME 2d_semi-circle_transient_traction
      COMMAND ./Soildynamics
      ARGS
        -A,//fem/solution-comparison-file=check/test_2D_transient_traction.txt
        inputs/transient-traction.arc)
  endif ()

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_results.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_quad_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_quad_results.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.quad.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_results.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.body-force.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_quad_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_quad_results.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.body-force.quad.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_soil_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_soil_results.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.soil.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_soil_quad_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_soil_quad_results.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/double-couple.paraxial.soil.quad.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.double-couple.paraxial.soil.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_hexa_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.hexa.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.double-couple.paraxial.soil.hexa.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_all-conditions_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d.all-conditions.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.all-conditions.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_all-conditions_hexa_hypocenter_petsc-direct
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d.all-conditions.hexa.txt
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3d.all-conditions.hexa.hypocenter.arc)
endif ()

if (FEMUTILS_HAS_SOLVER_BACKEND_HYPRE)
  set(SOLVER_HYPRE_CG
    -A,//fem/linear-system/@name=HypreLinearSystem
    -A,//fem/linear-system/solver=cg
    -A,//fem/linear-system/atol=1e-9
    -A,//fem/linear-system/rtol=0)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_results.txt
      inputs/double-couple.paraxial.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_quad
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_quad_results.txt
      inputs/double-couple.paraxial.quad.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_body-force
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_results.txt
      -A,//fem/linear-system/solver-backend=hypre
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_body-force_quad
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_quad_results.txt
      -A,//fem/linear-system/solver-backend=hypre
      inputs/double-couple.paraxial.body-force.quad.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_soil
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_soil_results.txt
      inputs/double-couple.paraxial.soil.arc)

  arcanefem_add_seq_test(NAME 3d_double-couple_paraxial_soil
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
      -A,//fem/linear-system/solver-backend=hypre
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_seq_test(NAME 3d_double-couple_paraxial_soil_hexa
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.hexa.txt
      -A,//fem/linear-system/solver-backend=hypre
      inputs/3d.double-couple.paraxial.soil.hexa.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_soil_quad
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_soil_quad_results.txt
      inputs/double-couple.paraxial.soil.quad.arc)

  arcanefem_add_seq_test(NAME 3d_all-conditions
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d.all-conditions.txt
      inputs/3d.all-conditions.arc)

  arcanefem_add_seq_test(NAME 3d_all-conditions_hexa
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d.all-conditions.hexa.txt
      inputs/3d.all-conditions.hexa.arc)

  arcanefem_add_full_test(NAME 2d_semi-circle_const_traction_pointbc_bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_2D_constant_traction_pointbc.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/constant-traction.pointbc.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_results.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_af-bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_results.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_af-bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  # Reuse the triangular square with the body force set to zero for native Hypre.
  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_displacement_bsr
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e9
      -A,//fem/f=0 0
      -A,//fem/solution-comparison-file=check/test_paraxial_displacement_results.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_quad_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e12
      -A,//fem/solution-comparison-file=check/test_paraxial_quad_displacement_results.txt
      inputs/double-couple.paraxial.quad.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_body-force_quad_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e12
      -A,//fem/linear-system/solver-backend=hypre
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_quad_displacement_results.txt
      inputs/double-couple.paraxial.body-force.quad.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e12
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_displacement_results.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_af-bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e12
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_displacement_results.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.body-force.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e9
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_displacement.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_af-bsr_displacement
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/penalty=1e9
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_displacement.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_hypre_displacement_rowelim
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/double-couple[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_elimination.txt
      -A,//fem/matrix-format=BSR
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/linear-system/solver=gmres
      -A,//fem/linear-system/preconditioner=jacobi
      -A,//fem/linear-system/krylov-dim=40
      -A,//fem/linear-system/atol=1e-14
      -A,//fem/linear-system/rtol=1e-14
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_hypre_displacement_rowcol
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/double-couple[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple_elimination.txt
      -A,//fem/matrix-format=BSR
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/linear-system/solver=cg
      -A,//fem/linear-system/preconditioner=jacobi
      -A,//fem/linear-system/atol=1e-14
      -A,//fem/linear-system/rtol=1e-14
      inputs/3d.double-couple.paraxial.soil.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_quad_displacement_rowelim
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/double-couple[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/solution-comparison-file=check/test_paraxial_quad_elimination_results.txt
      -A,//fem/linear-system/solver-method=gmres
      inputs/double-couple.paraxial.quad.arc)

  arcanefem_add_seq_test(NAME 2d_double-couple_paraxial_quad_displacement_rowcol
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/double-couple[1]/method=displacement-based
      -A,//fem/double-couple[1]/double-couple-input-file=data/displacement_loading_dc.txt
      -A,//fem/double-couple[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/solution-comparison-file=check/test_paraxial_quad_elimination_results.txt
      inputs/double-couple.paraxial.quad.arc)

  if (FEMUTILS_HAS_PARALLEL_SOLVER)
    arcanefem_add_mpi_test(NAME 2d_double-couple_paraxial
      COMMAND ./Soildynamics
      ARGS
        -A,//fem/solution-comparison-file=check/test_paraxial_results.txt
        inputs/double-couple.paraxial.arc)
    arcanefem_add_mpi_test(NAME 2d_double-couple_paraxial_soil
      COMMAND ./Soildynamics
      ARGS
        inputs/double-couple.paraxial.soil.arc)
    arcanefem_add_mpi_test(NAME 3d_double-couple_paraxial_soil
      COMMAND ./Soildynamics
      ARGS
        -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
        -A,//fem/linear-system/solver-backend=hypre
        inputs/3d.double-couple.paraxial.soil.arc)
    arcanefem_add_mpi_test(NAME 3d_double-couple_paraxial_soil_hexa
      COMMAND ./Soildynamics
      ARGS
        -A,//fem/linear-system/solver-backend=hypre
        -A,//fem/cross-validation=false
        inputs/3d.double-couple.paraxial.soil.hexa.arc)
    arcanefem_add_mpi_test(NAME 3d_all-conditions
      COMMAND ./Soildynamics
      ARGS
        inputs/3d.all-conditions.arc)
  endif ()

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_results.txt
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_quad_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_quad_results.txt
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.quad.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_quad_hypocenter_af-bsr_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=AF-BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_quad_results.txt
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.quad.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_results.txt
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.body-force.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_body-force_quad_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_body-force_quad_results.txt
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.body-force.quad.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_soil_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_soil_results.txt
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.soil.hypocenter.arc)

  arcanefem_add_full_test(NAME 2d_double-couple_paraxial_soil_quad_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/test_paraxial_soil_quad_results.txt
      ${SOLVER_HYPRE_CG}
      inputs/double-couple.paraxial.soil.quad.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.txt
      ${SOLVER_HYPRE_CG}
      inputs/3d.double-couple.paraxial.soil.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_hexa_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.hexa.txt
      ${SOLVER_HYPRE_CG}
      inputs/3d.double-couple.paraxial.soil.hexa.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_double-couple_paraxial_soil_hexa_hypocenter_af-bsr_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=AF-BSR
      -A,//fem/solution-comparison-file=check/3d_test_paraxial_double_couple.hexa.txt
      ${SOLVER_HYPRE_CG}
      inputs/3d.double-couple.paraxial.soil.hexa.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_all-conditions_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d.all-conditions.txt
      ${SOLVER_HYPRE_CG}
      inputs/3d.all-conditions.hypocenter.arc)

  arcanefem_add_full_test(NAME 3d_all-conditions_hexa_hypocenter_hypre
    COMMAND ./Soildynamics
    ARGS
      -A,//fem/matrix-format=BSR
      -A,//fem/solution-comparison-file=check/3d.all-conditions.hexa.txt
      ${SOLVER_HYPRE_CG}
      inputs/3d.all-conditions.hexa.hypocenter.arc)
endif ()
