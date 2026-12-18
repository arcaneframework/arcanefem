set(ACCELERATOR_SOURCES FemModule.cc)

add_executable(Elasticity
  ${ACCELERATOR_SOURCES}
  main.cc
  Fem_axl.h
)

arcane_accelerator_add_source_files(${ACCELERATOR_SOURCES})
arcane_accelerator_add_to_target(Elasticity)

arcane_generate_axl(Fem)
arcane_add_arcane_libraries_to_target(Elasticity)

target_include_directories(Elasticity PUBLIC . ../fem ${CMAKE_CURRENT_BINARY_DIR})

configure_file(Elasticity.config ${CMAKE_CURRENT_BINARY_DIR} COPYONLY)

target_link_libraries(Elasticity PUBLIC FemUtils)

# Copy the check files in the binary directory
file(COPY "check" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the inputs folder containing the arc files
file(COPY "inputs" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the mesh files into meshes directory
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/meshes)
set(MESH_FILES
  bar.msh
  plate.quad.msh
  five_quads.msh
  mms.quad8_n4.msh
  mms.quad9_n4.msh
  bar_dynamic_3D.msh
  truncated_cube.hexa.msh
  3x3x3_cube_hexa20.msh
  3x3x3_cube_hexa27.msh
  sphere_cut.msh
)
foreach (MESH_FILE IN LISTS MESH_FILES)
  file(COPY ${MSH_DIR}/${MESH_FILE} DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/meshes)
endforeach ()

enable_testing()
set(MODULE_NAME "elasticity")

if (FEMUTILS_HAS_SOLVER_BACKEND_PETSC)
  set(SOLVER_PETSC_GMRES
    -A,//fem/petsc-flags=-ksp_monitor\ -ksp_type\ gmres\ -pc_type\ bjacobi\ -ksp_rtol\ 1e-15\ -ksp_atol\ 1e-15)

  arcanefem_add_seq_test(NAME Dirichlet
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
      inputs/bar.2D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME petsc_gamg_near_null_space
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
      inputs/bar.2D.near-null-space.petsc.arc)

  arcanefem_add_full_test(NAME petsc_gamg_near_null_space_3d
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/result-min-value=1.0e-6
      inputs/bar.3D.near-null-space.petsc.arc)

  arcanefem_add_seq_test(NAME Dirichlet_quad
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.quad.txt
      inputs/bar.2D.Dirichlet.bodyForce.quad.arc)

  arcanefem_add_seq_test(NAME Dirichlet_traction
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.traction.txt
      inputs/bar.2D.Dirichlet.traction.arc)

  arcanefem_add_seq_test(NAME Dirichlet_pointBC
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME Dirichlet_pointBC_via_RowElimination
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowElimination
      ${SOLVER_PETSC_GMRES}
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME Dirichlet_pointBC_via_RowColElimination
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowColumnElimination
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME Dirichlet_via_RowElimination
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
      -A,//fem/boundary-conditions/dirichlet/enforce-Dirichlet-method=RowElimination
      ${SOLVER_PETSC_GMRES}
      inputs/bar.2D.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME Dirichlet_via_RowColElimination
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
      -A,//fem/boundary-conditions/dirichlet/enforce-Dirichlet-method=RowColumnElimination
      inputs/bar.2D.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME Dirichlet_bodyforce_quad
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/2D.dirichlet.bodyforce.quad.txt
      inputs/2D.dirichlet.bodyforce.quad.arc)

  arcanefem_add_seq_test(NAME Dirichlet_traction_bodyforce_quad
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/2D.dirichlet.traction.bodyforce.quad.txt
      inputs/2D.dirichlet.traction.bodyforce.quad.arc)

  arcanefem_add_seq_test(NAME Dirichlet_traction_bodyforce
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.txt
      inputs/bar.2D.traction.bodyforce.arc)

  arcanefem_add_seq_test(NAME 2D_Dirichlet_traction_bodyforce_quad
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.quad.txt
      inputs/bar.2D.traction.bodyforce.quad.arc)

  arcanefem_add_seq_test(NAME Dirichlet_traction_bodyforce_quad8
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad8_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad8.txt
      -A,//fem/matrix-format=DOK
      inputs/quadratic-displacement.arc)

  arcanefem_add_seq_test(NAME Dirichlet_traction_bodyforce_quad9
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad9_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad9.txt
      -A,//fem/matrix-format=DOK
      inputs/quadratic-displacement.arc)

  arcanefem_add_seq_test(NAME 2D_Dirichlet_cartesian
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.cartesian.Dirichlet.bodyForce.txt
      inputs/bar.2D.cartesian.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME bar_parse_and_exit
    COMMAND ./Elasticity
    ARGS
      -A,//fem/assemble-linear-system=false
      -A,//fem/solve-linear-system=false
      inputs/bar.2D.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME 3D_Dirichlet_cartesian
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.cartesian.Dirichlet.bodyForce.txt
      inputs/bar.3D.cartesian.Dirichlet.bodyForce.arc)

  arcanefem_add_seq_test(NAME 3D_Dirichlet_bodyforce_hexa
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.bodyforce.hexa.txt
      inputs/3D.dirichlet.bodyforce.hexa.arc)

  arcanefem_add_seq_test(NAME 3D_Dirichlet_traction_bodyforce_hexa
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.traction.bodyforce.hexa.txt
      inputs/3D.dirichlet.traction.bodyforce.hexa.arc)

  arcanefem_add_seq_test(NAME 3D_Dirichlet_traction_bodyforce_hexa20_dok
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa20.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa20.txt
      -A,//fem/matrix-format=DOK
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_seq_test(NAME 3D_Dirichlet_traction_bodyforce_hexa27_dok
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa27.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa27.txt
      -A,//fem/matrix-format=DOK
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_seq_test(NAME 3D_Dirichlet_bodyforce_subdivider
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/subdivider/nb-subdivision=2
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.traction.txt
      -A,//fem/matrix-format=BSR
      inputs/bar.2D.Dirichlet.traction.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.txt
      -A,//fem/matrix-format=BSR
      inputs/bar.2D.traction.bodyforce.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.txt
      -A,//fem/matrix-format=AF-BSR
      inputs/bar.2D.traction.bodyforce.arc)

  set(SOLVER_PETSC_DIRECT_CG
    -A,//fem/linear-system/@name=PetscLinearSystem
    -A,//fem/linear-system/solver=cg
    -A,//fem/linear-system/atol=1e-9
    -A,//fem/linear-system/rtol=0)

  set(SOLVER_PETSC_DIRECT_GMRES
    -A,//fem/linear-system/@name=PetscLinearSystem
    -A,//fem/linear-system/solver=gmres
    -A,//fem/linear-system/atol=1e-9
    -A,//fem/linear-system/rtol=0)

  arcanefem_add_full_test(NAME Dirichlet_quad_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.quad.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.2D.Dirichlet.bodyForce.quad.arc)

  arcanefem_add_full_test(NAME Dirichlet_quad_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.quad.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.2D.Dirichlet.bodyForce.quad.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_hexa_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.bodyforce.hexa.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3D.dirichlet.bodyforce.hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_hexa_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.bodyforce.hexa.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3D.dirichlet.bodyforce.hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_traction_petsc-direct_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.traction.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.3D.Dirichlet.traction.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_traction_petsc-direct_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.traction.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.3D.Dirichlet.traction.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_petsc-direct_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_petsc-direct_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_sphere_Dirichlet_bodyforce_petsc-direct_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3D.sphere.dirichlet.traction.bodyforce.tetra.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_RowElimination_petsc-direct_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_GMRES}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowElimination
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_RowElimination_petsc-direct_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_GMRES}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowElimination
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_RowColElimination_petsc-direct_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_GMRES}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowColumnElimination
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_petsc-direct_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=Penalty
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=Penalty
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=Penalty
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=Penalty
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.traction.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.2D.Dirichlet.traction.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.quad.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.2D.traction.bodyforce.quad.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad8_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad8_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad8.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement.arc)


  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad8_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad8_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad8.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement.arc)


  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad9_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad9_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad9.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement.arc)


  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad9_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad9_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad9.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.traction.bodyforce.hexa.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/3D.dirichlet.traction.bodyforce.hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa20_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa20.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa20.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa20_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa20.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa20.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa27_bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa27.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa27.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa27_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa27.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa27.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_af-bsr_petsc-direct
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_PETSC_DIRECT_CG}
      inputs/bar.2D.traction.bodyforce.arc)

  if (FEMUTILS_HAS_PARALLEL_SOLVER)
    arcanefem_add_mpi_test(NAME Dirichlet
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
        inputs/bar.2D.Dirichlet.bodyForce.arc)

    arcanefem_add_mpi_test(NAME Dirichlet_quad
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.quad.txt
        inputs/bar.2D.Dirichlet.bodyForce.quad.arc)

    arcanefem_add_mpi_test(NAME Dirichlet_via_RowElimination
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
        -A,//fem/boundary-conditions/dirichlet/enforce-Dirichlet-method=RowElimination
        ${SOLVER_PETSC_GMRES}
        inputs/bar.2D.Dirichlet.bodyForce.arc)

    arcanefem_add_mpi_test(NAME Dirichlet_RowColumnElim_quad
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.quad.txt
        -A,//fem/boundary-conditions/dirichlet/enforce-Dirichlet-method=RowColumnElimination
        inputs/bar.2D.Dirichlet.bodyForce.quad.arc)

    arcanefem_add_mpi_test(NAME Dirichlet_via_RowColElimination
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
        -A,//fem/boundary-conditions/dirichlet/enforce-Dirichlet-method=RowColumnElimination
        inputs/bar.2D.Dirichlet.bodyForce.arc)

    arcanefem_add_mpi_test(NAME Dirichlet_cartesian
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.2D.cartesian.Dirichlet.bodyForce.txt
        inputs/bar.2D.cartesian.Dirichlet.bodyForce.arc)

    arcanefem_add_mpi_test(NAME 3D_Dirichlet_cartesian
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.3D.cartesian.Dirichlet.bodyForce.txt
        inputs/bar.3D.cartesian.Dirichlet.bodyForce.arc)
  endif ()
endif ()

if (FEMUTILS_HAS_SOLVER_BACKEND_HYPRE)
  set(SOLVER_HYPRE_CG
    -A,//fem/linear-system/@name=HypreLinearSystem
    -A,//fem/linear-system/solver=cg
    -A,//fem/linear-system/atol=1e-9
    -A,//fem/linear-system/rtol=0)

  set(SOLVER_HYPRE_BICGSTAB
    -A,//fem/linear-system/@name=HypreLinearSystem
    -A,//fem/linear-system/solver=bicgstab)

  set(SOLVER_HYPRE_GMRES
    -A,//fem/linear-system/@name=HypreLinearSystem
    -A,//fem/linear-system/solver=gmres
    -A,//fem/linear-system/atol=1e-9
    -A,//fem/linear-system/rtol=0)

  arcanefem_add_full_test(NAME Dirichlet_quad_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.quad.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.2D.Dirichlet.bodyForce.quad.arc)

  arcanefem_add_full_test(NAME Dirichlet_quad_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.quad.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.2D.Dirichlet.bodyForce.quad.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_hexa_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.bodyforce.hexa.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/3D.dirichlet.bodyforce.hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.traction.bodyforce.hexa.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/3D.dirichlet.traction.bodyforce.hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.traction.bodyforce.hexa.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/3D.dirichlet.traction.bodyforce.hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa20_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa20.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa20.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa20_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa20.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa20.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa27_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa27.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa27.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_traction_bodyforce_hexa27_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/3x3x3_cube_hexa27.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.hexa27.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement-hexa.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_hexa_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/3D.dirichlet.bodyforce.hexa.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/3D.dirichlet.bodyforce.hexa.arc)

  arcanefem_add_seq_test(NAME hypre_amg_near_null_space
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
      inputs/bar.2D.near-null-space.hypre.arc)

  if (FEMUTILS_HAS_PARALLEL_SOLVER)
    arcanefem_add_mpi_test(NAME hypre_amg_near_null_space
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.bodyForce.txt
        inputs/bar.2D.near-null-space.hypre.arc)
  endif ()

  arcanefem_add_seq_test(NAME hypre_amg_near_null_space_3d
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/result-min-value=1.0e-6
      inputs/bar.3D.near-null-space.hypre.arc)

  if (FEMUTILS_HAS_PARALLEL_SOLVER)
    arcanefem_add_mpi_test(NAME hypre_amg_near_null_space_3d
      COMMAND ./Elasticity
      ARGS
        -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
        -A,//fem/result-min-value=1.0e-6
        inputs/bar.3D.near-null-space.hypre.arc)
  endif ()

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_traction_hypre_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.traction.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.3D.Dirichlet.traction.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_traction_hypre_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.traction.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.3D.Dirichlet.traction.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_hypre_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_Dirichlet_bodyforce_hypre_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.3D.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.3D.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME 3D_sphere_Dirichlet_bodyforce_hypre_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/3D.sphere.dirichlet.traction.bodyforce.tetra.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_RowElimination_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_BICGSTAB}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowElimination
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_RowElimination_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_BICGSTAB}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowElimination
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_RowColElimination_af-bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_GMRES}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=RowColumnElimination
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=RowColumnElimination
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_pointBC_hypre_bsr
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.PointDirichlet.Dirichlet.bodyForce.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      -A,//fem/boundary-conditions/dirichlet[1]/enforce-Dirichlet-method=Penalty
      -A,//fem/boundary-conditions/dirichlet[2]/enforce-Dirichlet-method=Penalty
      -A,//fem/boundary-conditions/dirichlet-point[1]/enforce-Dirichlet-method=Penalty
      -A,//fem/boundary-conditions/dirichlet-point[2]/enforce-Dirichlet-method=Penalty
      inputs/bar.2D.PointDirichlet.Dirichlet.bodyForce.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.Dirichlet.traction.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.2D.Dirichlet.traction.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.quad.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.2D.traction.bodyforce.quad.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.quad.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.2D.traction.bodyforce.quad.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad8_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad8_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad8.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement.arc)


  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad8_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad8_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad8.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement.arc)


  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad9_bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad9_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad9.txt
      -A,//fem/matrix-format=BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement.arc)


  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_quad9_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//meshes/mesh/filename=meshes/mms.quad9_n4.msh
      -A,//fem/solution-comparison-file=check/quadratic-displacement.quad9.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/quadratic-displacement.arc)

  arcanefem_add_full_test(NAME Dirichlet_traction_bodyforce_af-bsr_hypre
    COMMAND ./Elasticity
    ARGS
      -A,//fem/solution-comparison-file=check/bar.2D.traction.bodyforce.txt
      -A,//fem/matrix-format=AF-BSR
      ${SOLVER_HYPRE_CG}
      inputs/bar.2D.traction.bodyforce.arc)
endif ()
