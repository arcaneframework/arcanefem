set(ACCELERATOR_SOURCES FemModule.cc)

add_executable(Elasticity_dg
  ${ACCELERATOR_SOURCES}
  main.cc
  Fem_axl.h
)

arcane_accelerator_add_source_files(${ACCELERATOR_SOURCES})
arcane_accelerator_add_to_target(Elasticity_dg)

arcane_generate_axl(Fem)
arcane_add_arcane_libraries_to_target(Elasticity_dg)
target_include_directories(Elasticity_dg PRIVATE . ${CMAKE_CURRENT_BINARY_DIR})
configure_file(Elasticity_dg.config ${CMAKE_CURRENT_BINARY_DIR} COPYONLY)

target_link_libraries(Elasticity_dg PRIVATE FemUtils)

# Copy the inputs and reference solutions into the binary directory.
file(COPY "inputs" "check" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the meshes used by the validation cases.
file(COPY
  "${MSH_DIR}/unit_square.coarse.msh"
  "${MSH_DIR}/unit_square.msh"
  "${MSH_DIR}/unit_square.quad.msh"
  DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/meshes"
)

if(MEDFile_FOUND)
  file(COPY
    "${MED_DIR}/animals_2D.med"
    "${MED_DIR}/square_poly.med"
    "${MED_DIR}/square_tria.med"
    DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/meshes"
  )
endif()

enable_testing()
set(MODULE_NAME "elasticity_dg")

#--------------# SEQUENTIAL TESTS #--------------#
arcanefem_add_seq_test(NAME cartesian_dok_seq
  COMMAND ./Elasticity_dg
  ARGS
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
    inputs/square.2D.Cartesian.body-force.arc)

arcanefem_add_seq_test(NAME unit_square_coarse_dok_seq
  COMMAND ./Elasticity_dg
  ARGS
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    -A,//fem/solution-comparison-file=check/unit_square.coarse.2D.patch.txt
    inputs/square.2D.patch.dg.arc)

arcanefem_add_seq_test(NAME unit_square_tria_dok_seq
  COMMAND ./Elasticity_dg
  ARGS
    -A,//meshes/mesh/filename=meshes/unit_square.msh
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    -A,//fem/solution-comparison-file=check/unit_square.2D.patch.txt
    inputs/square.2D.patch.dg.arc)

arcanefem_add_seq_test(NAME unit_square_quad_dok_seq
  COMMAND ./Elasticity_dg
  ARGS
    -A,//meshes/mesh/filename=meshes/unit_square.quad.msh
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    -A,//fem/solution-comparison-file=check/unit_square.quad.2D.patch.txt
    inputs/square.2D.patch.dg.arc)

if(MEDFile_FOUND)
  arcanefem_add_seq_test(NAME square_tria_med_dok_seq
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/linear-system/@name=SequentialBasicLinearSystem
      -A,//fem/solution-comparison-file=check/square_tria.2D.translation.txt
      inputs/square.2D.translation.dg.arc)

  arcanefem_add_seq_test(NAME square_poly_med_dok_seq
    COMMAND ./Elasticity_dg
    ARGS
      -A,//meshes/mesh/filename=meshes/square_poly.med
      -A,//fem/linear-system/@name=SequentialBasicLinearSystem
      -A,//fem/solution-comparison-file=check/square_poly.2D.patch.txt
      inputs/square.2D.patch.dg.arc)
endif()

#--------------# ALINA TESTS #--------------#
if (FEMUTILS_HAS_SOLVER_BACKEND_ALINA)
  arcanefem_add_seq_test(NAME cartesian_dok_alina
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/linear-system/@name=AlinaLinearSystem
      -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME cartesian_csr_alina
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=AlinaLinearSystem
      -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
      inputs/square.2D.Cartesian.body-force.arc)
endif()

#--------------# ALEPH TESTS #--------------#
if(FEMUTILS_HAS_SOLVER_BACKEND_PETSC)
  arcanefem_add_seq_test(NAME cartesian_dok_aleph
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME cartesian_csr_aleph
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME cartesian_csr_petsc-direct
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
      inputs/square.2D.Cartesian.body-force.arc)
endif()

#--------------# HYPRE TESTS #--------------#
if(FEMUTILS_HAS_SOLVER_BACKEND_HYPRE)
  arcanefem_add_seq_test(NAME cartesian_dok_hypre
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME cartesian_csr_hypre
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/solution-comparison-file=check/square.2D.Cartesian.body-force.txt
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_full_test(NAME unit_square_tria_csr_hypre
    COMMAND ./Elasticity_dg
    ARGS
      -A,//meshes/mesh/filename=meshes/unit_square.msh
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/solution-comparison-file=check/unit_square.2D.patch.txt
      inputs/square.2D.patch.dg.arc)

  arcanefem_add_full_test(NAME unit_square_quad_csr_hypre
    COMMAND ./Elasticity_dg
    ARGS
      -A,//meshes/mesh/filename=meshes/unit_square.quad.msh
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/solution-comparison-file=check/unit_square.quad.2D.patch.txt
      inputs/square.2D.patch.dg.arc)

  if(MEDFile_FOUND)
    arcanefem_add_full_test(NAME square_poly_med_csr_hypre
      COMMAND ./Elasticity_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/square_poly.med
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=HypreLinearSystem
        -A,//fem/solution-comparison-file=check/square_poly.2D.patch.txt
        inputs/square.2D.patch.dg.arc)
  endif()
endif()

#--------------# PETSC TESTS #--------------#
if(FEMUTILS_HAS_SOLVER_BACKEND_PETSC)
  arcanefem_add_full_test(NAME unit_square_coarse_csr_petsc-direct
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      -A,//fem/solution-comparison-file=check/unit_square.coarse.2D.patch.txt
      inputs/square.2D.patch.dg.arc)

  arcanefem_add_full_test(NAME unit_square_tria_csr_petsc-direct
    COMMAND ./Elasticity_dg
    ARGS
      -A,//meshes/mesh/filename=meshes/unit_square.msh
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      -A,//fem/solution-comparison-file=check/unit_square.2D.patch.txt
      inputs/square.2D.patch.dg.arc)

  arcanefem_add_full_test(NAME unit_square_quad_csr_petsc-direct
    COMMAND ./Elasticity_dg
    ARGS
      -A,//meshes/mesh/filename=meshes/unit_square.quad.msh
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      -A,//fem/solution-comparison-file=check/unit_square.quad.2D.patch.txt
      inputs/square.2D.patch.dg.arc)

  if(MEDFile_FOUND)
    arcanefem_add_full_test(NAME animals_2d_med_petsc-direct
      COMMAND ./Elasticity_dg
      ARGS
				-A,//fem/matrix-format=CSR
				-A,//fem/linear-system/@name=PetscLinearSystem
        -A,//fem/solution-comparison-file=check/animals.2D.txt
        inputs/animals.2D.arc)

    arcanefem_add_full_test(NAME square_tria_med_csr_petsc-direct
      COMMAND ./Elasticity_dg
      ARGS
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=PetscLinearSystem
        -A,//fem/solution-comparison-file=check/square_tria.2D.translation.txt
        inputs/square.2D.translation.dg.arc)

    arcanefem_add_full_test(NAME square_poly_med_csr_petsc-direct
      COMMAND ./Elasticity_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/square_poly.med
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=PetscLinearSystem
        -A,//fem/solution-comparison-file=check/square_poly.2D.patch.txt
        inputs/square.2D.patch.dg.arc)
  endif()
endif()
