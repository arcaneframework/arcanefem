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
file(COPY "inputs" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

enable_testing()
set(MODULE_NAME "elasticity_dg")

arcanefem_add_seq_test(NAME square_dok_seq
  COMMAND ./Elasticity_dg
  ARGS
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    inputs/square.2D.Cartesian.body-force.arc)

if (FEMUTILS_HAS_SOLVER_BACKEND_ALINA)
  arcanefem_add_seq_test(NAME square_dok_alina
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/linear-system/@name=AlinaLinearSystem
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME square_csr_alina
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=AlinaLinearSystem
      inputs/square.2D.Cartesian.body-force.arc)
endif()

if(FEMUTILS_HAS_SOLVER_BACKEND_PETSC)
  arcanefem_add_seq_test(NAME square_dok_aleph
    COMMAND ./Elasticity_dg
    ARGS
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME square-csr_aleph
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME square_csr_petsc-direct
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      inputs/square.2D.Cartesian.body-force.arc)
endif()

if(FEMUTILS_HAS_SOLVER_BACKEND_HYPRE)
  arcanefem_add_seq_test(NAME square_dok_hypre
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/linear-system/@name=HypreLinearSystem
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME square_csr_hypre
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=HypreLinearSystem
      inputs/square.2D.Cartesian.body-force.arc)
endif()