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

if(FEMUTILS_HAS_SOLVER_BACKEND_PETSC)
  arcanefem_add_seq_test(NAME square_body_force
    COMMAND ./Elasticity_dg
    ARGS
      inputs/square.2D.Cartesian.body-force.arc)

  arcanefem_add_seq_test(NAME square_body_force-csr
    COMMAND ./Elasticity_dg
    ARGS
      -A,//fem/matrix-format=CSR
      inputs/square.2D.Cartesian.body-force.arc)
endif()