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