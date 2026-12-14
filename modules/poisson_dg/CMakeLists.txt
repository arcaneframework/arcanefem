set(ACCELERATOR_SOURCES FemModule.cc)

add_executable(Poisson_dg
  ${ACCELERATOR_SOURCES}
  main.cc
  Fem_axl.h
)

arcane_accelerator_add_source_files(${ACCELERATOR_SOURCES})
arcane_accelerator_add_to_target(Poisson_dg)

arcane_generate_axl(Fem)
arcane_add_arcane_libraries_to_target(Poisson_dg)
target_include_directories(Poisson_dg PUBLIC . ${CMAKE_CURRENT_BINARY_DIR})
configure_file(Poisson_dg.config ${CMAKE_CURRENT_BINARY_DIR} COPYONLY)

target_link_libraries(Poisson_dg PUBLIC FemUtils)

# Copy the check files in the binary directory
file(COPY "check" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the inputs folder containing the arc files
file(COPY "inputs" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

# Copy the mesh files into meshes directory
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/meshes)
set(MSH_FILES
    circle_cut.msh
    circle_cut.quad-tria.msh
    3x3x3_cube_hexa8.msh
    concave_hexa_pair.msh
    unit_cube.msh
)
set(MED_FILES
    circle_cut-tria.med
    circle_cut-quad-tria.med
    circle_cut-quad.med
    circle_cut-poly.med
    animals_2D.med
)
foreach(MSH_FILES IN LISTS MSH_FILES)
    file(COPY ${MSH_DIR}/${MSH_FILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/meshes)
endforeach()
foreach(MED_FILES IN LISTS MED_FILES)
    file(COPY ${MED_DIR}/${MED_FILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/meshes)
endforeach()


enable_testing()
set(MODULE_NAME "poisson_dg")

#--------------# SEQUENTIAL TESTS #--------------#
arcanefem_add_seq_test(NAME circle_homogenous_tria_dok_seq
  COMMAND ./Poisson_dg
  ARGS
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
    inputs/circle.2D.arc)

arcanefem_add_seq_test(NAME circle_neumann_tria_dok_seq
  COMMAND ./Poisson_dg
  ARGS
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    -A,//fem/solution-comparison-file=check/circle.2D.neumann.txt
    inputs/circle.2D.neumann.arc)

arcanefem_add_seq_test(NAME concave_3d_dok_seq
  COMMAND ./Poisson_dg
  ARGS
    -A,//fem/linear-system/@name=SequentialBasicLinearSystem
    -A,//fem/solution-comparison-file=check/concave.3D.txt
    inputs/concave.3D.arc)

#--------------# ALINA TESTS #--------------#
if(FEMUTILS_HAS_SOLVER_BACKEND_ALINA)
  arcanefem_add_seq_test(NAME circle_homogenous_tria_dok_alina
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/linear-system/@name=AlinaLinearSystem
      -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
      inputs/circle.2D.arc)

  arcanefem_add_seq_test(NAME circle_homogenous_tria_csr_alina
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=AlinaLinearSystem
      -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
      inputs/circle.2D.arc)
endif()

#--------------# PETSC AND ALEPH TESTS #--------------#
if(FEMUTILS_HAS_SOLVER_BACKEND_PETSC)
  arcanefem_add_seq_test(NAME circle_homogenous_tria
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
      inputs/circle.2D.arc)

  arcanefem_add_seq_test(NAME circle_homogenous_tria_csr_aleph
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
      inputs/circle.2D.arc)

  arcanefem_add_full_test(NAME circle_homogenous_tria_petsc-direct
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      inputs/circle.2D.arc)

  arcanefem_add_seq_test(NAME circle_neumann_tria
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/solution-comparison-file=check/circle.2D.neumann.txt
      inputs/circle.2D.neumann.arc)

  arcanefem_add_seq_test(NAME circle_homogenous_quad_tria
    COMMAND ./Poisson_dg
    ARGS
      -A,//meshes/mesh/filename=meshes/circle_cut.quad-tria.msh
      inputs/circle.2D.arc)

  arcanefem_add_full_test(NAME circle_neumann_tria_petsc-direct
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=PetscLinearSystem
      -A,//fem/solution-comparison-file=check/circle.2D.neumann.txt
      inputs/circle.2D.neumann.arc)

    arcanefem_add_seq_test(NAME cube_constant_3d_hexa_petsc-direct
      COMMAND ./Poisson_dg
      ARGS
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=PetscLinearSystem
        inputs/cube.3D.arc)

    arcanefem_add_seq_test(NAME cube_constant_3d_tetra
      COMMAND ./Poisson_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/unit_cube.msh
        inputs/cube.3D.arc)

  if(MEDFile_FOUND)
    message(STATUS "MEDFile found: ${MEDFile_FOUND}")
    arcanefem_add_full_test(NAME animals_2d_med_petsc-direct
      COMMAND ./Poisson_dg
      ARGS
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=PetscLinearSystem
        -A,//fem/solution-comparison-file=check/animals.2D.txt
        inputs/animals.2D.arc)

    arcanefem_add_seq_test(NAME circle_homogenous_tria_med
      COMMAND ./Poisson_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/circle_cut-tria.med
        -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
        inputs/circle.2D.arc)
    arcanefem_add_full_test(NAME circle_homogenous_tria_med_petsc-direct
      COMMAND ./Poisson_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/circle_cut-tria.med
        -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=PetscLinearSystem
        inputs/circle.2D.arc)
    arcanefem_add_seq_test(NAME circle_homogenous_quad_tria_med
      COMMAND ./Poisson_dg
      ARGS
        -A,//fem/solution-comparison-file=check/circle_homogenous_quad_tria.txt
        -A,//meshes/mesh/filename=meshes/circle_cut-quad-tria.med
        inputs/circle.2D.arc)
    arcanefem_add_full_test(NAME circle_homogenous_quad_tria_med_petsc
      COMMAND ./Poisson_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/circle_cut-quad-tria.med
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=PetscLinearSystem
        -A,//fem/solution-comparison-file=check/circle_homogenous_quad_tria.txt
        inputs/circle.2D.arc)
    arcanefem_add_seq_test(NAME circle_homogenous_quad_med
      COMMAND ./Poisson_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/circle_cut-quad.med
        inputs/circle.2D.arc)
    arcanefem_add_seq_test(NAME circle_homogenous_poly_med
      COMMAND ./Poisson_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/circle_cut-poly.med
        inputs/circle.2D.arc)
  endif()
endif()

#--------------# HYPRE TESTS #--------------#
if(FEMUTILS_HAS_SOLVER_BACKEND_HYPRE)
  arcanefem_add_seq_test(NAME circle_homogenous_tria_dok_hypre
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
      inputs/circle.2D.arc)

  arcanefem_add_full_test(NAME circle_homogenous_tria_hypre
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/linear-system/@name=HypreLinearSystem
      -A,//fem/solution-comparison-file=check/circle_homogenous_tria.txt
      inputs/circle.2D.arc)

  arcanefem_add_full_test(NAME circle_neumann_tria_hypre
    COMMAND ./Poisson_dg
    ARGS
      -A,//fem/matrix-format=CSR
      -A,//fem/solution-comparison-file=check/circle.2D.neumann.txt
      -A,//fem/linear-system/@name=HypreLinearSystem
      inputs/circle.2D.neumann.arc)

  if(MEDFile_FOUND)
    arcanefem_add_full_test(NAME circle_homogenous_quad_tria_med_hypre
      COMMAND ./Poisson_dg
      ARGS
        -A,//meshes/mesh/filename=meshes/circle_cut-quad-tria.med
        -A,//fem/matrix-format=CSR
        -A,//fem/linear-system/@name=HypreLinearSystem
        -A,//fem/solution-comparison-file=check/circle_homogenous_quad_tria.txt
        inputs/circle.2D.arc)
  endif()
endif()
