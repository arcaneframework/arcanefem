cmake_minimum_required(VERSION 3.21)
project(ArcaneFem LANGUAGES C CXX)

# A partir de 3.27:
# find_package() uses upper-case <PACKAGENAME>_ROOT variables.
if(POLICY CMP0144)
  cmake_policy(SET CMP0144 NEW)
endif()

find_package(Arcane 4.3.0.0 REQUIRED)

# Load Arccon to make sure ArcaneFem is used the same
# configuration packages than Arcane
find_package(Arccon REQUIRED)
list(APPEND CMAKE_MODULE_PATH ${ARCCON_MODULE_PATH})

find_package(MEDFile)
arcane_accelerator_enable()

enable_testing()
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/Utils.cmake)

set(MSH_DIR ${CMAKE_SOURCE_DIR}/meshes/msh)
set(MED_DIR ${CMAKE_SOURCE_DIR}/meshes/med)

# Needed for dynamic loading of services
set(BUILD_SHARED_LIBS TRUE)

option(ARCANEFEM_ENABLE_ALIEN "Whether to build Alien backend for linear systems" OFF)

add_subdirectory(femutils)

# Add subdirectories for modules
# FEM modules (Continous Galerkin)
add_subdirectory(modules/acoustics)
add_subdirectory(modules/aerodynamics)
add_subdirectory(modules/testlab)
add_subdirectory(modules/laplace)
add_subdirectory(modules/poisson)
add_subdirectory(modules/fourier)
add_subdirectory(modules/fourier_hybrid)
add_subdirectory(modules/fouriernl)
add_subdirectory(modules/electrostatics)
add_subdirectory(modules/bilaplacian)
add_subdirectory(modules/elasticity)
add_subdirectory(modules/elastoplasticity)
add_subdirectory(modules/elastoplasticity2)
add_subdirectory(modules/elastodynamics)
add_subdirectory(modules/soildynamics)
add_subdirectory(modules/heat)
add_subdirectory(modules/passmo)
add_subdirectory(modules/passmonl)

# FEM modules (Discontinous Galerkin)
add_subdirectory(modules/poisson_dg)
add_subdirectory(modules/elasticity_dg)

find_package(Doxygen)
if (Doxygen_FOUND AND TARGET Doxygen::doxygen)
  # Add a target to generate user documentation
  # The target is 'userdoc' and the doc is generated in directory 'share/userdoc/html'
  message(STATUS "Doxygen: ${Doxygen_FOUND}")
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/docs/userdoc.doxyfile.in ${CMAKE_BINARY_DIR}/share/userdoc.doxyfile @ONLY)
  add_custom_target(userdoc COMMAND
    Doxygen::doxygen ${CMAKE_BINARY_DIR}/share/userdoc.doxyfile
  )
endif()

# ----------------------------------------------------------------------------
# Local Variables:
# tab-width: 2
# indent-tabs-mode: nil
# coding: utf-8-with-signature
# End:
