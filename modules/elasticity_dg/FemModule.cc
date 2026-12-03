// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* FemModule.cc                                                (C) 2022-2026 */
/*                                                                           */
/* Linear Elasticity DG solver module of ArcaneFEM.                          */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include "FemModule.h"

/*---------------------------------------------------------------------------*/
/**
 * @brief Initializes the FemModuleElasticityDG at the start of the simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
startInit()
{
  info() << "[ArcaneFem-Info] Started module startInit()";
  Real elapsedTime = platform::getRealTime();

  m_dimension = mesh()->dimension();

  _getMaterialParameters();
  _getOtherParameters();

  m_nb_dof_per_cell = (m_dimension + 1)*m_dimension; // 2D 6, 3D 12
  m_dofs_on_cells.initialize(mesh(), m_nb_dof_per_cell);

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "initialize", elapsedTime);
}

void FemModuleElasticityDG::
compute()
{
  info() << "[ArcaneFem-Info] Started module compute()";
  Real elapsedTime = platform::getRealTime();

  // Stop code after computations
  if (m_global_iteration() > 0)
    subDomain()->timeLoopMng()->stopComputeLoop(true);

  if(m_assemble_linear_system){
    _initializeLinearSystem();
    _assembleLinearSystem();
  }
  if(m_solve_linear_system){
    _solve();
    _updateVariables();
  }
  if(m_cross_validation){
    _validateResults();
  }

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "compute", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Retrieves and calculates the material parameters for the simulation.
 * 
 * Parameters retrieved:  E (Youngs modulus) &  nu (Poission ratio ν)
 * Calculated parms:  mu (Lamé parameter μ) &  lambda (Lamé parameter λ)
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_getMaterialParameters()
{
  info() << "[ArcaneFem-Info] Started module _getMaterialParameters()";
  Real elapsedTime = platform::getRealTime();

  E = options()->E();
  nu = options()->nu();
  mu = (E / (2 * (1 + nu)));
  lambda = E * nu / ((1 + nu) * (1 - 2 * nu));
  debug() << "[ArcaneFem-Info] Material parameters: E=" << E << ", nu=" << nu << ", mu=" << mu << ", lambda=" << lambda;

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "get-material-parameters", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Retrieves and sets the other parameters for the simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_getOtherParameters()
{
  m_penalty = options()->penalty();
  m_matrix_format = options()->matrixFormat();
  m_assemble_linear_system = options()->assembleLinearSystem();
  m_cross_validation = options()->hasSolutionComparisonFile();
  m_solve_linear_system = options()->solveLinearSystem();
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Initializes the linear system for the FEM simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_initializeLinearSystem()
{
  info() << "[ArcaneFem-Info] Started module _initializeLinearSystem()";
  Real elapsedTime = platform::getRealTime();

  info() << "[ArcaneFem-Info] Matrix format used " << m_matrix_format;
  m_linear_system.reset();
  m_linear_system.setLinearSystemFactory(options()->linearSystem());

  const String ls_service = options()->linearSystem.serviceName();
  const eLinearSystemMatrixFormat ls_format = m_matrix_format == "CSR" ? eLinearSystemMatrixFormat::Csr : eLinearSystemMatrixFormat::DoK;

  if (ls_service == "PetscLinearSystem" || ls_service == "HypreLinearSystem" ||
      ls_service == "AlephLinearSystem" || ls_service == "AlinaLinearSystem") {
    m_linear_system.initialize(subDomain(), acceleratorMng()->defaultRunner(), m_dofs_on_cells.dofFamily(), "Solver", ls_format);
  }
  else {
    m_linear_system.initialize(subDomain(), acceleratorMng()->defaultRunner(), m_dofs_on_cells.dofFamily(), "Solver");
  }

  // Set solver command line arguments for PETSc if applicable
  m_linear_system.setSolverCommandLineArguments(ArcaneFemFunctions::GeneralFunctions::getPetscFlagsFromCommandline(options()->petscFlags()));

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "initialize-linear-system", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief assembles the linear system for the FEM simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_assembleLinearSystem()
{
  info() << "[ArcaneFem-Info] Started module _assembleLinearSystem()";
  Real elapsedTime = platform::getRealTime();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"assemble-linear-system", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Solves the linear system for the FEM simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_solve()
{
  info() << "[ArcaneFem-Info] Started module _solve()";
  Real elapsedTime = platform::getRealTime();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"solve-linear-system", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief updates the FEM variables after solving the linear system.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_updateVariables()
{
  info() << "[ArcaneFem-Info] Started module _updateVariables()";
  Real elapsedTime = platform::getRealTime();


  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"update-variables", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief validates the results of the FEM simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_validateResults()
{
  info() << "[ArcaneFem-Info] Started module _validateResults()";
  Real elapsedTime = platform::getRealTime();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"validate-results", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

ARCANE_REGISTER_MODULE_FEM(FemModuleElasticityDG);

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
