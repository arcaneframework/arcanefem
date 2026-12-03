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

  m_nb_dof_per_cell = (m_dimension + 1) * m_dimension; // 2D 6, 3D 12
  m_dofs_on_cells.initialize(mesh(), m_nb_dof_per_cell);
  m_dof_family = m_dofs_on_cells.dofFamily();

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

  if (m_assemble_linear_system) {
    _initializeLinearSystem();
    _assembleLinearSystem();
  }
  if (m_solve_linear_system) {
    _solve();
    _updateVariables();
  }
  if (m_cross_validation) {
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
    m_linear_system.initialize(subDomain(), acceleratorMng()->defaultRunner(), m_dof_family, "Solver", ls_format);
  }
  else {
    m_linear_system.initialize(subDomain(), acceleratorMng()->defaultRunner(), m_dof_family, "Solver");
  }

  // Set solver command line arguments for PETSc if applicable
  m_linear_system.setSolverCommandLineArguments(ArcaneFemFunctions::GeneralFunctions::getPetscFlagsFromCommandline(options()->petscFlags()));

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "initialize-linear-system", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Builds the sparsity pattern of the linear system matrix in CSR format.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_buildCsrSparsity()
{
  if (m_matrix_format != "CSR") {
    debug() << "[ArcaneFem-Info] Skipping _buildCsrSparsity() as matrix format is not CSR.";
    return;
  }

  info() << "[ArcaneFem-Info] Started module _buildCsrSparsity()";
  Real elapsedTime = platform::getRealTime();

  IndexedCellCellConnectivityView m_cell_cell_connectivity_view;
  {
    IItemFamily* cell_family = mesh()->cellFamily();
    auto* cn = new mesh::IncrementalItemConnectivity(cell_family, cell_family, "NeighbourCellCell");
    ENUMERATE_CELL (icell, allCells()) {
      Cell cell = *icell;
      cn->notifySourceItemAdded(cell);
      for (Face face : cell.faces()) {
        if (face.nbCell() != 2)
          continue;
        Cell opposite_cell = face.oppositeCell(cell);
        if (!opposite_cell.null())
          cn->addConnectedItem(cell, opposite_cell);
      }
    }
    m_cell_cell_connectivity_view = cn->connectivityView();
  }

  auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();
  CellInfoListView cells(mesh()->cellFamily());
  const Int32 nb_dof = m_dof_family->nbItem();
  Int32 nnz = 0;

  ENUMERATE_CELL (icell, allCells()) {
    Int32 nb_connected_cell = m_cell_cell_connectivity_view.nbCell(icell);
    nnz += m_nb_dof_per_cell * m_nb_dof_per_cell * (1 + nb_connected_cell);
  }

  RunQueue queue = subDomain()->acceleratorMng()->queue();

  NumArray<Int32, MDDim1> rows_index(queue.memoryResource());
  NumArray<Int32, MDDim1> columns(queue.memoryResource());
  rows_index.resize(nb_dof + 1);
  columns.resize(nnz);

  Int32 index = 0;
  Int32 column_index = 0;
  rows_index[0] = 0;
  ENUMERATE_CELL (icell, allCells()) {
    Cell cell = *icell;
    for (Int32 i = 0; i < m_nb_dof_per_cell; ++i) {
      for (Int32 j = 0; j < m_nb_dof_per_cell; ++j) {
        DoFLocalId column_dof = cell_dof.dofId(cell, j);
        columns[column_index++] = column_dof;
      }
      for (CellLocalId neighbor_cell_id : m_cell_cell_connectivity_view.cells(icell)) {
        Cell neighbor_cell = cells[neighbor_cell_id];
        for (Int32 j = 0; j < m_nb_dof_per_cell; ++j) {
          DoFLocalId column_dof = cell_dof.dofId(neighbor_cell, j);
          columns[column_index++] = column_dof;
        }
      }
      rows_index[++index] = column_index;
    }
  }
  m_csr_matrix.initialize(m_dof_family, std::move(rows_index), std::move(columns), queue);

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "build-csr-sparsity", elapsedTime);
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

  _buildCsrSparsity();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "assemble-linear-system", elapsedTime);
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
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "solve-linear-system", elapsedTime);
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
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "update-variables", elapsedTime);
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
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "validate-results", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

ARCANE_REGISTER_MODULE_FEM(FemModuleElasticityDG);

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
