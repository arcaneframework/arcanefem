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

#include "DgFaceAssembly.h"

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

  // get bodyforce vector
  const UniqueArray<String> f_string = options()->f();
  info() << "[ArcaneFem-Info] Applying Bodyforce " << f_string;
  for (Int32 i = 0; i < f_string.size(); ++i) {
    m_body_force[i] = 0.0;
    if (f_string[i] != "NULL") {
      m_apply_body_force = true;
      m_body_force[i] = std::stod(f_string[i].localstr());
    }
  }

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
 * @brief Assembles the cell contributions to the linear system for the FEM simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_assembleCells()
{
  if (m_dimension != 2)
    ARCANE_FATAL("DG elasticity cell assembly currently requires a 2D mesh.");

  auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();
  VariableDoFReal& rhs_values = m_linear_system.rhsVariable();
  rhs_values.fill(0.0);

  UniqueArray<QuadraturePoint> quadrature;

  // Try with FixedArray or NumMatrix ?
  const Real stiffness[4][4] = {
    { lambda + 2.0 * mu, 0.0, 0.0, lambda },
    { 0.0, mu, mu, 0.0 },
    { 0.0, mu, mu, 0.0 },
    { lambda, 0.0, 0.0, lambda + 2.0 * mu }
  };

  ENUMERATE_ (Cell, icell, allCells()) {
    Cell cell = *icell;
    Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell, m_node_coord);
    ArcaneFemFunctions::DgQuadrature::computeCellQuadrature2D(cell, m_node_coord, quadrature);
    Real measure = 0.0;

    for (const auto& qp : quadrature) {
      measure += qp.weight;

      // Apply body force if specified in the options 2D only
      if (m_apply_body_force) {
        Real3 relative = qp.point - centroid;
        Real phi[3] = { 1.0, relative.x, relative.y };

        for (Int32 i = 0; i < 3; ++i) {
          rhs_values[cell_dof.dofId(cell, 2 * i)] += m_body_force[0] * phi[i] * qp.weight;
          rhs_values[cell_dof.dofId(cell, 2 * i + 1)] += m_body_force[1] * phi[i] * qp.weight;
        }
      }
    }

    // Cell stiffness contribution: (sigma(u), grad(v))_K.
    for (Int32 i = 0; i < 4; ++i) {
      DoFLocalId row = cell_dof.dofId(cell, i + 2);

      for (Int32 j = 0; j < 4; ++j) {
        const Real value = measure * stiffness[i][j];

        if (value == 0.0)
          continue;

        const DoFLocalId column = cell_dof.dofId(cell, j + 2);

        if (m_matrix_format == "CSR")
          m_csr_matrix.matrixAddValue(row, column, value);
        else
          m_linear_system.matrixAddValue(row, column, value);
      }
    }
  }
}

void FemModuleElasticityDG::
_assembleInteriorFaces()
{
  auto dofs = m_dofs_on_cells.cellDoFConnectivityView();
  UniqueArray<QuadraturePoint> quadrature;

  ENUMERATE_FACE (iface, allFaces()) {
    Face face = *iface;

    if (face.nbCell() != 2)
      continue;

    const Cell cells[] = { face.cell(0), face.cell(1) };

    if (!cells[0].isOwn() && !cells[1].isOwn())
      continue;

    const Real measure = _faceQuadrature(face, quadrature);
    const Real3 normal = ArcaneFemFunctions::MeshOperation::computeOutwardUnitNormalEdge2D(face, cells[0], m_node_coord);

    const auto traction = _basisTractions2D(normal);
    const Real penalty = _facePenalty(measure, cells[0], cells[1]);

    // Cache DoF local IDs.
    DoFLocalId cell_dofs[2][6];
    for (Int32 s = 0; s < 2; ++s)
      for (Int32 i = 0; i < 6; ++i)
        cell_dofs[s][i] = dofs.dofId(cells[s], i);
    
    const Real3 centroid0 = ArcaneFemFunctions::MeshOperation::computeCentroid(cells[0], m_node_coord);
    const Real3 centroid1 = ArcaneFemFunctions::MeshOperation::computeCentroid(cells[1], m_node_coord);

    // Both sides use the same normal and jump v_0 - v_1.
    for (const auto& qp : quadrature) {
      const Real3 r0 = qp.point - centroid0;
      const Real3 r1 = qp.point - centroid1;

      const Real jumps[2][3] = {
        {  1.0,  r0.x,  r0.y },
        { -1.0, -r1.x, -r1.y }
      };

      for (Int32 row_side = 0; row_side < 2; ++row_side) {
        if (!cells[row_side].isOwn())
          continue;

        for (Int32 col_side = 0; col_side < 2; ++col_side) {
          for (Int32 i = 0; i < 6; ++i) {
            const Int32 a = i % 2;
            const Real test = jumps[row_side][i / 2];
            const DoFLocalId row = cell_dofs[row_side][i];

            for (Int32 j = 0; j < 6; ++j) {
              const Int32 b = j % 2;
              const Real trial = jumps[col_side][j / 2];

              // Penalty term.
              Real value = (a == b) ? penalty * test * trial : 0.0;

              // Consistency and symmetry terms.
              value -= 0.5 * (test * traction(j, a) + trial * traction(i, b));
              const Real contribution = qp.weight * value;

              if (contribution == 0.0)
                continue;

              const DoFLocalId column = cell_dofs[col_side][j];

              if (m_matrix_format == "CSR")
                m_csr_matrix.matrixAddValue(row, column, contribution);
              else
                m_linear_system.matrixAddValue(row, column, contribution);
            }
          }
        }
      }
    }
  }
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Assembles the boundary face contributions to the linear system for the FEM simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModuleElasticityDG::
_assembleBoundaryFaces()
{
  auto* bc = options()->boundaryConditions();
  if (!bc)
    return;

  auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();
  auto& rhs_values = m_linear_system.rhsVariable();
  UniqueArray<QuadraturePoint> quadrature;

  // Dirichlet boundary conditions (Nitsche method).
  for (auto* condition : bc->dirichletBoundaryConditions()) {
    const auto displacement_string = condition->getValue();

    Real3 displacement{};
    bool has_displacement[2] = {};

    for (Int32 d = 0; d < math::min(2, displacement_string.size()); ++d) {
      if (displacement_string[d] != "NULL") {
        displacement[d] = std::stod(displacement_string[d].localstr());
        has_displacement[d] = true;
      }
    }

    if (!has_displacement[0] && !has_displacement[1])
      continue;

    ENUMERATE_FACE (iface, condition->getSurface()) {
      Face face = *iface;
      Cell cell = face.cell(0);

      if (!cell.isOwn())
        continue;

      const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell, m_node_coord);
      const Real measure = _faceQuadrature(face, quadrature);
      const Real penalty = _facePenalty(measure, cell, Cell());
      const Real3 normal = ArcaneFemFunctions::MeshOperation::computeOutwardUnitNormalEdge2D(face, cell, m_node_coord);
      const auto traction = _basisTractions2D(normal);

      DoFLocalId cell_dofs[6];
      for (Int32 i = 0; i < 6; ++i)
        cell_dofs[i] = cell_dof.dofId(cell, i);

      constexpr Int32 component[6] = { 0, 1, 0, 1, 0, 1 };

      const Real dx = has_displacement[0] ? 1.0 : 0.0;
      const Real dy = has_displacement[1] ? 1.0 : 0.0;

      for (const auto& qp : quadrature) {
        const Real3 relative = qp.point - centroid;

        const Real phi[6] = {
          dx, dy,
          dx * relative.x, dy * relative.x,
          dx * relative.y, dy * relative.y
        };

        for (Int32 i = 0; i < 6; ++i) {
          const Int32 a = component[i];
          const DoFLocalId row = cell_dofs[i];
          const Real test = phi[i];

          // Dirichlet RHS contribution.
          rhs_values[row] += qp.weight * (penalty * test * displacement[a] - traction(i, 0) * displacement.x - traction(i, 1) * displacement.y);

          // Dirichlet matrix contribution.
          for (Int32 j = 0; j < 6; ++j) {
            const Int32 b = component[j];
            const Real trial = phi[j];

            Real value = (a == b) ? penalty * test * trial : 0.0;
            value -= test * traction(j, a) + trial * traction(i, b);

            const Real contribution = qp.weight * value;

            if (contribution == 0.0)
              continue;

            const DoFLocalId column = cell_dofs[j];

            if (m_matrix_format == "CSR")
              m_csr_matrix.matrixAddValue(row, column, contribution);
            else
              m_linear_system.matrixAddValue(row, column, contribution);
          }
        }
      }
    }
  }

  // Neumann boundary conditions (prescribed traction).
  for (auto* condition : bc->tractionBoundaryConditions()) {
    if (!condition->getTractionInputFile().empty())
      ARCANE_FATAL("Elasticity DG requires a constant traction value");

    const auto traction_string = condition->getValue();

    Real3 traction{};

    for (Int32 d = 0; d < math::min(2, traction_string.size()); ++d) {
      if (traction_string[d] != "NULL")
        traction[d] = std::stod(traction_string[d].localstr());
    }

    if (traction.x == 0.0 && traction.y == 0.0)
      continue;

    ENUMERATE_FACE (iface, condition->getSurface()) {
      Face face = *iface;
      Cell cell = face.cell(0);

      if (!cell.isOwn())
        continue;

      const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell, m_node_coord);

      _faceQuadrature(face, quadrature);

      DoFLocalId cell_dofs[6];
      for (Int32 i = 0; i < 6; ++i)
        cell_dofs[i] = cell_dof.dofId(cell, i);

      for (const auto& qp : quadrature) {
        const Real3 relative = qp.point - centroid;
        const Real phi[3] = { 1.0, relative.x, relative.y };

        for (Int32 i = 0; i < 3; ++i) {
          rhs_values[cell_dofs[2 * i]] +=
              traction.x * phi[i] * qp.weight;

          rhs_values[cell_dofs[2 * i + 1]] +=
              traction.y * phi[i] * qp.weight;
        }
      }
    }
  }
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
  _assembleCells();
  _assembleInteriorFaces();
  _assembleBoundaryFaces();

  if (m_matrix_format == "CSR")
   m_csr_matrix.translateToLinearSystem(m_linear_system, *subDomain()->acceleratorMng()->defaultQueue());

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

  m_linear_system.applyLinearSystemTransformationAndSolve();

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

  auto& solution = m_linear_system.solutionVariable();
  solution.synchronize();

  auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();

  ENUMERATE_NODE (inode, mesh()->ownNodes()) {
    Node node = *inode;
    Real3 displacement{};

    const Real3 node_position = m_node_coord[node];

    for (Cell cell : node.cells()) {
      const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell, m_node_coord);
      const Real3 relative = node_position - centroid;

      displacement.x += solution[cell_dof.dofId(cell, 0)]
                      + solution[cell_dof.dofId(cell, 2)] * relative.x
                      + solution[cell_dof.dofId(cell, 4)] * relative.y;

      displacement.y += solution[cell_dof.dofId(cell, 1)]
                      + solution[cell_dof.dofId(cell, 3)] * relative.x
                      + solution[cell_dof.dofId(cell, 5)] * relative.y;
    }

    m_U[node] = displacement / static_cast<Real>(node.nbCell());
  }

  m_U.synchronize();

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

  ENUMERATE_ (Node, inode, allNodes()) {
    Node node = *inode;
    info() << "u[" << node.uniqueId() << "] = (" << m_U[node].x << ", " << m_U[node].y << ", " << m_U[node].z << ")";
  }

  String filename = options()->solutionComparisonFile();

  checkNodeResultFile(traceMng(), filename, m_U, options()->resultEpsilon(), 1.0e-5);

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "result-validation", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

ARCANE_REGISTER_MODULE_FEM(FemModuleElasticityDG);

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
