// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* FemModule.cc                                                (C) 2022-2026 */
/*                                                                           */
/* Poisson solver module of ArcaneFEM.                                       */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include "FemModule.h"

#include <arcane/accelerator/NumArrayViews.h>
#include <arcane/accelerator/RunCommandEnumerate.h>
#include <arcane/accelerator/Scan.h>
#include <arcane/core/UnstructuredMeshConnectivity.h>

namespace
{
constexpr Real3 basis_gradients[4] = {
  { 0.0, 0.0, 0.0 },
  { 1.0, 0.0, 0.0 },
  { 0.0, 1.0, 0.0 },
  { 0.0, 0.0, 1.0 }
};
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Initializes the FemModulePoisson at the start of the simulation.
 *
 * This method is run at the beginning of simulation and performs the
 * following tasks:
 *  1. Initializes the DoF connectivity for scalar P1 DG elements.
 *  2. Reads configuration options for matrix format, assembly, solving, 
 *     and validation.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
startInit()
{
  info() << "[ArcaneFem-Info] Started module startInit()";
  Real elapsedTime = platform::getRealTime();

  m_dimension = mesh()->dimension();
  if (m_dimension == 2) {
    m_compute_dg_penalty_length = &ArcaneFemFunctions::MeshOperation::computeDGPenaltyLength2D;
    m_compute_face_normal = &ArcaneFemFunctions::MeshOperation::computeUnitNormalPolygonEdge2D;
    m_compute_face_quadrature = &ArcaneFemFunctions::DgQuadrature::computeFaceQuadrature2D;
  }
  else if (m_dimension == 3) {
    m_compute_dg_penalty_length = &ArcaneFemFunctions::MeshOperation::computeDGPenaltyLength3D;
    m_compute_face_normal = &ArcaneFemFunctions::MeshOperation::computeUnitNormalPolygon3D;
    m_compute_face_quadrature = &ArcaneFemFunctions::DgQuadrature::computeFaceQuadrature3D;
  }

  m_nb_dof_per_cell = m_dimension + 1;
  m_dofs_on_cells.initialize(mesh(), m_nb_dof_per_cell);
  m_dof_family = m_dofs_on_cells.dofFamily();

  m_matrix_format = options()->matrixFormat();
  m_assemble_linear_system = options()->assembleLinearSystem();
  m_solve_linear_system = options()->solveLinearSystem();
  m_cross_validation = options()->hasSolutionComparisonFile();
  m_petsc_flags = options()->petscFlags();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "initialize", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Performs the main computation for the FemModulePoisson.
 *
 * This method:
 *   1. Stops the time loop after 1 iteration since the equation is steady state.
 *   2. Resets, configures, and initializes the linear system.
 *   3. Executes the stationary solve.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
compute()
{
  info() << "[ArcaneFem-Info] Started module compute()";
  Real elapsedTime = platform::getRealTime();

  // Stop code after computations
  if (m_global_iteration() > 0)
    subDomain()->timeLoopMng()->stopComputeLoop(true);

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

  if (m_petsc_flags != NULL) {
    CommandLineArguments args = ArcaneFemFunctions::GeneralFunctions::getPetscFlagsFromCommandline(m_petsc_flags);
    m_linear_system.setSolverCommandLineArguments(args);
  }

  _doStationarySolve();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "compute", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Performs a stationary solve for the FEM system.
 *
 * This method follows a sequence of steps to solve FEM system:
 *
 *   1. _getMaterialParameters()     Retrieves material parameters via
 *   2. _assembleLinearSystem()      Assembles the FEM  matrix A RHS vector b
 *   3. _solve()                     Solves for solution vector u = A^-1*b
 *   4. _updateVariables()           Updates FEM variables u = x
 *   5. _validateResults()           Regression test
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_doStationarySolve()
{
  _getMaterialParameters();

  if (m_assemble_linear_system) {
    _assembleLinearSystem();
  }

  if (m_solve_linear_system) {
    _solve();
    _updateVariables();
  }

  if (m_cross_validation) {
    _validateResults();
  }
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Retrieves and sets the material parameters for the simulation.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_getMaterialParameters()
{
  info() << "[ArcaneFem-Info] Started module _getMaterialParameters()";
  Real elapsedTime = platform::getRealTime();

  f = options()->f();
  m_penalty = options()->penalty();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "get-material-params", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Builds the CSR sparsity pattern for the DG matrix.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_buildCsrSparsity()
{
  if (m_matrix_format != "CSR") {
    debug() << "[ArcaneFem-Info] Skipping _buildCsrSparsity() as matrix format is not CSR.";
    return;
  }

  info() << "[ArcaneFem-Info] Started module _buildCsrSparsity()";
  Real elapsedTime = platform::getRealTime();

  const UnstructuredMeshConnectivityView connectivity(mesh());
  const auto cell_face = connectivity.cellFace();
  const auto face_cell = connectivity.faceCell();
  const auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();
  const Int32 nb_dof_per_cell = m_nb_dof_per_cell;
  const Int32 nb_dof = m_dof_family->nbItem();

  RunQueue queue = subDomain()->acceleratorMng()->queue();
  NumArray<Int32, MDDim1> row_sizes(queue.memoryResource());
  NumArray<Int32, MDDim1> rows_index(queue.memoryResource());
  row_sizes.resize(nb_dof + 1);
  rows_index.resize(nb_dof + 1);

  // Compute the number of non-zero entries for each row in the CSR matrix
  row_sizes[nb_dof] = 0;
  {
    auto command = makeCommand(queue);
    auto out_row_sizes = Accelerator::viewOut(command, row_sizes);
    command << RUNCOMMAND_ENUMERATE(CellLocalId, cell_id, allCells())
    {
      Int32 nb_cell_blocks = 1;
      for (FaceLocalId face_id : cell_face.faceIds(cell_id)) {
        if (face_cell.nbCell(face_id) != 2)
          continue;

        const CellLocalId first_cell = face_cell.cellId(face_id, 0);
        const CellLocalId neighbor = first_cell == cell_id ? face_cell.cellId(face_id, 1) : first_cell;
        if (!neighbor.isNull())
          ++nb_cell_blocks;
      }
      for (DoFLocalId row : cell_dof.dofIds(cell_id))
        out_row_sizes[row] = nb_cell_blocks * nb_dof_per_cell;
    };
  }

  // Perform an exclusive scan to compute the starting index for each row in the CSR matrix
  Accelerator::Scanner<Int32> scanner;
  scanner.exclusiveSum(&queue, row_sizes.to1DSmallSpan(), rows_index.to1DSmallSpan());
  queue.barrier();

  // Allocate memory for the column indices of the CSR matrix
  NumArray<Int32, MDDim1> columns(queue.memoryResource());
  columns.resize(rows_index[nb_dof]);
  {
    auto command = makeCommand(queue);
    auto in_rows_index = Accelerator::viewIn(command, rows_index);
    auto out_columns = Accelerator::viewOut(command, columns);
    command << RUNCOMMAND_ENUMERATE(CellLocalId, cell_id, allCells())
    {
      const auto cell_dofs = cell_dof.dofIds(cell_id);
      for (DoFLocalId row : cell_dofs) {
        Int32 column_index = in_rows_index[row];
        for (DoFLocalId column : cell_dofs)
          out_columns[column_index++] = column;
      }

      Int32 block_offset = nb_dof_per_cell;
      for (FaceLocalId face_id : cell_face.faceIds(cell_id)) {
        if (face_cell.nbCell(face_id) != 2)
          continue;

        const CellLocalId first_cell = face_cell.cellId(face_id, 0);
        const CellLocalId neighbor = first_cell == cell_id ? face_cell.cellId(face_id, 1) : first_cell;
        if (neighbor.isNull())
          continue;

        const auto neighbor_dofs = cell_dof.dofIds(neighbor);
        for (DoFLocalId row : cell_dofs) {
          Int32 column_index = in_rows_index[row] + block_offset;
          for (DoFLocalId column : neighbor_dofs)
            out_columns[column_index++] = column;
        }
        block_offset += nb_dof_per_cell;
      }
    };
  }
  queue.barrier();

  // Initialize the CSR matrix with the computed sparsity pattern
  m_csr_matrix.initialize(m_dof_family, std::move(rows_index), std::move(columns), queue);

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "build-csr-sparsity", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Assembles the volume contributions to the matrix and RHS.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_assembleCells()
{
  auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();
  auto& rhs_values = m_linear_system.rhsVariable();
  UniqueArray<QuadraturePoint> quadrature;

  // Volume terms: (∇v, ∇u)_K and (v,f)_K.
  ENUMERATE_ (Cell, icell, ownCells()) {
    Cell cell = *icell;
    Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell.nodeIds(), m_node_coord.asArray());
    if (m_dimension == 2) {
      quadrature.clear();
      const auto qp = ArcaneFemFunctions::DgQuadrature::computeCellQuadrature2D(cell.nodeIds(), m_node_coord.asArray());
      if (qp.weight != 0.0)
        quadrature.add(qp);
    }
    else {
      ArcaneFemFunctions::DgQuadrature::computeCellQuadrature3D(cell, m_node_coord, quadrature);
    }
    Real measure = 0.0;

    for (const QuadraturePoint& qp : quadrature) {
      measure += qp.weight;
      Real3 relative = qp.point - centroid;
      Real phi[4] = { 1.0, relative.x, relative.y, relative.z };
      for (Int32 i = 0; i < m_nb_dof_per_cell; ++i)
        rhs_values[cell_dof.dofId(cell, i)] += f * phi[i] * qp.weight;
    }

    for (Int32 i = 0; i < m_nb_dof_per_cell; ++i) {
      for (Int32 j = 0; j < m_nb_dof_per_cell; ++j) {
        Real stiff = math::dot(basis_gradients[i], basis_gradients[j]) * measure;
        _addMatrixValue(cell_dof.dofId(cell, i), cell_dof.dofId(cell, j), stiff);
      }
    }
  }
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Assembles the interior-face SIPG terms.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_assembleInteriorFaces()
{
  auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();
  UniqueArray<QuadraturePoint> quadrature;

  ENUMERATE_ (Face, iface, allFaces()) {
    Face face = *iface;
    if (face.nbCell() != 2)
      continue;

    Cell cell_i = face.backCell();
    Cell cell_j = face.frontCell();
    const bool own_i = cell_i.isOwn();
    const bool own_j = cell_j.isOwn();
    if (!own_i && !own_j)
      continue;

    Real3 center_i = ArcaneFemFunctions::MeshOperation::computeCentroid(cell_i.nodeIds(), m_node_coord.asArray());
    Real3 center_j = ArcaneFemFunctions::MeshOperation::computeCentroid(cell_j.nodeIds(), m_node_coord.asArray());
    Real3 normal = m_compute_face_normal(face, m_node_coord);
    Real grad_n[4];
    for (Int32 i = 0; i < m_nb_dof_per_cell; ++i)
      grad_n[i] = math::dot(basis_gradients[i], normal);

    Real h_i = m_compute_dg_penalty_length(cell_i, face, m_node_coord);
    Real h_j = m_compute_dg_penalty_length(cell_j, face, m_node_coord);
    Real sigma = m_penalty / math::min(h_i, h_j);

    m_compute_face_quadrature(face, m_node_coord, quadrature);
    for (const QuadraturePoint& qp : quadrature) {
      Real3 relative_i = qp.point - center_i;
      Real3 relative_j = qp.point - center_j;
      Real phi_i[4] = { 1.0, relative_i.x, relative_i.y, relative_i.z };
      Real phi_j[4] = { 1.0, relative_j.x, relative_j.y, relative_j.z };

      for (Int32 i = 0; i < m_nb_dof_per_cell; ++i) {
        for (Int32 j = 0; j < m_nb_dof_per_cell; ++j) {
          DoFLocalId row_i = cell_dof.dofId(cell_i, i);
          DoFLocalId row_j = cell_dof.dofId(cell_j, i);
          DoFLocalId column_i = cell_dof.dofId(cell_i, j);
          DoFLocalId column_j = cell_dof.dofId(cell_j, j);
          Real weight = qp.weight;

          // - <[[v]], {∇u·n}> = - <v_i - v_j, 0.5(∇u_i·n + ∇u_j·n)>
          // - <{∇v·n}, [[u]]> = - <0.5(∇v_i·n + ∇v_j·n), u_i - u_j>
          // + <σ[[v]], [[u]]> = <σ(v_i - v_j), u_i - u_j>
          if (own_i) {
            _addMatrixValue(row_i, column_i, weight * (
              -0.5 * phi_i[i] * grad_n[j] - 0.5 * grad_n[i] * phi_i[j]
              + sigma * phi_i[i] * phi_i[j]));
            _addMatrixValue(row_i, column_j, weight * (
              -0.5 * phi_i[i] * grad_n[j] + 0.5 * grad_n[i] * phi_j[j]
              - sigma * phi_i[i] * phi_j[j]));
          }
          if (own_j) {
            _addMatrixValue(row_j, column_i, weight * (
              0.5 * phi_j[i] * grad_n[j] - 0.5 * grad_n[i] * phi_i[j]
              - sigma * phi_j[i] * phi_i[j]));
            _addMatrixValue(row_j, column_j, weight * (
              0.5 * phi_j[i] * grad_n[j] + 0.5 * grad_n[i] * phi_j[j]
              + sigma * phi_j[i] * phi_j[j]));
          }
        }
      }
    }
  }
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Assembles Dirichlet and Neumann boundary contributions.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_assembleBoundaryFaces()
{
  auto* bc = options()->boundaryConditions();
  if (!bc)
    return;

  auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();
  auto& rhs_values = m_linear_system.rhsVariable();
  UniqueArray<QuadraturePoint> quadrature;

  // Loop over Dirichlet BCs and apply them as penalty terms in SIPG
  for (BC::IDirichletBoundaryCondition* bs : bc->dirichletBoundaryConditions()) {
    FaceGroup face_group = bs->getSurface();

    // Retrieve the Dirichlet value and convert to Real
    const StringConstArrayView value = bs->getValue();
    Real g = 0.0;
    if (builtInGetValue(g, value[0]))
      ARCANE_FATAL("Can not convert '{0}' to real", value[0]);

    ENUMERATE_ (Face, iface, face_group) {
      Face face = *iface;
      Cell cell = face.boundaryCell();

      if (!cell.isOwn())
        continue;
      Real3 center = ArcaneFemFunctions::MeshOperation::computeCentroid(cell.nodeIds(), m_node_coord.asArray());
      Real3 normal = m_compute_face_normal(face, m_node_coord);
      if (cell == face.frontCell())
        normal = -normal;
      Real grad_n[4];
      for (Int32 i = 0; i < m_nb_dof_per_cell; ++i)
        grad_n[i] = math::dot(basis_gradients[i], normal);

      Real h = m_compute_dg_penalty_length(cell, face, m_node_coord);
      Real sigma = m_penalty / h;

      m_compute_face_quadrature(face, m_node_coord, quadrature);
      for (const QuadraturePoint& qp : quadrature) {
        Real3 relative = qp.point - center;
        Real phi[4] = { 1.0, relative.x, relative.y, relative.z };
        for (Int32 i = 0; i < m_nb_dof_per_cell; ++i) {
          DoFLocalId row = cell_dof.dofId(cell, i);
          for (Int32 j = 0; j < m_nb_dof_per_cell; ++j) {
            DoFLocalId column = cell_dof.dofId(cell, j);
            _addMatrixValue(row, column, qp.weight * (
              -phi[i] * grad_n[j] - grad_n[i] * phi[j] + sigma * phi[i] * phi[j]));
          }
          rhs_values[row] += qp.weight * (-grad_n[i] * g + sigma * phi[i] * g);
        }
      }
    }
  }

  for (BC::INeumannBoundaryCondition* bs : bc->neumannBoundaryConditions()) {
    FaceGroup face_group = bs->getSurface();

    // Retrieve the Neumann value and convert to Real
    const StringConstArrayView value = bs->getValue();
    Real g = 0.0;
    if (builtInGetValue(g, value[0]))
      ARCANE_FATAL("Can not convert '{0}' to real", value[0]);

    ENUMERATE_ (Face, iface, face_group) {
      Face face = *iface;
      Cell cell = face.boundaryCell();

      if (!cell.isOwn())
        continue;
      Real3 center = ArcaneFemFunctions::MeshOperation::computeCentroid(cell.nodeIds(), m_node_coord.asArray());

      m_compute_face_quadrature(face, m_node_coord, quadrature);
      for (const QuadraturePoint& qp : quadrature) {
        Real3 relative = qp.point - center;
        Real phi[4] = { 1.0, relative.x, relative.y, relative.z };
        for (Int32 i = 0; i < m_nb_dof_per_cell; ++i)
          rhs_values[cell_dof.dofId(cell, i)] += phi[i] * g * qp.weight;
      }
    }
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_addMatrixValue(DoFLocalId row, DoFLocalId column, Real value)
{
  if (m_matrix_format == "CSR")
    m_csr_matrix.matrixAddValue(row, column, value);
  else
    m_linear_system.matrixAddValue(row, column, value);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Assembles the DG Poisson linear system.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_assembleLinearSystem()
{
  info() << "[ArcaneFem-Info] Started module _assembleLinearSystem()";
  Real elapsedTime = platform::getRealTime();

  m_linear_system.rhsVariable().fill(0.0);
  _buildCsrSparsity();
  _assembleCells();
  _assembleInteriorFaces();
  _assembleBoundaryFaces();

  if (m_matrix_format == "CSR") {
    RunQueue* queue = subDomain()->acceleratorMng()->defaultQueue();
    m_csr_matrix.translateToLinearSystem(m_linear_system, *queue);
  }

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "lhs-matrix-assembly", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Solves the linear system.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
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
 * @brief Update the FEM variables.
 *
 * This method performs the following actions:
 *   1. Fetches values of solution from solved linear system to FEM variables.
 *   2. Performs synchronize of FEM variables across subdomains.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_updateVariables()
{
  info() << "[ArcaneFem-Info] Started module _updateVariables()";
  Real elapsedTime = platform::getRealTime();

  {
    // For DG, interpolate cell-based solution to node-based P1 field for visualization
    VariableDoFReal& dof_u(m_linear_system.solutionVariable());
    auto cell_dof = m_dofs_on_cells.cellDoFConnectivityView();

    dof_u.synchronize(); // Ensure solution is up to date across subdomains before interpolation
    m_u.fill(0.0);

    ENUMERATE_ (Cell, icell, allCells()) {
      Cell cell = *icell;
      Real3 centroid =  ArcaneFemFunctions::MeshOperation::computeCentroid(cell.nodeIds(), m_node_coord.asArray());

      Real coefficients[4] = {};
      for (Int32 i = 0; i < m_nb_dof_per_cell; ++i)
        coefficients[i] = dof_u[cell_dof.dofId(cell, i)];

      // Evaluate solution at each node of this cell
      for (Node node : cell.nodes()) {
        Real3 relative = m_node_coord[node] - centroid;
        Real u_value = coefficients[0];
        for (Int32 d = 0; d < m_dimension; ++d)
          u_value += coefficients[d + 1] * relative[d];

        m_u[node] += u_value / node.nbCell(); // Average contributions from all cells sharing this node
      }
    }
  }

  m_u.synchronize();

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"update-variables", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Validates and prints the results of the FEM computation.
 *
 * This method performs the following actions:
 *   1. Prints the computed values for each node.
 *   2. Retrieves the filename for the result file from options.
 *   3. If a filename is provided, checks the computed results against result file.
 *
 * @note The result comparison uses a tolerance of 1.0e-4.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_validateResults()
{
  info() << "[ArcaneFem-Info] Started module _validateResults()";
  Real elapsedTime = platform::getRealTime();

  ENUMERATE_ (Node, inode, allNodes()) {
    Node node = *inode;
    info() << "u[" << node.uniqueId() << "] = " << m_u[node];
  }

  String filename = options()->solutionComparisonFile();

  checkNodeResultFile(traceMng(), filename, m_u, 1.0e-4);

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"result-validation", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

ARCANE_REGISTER_MODULE_FEM(FemModulePoisson);

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
