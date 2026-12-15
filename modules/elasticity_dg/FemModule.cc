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

#include <arcane/accelerator/NumArrayViews.h>
#include <arcane/accelerator/RunCommandEnumerate.h>
#include <arcane/accelerator/Scan.h>
#include <arcane/accelerator/VariableViews.h>
#include <arcane/core/UnstructuredMeshConnectivity.h>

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
 * @brief Builds the sparsity pattern of the DG matrix in CSR format.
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

  // Todo: Imlement with simple constructor after Arcane update.
  RealMatrix<4, 4> stiffness;
  stiffness.setRow(0, { lambda + 2.0 * mu, 0.0, 0.0, lambda });
  stiffness.setRow(1, { 0.0, mu, mu, 0.0 });
  stiffness.setRow(2, { 0.0, mu, mu, 0.0 });
  stiffness.setRow(3, { lambda, 0.0, 0.0, lambda + 2.0 * mu });

  if (m_matrix_format == "CSR") {
    RunQueue queue = subDomain()->acceleratorMng()->queue();
    const UnstructuredMeshConnectivityView connectivity(mesh());
    const auto cell_node = connectivity.cellNode();
    const auto rows_index = m_csr_matrix.rowsIndex();
    const auto matrix_values = m_csr_matrix.values();
    const bool apply_body_force = m_apply_body_force;
    const Real3 body_force = m_body_force;

    auto command = makeCommand(queue);
    const auto node_coord = Accelerator::viewIn(command, m_node_coord);
    const auto rhs = Accelerator::viewInOut(command, rhs_values);
    command << RUNCOMMAND_ENUMERATE(CellLocalId, cell_id, ownCells())
    {
      const auto nodes = cell_node.nodeIds(cell_id);
      const auto dofs = cell_dof.dofIds(cell_id);

      const auto qp = ArcaneFemFunctions::DgQuadrature::computeCellQuadrature2D(nodes, node_coord);
      if (qp.weight == 0.0)
        return;

      // Apply body force if specified in the options 2D only
      if (apply_body_force) {
        const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(nodes, node_coord);
        const Real3 relative = qp.point - centroid;
        const Real phi[3] = { 1.0, relative.x, relative.y };
        for (Int32 i = 0; i < 3; ++i) {
          rhs[dofs[2 * i]] += body_force.x * phi[i] * qp.weight;
          rhs[dofs[2 * i + 1]] += body_force.y * phi[i] * qp.weight;
        }
      }

      // Cell stiffness contribution: (sigma(u), grad(v))_K.
      // The first CSR block contains this cell's DoFs in local order.
      // Each cell owns its rows, so no atomic updates are needed.
      for (Int32 i = 0; i < 4; ++i) {
        const Int32 block_begin = rows_index[dofs[i + 2]];
        for (Int32 j = 0; j < 4; ++j)
          matrix_values[block_begin + j + 2] += qp.weight * stiffness(i, j);
      }
    };
    queue.barrier();
    return;
  }

  const auto node_coord = m_node_coord.asArray();
  ENUMERATE_ (Cell, icell, ownCells()) {
    Cell cell = *icell;
    const auto nodes = cell.nodeIds();
    const auto qp = ArcaneFemFunctions::DgQuadrature::computeCellQuadrature2D(nodes, node_coord);
    if (qp.weight == 0.0)
      continue;

    if (m_apply_body_force) {
      const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(nodes, node_coord);
      const Real3 relative = qp.point - centroid;
      const Real phi[3] = { 1.0, relative.x, relative.y };

      for (Int32 i = 0; i < 3; ++i) {
        rhs_values[cell_dof.dofId(cell, 2 * i)] += m_body_force.x * phi[i] * qp.weight;
        rhs_values[cell_dof.dofId(cell, 2 * i + 1)] += m_body_force.y * phi[i] * qp.weight;
      }
    }

    // Cell stiffness contribution: (sigma(u), grad(v))_K.
    for (Int32 i = 0; i < 4; ++i) {
      DoFLocalId row = cell_dof.dofId(cell, i + 2);

      for (Int32 j = 0; j < 4; ++j) {
        const Real value = qp.weight * stiffness(i, j);

        if (value == 0.0)
          continue;

        const DoFLocalId column = cell_dof.dofId(cell, j + 2);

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

    const Cell cells[] = { face.backCell(), face.frontCell() };

    if (!cells[0].isOwn() && !cells[1].isOwn())
      continue;

    const Real measure = _faceQuadrature(face, quadrature);
    const Real3 normal = ArcaneFemFunctions::MeshOperation::computeUnitNormalPolygonEdge2D(face, m_node_coord);

    const auto traction = _basisTractions2D(normal);
    const Real penalty = _facePenalty(measure, cells[0], cells[1]);

    // Cache DoF local IDs.
    DoFLocalId cell_dofs[2][6];
    for (Int32 s = 0; s < 2; ++s)
      for (Int32 i = 0; i < 6; ++i)
        cell_dofs[s][i] = dofs.dofId(cells[s], i);

    const Real3 centroid0 = ArcaneFemFunctions::MeshOperation::computeCentroid(cells[0].nodeIds(), m_node_coord.asArray());
    const Real3 centroid1 = ArcaneFemFunctions::MeshOperation::computeCentroid(cells[1].nodeIds(), m_node_coord.asArray());

    // Both sides use the same normal and jump v_0 - v_1.
    for (const auto& qp : quadrature) {
      const Real3 r0 = qp.point - centroid0;
      const Real3 r1 = qp.point - centroid1;

      const Real jumps[2][3] = {
        { 1.0, r0.x, r0.y },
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
      Cell cell = face.boundaryCell();

      if (!cell.isOwn())
        continue;

      const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell.nodeIds(), m_node_coord.asArray());
      const Real measure = _faceQuadrature(face, quadrature);
      const Real penalty = _facePenalty(measure, cell, Cell());
      const Real3 normal = ArcaneFemFunctions::MeshOperation::computeOutwardUnitNormalPolygonEdge2D(face, cell, m_node_coord);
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
      Cell cell = face.boundaryCell();

      if (!cell.isOwn())
        continue;

      const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell.nodeIds(), m_node_coord.asArray());

      _faceQuadrature(face, quadrature);

      DoFLocalId cell_dofs[6];
      for (Int32 i = 0; i < 6; ++i)
        cell_dofs[i] = cell_dof.dofId(cell, i);

      for (const auto& qp : quadrature) {
        const Real3 relative = qp.point - centroid;
        const Real phi[3] = { 1.0, relative.x, relative.y };

        for (Int32 i = 0; i < 3; ++i) {
          rhs_values[cell_dofs[2 * i]] += traction.x * phi[i] * qp.weight;
          rhs_values[cell_dofs[2 * i + 1]] += traction.y * phi[i] * qp.weight;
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
      const Real3 centroid = ArcaneFemFunctions::MeshOperation::computeCentroid(cell.nodeIds(), m_node_coord.asArray());
      const Real3 relative = node_position - centroid;

      displacement.x += solution[cell_dof.dofId(cell, 0)] + solution[cell_dof.dofId(cell, 2)] * relative.x + solution[cell_dof.dofId(cell, 4)] * relative.y;
      displacement.y += solution[cell_dof.dofId(cell, 1)] + solution[cell_dof.dofId(cell, 3)] * relative.x + solution[cell_dof.dofId(cell, 5)] * relative.y;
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
