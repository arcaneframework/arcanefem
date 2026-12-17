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

#include <arcane/utils/IProfilingService.h>

#include "FemModule.h"
#include "ElementMatrix.h"
#include "ElementMatrixHexQuad.h"

/*---------------------------------------------------------------------------*/
/**
 * @brief Initializes the FemModulePoisson at the start of the simulation.
 *
 * This method initializes degrees of freedom (DoFs) on nodes.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
startInit()
{
  info() << "[ArcaneFem-Info] Started module startInit()";
  Real elapsedTime = platform::getRealTime();

  m_dofs_on_nodes.initialize(mesh(), 1);
  m_dof_family = m_dofs_on_nodes.dofFamily();

  m_matrix_format = options()->matrixFormat();
  m_assemble_linear_system = options()->assembleLinearSystem();
  m_solve_linear_system = options()->solveLinearSystem();
  m_cross_validation = options()->hasSolutionComparisonFile();
  m_petsc_flags = options()->petscFlags();

  m_manufactured_solution_tolerance = options()->manufacturedSolutionTolerance();
  m_manufactured_solution_name = options()->manufacturedSolution();
  m_has_manufactured_solution = ManufacturedSolutions::isEnabled(m_manufactured_solution_name);

  // Check if the mesh is a quad or hex mesh by examining the number of nodes in the first cell
  UnstructuredMeshConnectivityView connectivity(mesh());
  const Int32 nb_node = connectivity.cellNode().nbNode(CellLocalId(0));

  if (mesh()->dimension() == 2) {
    m_is_quad4_mesh = (nb_node == 4);
    m_is_quad8_mesh = (nb_node == 8);
    m_is_quad9_mesh = (nb_node == 9);
  }
  else if (mesh()->dimension() == 3) {
    m_is_hexa8_mesh = (nb_node == 8);
    m_is_hexa20_mesh = (nb_node == 20);
    m_is_hexa27_mesh = (nb_node == 27);
  }

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"initialize", elapsedTime);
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

  String name = options()->linearSystem.serviceName();
  // At the moment some linear systems does not support using a specific matrix format
  bool is_change_format_supported = (name == "HypreLinearSystem") || (name == "PetscLinearSystem") || (name == "AlephLinearSystem") || (name == "AlinaLinearSystem");

  eLinearSystemMatrixFormat format = eLinearSystemMatrixFormat::DoK;
  if (is_change_format_supported && (m_matrix_format == "BSR" || m_matrix_format == "AF-BSR"))
    format = eLinearSystemMatrixFormat::Csr;

  info() << "[ArcaneFem-Info] Matrix format used " << m_matrix_format;
  m_linear_system.reset();
  m_linear_system.setLinearSystemFactory(options()->linearSystem());
  if (is_change_format_supported)
    m_linear_system.initialize(subDomain(), acceleratorMng()->defaultRunner(), m_dofs_on_nodes.dofFamily(), "Solver", format);
  else
    m_linear_system.initialize(subDomain(), acceleratorMng()->defaultRunner(), m_dofs_on_nodes.dofFamily(), "Solver");

  if (m_petsc_flags != NULL) {
    CommandLineArguments args = ArcaneFemFunctions::GeneralFunctions::getPetscFlagsFromCommandline(m_petsc_flags);
    m_linear_system.setSolverCommandLineArguments(args);
  }

  if (m_matrix_format == "BSR" || m_matrix_format == "AF-BSR") {
    bool use_csr_in_linear_system = is_change_format_supported || (name == "HypreLinearSystem");
    if (m_matrix_format == "BSR")
      m_bsr_format.initialize(mesh(), 1, use_csr_in_linear_system, 0);
    else
      m_bsr_format.initialize(mesh(), 1, use_csr_in_linear_system, 1);
    m_bsr_format.computeSparsity();
  }

  IProfilingService* ps = platform::getProfilingService();
  if (ps) {
    if (ps->isRunning())
      ps->stopProfiling();
    ps->startProfiling();
  }
  _doStationarySolve();
  if (ps)
    ps->stopProfiling();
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
 *   2. _assembleBilinearOperator()  Assembles the FEM  matrix A
 *   3. _assembleLinearOperator()    Assembles the FEM RHS vector b
 *   4. _solve()                     Solves for solution vector u = A^-1*b
 *   5. _updateVariables()           Updates FEM variables u = x
 *   6. _validateResults()           Regression test
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_doStationarySolve()
{
  _getMaterialParameters();

  if(m_assemble_linear_system){
    _assembleBilinearOperator();
    _assembleLinearOperator();
  }

  if(m_solve_linear_system){
    _solve();
    _updateVariables();
  }

  if(m_cross_validation){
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

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"get-material-params", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Assembles the FEM linear operator for the current simulation step.
 *
 * This method constructs the right-hand side (RHS) vector by calling then
 * appropriate assembly function based on the execution context:
 *  - CPU-exclusive execution: Calls _assembleLinearOperatorCpu().
 *  - CPU or GPU execution: Calls _assembleLinearOperatorGpu().
 *
 */
 /*---------------------------------------------------------------------------*/

void FemModulePoisson::_assembleLinearOperator()
{

  if (m_has_manufactured_solution) {
    _applyManufacturedSource();
    _applyManufacturedDirichlet();
    return;
  }

  if (options()->linearSystem.serviceName() == "HypreLinearSystem" ||
      options()->linearSystem.serviceName() == "PetscLinearSystem")
    _assembleLinearOperatorGpu();
  else
    _assembleLinearOperatorCpu();
}

/*---------------------------------------------------------------------------*/
/**
 * @brief FEM linear operator for the current simulation step.
 * GPU compatible with HypreDoFLinearSystem and PetscDoFLinearSystem.
 *
 * This method constructs the linear  system by  assembling the LHS matrix
 * and  RHS vector, applying various boundary conditions and source terms.
 *
 * Steps involved:
 *  1. The RHS vector is initialized to zero before applying any conditions.
 *  2. If source terms are specified, they are applied to the RHS vector.
 *  3. If Neumann BC are specified applied to the RHS.
 *  4. If Dirichlet BC/Point are specified apply to the LHS & RHS.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::_assembleLinearOperatorGpu()
{
  info() << "[ArcaneFem-Info] Started module _assembleLinearOperatorGpu()";
  Real elapsedTime = platform::getRealTime();

  auto& rhs_values(m_linear_system.rhsVariable());
  rhs_values.fill(0.0);

  // Because of Dirichlet (Penalty) implementation in Hypre.
  m_linear_system.getForcedInfo().fill(false);

  auto queue = subDomain()->acceleratorMng()->defaultQueue();
  auto mesh_ptr = mesh();

  if (options()->f.isPresent())
    FemUtils::Gpu::BoundaryConditions::applyConstantSourceToRhs(f, m_dofs_on_nodes, m_node_coord, rhs_values, mesh_ptr, queue);

  BC::IArcaneFemBC* bc = options()->boundaryConditions();
  if (bc) {
    for (BC::INeumannBoundaryCondition* bs : bc->neumannBoundaryConditions())
      FemUtils::Gpu::BoundaryConditions::applyNeumannToRhs(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh_ptr, queue);

    for (BC::IDirichletBoundaryCondition* bs : bc->dirichletBoundaryConditions())
      FemUtils::Gpu::BoundaryConditions::applyDirichletToLhsAndRhs(bs, m_dofs_on_nodes, m_linear_system, mesh_ptr, queue);

    for (BC::IDirichletPointCondition* bs : bc->dirichletPointConditions())
      FemUtils::Gpu::BoundaryConditions::applyPointDirichletToLhsAndRhs(bs, m_dofs_on_nodes, m_linear_system, mesh_ptr, queue);
  }

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "rhs-vector-assembly-gpu", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief FEM linear operator for the current simulation step.
 *
 * This method constructs the linear  system by  assembling the LHS matrix
 * and  RHS vector, applying various boundary conditions and source terms.
 *
 * Steps involved:
 *  1. The RHS vector is initialized to zero before applying any conditions.
 *  2. If source terms are specified, they are applied to the RHS vector.
 *  3. If Neumann BC are specified applied to the RHS.
 *  4. If Dirichlet BC/Point are specified apply to the LHS & RHS.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::_assembleLinearOperatorCpu()
{
  info() << "[ArcaneFem-Info] Started module _assembleLinearOperatorCpu()";
  Real elapsedTime = platform::getRealTime();

  VariableDoFReal& rhs_values(m_linear_system.rhsVariable()); // Temporary variable to keep values for the RHS
  rhs_values.fill(0.0);

  auto node_dof(m_dofs_on_nodes.nodeDoFConnectivityView());

  if (options()->f.isPresent())
    ArcaneFemFunctions::BoundaryConditions::applyConstantSourceToRhs(f, mesh(), node_dof, m_node_coord, rhs_values);

  BC::IArcaneFemBC* bc = options()->boundaryConditions();
  if (bc) {
    for (BC::INeumannBoundaryCondition* bs : bc->neumannBoundaryConditions())
      ArcaneFemFunctions::BoundaryConditions::applyNeumannToRhs(bs, mesh(), node_dof, m_node_coord, rhs_values);

    for (BC::IDirichletBoundaryCondition* bs : bc->dirichletBoundaryConditions())
      ArcaneFemFunctions::BoundaryConditions::applyDirichletToLhsAndRhs(bs, node_dof, m_linear_system, rhs_values);

    for (BC::IDirichletPointCondition* bs : bc->dirichletPointConditions())
      ArcaneFemFunctions::BoundaryConditions::applyPointDirichletToLhsAndRhs(bs, node_dof, m_linear_system, rhs_values);
  }

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "rhs-vector-assembly", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Calls the right function for LHS assembly given as mesh type.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_assembleBilinearOperator()
{
  info() << "[ArcaneFem-Info] Started module _assembleBilinearOperator()";
  Real elapsedTime = platform::getRealTime();
  IProfilingService* ps = platform::getProfilingService();
  if (ps) {
    if (ps->isRunning())
      ps->stopProfiling();
    ps->startProfiling();
  }
  bool use_fast_quad9 = options()->usePrecomputeAfBsr();
  if (use_fast_quad9 && m_is_quad9_mesh)
    info() << "Using PreCompute valeurs for AF_BSR for Quad9";
  if (m_matrix_format == "BSR") {
    UnstructuredMeshConnectivityView m_connectivity_view(mesh());
    auto cn_cv = m_connectivity_view.cellNode();
    auto queue = subDomain()->acceleratorMng()->defaultQueue();
    auto command = makeCommand(queue);
    auto in_node_coord = ax::viewIn(command, m_node_coord);

    if (mesh()->dimension() == 2) {
      if (m_is_quad8_mesh)
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixQuad8Gpu(cell_lid, cn_cv, in_node_coord); });
      else if (m_is_quad9_mesh)
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixQuad9Gpu(cell_lid, cn_cv, in_node_coord); });
      else if (m_is_quad4_mesh)
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixQuad4Gpu(cell_lid, cn_cv, in_node_coord); });
      else
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixTria3Gpu(cell_lid, cn_cv, in_node_coord); });
    }
    else {
      if (m_is_hexa27_mesh)
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixHexa27Gpu(cell_lid, cn_cv, in_node_coord); });
      else if (m_is_hexa20_mesh)
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixHexa20Gpu(cell_lid, cn_cv, in_node_coord); });
      else if (m_is_hexa8_mesh)
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixHexa8Gpu(cell_lid, cn_cv, in_node_coord); });
      else
        m_bsr_format.assembleBilinearAtomic([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid) { return _computeElementMatrixTetra4Gpu(cell_lid, cn_cv, in_node_coord); });
    }
    m_bsr_format.toLinearSystem(m_linear_system);
    // m_bsr_format.dumpMatrix("assembled_matrix.bsr");
  }

  if (m_matrix_format == "AF-BSR") {
    UnstructuredMeshConnectivityView m_connectivity_view(mesh());
    auto cn_cv = m_connectivity_view.cellNode();
    auto queue = subDomain()->acceleratorMng()->queue();
    auto in_node_coord = viewIn(queue, m_node_coord);

    if (mesh()->dimension() == 2) {
      if (m_is_quad8_mesh)
        m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorQuad8Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });
      else if (m_is_quad9_mesh && use_fast_quad9) {
        // Keep the value of the reference gradients in an array.
        NumArray<FemUtils::ShapeFunctions::ReferenceGradients2D<9>, MDDim1> reference_gradients(9);
        for (Int16 ixi = 0; ixi < 3; ++ixi) {
          for (Int16 ieta = 0; ieta < 3; ++ieta) {
            constexpr Real gp[3] = { -0.77459666924148337704, 0.0, 0.77459666924148337704 };
            constexpr Real weight[3] = { 5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0 };
            const Real xi = gp[ixi];
            const Real eta = gp[ieta];
            reference_gradients(3 * ixi + ieta) = Arcane::FemUtils::ShapeFunctions::computeReferenceGradientsQuad9(xi, eta);
          }
        }
        MDSpan<const FemUtils::ShapeFunctions::ReferenceGradients2D<9>, MDDim1> reference_gradients_view = reference_gradients;

        // Create an array to keep the values of _computeElementVectorQuad9GpuV2
        NumArray<RealMatrix<1, 9>, MDDim2> cell_node_integration;
        cell_node_integration.resize(mesh()->nbCell(), 9);
        {
          auto command = makeCommand(queue);
          MDSpan<RealMatrix<1, 9>, MDDim2> out_cell_node_integration_view(cell_node_integration);
          command << RUNCOMMAND_ENUMERATE(Cell, cell_lid, mesh()->allCells())
          {
            _computeElementVectorQuad9GpuV2(cell_lid, cn_cv, in_node_coord, reference_gradients_view, out_cell_node_integration_view);
          };
        }
        Real elapsedTime0 = platform::getRealTime() - elapsedTime;
        ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "lhs-matrix-assembly-pre-compute", elapsedTime0);

        MDSpan<RealMatrix<1, 9>, MDDim2> cell_node_integration_view(cell_node_integration);

        auto f = [=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_index) {
          return cell_node_integration_view(cell_lid, node_index);
        };

        m_bsr_format.assembleBilinearAtomicFree(f);
      }
      else if (m_is_quad9_mesh) {
        m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorQuad9Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });
      }
      else if (m_is_quad4_mesh)
        m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorQuad4Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });
      else
        m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorTria3Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });
    }
    else if (m_is_hexa27_mesh)
      m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorHexa27Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });
    else if (m_is_hexa20_mesh)
      m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorHexa20Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });
    else if (m_is_hexa8_mesh)
      m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorHexa8Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });
    else
      m_bsr_format.assembleBilinearAtomicFree([=] ARCCORE_HOST_DEVICE(CellLocalId cell_lid, Int32 node_lid) { return _computeElementVectorTetra4Gpu(cell_lid, cn_cv, in_node_coord, node_lid); });

    m_bsr_format.toLinearSystem(m_linear_system);
    //m_bsr_format.dumpMatrix("assembled_matrix.af-bsr");
  }

  if (m_matrix_format == "DOK") {
    if (mesh()->dimension() == 3) {
      if (m_is_hexa27_mesh)
        _assembleBilinear<27>([this](const Cell& cell) { return _computeElementMatrixHexa27(cell); });
      else if (m_is_hexa20_mesh)
        _assembleBilinear<20>([this](const Cell& cell) { return _computeElementMatrixHexa20(cell); });
      else if (m_is_hexa8_mesh)
        _assembleBilinear<8>([this](const Cell& cell) { return _computeElementMatrixHexa8(cell); });
      else
        _assembleBilinear<4>([this](const Cell& cell) { return _computeElementMatrixTetra4(cell); });
    }
    else {
      if (m_is_quad4_mesh)
        _assembleBilinear<4>([this](const Cell& cell) { return _computeElementMatrixQuad4(cell); });
      else if (m_is_quad9_mesh)
        _assembleBilinear<9>([this](const Cell& cell) { return _computeElementMatrixQuad9(cell); });
      else if (m_is_quad8_mesh)
        _assembleBilinear<8>([this](const Cell& cell) { return _computeElementMatrixQuad8(cell); });
      else
        _assembleBilinear<3>([this](const Cell& cell) { return _computeElementMatrixTria3(cell); });
    }
  }

  if (ps) {
    ps->stopProfiling();
    ps->printInfos(true);
  }
  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "lhs-matrix-assembly", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Assembles the bilinear operator matrix for the FEM linear system.
 *
 * The method performs the following steps:
 *   1. For each cell, retrieves the cell-specific constant `lambda`.
 *   2. Computes element matrix using provided `compute_element_matrix` function.
 *   3. Assembles global matrix by adding contributions from each cell's element
 *      matrix to the corresponding entries in the global matrix.
 */
/*---------------------------------------------------------------------------*/

template <int N>
void FemModulePoisson::
_assembleBilinear(const std::function<RealMatrix<N, N>(const Cell&)>& compute_element_matrix)
{
  auto node_dof(m_dofs_on_nodes.nodeDoFConnectivityView());

  ENUMERATE_ (Cell, icell, allCells()) {
    Cell cell = *icell;

    auto K_e = compute_element_matrix(cell); // element matrix based on the provided function
    Int32 n1_index = 0;
    for (Node node1 : cell.nodes()) {
      Int32 n2_index = 0;
      for (Node node2 : cell.nodes()) {
        Real v = K_e(n1_index, n2_index);
        if (node1.isOwn()) {
          m_linear_system.matrixAddValue(node_dof.dofId(node1, 0), node_dof.dofId(node2, 0), v);
        }
        ++n2_index;
      }
      ++n1_index;
    }
  }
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
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"solve-linear-system", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Update the FEM variables.
 *
 * This method performs the following actions:
 *   1. Fetches values of solution from solved linear system to FEM variables,
 *      i.e., it copies RHS DOF to u.
 *   2. Performs synchronize of FEM variables across subdomains.
 */
/*---------------------------------------------------------------------------*/

void FemModulePoisson::
_updateVariables()
{
  info() << "[ArcaneFem-Info] Started module _updateVariables()";
  Real elapsedTime = platform::getRealTime();

  {
    VariableDoFReal& dof_u(m_linear_system.solutionVariable());
    auto node_dof(m_dofs_on_nodes.nodeDoFConnectivityView());
    ENUMERATE_ (Node, inode, ownNodes()) {
      Node node = *inode;
      m_u[node] = dof_u[node_dof.dofId(node, 0)];
    }
  }

  m_u.synchronize();

  if (m_has_manufactured_solution) {
    _updateManufacturedExactSolution();
    m_u_exact.synchronize();
    const Real l2_error = _computeManufacturedL2Error();
    info() << "[ArcaneFem-Info] Manufactured solution L2 error = " << l2_error;
    if (l2_error > m_manufactured_solution_tolerance)
      ARCANE_FATAL("Manufactured solution L2 error '{0}' is greater than tolerance '{1}'", l2_error, m_manufactured_solution_tolerance);
  }

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(),"update-variables", elapsedTime);
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Validates and prints the results of the FEM computation.
 *
 * This method performs the following actions:
 *   1. If number of nodes < 200, prints the computed values for each node.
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
