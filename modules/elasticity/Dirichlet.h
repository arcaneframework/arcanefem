// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* Dirichlet.h                                                 (C) 2000-2026 */
/*                                                                           */
/* Contains functions to compute and assemble dirichlet contribution to RHS  */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/**
 * @brief Applies dirichlet to LHS matrix and RHS vector of the linear system.
 * 
 * This function applies Dirichlet boundary conditions to both the LHS matrix
 * and RHS vector of the linear system.
 * 
 * @param rhs_values The variable representing the RHS vector to be updated.
 * @param node_dof The connectivity view mapping nodes to their corresponding
 */
/*---------------------------------------------------------------------------*/

inline void FemModuleElasticity::
_applyDirichlet(VariableDoFReal& rhs_values, const IndexedNodeDoFConnectivityView& node_dof)
{
  BC::IArcaneFemBC* bc = options()->boundaryConditions();
  if (!bc)
    return;

  auto* queue = acceleratorMng()->defaultQueue();
  if (m_linear_system.hasSetCSRValues()) {
    info() << "[ArcaneFem-Info] Applying Dirichlet on " << (queue->isAcceleratorPolicy() ? "GPU" : "CPU");

    for (BC::IDirichletBoundaryCondition* bs : bc->dirichletBoundaryConditions())
      FemUtils::Gpu::BoundaryConditions::applyDirichletToLhsAndRhs(bs, m_dofs_on_nodes, m_linear_system, mesh(), queue);

    for (BC::IDirichletPointCondition* bs : bc->dirichletPointConditions())
      FemUtils::Gpu::BoundaryConditions::applyPointDirichletToLhsAndRhs(bs, m_dofs_on_nodes, m_linear_system, mesh(), queue);
    queue->barrier();
    return;
  }

  info() << "[ArcaneFem-Info] Applying Dirichlet on CPU";
  for (BC::IDirichletBoundaryCondition* bs : bc->dirichletBoundaryConditions())
    ArcaneFemFunctions::BoundaryConditions::applyDirichletToLhsAndRhs(bs, node_dof, m_linear_system, rhs_values);

  for (BC::IDirichletPointCondition* bs : bc->dirichletPointConditions())
    ArcaneFemFunctions::BoundaryConditions::applyPointDirichletToLhsAndRhs(bs, node_dof, m_linear_system, rhs_values);
}
