// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* Traction.h                                                  (C) 2000-2026 */
/*                                                                           */
/* Contains functions to compute and assemble traction contribution to RHS   */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/**
 * @brief Applies traction to the RHS vector of the linear system.
 * 
 * This function  computes  the  contribution of traction to the RHS vector 
 * of the linear system. It integrates the traction over the boundary faces
 * and adds its contributions to the degrees of freedom of owned nodes.
 * 
 * traction term ∫∫ (𝐭.𝐯)  with 𝐭 = (𝑡𝑥, 𝑡𝑦, 𝑡𝑧) = (t[0], t[1], t[2])
 * 
 * @param rhs_values The variable representing the RHS vector to be updated.
 * @param node_dof The connectivity view mapping nodes to their corresponding 
 *                 degrees of freedom (DoFs).
 * 
/*---------------------------------------------------------------------------*/

inline void FemModuleElasticity::
_applyTraction(VariableDoFReal& rhs_values, const IndexedNodeDoFConnectivityView& node_dof)
{
  BC::IArcaneFemBC* bc = options()->boundaryConditions();
  if (!bc)
    return;

  auto* queue = acceleratorMng()->defaultQueue();
  if (queue->isAcceleratorPolicy()) {
    for (BC::ITractionBoundaryCondition* bs : bc->tractionBoundaryConditions()) {
      if (mesh()->dimension() == 2) {
        if (m_is_quad4_mesh)
          FemUtils::Gpu::BoundaryConditions2D::applyTractionToRhsQuad4(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
        else if (m_is_quad8_mesh)
          FemUtils::Gpu::BoundaryConditions2D::applyTractionToRhsQuad8(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
        else if (m_is_quad9_mesh)
          FemUtils::Gpu::BoundaryConditions2D::applyTractionToRhsQuad9(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
        else
          FemUtils::Gpu::BoundaryConditions2D::applyTractionToRhsTria3(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      }
      else if (m_is_hexa8_mesh)
        FemUtils::Gpu::BoundaryConditions3D::applyTractionToRhsHexa8(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      else if (m_is_hexa20_mesh)
        FemUtils::Gpu::BoundaryConditions3D::applyTractionToRhsHexa20(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      else if (m_is_hexa27_mesh)
        FemUtils::Gpu::BoundaryConditions3D::applyTractionToRhsHexa27(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      else
        FemUtils::Gpu::BoundaryConditions3D::applyTractionToRhsTetra4(bs, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
    }
    queue->barrier();
    return;
  }

  for (BC::ITractionBoundaryCondition* bs : bc->tractionBoundaryConditions()) {
    if (mesh()->dimension() == 2) {
      if (m_is_quad4_mesh)
        ArcaneFemFunctions::BoundaryConditions2D::applyTractionToRhsQuad4(bs, node_dof, m_node_coord, rhs_values);
      else if (m_is_quad8_mesh)
        ArcaneFemFunctions::BoundaryConditions2D::applyTractionToRhsQuad8(bs, node_dof, m_node_coord, rhs_values);
      else if (m_is_quad9_mesh)
        ArcaneFemFunctions::BoundaryConditions2D::applyTractionToRhsQuad9(bs, node_dof, m_node_coord, rhs_values);
      else
        ArcaneFemFunctions::BoundaryConditions2D::applyTractionToRhsTria3(bs, node_dof, m_node_coord, rhs_values);
    }
    else if (mesh()->dimension() == 3) {
      if (m_is_hexa8_mesh)
        ArcaneFemFunctions::BoundaryConditions3D::applyTractionToRhsHexa8(bs, node_dof, m_node_coord, rhs_values);
      else if (m_is_hexa20_mesh)
        ArcaneFemFunctions::BoundaryConditions3D::applyTractionToRhsHexa20(bs, node_dof, m_node_coord, rhs_values);
      else if (m_is_hexa27_mesh)
        ArcaneFemFunctions::BoundaryConditions3D::applyTractionToRhsHexa27(bs, node_dof, m_node_coord, rhs_values);
      else
        ArcaneFemFunctions::BoundaryConditions3D::applyTractionToRhsTetra4(bs, node_dof, m_node_coord, rhs_values);
    }
  }
}
