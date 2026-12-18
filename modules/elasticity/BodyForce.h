// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* BodyForce.h                                                 (C) 2000-2026 */
/*                                                                           */
/* Contains functions to compute and assemble body force contribution to RHS */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/**
 * @brief Applies body force to the RHS vector of the linear system.
 * 
 * This function computes the contribution of body forces to the RHS vector 
 * of the linear system. It iterates over all cells in the mesh, calculates 
 * the appropriate force  contributions  based on the element type and mesh 
 * dimension, and updates the RHS vector accordingly.
 * 
 * body force ∫∫∫ (𝐟.𝐯)  with 𝐟 = (𝑓𝑥, 𝑓𝑦, 𝑓𝑧) = (f[0], f[1], f[2])
 * 
 * @param rhs_values The variable representing the RHS vector to be updated.
 * @param node_dof The connectivity view mapping nodes to their corresponding 
 *                 degrees of freedom (DoFs).
 * 
/*---------------------------------------------------------------------------*/

inline void FemModuleElasticity::
_applyBodyForce(VariableDoFReal& rhs_values, const IndexedNodeDoFConnectivityView& node_dof)
{
  const auto values = options()->f();
  info() << "[ArcaneFem-Info] Applying Bodyforce " << values;
  const Int32 dimension = mesh()->dimension();
  Real3 body_force;
  bool has_body_force = false;
  for (Int32 component = 0; component < dimension; ++component) {
    if (component >= values.size())
      break;
    if (values[component] != "NULL") {
      body_force[component] = std::stod(values[component].localstr());
      has_body_force = true;
    }
  }
  if (!has_body_force)
    return;

  auto* queue = acceleratorMng()->defaultQueue();
  if (queue->isAcceleratorPolicy()) {
    if (dimension == 2) {
      if (m_is_quad4_mesh)
        FemUtils::Gpu::BoundaryConditions2D::applyBodyForceToRhsQuad4(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      else if (m_is_quad8_mesh)
        FemUtils::Gpu::BoundaryConditions2D::applyBodyForceToRhsQuad8(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      else if (m_is_quad9_mesh)
        FemUtils::Gpu::BoundaryConditions2D::applyBodyForceToRhsQuad9(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      else
        FemUtils::Gpu::BoundaryConditions2D::applyBodyForceToRhsTria3(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
    }
    else if (m_is_hexa8_mesh)
      FemUtils::Gpu::BoundaryConditions3D::applyBodyForceToRhsHexa8(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
    else if (m_is_hexa20_mesh)
      FemUtils::Gpu::BoundaryConditions3D::applyBodyForceToRhsHexa20(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
    else if (m_is_hexa27_mesh)
      FemUtils::Gpu::BoundaryConditions3D::applyBodyForceToRhsHexa27(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
    else
      FemUtils::Gpu::BoundaryConditions3D::applyBodyForceToRhsTetra4(body_force, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
    queue->barrier();
    return;
  }

  if (dimension == 2) {
    if (m_is_quad4_mesh)
      ArcaneFemFunctions::BoundaryConditions2D::applyBodyForceToRhsQuad4(body_force, mesh(), node_dof, m_node_coord, rhs_values);
    else if (m_is_quad8_mesh)
      ArcaneFemFunctions::BoundaryConditions2D::applyBodyForceToRhsQuad8(body_force, mesh(), node_dof, m_node_coord, rhs_values);
    else if (m_is_quad9_mesh)
      ArcaneFemFunctions::BoundaryConditions2D::applyBodyForceToRhsQuad9(body_force, mesh(), node_dof, m_node_coord, rhs_values);
    else
      ArcaneFemFunctions::BoundaryConditions2D::applyBodyForceToRhsTria3(body_force, mesh(), node_dof, m_node_coord, rhs_values);
  }
  else if (m_is_hexa8_mesh)
    ArcaneFemFunctions::BoundaryConditions3D::applyBodyForceToRhsHexa8(body_force, mesh(), node_dof, m_node_coord, rhs_values);
  else if (m_is_hexa20_mesh)
    ArcaneFemFunctions::BoundaryConditions3D::applyBodyForceToRhsHexa20(body_force, mesh(), node_dof, m_node_coord, rhs_values);
  else if (m_is_hexa27_mesh)
    ArcaneFemFunctions::BoundaryConditions3D::applyBodyForceToRhsHexa27(body_force, mesh(), node_dof, m_node_coord, rhs_values);
  else
    ArcaneFemFunctions::BoundaryConditions3D::applyBodyForceToRhsTetra4(body_force, mesh(), node_dof, m_node_coord, rhs_values);
}
