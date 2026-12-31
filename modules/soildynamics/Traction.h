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
 * of the linear system. It iterates over the boundary faces, calculates
 * the appropriate force  contributions  based on the element type and mesh 
 * dimension, and updates the RHS vector accordingly.
 * 
 * traction term ∫∫ (𝐭.𝐯)  with 𝐭 = (𝑡𝑥, 𝑡𝑦, 𝑡𝑧) = (t[0], t[1], t[2])
 * 
 * @param rhs_values The variable representing the RHS vector to be updated.
 * @param node_dof The connectivity view mapping nodes to their corresponding 
 *                 degrees of freedom (DoFs).
 * 
/*---------------------------------------------------------------------------*/

void FemModuleSoildynamics::
_applyTraction(VariableDoFReal& rhs_values, const IndexedNodeDoFConnectivityView& node_dof)
{
  BC::IArcaneFemBC* bc = options()->boundaryConditions();
  if (!bc)
    return;

  const auto conditions = bc->tractionBoundaryConditions();
  if (conditions.empty())
    return;

  auto* queue = acceleratorMng()->defaultQueue();
  const Int32 dimension = mesh()->dimension();
  if (queue->isAcceleratorPolicy()) {
    for (Int32 index = 0; index < conditions.size(); ++index) {
      auto* bs = conditions[index];
      Real3 traction = Real3::zero();
      const auto input_file = bs->getTractionInputFile();
      if (!input_file.empty()) {
        const auto& table_info = m_traction_case_table_list[index];
        if (!table_info.case_table)
          ARCANE_FATAL("CaseTable is null. Maybe there is a missing call to _readCaseTables()");
        if (input_file != table_info.file_name)
          ARCANE_FATAL("Incoherent CaseTable. The current CaseTable is associated to file '{0}'", table_info.file_name);
        table_info.case_table->value(t, traction);
      }
      else if (!FemUtils::Gpu::readTraction(bs, dimension, traction))
        continue;

      const FaceGroup group = bs->getSurface();
      if (dimension == 2) {
        if (m_is_quad4_mesh)
          FemUtils::Gpu::BoundaryConditions2D::applyTractionToRhsQuad4(group, traction, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
        else
          FemUtils::Gpu::BoundaryConditions2D::applyTractionToRhsTria3(group, traction, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      }
      else if (dimension == 3) {
        if (m_is_hexa8_mesh)
          FemUtils::Gpu::BoundaryConditions3D::applyTractionToRhsHexa8(group, traction, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
        else
          FemUtils::Gpu::BoundaryConditions3D::applyTractionToRhsTetra4(group, traction, m_dofs_on_nodes, m_node_coord, rhs_values, mesh(), queue);
      }
    }
    queue->barrier();
    return;
  }

  for (Int32 index = 0; index < conditions.size(); ++index) {
    auto* bs = conditions[index];
    const auto traction_table_file_name = bs->getTractionInputFile();
    const bool is_transient_traction = !traction_table_file_name.empty();

    auto transientTraction = [&](auto fn) { fn(bs, t, index, m_traction_case_table_list, node_dof, m_node_coord, rhs_values); };
    auto constantTraction = [&](auto fn) { fn(bs, node_dof, m_node_coord, rhs_values); };

    if (dimension == 2) {
      if (m_is_quad4_mesh)
        is_transient_traction ? transientTraction(ArcaneFemFunctions::BoundaryConditions2D::applyTractionTableToRhsQuad4)
                              : constantTraction(ArcaneFemFunctions::BoundaryConditions2D::applyTractionToRhsQuad4);
      else
        is_transient_traction ? transientTraction(ArcaneFemFunctions::BoundaryConditions2D::applyTractionTableToRhsTria3)
                              : constantTraction(ArcaneFemFunctions::BoundaryConditions2D::applyTractionToRhsTria3);
    }
    else if (dimension == 3) {
      if (m_is_hexa8_mesh)
        is_transient_traction ? transientTraction(ArcaneFemFunctions::BoundaryConditions3D::applyTractionTableToRhsHexa8)
                              : constantTraction(ArcaneFemFunctions::BoundaryConditions3D::applyTractionToRhsHexa8);
      else
        is_transient_traction ? transientTraction(ArcaneFemFunctions::BoundaryConditions3D::applyTractionTableToRhsTetra4)
                              : constantTraction(ArcaneFemFunctions::BoundaryConditions3D::applyTractionToRhsTetra4);
    }
  }
}
