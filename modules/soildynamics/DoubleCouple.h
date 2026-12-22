// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* DoubleCouple.h                                               (C) 2000-2026*/
/*                                                                           */
/* Functions to compute & assemble double-couple contribution to LHS/RHS     */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/**
 * @brief Applies the four signed components of a double-couple source.
 *
 * Two methods are supported: "force-based" and "displacement-based".
 * The former applies forces to the nodes, while the latter  applies 
 * displacements (Dirichlet conditions).
 *
 * @param rhs_values The RHS values to be updated.
 * @param node_dof The node DoF connectivity view.
 * 
/*---------------------------------------------------------------------------*/

void FemModuleSoildynamics::
_applyDoubleCouple(VariableDoFReal& rhs_values, const IndexedNodeDoFConnectivityView& node_dof)
{
  // Index of the boundary condition. Needed to associate a CaseTable
  Int32 boundary_condition_index = 0;

  const Int8 NorthSouthId = 0; // X-Direction DoF imposed by double-couple
  const Int8 EastWestId = (mesh()->dimension() == 3) ? 2 : 1; // Y or Z-Direction DoF imposed by double-couple

  for (const auto& bs : options()->doubleCouple()) {

    const CaseTableInfo& case_table_dc_info = m_double_couple_case_table_list[boundary_condition_index];

    ++boundary_condition_index;

    if (bs->method() == "force-based") {
      Real dc_force; // double-couple force

      CaseTable* dc_case_table = case_table_dc_info.case_table;
      dc_case_table->value(t, dc_force);

      NodeGroup north = bs->northNodeName();
      NodeGroup south = bs->southNodeName();
      NodeGroup east = bs->eastNodeName();
      NodeGroup west = bs->westNodeName();

      ENUMERATE_ (Node, inode, north.own()) {
        Node node = *inode;
        DoFLocalId dof_id1 = node_dof.dofId(node, NorthSouthId);
        rhs_values[dof_id1] = dc_force;
      }
      ENUMERATE_ (Node, inode, south.own()) {
        Node node = *inode;
        DoFLocalId dof_id1 = node_dof.dofId(node, NorthSouthId);
        rhs_values[dof_id1] = -dc_force;
      }
      ENUMERATE_ (Node, inode, east.own()) {
        Node node = *inode;
        DoFLocalId dof_id2 = node_dof.dofId(node, EastWestId);
        rhs_values[dof_id2] = -dc_force;
      }
      ENUMERATE_ (Node, inode, west.own()) {
        Node node = *inode;
        DoFLocalId dof_id2 = node_dof.dofId(node, EastWestId);
        rhs_values[dof_id2] = dc_force;
      }
    }
    else if (bs->method() == "displacement-based") {

      Real displacement;
      case_table_dc_info.case_table->value(t, displacement);

      const String enforcementMethod = bs->enforceDirichletMethod();

      auto apply_source = [&](NodeGroup group, Int32 component, Real value) {
        using CpuBoundary = ArcaneFemFunctions::BoundaryConditionsHelpers;
        using GpuBoundary = FemUtils::Gpu::BoundaryConditionsHelpers;
        if (enforcementMethod == "Penalty") {
          const Real penalty = options()->penalty();
          if (m_linear_system.hasSetCSRValues()) {
            auto* queue = acceleratorMng()->defaultQueue();
            GpuBoundary::applyDirichletToNodeGroupViaPenalty(
              component, value, penalty, queue, mesh(), m_linear_system, m_dofs_on_nodes, group);
          }
          else {
            CpuBoundary::applyDirichletToNodeGroupViaPenalty(
              component, value, penalty, node_dof, m_linear_system, rhs_values, group);
          }
        }
        else if (enforcementMethod == "RowElimination") {
          if (m_linear_system.hasSetCSRValues()) {
            auto* queue = acceleratorMng()->defaultQueue();
            GpuBoundary::applyDirichletToNodeGroupViaRowOrRowColumnElimination(
              ELIMINATE_ROW, component, value, queue, m_linear_system, m_dofs_on_nodes, group);
          }
          else {
            CpuBoundary::applyDirichletToNodeGroupViaRowElimination(
              component, value, node_dof, m_linear_system, rhs_values, group);
          }
        }
        else if (enforcementMethod == "RowColumnElimination") {
          if (m_linear_system.hasSetCSRValues()) {
            auto* queue = acceleratorMng()->defaultQueue();
            GpuBoundary::applyDirichletToNodeGroupViaRowOrRowColumnElimination(
              ELIMINATE_ROW_COLUMN, component, value, queue, m_linear_system, m_dofs_on_nodes, group);
          }
          else {
            CpuBoundary::applyDirichletToNodeGroupViaRowColumnElimination(
              component, value, node_dof, m_linear_system, rhs_values, group);
          }
        }
        else {
          ARCANE_FATAL("Unknown Dirichlet enforcement '{0}' for displacement-based double couple", enforcementMethod);
        }
      };

      apply_source(bs->northNodeName(), NorthSouthId, displacement);
      apply_source(bs->southNodeName(), NorthSouthId, -displacement);
      apply_source(bs->eastNodeName(), EastWestId, -displacement);
      apply_source(bs->westNodeName(), EastWestId, displacement);
    }
    else {
      ARCANE_FATAL("Unknown method '{0}' for double-couple boundary condition", bs->method());
    }
  }
}
