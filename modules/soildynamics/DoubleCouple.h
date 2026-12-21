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
 * A displacement source sets the penalty diagonal on the first step and
 * updates the prescribed displacement in the RHS on every step.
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

      Real amplitude;
      case_table_dc_info.case_table->value(t, amplitude);

      const bool prescribe_displacement = bs->method() == "displacement-based";
      const Real penalty = prescribe_displacement ? options()->penalty() : 1.0;
      const bool set_penalty = prescribe_displacement && t <= dt;

      auto apply_source = [&](NodeGroup group, Int32 component, Real value) {
        if (!set_penalty) {
          ArcaneFemFunctions::BoundaryConditionsHelpers::applyDirichletToNodeGroupRhsOnly(component, penalty * value, node_dof, rhs_values, group);
        }
        else if (m_linear_system.hasSetCSRValues()) {
          auto* queue = subDomain()->acceleratorMng()->defaultQueue();
          FemUtils::Gpu::BoundaryConditionsHelpers::applyDirichletToNodeGroupViaPenalty(
          component, value, penalty, queue, mesh(), m_linear_system, m_dofs_on_nodes, group);
        }
        else {
          ArcaneFemFunctions::BoundaryConditionsHelpers::applyDirichletToNodeGroupViaPenalty(
          component, value, penalty, node_dof, m_linear_system, rhs_values, group);
        }
      };

      apply_source(bs->northNodeName(), NorthSouthId, amplitude);
      apply_source(bs->southNodeName(), NorthSouthId, -amplitude);
      apply_source(bs->eastNodeName(), EastWestId, -amplitude);
      apply_source(bs->westNodeName(), EastWestId, amplitude);
    }
    else {
      ARCANE_FATAL("Unknown method '{0}' for double-couple boundary condition", bs->method());
    }
  }
}