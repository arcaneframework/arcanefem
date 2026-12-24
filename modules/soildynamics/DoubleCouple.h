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

FixedArray<NodeGroup, 4> FemModuleSoildynamics::
_createDoubleCoupleNodeGroups(const CaseOptionsFem::CaseOptionDoubleCoupleValue& source)
{
  const Int32 source_index = m_double_couple_sources.size() + 1;
  const Int32 nb_names = source.northNodeName.isPresent() + source.southNodeName.isPresent()
    + source.eastNodeName.isPresent() + source.westNodeName.isPresent();
  if (nb_names == 4)
    return FixedArray<NodeGroup, 4>({ source.northNodeName(), source.southNodeName(),
                                       source.eastNodeName(), source.westNodeName() });
  if (nb_names != 0 || !source.hypocenter.isPresent())
    ARCANE_FATAL("Double couple {0} requires all four node names or a hypocenter with all node names omitted", source_index);

  auto* queue = acceleratorMng()->defaultQueue();
  const auto uids = FemUtils::Gpu::BoundaryConditions::findDoubleCoupleNodes(mesh(), source.hypocenter(), queue);
  auto* node_family = mesh()->nodeFamily();
  FixedArray<Int32, 4> local_ids;
  node_family->itemsUniqueIdToLocalId(local_ids.view(), uids.view(), false);

  const FixedArray<String, 4> directions({ "North", "South", "East", "West" });
  FixedArray<NodeGroup, 4> groups;
  for (Int32 i = 0; i < groups.size(); ++i) {
    const String name = String::format("SoildynamicsDoubleCouple{0}{1}", source_index, directions[i]);
    // Include local ghost copies so the group represents the same global node on every rank.
    const Int32 nb_local = local_ids[i] == NULL_ITEM_LOCAL_ID ? 0 : 1;
    groups[i] = node_family->createGroup(name, local_ids.view().subView(i, nb_local));
  }
  return groups;
}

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
  info() << "[ArcaneFem-Info] Started module  _applyDoubleCouple()";
  Real elapsedTime = platform::getRealTime();

  // Index of the boundary condition. Needed to associate a CaseTable
  Int32 boundary_condition_index = 0;

  const Int8 NorthSouthId = 0; // X-Direction DoF imposed by double-couple
  const Int8 EastWestId = (mesh()->dimension() == 3) ? 2 : 1; // Y or Z-Direction DoF imposed by double-couple

  for (const auto& bs : options()->doubleCouple()) {

    const auto& source = m_double_couple_sources[boundary_condition_index++];
    const auto& nodes = source.nodes;

    if (bs->method() == "force-based") {
      Real dc_force; // double-couple force
      source.case_table->value(t, dc_force);

      auto* queue = acceleratorMng()->defaultQueue();
      auto apply_force = [&](const NodeGroup& group, Int32 component, Real value) {
        auto command = makeCommand(queue);
        auto rhs = Accelerator::viewInOut(command, rhs_values);
        command << RUNCOMMAND_ENUMERATE(NodeLocalId, node_id, group.own())
        {
          rhs[node_dof.dofId(node_id, component)] = value;
        };
      };

      apply_force(nodes[0], NorthSouthId, dc_force);
      apply_force(nodes[1], NorthSouthId, -dc_force);
      apply_force(nodes[2], EastWestId, -dc_force);
      apply_force(nodes[3], EastWestId, dc_force);
    }
    else if (bs->method() == "displacement-based") {

      Real dc_disp; // double-couple displacement
      source.case_table->value(t, dc_disp);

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

      apply_source(nodes[0], NorthSouthId, dc_disp);
      apply_source(nodes[1], NorthSouthId, -dc_disp);
      apply_source(nodes[2], EastWestId, -dc_disp);
      apply_source(nodes[3], EastWestId, dc_disp);
    }
    else {
      ARCANE_FATAL("Unknown method '{0}' for double-couple boundary condition", bs->method());
    }
  }

  elapsedTime = platform::getRealTime() - elapsedTime;
  ArcaneFemFunctions::GeneralFunctions::printArcaneFemTime(traceMng(), "double-couple-assembly", elapsedTime);
}
