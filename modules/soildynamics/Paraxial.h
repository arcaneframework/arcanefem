// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* Paraxial.h                                                   (C) 2000-2026 */
/*                                                                           */
/* Contains functions to compute & assemble paraxial contribution to LHS/RHS */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/**
 * @brief Applies paraxial boundary conditions to the RHS and LHS
 * of the linear system.
 * 
 * @param rhs_values The RHS values to be updated.
 * @param node_dof The node DoF connectivity view.
 * @param bsr_matrix The BSR matrix to be updated (optional).
 * 
/*---------------------------------------------------------------------------*/

void FemModuleSoildynamics::
_applyParaxial(VariableDoFReal& rhs_values, const IndexedNodeDoFConnectivityView& node_dof, BSRMatrix* bsr_matrix)
{
  const bool assemble_matrix = t <= dt || m_reassemble_dok_matrix;
  if (acceleratorMng()->defaultQueue()->isAcceleratorPolicy() && (bsr_matrix || !assemble_matrix)) {
    _applyParaxialGpu(rhs_values, node_dof, bsr_matrix);
    return;
  }

  for (const auto& bs : options()->paraxialBoundaryCondition()) {
    FaceGroup group = bs->surface();

    info() << "[ArcaneFem-Info] Applying constant Paraxial boundary conditions for surface " << group.name();

    if (mesh()->dimension() == 2) {
      ENUMERATE_ (Face, iface, group) {
        Face face = *iface;
        Real length = ArcaneFemFunctions::MeshOperation::computeLengthEdge2(face, m_node_coord);

        RealVector<4> Un = { m_U[face.nodeId(0)].x, m_U[face.nodeId(0)].y, m_U[face.nodeId(1)].x, m_U[face.nodeId(1)].y };
        RealVector<4> Vn = { m_V[face.nodeId(0)].x, m_V[face.nodeId(0)].y, m_V[face.nodeId(1)].x, m_V[face.nodeId(1)].y };
        RealVector<4> An = { m_A[face.nodeId(0)].x, m_A[face.nodeId(0)].y, m_A[face.nodeId(1)].x, m_A[face.nodeId(1)].y };

        RealMatrix<4, 4> ParaxialElementMatrixEdge2 = _computeParaxialElementMatrixEdge2(face);
        RealVector<4> rhs = length * (c7 * Un * ParaxialElementMatrixEdge2 - c8 * Vn * ParaxialElementMatrixEdge2 + c9 * An * ParaxialElementMatrixEdge2);

        rhs_values[node_dof.dofId(face.nodeId(0), 0)] += rhs(0);
        rhs_values[node_dof.dofId(face.nodeId(0), 1)] += rhs(1);
        rhs_values[node_dof.dofId(face.nodeId(1), 0)] += rhs(2);
        rhs_values[node_dof.dofId(face.nodeId(1), 1)] += rhs(3);

        if (assemble_matrix) {
          ParaxialElementMatrixEdge2 = c7 * length * ParaxialElementMatrixEdge2;
          Int32 n1_index = 0;
          for (Node node1 : face.nodes()) {
            Int32 n2_index = 0;
            for (Node node2 : face.nodes()) {
              Real v1 = ParaxialElementMatrixEdge2(2 * n1_index, 2 * n2_index);
              Real v2 = ParaxialElementMatrixEdge2(2 * n1_index, 2 * n2_index + 1);
              Real v3 = ParaxialElementMatrixEdge2(2 * n1_index + 1, 2 * n2_index);
              Real v4 = ParaxialElementMatrixEdge2(2 * n1_index + 1, 2 * n2_index + 1);
              if (node1.isOwn()) {
                DoFLocalId node1_dof1 = node_dof.dofId(node1, 0);
                DoFLocalId node1_dof2 = node_dof.dofId(node1, 1);
                DoFLocalId node2_dof1 = node_dof.dofId(node2, 0);
                DoFLocalId node2_dof2 = node_dof.dofId(node2, 1);

                if (bsr_matrix) {
                  bsr_matrix->addValue(node1_dof1, node2_dof1, v1);
                  bsr_matrix->addValue(node1_dof1, node2_dof2, v2);
                  bsr_matrix->addValue(node1_dof2, node2_dof1, v3);
                  bsr_matrix->addValue(node1_dof2, node2_dof2, v4);
                }
                else {
                  m_linear_system.matrixAddValue(node1_dof1, node2_dof1, v1);
                  m_linear_system.matrixAddValue(node1_dof1, node2_dof2, v2);
                  m_linear_system.matrixAddValue(node1_dof2, node2_dof1, v3);
                  m_linear_system.matrixAddValue(node1_dof2, node2_dof2, v4);
                }
              }
              ++n2_index;
            }
            ++n1_index;
          }
        }
      }
    }

    if (mesh()->dimension() == 3) {
      if (m_is_hexa8_mesh)
        ENUMERATE_ (Face, iface, group) {
          Face face = *iface;
          Real area = ArcaneFemFunctions::MeshOperation::computeAreaQuad4(face, m_node_coord);

          RealVector<12> Un = { { m_U[face.nodeId(0)].x, m_U[face.nodeId(0)].y, m_U[face.nodeId(0)].z,
                                  m_U[face.nodeId(1)].x, m_U[face.nodeId(1)].y, m_U[face.nodeId(1)].z,
                                  m_U[face.nodeId(2)].x, m_U[face.nodeId(2)].y, m_U[face.nodeId(2)].z,
                                  m_U[face.nodeId(3)].x, m_U[face.nodeId(3)].y, m_U[face.nodeId(3)].z } };

          RealVector<12> Vn = { { m_V[face.nodeId(0)].x, m_V[face.nodeId(0)].y, m_V[face.nodeId(0)].z,
                                  m_V[face.nodeId(1)].x, m_V[face.nodeId(1)].y, m_V[face.nodeId(1)].z,
                                  m_V[face.nodeId(2)].x, m_V[face.nodeId(2)].y, m_V[face.nodeId(2)].z,
                                  m_V[face.nodeId(3)].x, m_V[face.nodeId(3)].y, m_V[face.nodeId(3)].z } };

          RealVector<12> An = { { m_A[face.nodeId(0)].x, m_A[face.nodeId(0)].y, m_A[face.nodeId(0)].z,
                                  m_A[face.nodeId(1)].x, m_A[face.nodeId(1)].y, m_A[face.nodeId(1)].z,
                                  m_A[face.nodeId(2)].x, m_A[face.nodeId(2)].y, m_A[face.nodeId(2)].z,
                                  m_A[face.nodeId(3)].x, m_A[face.nodeId(3)].y, m_A[face.nodeId(3)].z } };

          RealMatrix<12, 12> ParaxialElementMatrix = _computeParaxialElementMatrixQuad4(face);
          RealVector<12> rhs = area * (c7 * Un * ParaxialElementMatrix - c8 * Vn * ParaxialElementMatrix + c9 * An * ParaxialElementMatrix);

          rhs_values[node_dof.dofId(face.nodeId(0), 0)] += rhs(0);
          rhs_values[node_dof.dofId(face.nodeId(0), 1)] += rhs(1);
          rhs_values[node_dof.dofId(face.nodeId(0), 2)] += rhs(2);
          rhs_values[node_dof.dofId(face.nodeId(1), 0)] += rhs(3);
          rhs_values[node_dof.dofId(face.nodeId(1), 1)] += rhs(4);
          rhs_values[node_dof.dofId(face.nodeId(1), 2)] += rhs(5);
          rhs_values[node_dof.dofId(face.nodeId(2), 0)] += rhs(6);
          rhs_values[node_dof.dofId(face.nodeId(2), 1)] += rhs(7);
          rhs_values[node_dof.dofId(face.nodeId(2), 2)] += rhs(8);
          rhs_values[node_dof.dofId(face.nodeId(3), 0)] += rhs(9);
          rhs_values[node_dof.dofId(face.nodeId(3), 1)] += rhs(10);
          rhs_values[node_dof.dofId(face.nodeId(3), 2)] += rhs(11);

          if (assemble_matrix) {
            ParaxialElementMatrix = area * c7 * ParaxialElementMatrix;
            Int32 n1_index = 0;
            for (Node node1 : face.nodes()) {
              Int32 n2_index = 0;
              for (Node node2 : face.nodes()) {
                Real v1 = ParaxialElementMatrix(3 * n1_index, 3 * n2_index);
                Real v2 = ParaxialElementMatrix(3 * n1_index, 3 * n2_index + 1);
                Real v3 = ParaxialElementMatrix(3 * n1_index, 3 * n2_index + 2);

                Real v4 = ParaxialElementMatrix(3 * n1_index + 1, 3 * n2_index);
                Real v5 = ParaxialElementMatrix(3 * n1_index + 1, 3 * n2_index + 1);
                Real v6 = ParaxialElementMatrix(3 * n1_index + 1, 3 * n2_index + 2);

                Real v7 = ParaxialElementMatrix(3 * n1_index + 2, 3 * n2_index);
                Real v8 = ParaxialElementMatrix(3 * n1_index + 2, 3 * n2_index + 1);
                Real v9 = ParaxialElementMatrix(3 * n1_index + 2, 3 * n2_index + 2);
                if (node1.isOwn()) {
                  DoFLocalId node1_dof1 = node_dof.dofId(node1, 0);
                  DoFLocalId node1_dof2 = node_dof.dofId(node1, 1);
                  DoFLocalId node1_dof3 = node_dof.dofId(node1, 2);

                  DoFLocalId node2_dof1 = node_dof.dofId(node2, 0);
                  DoFLocalId node2_dof2 = node_dof.dofId(node2, 1);
                  DoFLocalId node2_dof3 = node_dof.dofId(node2, 2);

                  if (bsr_matrix) {
                    bsr_matrix->addValue(node1_dof1, node2_dof1, v1);
                    bsr_matrix->addValue(node1_dof1, node2_dof2, v2);
                    bsr_matrix->addValue(node1_dof1, node2_dof3, v3);

                    bsr_matrix->addValue(node1_dof2, node2_dof1, v4);
                    bsr_matrix->addValue(node1_dof2, node2_dof2, v5);
                    bsr_matrix->addValue(node1_dof2, node2_dof3, v6);

                    bsr_matrix->addValue(node1_dof3, node2_dof1, v7);
                    bsr_matrix->addValue(node1_dof3, node2_dof2, v8);
                    bsr_matrix->addValue(node1_dof3, node2_dof3, v9);
                  }
                  else {
                    m_linear_system.matrixAddValue(node1_dof1, node2_dof1, v1);
                    m_linear_system.matrixAddValue(node1_dof1, node2_dof2, v2);
                    m_linear_system.matrixAddValue(node1_dof1, node2_dof3, v3);

                    m_linear_system.matrixAddValue(node1_dof2, node2_dof1, v4);
                    m_linear_system.matrixAddValue(node1_dof2, node2_dof2, v5);
                    m_linear_system.matrixAddValue(node1_dof2, node2_dof3, v6);

                    m_linear_system.matrixAddValue(node1_dof3, node2_dof1, v7);
                    m_linear_system.matrixAddValue(node1_dof3, node2_dof2, v8);
                    m_linear_system.matrixAddValue(node1_dof3, node2_dof3, v9);
                  }
                }
                ++n2_index;
              }
              ++n1_index;
            }
          }
        }
      else
        ENUMERATE_ (Face, iface, group) {
          Face face = *iface;
          Real area = ArcaneFemFunctions::MeshOperation::computeAreaTria3(face, m_node_coord);

          RealVector<9> Un = { {
          m_U[face.nodeId(0)].x,
          m_U[face.nodeId(0)].y,
          m_U[face.nodeId(0)].z,
          m_U[face.nodeId(1)].x,
          m_U[face.nodeId(1)].y,
          m_U[face.nodeId(1)].z,
          m_U[face.nodeId(2)].x,
          m_U[face.nodeId(2)].y,
          m_U[face.nodeId(2)].z,
          } };

          RealVector<9> Vn = { {
          m_V[face.nodeId(0)].x,
          m_V[face.nodeId(0)].y,
          m_V[face.nodeId(0)].z,
          m_V[face.nodeId(1)].x,
          m_V[face.nodeId(1)].y,
          m_V[face.nodeId(1)].z,
          m_V[face.nodeId(2)].x,
          m_V[face.nodeId(2)].y,
          m_V[face.nodeId(2)].z,
          } };

          RealVector<9> An = { {
          m_A[face.nodeId(0)].x,
          m_A[face.nodeId(0)].y,
          m_A[face.nodeId(0)].z,
          m_A[face.nodeId(1)].x,
          m_A[face.nodeId(1)].y,
          m_A[face.nodeId(1)].z,
          m_A[face.nodeId(2)].x,
          m_A[face.nodeId(2)].y,
          m_A[face.nodeId(2)].z,
          } };

          RealMatrix<9, 9> ParaxialElementMatrixTria3 = _computeParaxialElementMatrixTria3(face);
          RealVector<9> rhs = area * (c7 * Un * ParaxialElementMatrixTria3 - c8 * Vn * ParaxialElementMatrixTria3 + c9 * An * ParaxialElementMatrixTria3);

          rhs_values[node_dof.dofId(face.nodeId(0), 0)] += rhs(0);
          rhs_values[node_dof.dofId(face.nodeId(0), 1)] += rhs(1);
          rhs_values[node_dof.dofId(face.nodeId(0), 2)] += rhs(2);
          rhs_values[node_dof.dofId(face.nodeId(1), 0)] += rhs(3);
          rhs_values[node_dof.dofId(face.nodeId(1), 1)] += rhs(4);
          rhs_values[node_dof.dofId(face.nodeId(1), 2)] += rhs(5);
          rhs_values[node_dof.dofId(face.nodeId(2), 0)] += rhs(6);
          rhs_values[node_dof.dofId(face.nodeId(2), 1)] += rhs(7);
          rhs_values[node_dof.dofId(face.nodeId(2), 2)] += rhs(8);

          if (assemble_matrix) {
            ParaxialElementMatrixTria3 = area * c7 * ParaxialElementMatrixTria3;
            Int32 n1_index = 0;
            for (Node node1 : face.nodes()) {
              Int32 n2_index = 0;
              for (Node node2 : face.nodes()) {
                Real v1 = ParaxialElementMatrixTria3(3 * n1_index, 3 * n2_index);
                Real v2 = ParaxialElementMatrixTria3(3 * n1_index, 3 * n2_index + 1);
                Real v3 = ParaxialElementMatrixTria3(3 * n1_index, 3 * n2_index + 2);

                Real v4 = ParaxialElementMatrixTria3(3 * n1_index + 1, 3 * n2_index);
                Real v5 = ParaxialElementMatrixTria3(3 * n1_index + 1, 3 * n2_index + 1);
                Real v6 = ParaxialElementMatrixTria3(3 * n1_index + 1, 3 * n2_index + 2);

                Real v7 = ParaxialElementMatrixTria3(3 * n1_index + 2, 3 * n2_index);
                Real v8 = ParaxialElementMatrixTria3(3 * n1_index + 2, 3 * n2_index + 1);
                Real v9 = ParaxialElementMatrixTria3(3 * n1_index + 2, 3 * n2_index + 2);
                if (node1.isOwn()) {
                  DoFLocalId node1_dof1 = node_dof.dofId(node1, 0);
                  DoFLocalId node1_dof2 = node_dof.dofId(node1, 1);
                  DoFLocalId node1_dof3 = node_dof.dofId(node1, 2);

                  DoFLocalId node2_dof1 = node_dof.dofId(node2, 0);
                  DoFLocalId node2_dof2 = node_dof.dofId(node2, 1);
                  DoFLocalId node2_dof3 = node_dof.dofId(node2, 2);

                  if (bsr_matrix) {
                    bsr_matrix->addValue(node1_dof1, node2_dof1, v1);
                    bsr_matrix->addValue(node1_dof1, node2_dof2, v2);
                    bsr_matrix->addValue(node1_dof1, node2_dof3, v3);

                    bsr_matrix->addValue(node1_dof2, node2_dof1, v4);
                    bsr_matrix->addValue(node1_dof2, node2_dof2, v5);
                    bsr_matrix->addValue(node1_dof2, node2_dof3, v6);

                    bsr_matrix->addValue(node1_dof3, node2_dof1, v7);
                    bsr_matrix->addValue(node1_dof3, node2_dof2, v8);
                    bsr_matrix->addValue(node1_dof3, node2_dof3, v9);
                  }
                  else {
                    m_linear_system.matrixAddValue(node1_dof1, node2_dof1, v1);
                    m_linear_system.matrixAddValue(node1_dof1, node2_dof2, v2);
                    m_linear_system.matrixAddValue(node1_dof1, node2_dof3, v3);

                    m_linear_system.matrixAddValue(node1_dof2, node2_dof1, v4);
                    m_linear_system.matrixAddValue(node1_dof2, node2_dof2, v5);
                    m_linear_system.matrixAddValue(node1_dof2, node2_dof3, v6);

                    m_linear_system.matrixAddValue(node1_dof3, node2_dof1, v7);
                    m_linear_system.matrixAddValue(node1_dof3, node2_dof2, v8);
                    m_linear_system.matrixAddValue(node1_dof3, node2_dof3, v9);
                  }
                }
                ++n2_index;
              }
              ++n1_index;
            }
          }
        }
    }
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void FemModuleSoildynamics::
_applyParaxialGpu(VariableDoFReal& rhs_values, const IndexedNodeDoFConnectivityView& node_dof,
                  BSRMatrix* bsr_matrix)
{
  if (options()->paraxialBoundaryCondition().size() == 0)
    return;

  auto* queue = acceleratorMng()->defaultQueue();
  auto face_node = UnstructuredMeshConnectivityView(mesh()).faceNode();
  FaceInfoListView face_info(mesh()->faceFamily());
  const Int32 dimension = mesh()->dimension();
  const Real primary_speed = cp;
  const Real secondary_speed = cs;
  const Real c7_copy = c7;
  const Real c8_copy = c8;
  const Real c9_copy = c9;
  const bool assemble_matrix = bsr_matrix && t <= dt;

  for (const auto& bc : options()->paraxialBoundaryCondition()) {
    FaceGroup faces = bc->surface();
    info() << "[ArcaneFem-Info] Applying constant Paraxial boundary conditions for surface " << faces.name();

    auto command = makeCommand(queue);
    auto coordinates = ax::viewIn(command, m_node_coord);
    auto displacement = ax::viewIn(command, m_U);
    auto velocity = ax::viewIn(command, m_V);
    auto acceleration = ax::viewIn(command, m_A);
    auto rhs = ax::viewInOut(command, rhs_values);

    if (dimension == 2) {
      command << RUNCOMMAND_ENUMERATE(FaceLocalId, face, faces)
      {
        const Real length = FemUtils::Gpu::MeshOperation::computeLengthEdge2(face, face_node, coordinates);
        const NodeLocalId node0 = face_node.nodeId(face, 0);
        const NodeLocalId node1 = face_node.nodeId(face, 1);

        const RealVector<4> Un = { displacement[node0].x, displacement[node0].y,
                                   displacement[node1].x, displacement[node1].y };

        const RealVector<4> Vn = { velocity[node0].x, velocity[node0].y,
                                   velocity[node1].x, velocity[node1].y };

        const RealVector<4> An = { acceleration[node0].x, acceleration[node0].y,
                                   acceleration[node1].x, acceleration[node1].y };

        const auto matrix = computeParaxialElementMatrixEdge2Gpu(face, face_node, coordinates, face_info, primary_speed, secondary_speed);
        const RealVector<4> face_rhs = length * (c7_copy * Un * matrix - c8_copy * Vn * matrix + c9_copy * An * matrix);

        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 0)], face_rhs(0));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 1)], face_rhs(1));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 0)], face_rhs(2));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 1)], face_rhs(3));
      };

      if (assemble_matrix) {
        m_bsr_format.assembleBoundaryBilinearAtomic<2>(faces, [=] ARCCORE_HOST_DEVICE(FaceLocalId face) {
          const Real length = FemUtils::Gpu::MeshOperation::computeLengthEdge2(face, face_node, coordinates);
          return (c7_copy * length) * computeParaxialElementMatrixEdge2Gpu(face, face_node, coordinates, face_info, primary_speed, secondary_speed);
        });
      }
    }
    else if (m_is_hexa8_mesh) {
      command << RUNCOMMAND_ENUMERATE(FaceLocalId, face, faces)
      {
        const Real area = FemUtils::Gpu::MeshOperation::computeAreaQuad4(face, face_node, coordinates);
        const NodeLocalId node0 = face_node.nodeId(face, 0);
        const NodeLocalId node1 = face_node.nodeId(face, 1);
        const NodeLocalId node2 = face_node.nodeId(face, 2);
        const NodeLocalId node3 = face_node.nodeId(face, 3);

        const RealVector<12> Un = {{ displacement[node0].x, displacement[node0].y, displacement[node0].z,
                                     displacement[node1].x, displacement[node1].y, displacement[node1].z,
                                     displacement[node2].x, displacement[node2].y, displacement[node2].z,
                                     displacement[node3].x, displacement[node3].y, displacement[node3].z }};

        const RealVector<12> Vn = {{ velocity[node0].x, velocity[node0].y, velocity[node0].z,
                                     velocity[node1].x, velocity[node1].y, velocity[node1].z,
                                     velocity[node2].x, velocity[node2].y, velocity[node2].z,
                                     velocity[node3].x, velocity[node3].y, velocity[node3].z }};

        const RealVector<12> An = {{ acceleration[node0].x, acceleration[node0].y, acceleration[node0].z,
                                     acceleration[node1].x, acceleration[node1].y, acceleration[node1].z,
                                     acceleration[node2].x, acceleration[node2].y, acceleration[node2].z,
                                     acceleration[node3].x, acceleration[node3].y, acceleration[node3].z }};

        const auto matrix = computeParaxialElementMatrixQuad4Gpu(face, face_node, coordinates, primary_speed, secondary_speed);
        const RealVector<12> face_rhs = area * (c7_copy * Un * matrix - c8_copy * Vn * matrix + c9_copy * An * matrix);

        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 0)], face_rhs(0));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 1)], face_rhs(1));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 2)], face_rhs(2));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 0)], face_rhs(3));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 1)], face_rhs(4));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 2)], face_rhs(5));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node2, 0)], face_rhs(6));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node2, 1)], face_rhs(7));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node2, 2)], face_rhs(8));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node3, 0)], face_rhs(9));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node3, 1)], face_rhs(10));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node3, 2)], face_rhs(11));
      };

      if (assemble_matrix) {
        m_bsr_format.assembleBoundaryBilinearAtomic<3>(faces, [=] ARCCORE_HOST_DEVICE(FaceLocalId face) {
          const Real area = FemUtils::Gpu::MeshOperation::computeAreaQuad4(face, face_node, coordinates);
          return (c7_copy * area) * computeParaxialElementMatrixQuad4Gpu(face, face_node, coordinates, primary_speed, secondary_speed);
        });
      }
    }
    else {
      command << RUNCOMMAND_ENUMERATE(FaceLocalId, face, faces)
      {
        const Real area = FemUtils::Gpu::MeshOperation::computeAreaTria(face, face_node, coordinates);
        const NodeLocalId node0 = face_node.nodeId(face, 0);
        const NodeLocalId node1 = face_node.nodeId(face, 1);
        const NodeLocalId node2 = face_node.nodeId(face, 2);

        const RealVector<9> Un = {{ displacement[node0].x, displacement[node0].y, displacement[node0].z,
                                    displacement[node1].x, displacement[node1].y, displacement[node1].z,
                                    displacement[node2].x, displacement[node2].y, displacement[node2].z }};

        const RealVector<9> Vn = {{ velocity[node0].x, velocity[node0].y, velocity[node0].z,
                                    velocity[node1].x, velocity[node1].y, velocity[node1].z,
                                    velocity[node2].x, velocity[node2].y, velocity[node2].z }};

        const RealVector<9> An = {{ acceleration[node0].x, acceleration[node0].y, acceleration[node0].z,
                                    acceleration[node1].x, acceleration[node1].y, acceleration[node1].z,
                                    acceleration[node2].x, acceleration[node2].y, acceleration[node2].z }};

        const auto matrix = computeParaxialElementMatrixTria3Gpu(face, face_node, coordinates, face_info, primary_speed, secondary_speed);
        const RealVector<9> face_rhs = area * (c7_copy * Un * matrix - c8_copy * Vn * matrix + c9_copy * An * matrix);

        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 0)], face_rhs(0));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 1)], face_rhs(1));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node0, 2)], face_rhs(2));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 0)], face_rhs(3));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 1)], face_rhs(4));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node1, 2)], face_rhs(5));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node2, 0)], face_rhs(6));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node2, 1)], face_rhs(7));
        ax::doAtomic<ax::eAtomicOperation::Add>(rhs[node_dof.dofId(node2, 2)], face_rhs(8));
      };

      if (assemble_matrix) {
        m_bsr_format.assembleBoundaryBilinearAtomic<3>(faces, [=] ARCCORE_HOST_DEVICE(FaceLocalId face) {
          const Real area = FemUtils::Gpu::MeshOperation::computeAreaTria(face, face_node, coordinates);
          return (c7_copy * area) * computeParaxialElementMatrixTria3Gpu(face, face_node, coordinates, face_info, primary_speed, secondary_speed);
        });
      }
    }
  }
  queue->barrier();
}
