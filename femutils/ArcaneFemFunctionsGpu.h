// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* ArcaneFemFunctionsGpu.h                                     (C) 2000-2026 */
/*---------------------------------------------------------------------------*/
#ifndef ARCANEFEM_FEMTUILS_ARCANEFEMFUNCTIONSGPU_H
#define ARCANEFEM_FEMTUILS_ARCANEFEMFUNCTIONSGPU_H
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include <arcane/core/UnstructuredMeshConnectivity.h>
#include <arcane/core/IndexedItemConnectivityView.h>
#include <arcane/core/ItemInfoListView.h>
#include <arcane/core/ItemEnumerator.h>
#include <arcane/core/MathUtils.h>
#include <arcane/core/ItemTypes.h>
#include <arcane/core/DataView.h>
#include <arcane/core/Item.h>
#include <arcane/core/VariableTypes.h>
#include <arcane/core/IMesh.h>
#include <arcane/core/IIndexedIncrementalItemConnectivity.h>
#include <arcane/core/IItemFamily.h>
#include <arcane/core/IParallelMng.h>
#include <arcane/core/ISubDomain.h>
#include <arcane/core/IVariableMng.h>
#include <arcane/core/MeshUtils.h>
#include <arcane/utils/FixedArray.h>
#include <arcane/utils/ITraceMng.h>
#include <arcane/utils/Limits.h>

#include <arcane/accelerator/RunCommandEnumerate.h>
#include <arcane/accelerator/VariableViews.h>
#include <arcane/accelerator/RunCommand.h>
#include <arcane/accelerator/RunQueue.h>
#include <arcane/accelerator/Atomic.h>
#include <arcane/accelerator/Reduce.h>
#include <arcane/accelerator/core/IAcceleratorMng.h>

#include "DoFLinearSystem.h"
#include "FemDoFsOnNodes.h"
#include "IArcaneFemBC.h"
#include "FemUtils.h"
#include "ShapeFunctions.h"

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils::Gpu::Csr
{

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Int32
findIndex(Int32 begin, Int32 end, Int32 column_lid, Span<const Int32> in_csr_columns)
{
  for (auto i = begin; i < end; ++i)
    if (in_csr_columns[i] == column_lid)
      return i;
  return -1;
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane::FemUtils::Gpu::Csr

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils::Gpu::MeshOperation
{

/*---------------------------------------------------------------------------*/
/**
 * @brief computes the area of a triangle defined by three nodes.
 *
 * The area is determined as half the magnitude of the cross-product 
 * of two edge vectors originating from the first node.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real
computeAreaTria3(CellLocalId cell_lid, const IndexedCellNodeConnectivityView& cn_cv,
                 const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];

  auto v = math::cross(n1 - n0, n2 - n0);
  return v.normL2() / 2.0;
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real
computeAreaTria(FaceLocalId face_lid,
                const IndexedFaceNodeConnectivityView& fn_cv,
                const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[fn_cv.nodeId(face_lid, 0)];
  Real3 n1 = in_node_coord[fn_cv.nodeId(face_lid, 1)];
  Real3 n2 = in_node_coord[fn_cv.nodeId(face_lid, 2)];

  auto v = math::cross(n1 - n0, n2 - n0);
  return v.normL2() / 2.0;
};

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the area of a Quad4 face by splitting it along nodes 0 and 2.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real
computeAreaQuad4(FaceLocalId face_lid,
                 const IndexedFaceNodeConnectivityView& fn_cv,
                 const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  const Real3 n0 = in_node_coord[fn_cv.nodeId(face_lid, 0)];
  const Real3 n1 = in_node_coord[fn_cv.nodeId(face_lid, 1)];
  const Real3 n2 = in_node_coord[fn_cv.nodeId(face_lid, 2)];
  const Real3 n3 = in_node_coord[fn_cv.nodeId(face_lid, 3)];
  const Real3 triangle1 = math::cross(n2 - n1, n0 - n1);
  const Real3 triangle2 = math::cross(n0 - n3, n2 - n3);
  return 0.5 * (triangle1.normL2() + triangle2.normL2());
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the volume of a tetrahedra defined by four nodes.
 *
 * The volume is given by one-sixth of the absolute value of the determinant
 * formed by three edge vectors originating from the first node.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real
computeVolumeTetra4(CellLocalId cell_lid,
                    const IndexedCellNodeConnectivityView& cn_cv,
                    const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];
  Real3 n3 = in_node_coord[cn_cv.nodeId(cell_lid, 3)];

  Real3 v0 = n1 - n0;
  Real3 v1 = n2 - n0;
  Real3 v2 = n3 - n0;

  return math::abs(math::dot(v0, math::cross(v1, v2))) / 6.0;
};

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the length of an Edge2 face using all three coordinates.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real
computeLengthEdge2(FaceLocalId face_lid,
                   const IndexedFaceNodeConnectivityView& fn_cv,
                   const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  const Real3 n0 = in_node_coord[fn_cv.nodeId(face_lid, 0)];
  const Real3 n1 = in_node_coord[fn_cv.nodeId(face_lid, 1)];
  return (n1 - n0).normL2();
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the length of the edge defined by a given face.
 *
 * This method calculates Euclidean distance between the two nodes of the face.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real
computeLengthFace(FaceLocalId face_lid,
                  IndexedFaceNodeConnectivityView fn_cv,
                  Accelerator::VariableNodeReal3InView in_node_coord)
{
  Real3 n0 = in_node_coord[fn_cv.nodeId(face_lid, 0)];
  Real3 n1 = in_node_coord[fn_cv.nodeId(face_lid, 1)];

  return math::sqrt((n1.x - n0.x) * (n1.x - n0.x) + (n1.y - n0.y) * (n1.y - n0.y));
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the normalized edge normal for a given face.
 *
 * This method calculates normal vector to the edge defined by nodes of the face,
 * normalizes it, and ensures the correct orientation.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real2
computeNormalFace(FaceLocalId face_lid,
                  IndexedFaceNodeConnectivityView fn_cv,
                  Accelerator::VariableNodeReal3InView in_node_coord,
                  FaceInfoListView faces_infos)
{
  Real3 n0 = in_node_coord[fn_cv.nodeId(face_lid, 0)];
  Real3 n1 = in_node_coord[fn_cv.nodeId(face_lid, 1)];

  if (!faces_infos.isSubDomainBoundaryOutside(face_lid)) {
    Real3 tmp = n0;
    n0 = n1;
    n1 = tmp;
  }

  Real2 N;
  Real norm_N = math::sqrt((n1.y - n0.y) * (n1.y - n0.y) + (n1.x - n0.x) * (n1.x - n0.x));
  N.x = (n1.y - n0.y) / norm_N;
  N.y = (n0.x - n1.x) / norm_N;
  return N;
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the normalized triangle normal for a given face.
 *
 * This method calculates normal vector to the triangle defined by nodes,
 * of the face and normalizes it, and ensures the correct orientation.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real3
computeNormalTriangle(FaceLocalId face_lid,
                      IndexedFaceNodeConnectivityView fn_cv,
                      Accelerator::VariableNodeReal3InView in_node_coord,
                      FaceInfoListView faces_infos)
{

  Real3 n0 = in_node_coord[fn_cv.nodeId(face_lid, 0)];
  Real3 n1 = in_node_coord[fn_cv.nodeId(face_lid, 1)];
  Real3 n2 = in_node_coord[fn_cv.nodeId(face_lid, 2)];

  if (!faces_infos.isSubDomainBoundaryOutside(face_lid))
    std::swap(n0, n1);

  Real3 edge1 = { n1.x - n0.x, n1.y - n0.y, n1.z - n0.z };
  Real3 edge2 = { n2.x - n0.x, n2.y - n0.y, n2.z - n0.z };

  Real3 normal = {
    edge1.y * edge2.z - edge1.z * edge2.y,
    edge1.z * edge2.x - edge1.x * edge2.z,
    edge1.x * edge2.y - edge1.y * edge2.x
  };

  Real norm = math::sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
  return { normal.x / norm, normal.y / norm, normal.z / norm };
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the unit normal of a quadrilateral face using Newell's method.
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real3
computeNormalQuad(FaceLocalId face_lid,
                  const IndexedFaceNodeConnectivityView& fn_cv,
                  const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 normal = Real3::zero();
  const Int32 nb_node = fn_cv.nbNode(face_lid);
  for (Int32 i = 0; i < nb_node; ++i) {
    const Real3 current = in_node_coord[fn_cv.nodeId(face_lid, i)];
    const Real3 next = in_node_coord[fn_cv.nodeId(face_lid, (i + 1) % nb_node)];
    normal.x += (current.y - next.y) * (current.z + next.z);
    normal.y += (current.z - next.z) * (current.x + next.x);
    normal.z += (current.x - next.x) * (current.y + next.y);
  }
  return normal / normal.normL2();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane::FemUtils::Gpu::MeshOperation

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils::Gpu::FeOperation2D
{
/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the gradients of given scalar function U for P1 triangles.
 *
 * This method calculates gradient operator ∇ Ui for a given P1 cell
 * with i = 1,..,3 for the three scalar values of Ui hence at cell nodes.
 * The output is ∇ Ui is P0 (piece-wise constant) hence Real3 value
 * per cell
 *
 *         ∇ Ui = [ ∂U/∂𝑥   ∂U/∂𝑦   ∂U/∂𝑧 ]
 *
 * @param cell_lid The Tria3 cell local id.
 * @param in_node_coord The coordinates of the mesh nodes.
 * @param in_u The variable Ui defined at the nodes.
 *
 * @return A Real3 vector of the gradient ∇Ui = {∂U/∂𝑥, ∂U/∂𝑦, 0} at the cell center.
 *
 * @note we can adapt the same for 3D by filling the third component
 */
/*---------------------------------------------------------------------------*/
ARCCORE_HOST_DEVICE inline Real3
computeGradientTria3(CellLocalId cell_lid,
                      const IndexedCellNodeConnectivityView& cn_cv,
                      const Accelerator::VariableNodeReal3InView& in_node_coord,
                      const Accelerator::VariableNodeRealInView&  in_u)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];

  Real u0 = in_u[cn_cv.nodeId(cell_lid, 0)];
  Real u1 = in_u[cn_cv.nodeId(cell_lid, 1)];
  Real u2 = in_u[cn_cv.nodeId(cell_lid, 2)];

  Real A2 = ((n1.x - n0.x) * (n2.y - n0.y) - (n2.x - n0.x) * (n1.y - n0.y));

  return { (u0 * (n1.y - n2.y) + u1 * (n2.y - n0.y) + u2 * (n0.y - n1.y)) / A2, (u0 * (n2.x - n1.x) + u1 * (n0.x - n2.x) + u2 * (n1.x - n0.x)) / A2, 0 };
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the gradients of given vector function U for P1 triangles.
 *
 * This method calculates gradient operator ∇ Ui for a given P1 cell
 * with i = 1,..,3 for the three vector values of Ui hence at cell nodes.
 * The output is ∇ Ui is P0 (piece-wise constant) hence Real3x3 value
 * per cell
 *
 *         ∇ Ui = [ ∂U/∂𝑥   ∂U/∂𝑦   ∂U/∂𝑧 ]
 *
* @param cell_lid The Tria3 cell local id.
 * @param in_node_coord The coordinates of the mesh nodes.
 * @param in_u The variable Ui defined at the nodes.
 *
 * @return A Real3x3 vector of the gradient ∇Ui = {∂U/∂𝑥, ∂U/∂𝑦, 0} at the cell center.
 *
 * @note we can adapt the same for 3D by filling the third component
 */
/*---------------------------------------------------------------------------*/
ARCCORE_HOST_DEVICE inline Real3x3
computeGradientTria3(CellLocalId cell_lid,
                      const IndexedCellNodeConnectivityView& cn_cv,
                      const Accelerator::VariableNodeReal3InView& in_node_coord,
                      const Accelerator::VariableNodeReal3InView& in_u)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];

  Real3  u0 = in_u[cn_cv.nodeId(cell_lid, 0)];
  Real3  u1 = in_u[cn_cv.nodeId(cell_lid, 1)];
  Real3  u2 = in_u[cn_cv.nodeId(cell_lid, 2)];

  Real A2 = ((n1.x - n0.x) * (n2.y - n0.y) - (n2.x - n0.x) * (n1.y - n0.y));

  Real3 d_ux = { (u0.x * (n1.y - n2.y) + u1.x * (n2.y - n0.y) + u2.x * (n0.y - n1.y)) / A2, (u0.x * (n2.x - n1.x) + u1.x * (n0.x - n2.x) + u2.x * (n1.x - n0.x)) / A2, 0 };
  Real3 d_uy = { (u0.y * (n1.y - n2.y) + u1.y * (n2.y - n0.y) + u2.y * (n0.y - n1.y)) / A2, (u0.y * (n2.x - n1.x) + u1.y * (n0.x - n2.x) + u2.y * (n1.x - n0.x)) / A2, 0 };
  Real3 d_uz = {0. , 0. , 0. };
  Real3x3 grad = { d_ux, d_uy, d_uz };

  return grad;
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the 𝑥 gradients of basis functions 𝐍 for ℙ1 triangles.
 *
 * This method calculates gradient operator ∂/∂𝑥 of 𝑁ᵢ for a given ℙ1
 * cell with i = 1,..,3 for the three shape function  𝑁ᵢ  hence output
 * is a vector of size 3
 *
 *         ∂𝐍/∂𝑥 = [ ∂𝑁₁/∂𝑥  ∂𝑁₂/∂𝑥  ∂𝑁₃/∂𝑥 ]
 *
 *         ∂𝐍/∂𝑥 = 1/(2𝐴) [ y2-y3  y3−y1  y1−y2 ]
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real3
computeGradientXTria3(CellLocalId cell_lid,
                      const IndexedCellNodeConnectivityView& cn_cv,
                      const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];

  auto A2 = ((n1.x - n0.x) * (n2.y - n0.y) - (n2.x - n0.x) * (n1.y - n0.y));

  return { (n1.y - n2.y) / A2, (n2.y - n0.y) / A2, (n0.y - n1.y) / A2 };
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Computes the 𝑦 gradients of basis functions 𝐍 for ℙ1 triangles.
 *
 * This method calculates gradient operator ∂/∂𝑦 of 𝑁ᵢ for a given ℙ1
 * cell with i = 1,..,3 for the three shape function  𝑁ᵢ  hence output
 * is a vector of size 3
 *
 *         ∂𝐍/∂𝑥 = [ ∂𝑁₁/∂𝑦  ∂𝑁₂/∂𝑦  ∂𝑁₃/∂𝑦 ]
 *
 *         ∂𝐍/∂𝑥 = 1/(2𝐴) [ 𝑥₃−𝑥₂  𝑥₁−𝑥₃  𝑥₂−𝑥₁ ]
 */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real3
computeGradientYTria3(CellLocalId cell_lid,
                      const IndexedCellNodeConnectivityView& cn_cv,
                      const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];

  auto A2 = ((n1.x - n0.x) * (n2.y - n0.y) - (n2.x - n0.x) * (n1.y - n0.y));

  return { (n2.x - n1.x) / A2, (n0.x - n2.x) / A2, (n1.x - n0.x) / A2 };
}

/*---------------------------------------------------------------------------*/
/**
 * @brief Quad Gauss point information structure for 2D quadrilateral elements.
 *
 * This structure holds the derivatives of shape functions with respect to
 * physical coordinates (𝑥, 𝑦) and the determinant of the Jacobian.
/*---------------------------------------------------------------------------*/
template <Int32 N> struct QuadGaussPointInfo
{
  RealVector<N> dN_dx; // Derivatives of shape functions in 𝑥 {∂𝑁₁/∂𝑥  ∂𝑁₂/∂𝑥  ∂𝑁₃/∂𝑥  ... ∂𝑁ₙ/∂𝑥}
  RealVector<N> dN_dy; // Derivatives of shape functions in 𝑦 {∂𝑁₁/∂𝑦  ∂𝑁₂/∂𝑦  ∂𝑁₃/∂𝑦  ... ∂𝑁ₙ/∂𝑦}
  Real det_j; // Determinant of the Jacobian matrix at the Gauss point.
};

template <Int32 N> ARCCORE_HOST_DEVICE inline QuadGaussPointInfo<N>
_computeQuadGradientsAndJacobian(CellLocalId cell_lid,
                                 const IndexedCellNodeConnectivityView& cn_cv,
                                 const Accelerator::VariableNodeReal3InView& in_node_coord,
                                 const Arcane::FemUtils::ShapeFunctions::ReferenceGradients2D<N>& reference_gradients)
{
  // Jacobian calculation 𝑱
  //    𝑱 = [ 𝒋₀₀  𝒋₀₁ ] = [ ∂𝑥/∂ξ  ∂𝑦/∂ξ ]
  //        [ 𝒋₁₀  𝒋₁₁ ]   [ ∂𝑥/∂η  ∂𝑦/∂η ]
  //
  // The Jacobian is computed as follows:
  //   𝒋₀₀ = ∑ (∂𝑁ᵢ/∂ξ * 𝑥ᵢ) ∀ 𝑖= 𝟏,……,N
  //   𝒋₀₁ = ∑ (∂𝑁ᵢ/∂ξ * 𝑦ᵢ) ∀ 𝑖= 𝟏,……,N
  //   𝒋₁₀ = ∑ (∂𝑁ᵢ/∂η * 𝑦ᵢ) ∀ 𝑖= 𝟏,……,N
  //   𝒋₁₁ = ∑ (∂𝑁ᵢ/∂η * 𝑥ᵢ) ∀ 𝑖= 𝟏,……,N
  Real2x2 J;
  J[0][0] = 0.0; J[0][1] = 0.0;
  J[1][0] = 0.0; J[1][1] = 0.0;

  for (Int8 a = 0; a < N; ++a) {
    const auto& coord = in_node_coord[cn_cv.nodeId(cell_lid, a)];
    J[0][0] += reference_gradients.dN_dxi[a] * coord.x;
    J[0][1] += reference_gradients.dN_dxi[a] * coord.y;
    J[1][0] += reference_gradients.dN_deta[a] * coord.x;
    J[1][1] += reference_gradients.dN_deta[a] * coord.y;
  }

  // Determinant of the Jacobian
  const Real detJ = J[0][0] * J[1][1] - J[0][1] * J[1][0];

  // TODO : Handle non-positive Jacobian determinant case appropriately for GPU execution.
  //if (detJ <= 0.0) {
  //  ARCANE_FATAL("Invalid (non-positive) Jacobian determinant: {0}", detJ);
  //}

  // Inverse of the Jacobian
  //    𝑱⁻¹ = [ invJ00 invJ01 ]
  //          [ invJ10 invJ11 ]
  const Real invJ00 = J[1][1] / detJ;
  const Real invJ01 = -J[0][1] / detJ;
  const Real invJ10 = -J[1][0] / detJ;
  const Real invJ11 = J[0][0] / detJ;

  //   Gradients in physical space (∂𝐍/∂𝑥, ∂𝐍/∂𝑦)
  //    {∂𝐍/∂𝑥} = [J]⁻¹ {∂𝐍/∂ξ}
  //    {∂𝐍/∂𝑦}         {∂𝐍/∂η}
  RealVector<N> dN_dx_result, dN_dy_result;
  for (Int8 a = 0; a < N; ++a) {
    dN_dx_result(a) = invJ00 * reference_gradients.dN_dxi[a] + invJ01 * reference_gradients.dN_deta[a];
    dN_dy_result(a) = invJ10 * reference_gradients.dN_dxi[a] + invJ11 * reference_gradients.dN_deta[a];
  }

  return { dN_dx_result, dN_dy_result, detJ };
}

ARCCORE_HOST_DEVICE inline QuadGaussPointInfo<4>
computeGradientsAndJacobianQuad4Gpu(CellLocalId cell_lid,
                                    const IndexedCellNodeConnectivityView& cn_cv,
                                    const Accelerator::VariableNodeReal3InView& in_node_coord,
                                    Real xi, Real eta)
{
  const auto reference_gradients = Arcane::FemUtils::ShapeFunctions::computeReferenceGradientsQuad4(xi, eta);
  return _computeQuadGradientsAndJacobian<4>(cell_lid, cn_cv, in_node_coord, reference_gradients);
}

ARCCORE_HOST_DEVICE inline QuadGaussPointInfo<8>
computeGradientsAndJacobianQuad8Gpu(CellLocalId cell_lid,
                                    const IndexedCellNodeConnectivityView& cn_cv,
                                    const Accelerator::VariableNodeReal3InView& in_node_coord,
                                    Real xi, Real eta)
{
  const auto reference_gradients = Arcane::FemUtils::ShapeFunctions::computeReferenceGradientsQuad8(xi, eta);
  return _computeQuadGradientsAndJacobian<8>(cell_lid, cn_cv, in_node_coord, reference_gradients);
}

ARCCORE_HOST_DEVICE inline QuadGaussPointInfo<9>
computeGradientsAndJacobianQuad9Gpu(CellLocalId cell_lid,
                                    const IndexedCellNodeConnectivityView& cn_cv,
                                    const Accelerator::VariableNodeReal3InView& in_node_coord,
                                    Real xi, Real eta)
{
  const auto reference_gradients = Arcane::FemUtils::ShapeFunctions::computeReferenceGradientsQuad9(xi, eta);
  return _computeQuadGradientsAndJacobian<9>(cell_lid, cn_cv, in_node_coord, reference_gradients);
}

ARCCORE_HOST_DEVICE inline QuadGaussPointInfo<9>
computeGradientsAndJacobianQuad9Gpu(CellLocalId cell_lid,
                                    const IndexedCellNodeConnectivityView& cn_cv,
                                    const Accelerator::VariableNodeReal3InView& in_node_coord,
                                    const Arcane::FemUtils::ShapeFunctions::ReferenceGradients2D<9>& reference_gradients)
{
  return _computeQuadGradientsAndJacobian<9>(cell_lid, cn_cv, in_node_coord, reference_gradients);
}

} // namespace Arcane::FemUtils::Gpu::FeOperation2D

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils::Gpu::FeOperation3D
{

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*-------------------------------------------------------------------------*/
/**
 * @brief Computes the X gradients of basis functions 𝐍 for ℙ1 Tetrahedron.
 *
 * This method calculates gradient operator ∂/∂𝑥 of 𝑁ᵢ for a given ℙ1
 * cell with i = 1,..,4 for the four shape function  𝑁ᵢ  hence output
 * is a vector of size 4
 *
 *         ∂𝐍/∂𝑥 = [ ∂𝑁₁/∂𝑥  ∂𝑁₂/∂𝑥  ∂𝑁₃/∂𝑥  ∂𝑁₄/∂𝑥 ]
 *
 *         ∂𝐍/∂𝑥 = 1/(6𝑉) [ b0  b1  b2  b3 ]
 *
 * where:
 *    b0 = (n1.y * (n3.z - n2.z) + n2.y * (n1.z - n3.z) + n3.y * (n2.z - n1.z)),
 *    b1 = (n0.y * (n2.z - n3.z) + n2.y * (n3.z - n0.z) + n3.y * (n0.z - n2.z)),
 *    b2 = (n0.y * (n3.z - n1.z) + n1.y * (n0.z - n3.z) + n3.y * (n1.z - n0.z)),
 *    b3 = (n0.y * (n1.z - n2.z) + n1.y * (n2.z - n0.z) + n2.y * (n0.z - n1.z)).
 *
 */
/*-------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real4
computeGradientXTetra4(CellLocalId cell_lid,
                       const IndexedCellNodeConnectivityView& cn_cv,
                       const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];
  Real3 n3 = in_node_coord[cn_cv.nodeId(cell_lid, 3)];

  Real3 v0 = n1 - n0;
  Real3 v1 = n2 - n0;
  Real3 v2 = n3 - n0;

  // 6 x Volume of tetrahedron
  Real V6 = math::abs(math::dot(v0, math::cross(v1, v2)));

  Real4 dx{};

  dx[0] = (n1.y * (n3.z - n2.z) + n2.y * (n1.z - n3.z) + n3.y * (n2.z - n1.z)) / V6;
  dx[1] = (n0.y * (n2.z - n3.z) + n2.y * (n3.z - n0.z) + n3.y * (n0.z - n2.z)) / V6;
  dx[2] = (n0.y * (n3.z - n1.z) + n1.y * (n0.z - n3.z) + n3.y * (n1.z - n0.z)) / V6;
  dx[3] = (n0.y * (n1.z - n2.z) + n1.y * (n2.z - n0.z) + n2.y * (n0.z - n1.z)) / V6;

  return dx;
};

/*-------------------------------------------------------------------------*/
/**
 * @brief Computes the Y gradients of basis functions 𝐍 for ℙ1 Tetrahedron.
 *
 * This method calculates gradient operator ∂/∂𝑦 of 𝑁ᵢ for a given ℙ1
 * cell with i = 1,..,4 for the four shape functions 𝑁ᵢ, hence the output
 * is a vector of size 4.
 *
 *         ∂𝐍/∂𝑦 = [ ∂𝑁₁/∂𝑦  ∂𝑁₂/∂𝑦  ∂𝑁₃/∂𝑦  ∂𝑁₄/∂𝑦 ]
 *
 *         ∂𝐍/∂𝑦 = 1/(6𝑉) [ c0  c1  c2  c3 ]
 *
 * where:
 *    c0 = (n1.z * (n3.x - n2.x) + n2.z * (n1.x - n3.x) + n3.z * (n2.x - n1.x)),
 *    c1 = (n0.z * (n2.x - n3.x) + n2.z * (n3.x - n0.x) + n3.z * (n0.x - n2.x)),
 *    c2 = (n0.z * (n3.x - n1.x) + n1.z * (n0.x - n3.x) + n3.z * (n1.x - n0.x)),
 *    c3 = (n0.z * (n1.x - n2.x) + n1.z * (n2.x - n0.x) + n2.z * (n0.x - n1.x)).
 *
 */
/*-------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real4
computeGradientYTetra4(CellLocalId cell_lid,
                       const IndexedCellNodeConnectivityView& cn_cv,
                       const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];
  Real3 n3 = in_node_coord[cn_cv.nodeId(cell_lid, 3)];

  Real3 v0 = n1 - n0;
  Real3 v1 = n2 - n0;
  Real3 v2 = n3 - n0;

  // 6 x Volume of tetrahedron
  Real V6 = math::abs(math::dot(v0, math::cross(v1, v2)));

  Real4 dy{};

  dy[0] = (n1.z * (n3.x - n2.x) + n2.z * (n1.x - n3.x) + n3.z * (n2.x - n1.x)) / V6;
  dy[1] = (n0.z * (n2.x - n3.x) + n2.z * (n3.x - n0.x) + n3.z * (n0.x - n2.x)) / V6;
  dy[2] = (n0.z * (n3.x - n1.x) + n1.z * (n0.x - n3.x) + n3.z * (n1.x - n0.x)) / V6;
  dy[3] = (n0.z * (n1.x - n2.x) + n1.z * (n2.x - n0.x) + n2.z * (n0.x - n1.x)) / V6;

  return dy;
}

/*-------------------------------------------------------------------------*/
/**
 * @brief Computes the 𝑧 gradients of basis functions 𝐍 for ℙ1 Tetrahedron.
 *
 * This method calculates gradient operator ∂/∂𝑧 of 𝑁ᵢ for a given ℙ1
 * cell with i = 1,..,4 for the four shape functions 𝑁ᵢ, hence the output
 * is a vector of size 4.
 *
 *         ∂𝐍/∂𝑧 = [ ∂𝑁₁/∂𝑧  ∂𝑁₂/∂𝑧  ∂𝑁₃/∂𝑧  ∂𝑁₄/∂𝑧 ]
 *
 *         ∂𝐍/∂𝑧 = 1/(6𝑉) [ d0  d1  d2  d3 ]
 *
 * where:
 *    d0 = (n1.x * (n3.y - n2.y) + n2.x * (n1.y - n3.y) + n3.x * (n2.y - n1.y)),
 *    d1 = (n0.x * (n2.y - n3.y) + n2.x * (n3.y - n0.y) + n3.x * (n0.y - n2.y)),
 *    d2 = (n0.x * (n3.y - n1.y) + n1.x * (n0.y - n3.y) + n3.x * (n1.y - n0.y)),
 *    d3 = (n0.x * (n1.y - n2.y) + n1.x * (n2.y - n0.y) + n2.x * (n0.y - n1.y)).
 *
 */
/*-------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline Real4
computeGradientZTetra4(CellLocalId cell_lid,
                       const IndexedCellNodeConnectivityView& cn_cv,
                       const Accelerator::VariableNodeReal3InView& in_node_coord)
{
  Real3 n0 = in_node_coord[cn_cv.nodeId(cell_lid, 0)];
  Real3 n1 = in_node_coord[cn_cv.nodeId(cell_lid, 1)];
  Real3 n2 = in_node_coord[cn_cv.nodeId(cell_lid, 2)];
  Real3 n3 = in_node_coord[cn_cv.nodeId(cell_lid, 3)];

  auto v0 = n1 - n0;
  auto v1 = n2 - n0;
  auto v2 = n3 - n0;

  // 6 x Volume of tetrahedron
  Real V6 = math::abs(math::dot(v0, math::cross(v1, v2)));

  Real4 dz{};

  dz[0] = (n1.x * (n3.y - n2.y) + n2.x * (n1.y - n3.y) + n3.x * (n2.y - n1.y)) / V6;
  dz[1] = (n0.x * (n2.y - n3.y) + n2.x * (n3.y - n0.y) + n3.x * (n0.y - n2.y)) / V6;
  dz[2] = (n0.x * (n3.y - n1.y) + n1.x * (n0.y - n3.y) + n3.x * (n1.y - n0.y)) / V6;
  dz[3] = (n0.x * (n1.y - n2.y) + n1.x * (n2.y - n0.y) + n2.x * (n0.y - n1.y)) / V6;

  return dz;
};

/*---------------------------------------------------------------------------*/
/**
  * @brief Holds information for a hexahedral element at a single Gauss point.
  *
  * This includes the gradients of the shape functions in the physical space (𝑥,𝑦,𝑧)
  * and the determinant of the Jacobian matrix.
  */
/*---------------------------------------------------------------------------*/
template <Int32 N> struct HexaGaussPointInfo
{
  RealVector<N> dN_dx; // Derivatives of shape functions in x.
  RealVector<N> dN_dy; // Derivatives of shape functions in y.
  RealVector<N> dN_dz; // Derivatives of shape functions in z.
  Real det_j; // Determinant of the Jacobian matrix at the Gauss point.
};

template <Int32 N> ARCCORE_HOST_DEVICE inline HexaGaussPointInfo<N>
_computeHexaGradientsAndJacobian(CellLocalId cell_lid,
                                 const IndexedCellNodeConnectivityView& cn_cv,
                                 const Accelerator::VariableNodeReal3InView& in_node_coord,
                                 const Arcane::FemUtils::ShapeFunctions::ReferenceGradients3D<N>& reference_gradients)
{
  Real3x3 J;
  for (Int8 a = 0; a < N; ++a) {
    const Real3& n_coord = in_node_coord[cn_cv.nodeId(cell_lid, a)];
    J[0][0] += reference_gradients.dN_dxi[a] * n_coord.x;
    J[0][1] += reference_gradients.dN_dxi[a] * n_coord.y;
    J[0][2] += reference_gradients.dN_dxi[a] * n_coord.z;
    J[1][0] += reference_gradients.dN_deta[a] * n_coord.x;
    J[1][1] += reference_gradients.dN_deta[a] * n_coord.y;
    J[1][2] += reference_gradients.dN_deta[a] * n_coord.z;
    J[2][0] += reference_gradients.dN_dzeta[a] * n_coord.x;
    J[2][1] += reference_gradients.dN_dzeta[a] * n_coord.y;
    J[2][2] += reference_gradients.dN_dzeta[a] * n_coord.z;
  }

  const Real detJ = math::matrixDeterminant(J);
  const Real3x3 invJ = math::inverseMatrix(J, detJ);

  RealVector<N> dN_dx_result;
  RealVector<N> dN_dy_result;
  RealVector<N> dN_dz_result;
  for (Int8 a = 0; a < N; ++a) {
    dN_dx_result(a) = invJ[0][0] * reference_gradients.dN_dxi[a] + invJ[0][1] * reference_gradients.dN_deta[a] + invJ[0][2] * reference_gradients.dN_dzeta[a];
    dN_dy_result(a) = invJ[1][0] * reference_gradients.dN_dxi[a] + invJ[1][1] * reference_gradients.dN_deta[a] + invJ[1][2] * reference_gradients.dN_dzeta[a];
    dN_dz_result(a) = invJ[2][0] * reference_gradients.dN_dxi[a] + invJ[2][1] * reference_gradients.dN_deta[a] + invJ[2][2] * reference_gradients.dN_dzeta[a];
  }

  return { dN_dx_result, dN_dy_result, dN_dz_result, detJ };
}

/*---------------------------------------------------------------------------*/
/**
  * @brief Computes shape function gradients and the Jacobian determinant for a Hexa8 element.
  *
  * @param cell_lid The local ID of the cell in the mesh.
  * @param cn_cv The connectivity view for the cell nodes.
  * @param in_node_coord The coordinates of the mesh nodes.
  * @param xi The ξ coordinate of the evaluation point (-1 to 1).
  * @param eta The η coordinate of the evaluation point (-1 to 1).
  * @param zeta The ζ coordinate of the evaluation point (-1 to 1).
  * @return A HexaGaussPointInfo<8> struct containing the gradients and Jacobian determinant.
  */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline HexaGaussPointInfo<8>
computeGradientsAndJacobianHexa8Gpu(CellLocalId cell_lid,
                                    const IndexedCellNodeConnectivityView& cn_cv,
                                    const Accelerator::VariableNodeReal3InView& in_node_coord,
                                    Real xi, Real eta, Real zeta)
{
  const auto reference_gradients = Arcane::FemUtils::ShapeFunctions::computeReferenceGradientsHexa8(xi, eta, zeta);
  return _computeHexaGradientsAndJacobian<8>(cell_lid, cn_cv, in_node_coord, reference_gradients);
}

/*---------------------------------------------------------------------------*/
/**
  * @brief Computes shape function gradients and the Jacobian determinant for a Hexa20 element.
  *
  * @param cell_lid The local ID of the cell in the mesh.
  * @param cn_cv The connectivity view for the cell nodes.
  * @param in_node_coord The coordinates of the mesh nodes.
  * @param xi The ξ coordinate of the evaluation point (-1 to 1).
  * @param eta The η coordinate of the evaluation point (-1 to 1).
  * @param zeta The ζ coordinate of the evaluation point (-1 to 1).
  * @return A HexaGaussPointInfo<20> struct containing the gradients and Jacobian determinant.
  */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline HexaGaussPointInfo<20>
computeGradientsAndJacobianHexa20Gpu(CellLocalId cell_lid,
                                     const IndexedCellNodeConnectivityView& cn_cv,
                                     const Accelerator::VariableNodeReal3InView& in_node_coord,
                                     Real xi, Real eta, Real zeta)
{
  const auto reference_gradients = Arcane::FemUtils::ShapeFunctions::computeReferenceGradientsHexa20(xi, eta, zeta);
  return _computeHexaGradientsAndJacobian<20>(cell_lid, cn_cv, in_node_coord, reference_gradients);
}

/*---------------------------------------------------------------------------*/
/**
  * @brief Computes shape function gradients and the Jacobian determinant for a Hexa27 element.
  *
  * @param cell_lid The local ID of the cell in the mesh.
  * @param cn_cv The connectivity view for the cell nodes.
  * @param in_node_coord The coordinates of the mesh nodes.
  * @param xi The ξ coordinate of the evaluation point (-1 to 1).
  * @param eta The η coordinate of the evaluation point (-1 to 1).
  * @param zeta The ζ coordinate of the evaluation point (-1 to 1).
  * @return A HexaGaussPointInfo<27> struct containing the gradients and Jacobian determinant.
  */
/*---------------------------------------------------------------------------*/

ARCCORE_HOST_DEVICE inline HexaGaussPointInfo<27>
computeGradientsAndJacobianHexa27Gpu(CellLocalId cell_lid,
                                     const IndexedCellNodeConnectivityView& cn_cv,
                                     const Accelerator::VariableNodeReal3InView& in_node_coord,
                                     Real xi, Real eta, Real zeta)
{
  const auto reference_gradients = Arcane::FemUtils::ShapeFunctions::computeReferenceGradientsHexa27(xi, eta, zeta);
  return _computeHexaGradientsAndJacobian<27>(cell_lid, cn_cv, in_node_coord, reference_gradients);
}

} // namespace Arcane::FemUtils::Gpu::FeOperation3D

/*-------------------------------------------------------------------------*/
/*-------------------------------------------------------------------------*/

namespace Arcane::FemUtils::Gpu
{

/*-------------------------------------------------------------------------*/
/*-------------------------------------------------------------------------*/

class BoundaryConditionsHelpers
{
 public:

  template <class Function>
  static void applyConstantSourceToRhsBase(Function computeSpatialIntegral, Real qdot,
                                           RunQueue* queue, VariableDoFReal& rhs_variable_na, IMesh* mesh,
                                           const FemDoFsOnNodes& dofs_on_nodes, const VariableNodeReal3& node_coord)
  {
    ARCANE_CHECK_PTR(queue);
    ARCANE_CHECK_PTR(mesh);
    ARCANE_CHECK_PTR(computeSpatialIntegral);

    UnstructuredMeshConnectivityView connectivity_view;
    connectivity_view.setMesh(mesh);
    NodeInfoListView nodes_infos(mesh->nodeFamily());
    auto node_dof(dofs_on_nodes.nodeDoFConnectivityView());
    auto cn_cv = connectivity_view.cellNode();
    auto nc_cv = connectivity_view.nodeCell();

    auto command = Accelerator::makeCommand(queue);

    auto in_out_rhs_variable_na = Accelerator::viewInOut(command, rhs_variable_na);
    auto in_node_coord = Accelerator::viewIn(command, node_coord);

    // Iterate over all nodes and compute the contribution to the RHS
    command << RUNCOMMAND_ENUMERATE(NodeLocalId, node_lid, mesh->allNodes())
    {
      if (nodes_infos.isOwn(node_lid)) {
        Real sum = 0.0;
        for (CellLocalId cell_lid : nc_cv.cells(node_lid)) {
          Real domain = computeSpatialIntegral(cell_lid, cn_cv, in_node_coord);
          sum += qdot * domain / cn_cv.nbItem(cell_lid);
        }
        in_out_rhs_variable_na[node_dof.dofId(node_lid, 0)] = sum;
      }
    };
  }

  static void
  applyDirichletToNodeGroupRhsOnly(Int32 dof_index, Real value, RunQueue* queue,
                                   IMesh* mesh, DoFLinearSystem& linear_system, const FemDoFsOnNodes& dofs_on_nodes,
                                   const NodeGroup& node_group);

  static void
  applyDirichletToNodeGroupViaPenalty(Int32 dof_index, Real value, Real penalty, RunQueue* queue,
                                      IMesh* mesh, DoFLinearSystem& linear_system, const FemDoFsOnNodes& dofs_on_nodes,
                                      const NodeGroup& node_group);

  static void
  applyDirichletToNodeGroupViaRowOrRowColumnElimination(Byte elimination_type, Int32 dof_index, Real value, RunQueue* queue,
                                                        DoFLinearSystem& linear_system, const FemDoFsOnNodes& dofs_on_nodes,
                                                        const NodeGroup& node_group);
};

/*-------------------------------------------------------------------------*/
/*-------------------------------------------------------------------------*/

class BoundaryConditions
{
 public:

  /*!
   * \brief Returns the North, South, East, and West node unique IDs, in that order.
   *
   * The closest mesh node to the hypocenter is the center. The four source nodes
   * are selected from its edge neighbors. East is +X and West is -X. North and
   * South follow the Y axis in 2D and the Z axis in 3D.
   *
   * Collective over the mesh communicator. Uses the subdomain's default
   * accelerator queue and returns the same global IDs on every rank.
   */
  static FixedArray<Int64, 4> findDoubleCoupleNodes(IMesh* mesh, Real3 hypocenter, RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies Dirichlet boundary conditions to RHS and LHS.
   *
   * - For LHS matrix `𝐀`, the diagonal term for the Dirichlet DOF is set to `𝑃`.
   * - For RHS vector `𝐛`, the Dirichlet DOF term is scaled by `𝑃`.
   */
  /*---------------------------------------------------------------------------*/

  static void
  applyDirichletToLhsAndRhs(BC::IDirichletBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                            DoFLinearSystem& linear_system,
                            IMesh* mesh, Accelerator::RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies Point Dirichlet boundary conditions to RHS and LHS.
   *
   * - For LHS matrix `𝐀`, the diagonal term for the Dirichlet DOF is set to `𝑃`.
   * - For RHS vector `𝐛`, the Dirichlet DOF term is scaled by `𝑃`.
   */
  /*---------------------------------------------------------------------------*/

  static void
  applyPointDirichletToLhsAndRhs(BC::IDirichletPointCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                 DoFLinearSystem& linear_system,
                                 IMesh* mesh, RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies Dirichlet boundary conditions to RHS.
   *
   * - For RHS vector `𝐛`, the Dirichlet DOF term is scaled by `𝑃`.
   */
  /*---------------------------------------------------------------------------*/

  static void
  applyDirichletToRhs(BC::IDirichletBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                      DoFLinearSystem& linear_system,
                      IMesh* mesh, Accelerator::RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies Point Dirichlet boundary conditions to RHS.
   *
   * - For RHS vector `𝐛`, the Dirichlet DOF term is scaled by `𝑃`.
   */
  /*---------------------------------------------------------------------------*/

  static void
  applyPointDirichletToRhs(BC::IDirichletPointCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                           DoFLinearSystem& linear_system,
                           IMesh* mesh, Accelerator::RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies a constant source term to the RHS vector.
   *
   * This method adds a constant source term `qdot` to the RHS vector for each
   * node in the mesh. The contribution to each node is weighted by the area of
   * the cell and evenly distributed among the number of nodes of the cell.
   *
   */
  /*---------------------------------------------------------------------------*/

  static void applyConstantSourceToRhs(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                       const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                       IMesh* mesh, Accelerator::RunQueue* queue);
  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies Neumann conditions to the right-hand side (RHS) values.
   *
   * This method updates the RHS values of the finite element method equations
   * based on the provided Neumann boundary condition. The boundary condition
   * can specify a value or its components along the x and y directions.
   *
   */
  /*---------------------------------------------------------------------------*/

  static void applyNeumannToRhs(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                IMesh* mesh, Accelerator::RunQueue* queue);

};

//! Reads the constant traction components specified for this boundary condition.
bool readTraction(BC::ITractionBoundaryCondition* bs, Int32 dimension, Real3& traction);

class BoundaryConditions2D
{
 public:

  static void applyBodyForceToRhsTria3(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyBodyForceToRhsQuad4(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyBodyForceToRhsQuad8(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyBodyForceToRhsQuad9(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies a constant source term to the RHS vector.
   *
   * This method adds a constant source term `qdot` to the RHS vector for each
   * node in the mesh. The contribution to each node is weighted by the area of
   * the cell and evenly distributed among the number of nodes of the cell.
   *
   */
  /*---------------------------------------------------------------------------*/

  static void applyConstantSourceToRhsTria3(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                       const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                       IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyConstantSourceToRhsQuad4(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                            const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                            IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyConstantSourceToRhsQuad8(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                            const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                            IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyConstantSourceToRhsQuad9(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                            const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                            IMesh* mesh, Accelerator::RunQueue* queue);
  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies Neumann conditions to the right-hand side (RHS) values.
   *
   * This method updates the RHS values of the finite element method equations
   * based on the provided Neumann boundary condition. The boundary condition
   * can specify a value or its components along the x and y directions.
   *
   */
  /*---------------------------------------------------------------------------*/

  static void applyNeumannToRhsTria3(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyNeumannToRhsQuad4(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyNeumannToRhsQuad8(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyNeumannToRhsQuad9(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsTria3(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                    const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                    IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsTria3(const FaceGroup& group, Real3 traction, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsQuad4(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                    const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                    IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsQuad4(const FaceGroup& group, Real3 traction, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsQuad8(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                    const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                    IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsQuad9(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                    const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                    IMesh* mesh, Accelerator::RunQueue* queue);
};

class BoundaryConditions3D
{
 public:

  static void applyBodyForceToRhsTetra4(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                       const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                       IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyBodyForceToRhsHexa8(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyBodyForceToRhsHexa20(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyBodyForceToRhsHexa27(Real3 body_force, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies a constant source term to the RHS vector.
   *
   * This method adds a constant source term `qdot` to the RHS vector for each
   * node in the mesh. The contribution to each node is weighted by the area of
   * the cell and evenly distributed among the number of nodes of the cell.
   *
   */
  /*---------------------------------------------------------------------------*/

  static void applyConstantSourceToRhsTetra4(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                       const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                       IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyConstantSourceToRhsHexa8(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                       const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                       IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyConstantSourceToRhsHexa20(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                             const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                             IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyConstantSourceToRhsHexa27(Real qdot, const FemDoFsOnNodes& dofs_on_nodes,
                                             const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                             IMesh* mesh, Accelerator::RunQueue* queue);

  /*---------------------------------------------------------------------------*/
  /**
   * @brief Applies Neumann conditions to the right-hand side (RHS) values.
   *
   * This method updates the RHS values of the finite element method equations
   * based on the provided Neumann boundary condition. The boundary condition
   * can specify a value or its components along the x and y directions.
   *
   */
  /*---------------------------------------------------------------------------*/

  static void applyNeumannToRhsTetra4(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyNeumannToRhsHexa8(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                       const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                       IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyNeumannToRhsHexa20(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyNeumannToRhsHexa27(BC::INeumannBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                      const VariableNodeReal3& node_coord, VariableDoFReal& rhs_variable_na,
                                      IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsTetra4(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsTetra4(const FaceGroup& group, Real3 traction, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsHexa8(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                    const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                    IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsHexa8(const FaceGroup& group, Real3 traction, const FemDoFsOnNodes& dofs_on_nodes,
                                     const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                     IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsHexa20(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                    const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                    IMesh* mesh, Accelerator::RunQueue* queue);

  static void applyTractionToRhsHexa27(BC::ITractionBoundaryCondition* bs, const FemDoFsOnNodes& dofs_on_nodes,
                                    const VariableNodeReal3& node_coord, VariableDoFReal& rhs_values,
                                    IMesh* mesh, Accelerator::RunQueue* queue);
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane::FemUtils::Gpu

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#endif
