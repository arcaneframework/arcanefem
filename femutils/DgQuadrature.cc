// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* DgQuadrature.cc                                             (C) 2000-2026 */
/*                                                                           */
/* Provides quadrature rules used by discontinuous Galerkin methods.         */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include "DgQuadrature.h"

#include "MeshOperation.h"

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace ArcaneFemFunctions
{

void DgQuadrature::
computeCellQuadrature2D(Cell cell, const VariableNodeReal3& node_coord,
                        Array<DgQuadraturePoint>& quadrature)
{
  quadrature.clear();

  const Real3 origin = node_coord[cell.nodeId(0)];
  const Int32 nb_node = cell.nbNode();

  Real twice_area = 0.0;
  Real3 moment{};

  for (Int32 i = 1; i + 1 < nb_node; ++i) {
    const Real3 a = node_coord[cell.nodeId(i)] - origin;
    const Real3 b = node_coord[cell.nodeId(i + 1)] - origin;

    const Real cross = a.x * b.y - a.y * b.x;

    twice_area += cross;
    moment += cross * (a + b);
  }

  if (twice_area != 0.0)
    quadrature.add({ origin + moment / (3.0 * twice_area),
                     0.5 * math::abs(twice_area) });
}

/*---------------------------------------------------------------------------*/

void DgQuadrature::
computeFaceQuadrature2D(Face face, const VariableNodeReal3& node_coord,
                        Array<DgQuadraturePoint>& quadrature)
{
  quadrature.clear();
  quadrature.add({ MeshOperation::computeCentroid(face, node_coord),
                   MeshOperation::computeLengthEdge2(face, node_coord) });
}

void DgQuadrature::
computeQuadraticFaceQuadrature2D(Face face, const VariableNodeReal3& node_coord,
                                Array<DgQuadraturePoint>& quadrature)
{
  quadrature.clear();
  Real3 a = node_coord[face.nodeId(0)];
  Real3 edge = node_coord[face.nodeId(1)] - a;
  constexpr Real half_gauss = 0.28867513459481287; // 1 / (2 sqrt(3))
  Real weight = 0.5 * edge.normL2();
  quadrature.add({ a + (0.5 - half_gauss) * edge, weight });
  quadrature.add({ a + (0.5 + half_gauss) * edge, weight });
}

/*---------------------------------------------------------------------------*/

void DgQuadrature::
computeFaceQuadrature3D(Face face, const VariableNodeReal3& node_coord,
                        Array<DgQuadraturePoint>& quadrature)
{
  quadrature.clear();
  const Real3 newell_normal = MeshOperation::computeNewellNormalPolygon3D(face, node_coord);

  // Signed areas cancel overlapping triangles when the center lies outside
  Real3 center = MeshOperation::computeCentroid(face, node_coord);
  for (Int32 i = 0; i < face.nbNode(); ++i) {
    Real3 b = node_coord[face.nodeId(i)];
    Real3 c = node_coord[face.nodeId((i + 1) % face.nbNode())];
    const Real3 triangle_normal = math::cross(b - center, c - center);
    Real triangle_area = 0.5 * triangle_normal.normL2();
    // Skip degenerate triangles
    if (triangle_area <= 1.0e-30)
      continue;
    if (math::dot(triangle_normal, newell_normal) < 0.0)
      triangle_area = -triangle_area;
    Real weight = triangle_area / 3.0;
    quadrature.add({ { (4.0 * center.x + b.x + c.x) / 6.0,
                       (4.0 * center.y + b.y + c.y) / 6.0,
                       (4.0 * center.z + b.z + c.z) / 6.0 },
                     weight });
    quadrature.add({ { (center.x + 4.0 * b.x + c.x) / 6.0,
                       (center.y + 4.0 * b.y + c.y) / 6.0,
                       (center.z + 4.0 * b.z + c.z) / 6.0 },
                     weight });
    quadrature.add({ { (center.x + b.x + 4.0 * c.x) / 6.0,
                       (center.y + b.y + 4.0 * c.y) / 6.0,
                       (center.z + b.z + 4.0 * c.z) / 6.0 },
                     weight });
  }
}

/*---------------------------------------------------------------------------*/

void DgQuadrature::
computeCellQuadrature3D(Cell cell, const VariableNodeReal3& node_coord,
                        Array<DgQuadraturePoint>& quadrature)
{
  quadrature.clear();
  const Real3 center = MeshOperation::computeCentroid(cell, node_coord);
  Real total_volume = 0.0;
  Real3 moment{};

  // Signed tetrahedral moments cancel contributions outside concave cells.
  for (Face face : cell.faces()) {
    const Real3 a = node_coord[face.nodeId(0)] - center;
    for (Int32 i = 1; i + 1 < face.nbNode(); ++i) {
      const Real3 b = node_coord[face.nodeId(i)] - center;
      const Real3 c = node_coord[face.nodeId(i + 1)] - center;
      Real volume = math::dot(a, math::cross(b, c)) / 6.0;
      if (cell == face.frontCell())
        volume *= -1.0;
      // Skip degenerate tetrahedra
      if (math::abs(volume) <= 1.0e-30)
        continue;

      total_volume += volume;
      moment += volume * (a + b + c);
    }
  }
  if (total_volume != 0.0)
    quadrature.add({ center + moment / (4.0 * total_volume), math::abs(total_volume) });
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace ArcaneFemFunctions
