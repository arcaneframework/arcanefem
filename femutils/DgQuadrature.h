// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* DgQuadrature.h                                              (C) 2000-2026 */
/*                                                                           */
/* Provides quadrature rules used by discontinuous Galerkin methods.         */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
#ifndef ARCANEFEM_FEMUTILS_DGQUADRATURE_H
#define ARCANEFEM_FEMUTILS_DGQUADRATURE_H
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include "FemUtilsGlobal.h"

#include <arcane/core/Item.h>
#include <arcane/core/VariableTypes.h>
#include <arcane/utils/Array.h>

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace ArcaneFemFunctions
{

using namespace Arcane;

struct DgQuadraturePoint
{
  Real3 point;
  Real weight;
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
/**
 * @brief Provides quadrature rules used by discontinuous Galerkin methods.
 */
class DgQuadrature
{
 public:

  /** @brief One-point centroid quadrature, with zero weight for a degenerate cell. */
  template <typename NodeCoordinates>
  static ARCCORE_HOST_DEVICE DgQuadraturePoint
  computeCellQuadrature2D(NodeLocalIdView nodes, const NodeCoordinates& node_coord)
  {
    if (nodes.size() < 3)
      return {};

    const Real3 origin = node_coord[nodes[0]];
    Real twice_area = 0.0;
    Real3 moment{};

    for (Int32 i = 1; i + 1 < nodes.size(); ++i) {
      const Real3 a = node_coord[nodes[i]] - origin;
      const Real3 b = node_coord[nodes[i + 1]] - origin;
      const Real cross = a.x * b.y - a.y * b.x;
      twice_area += cross;
      moment += cross * (a + b);
    }

    if (twice_area == 0.0)
      return {};

    return { origin + moment / (3.0 * twice_area), 0.5 * math::abs(twice_area) };
  }

  /** @brief One-point midpoint quadrature for a two-dimensional edge. */
  static void
  computeFaceQuadrature2D(Face face, const VariableNodeReal3& node_coord,
                          Array<DgQuadraturePoint>& quadrature);

  /** @brief Two-point Gauss quadrature for a straight edge. */
  static void
  computeQuadraticFaceQuadrature2D(Face face, const VariableNodeReal3& node_coord,
                                  Array<DgQuadraturePoint>& quadrature);

  /** @brief Degree-two quadrature for a planar polygonal face in 3D. */
  static void
  computeFaceQuadrature3D(Face face, const VariableNodeReal3& node_coord,
                          Array<DgQuadraturePoint>& quadrature);

  /** @brief One-point volume centroid quadrature for a closed polyhedron with planar faces. */
  static void
  computeCellQuadrature3D(Cell cell, const VariableNodeReal3& node_coord,
                          Array<DgQuadraturePoint>& quadrature);
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace ArcaneFemFunctions

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#endif
