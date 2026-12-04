// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* DgFaceAssembly.h                                            (C) 2000-2026 */
/*                                                                           */
/* Contains helper functions for DG Face assembly  for Elasticity            */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#ifndef ARCANEFEM_ELASTICITY_DG_DGFACEASSEMBLY_H
#define ARCANEFEM_ELASTICITY_DG_DGFACEASSEMBLY_H

#include "FemModule.h"

#include "DgQuadrature.h"
#include "MeshOperation.h"

inline RealMatrix<6, 2> FemModuleElasticityDG::
_basisTractions2D(Real3 normal) const
{
  const Real nx = normal.x;
  const Real ny = normal.y;
  const Real lambda_2mu = lambda + 2.0 * mu;

  return {
    { 0.0, 0.0 },
    { 0.0, 0.0 },
    { lambda_2mu * nx, lambda * ny },
    { mu * ny, mu * nx },
    { mu * ny, mu * nx },
    { lambda * nx, lambda_2mu * ny }
  };
}

inline Real FemModuleElasticityDG::
_facePenalty(Real measure, Cell first, Cell second) const
{
  Real cell_measure = ArcaneFemFunctions::MeshOperation::computeAreaPolygon2D(first, m_node_coord);

  if (!second.null()) {
    Real area_second = ArcaneFemFunctions::MeshOperation::computeAreaPolygon2D(second, m_node_coord);
    cell_measure = math::min(cell_measure, area_second);
  }

  return m_penalty * (lambda + 2.0 * mu) * measure
      / (m_dimension * cell_measure);
}

inline Real FemModuleElasticityDG::
_faceQuadrature(Face face, Array<QuadraturePoint>& quadrature) const
{
  ArcaneFemFunctions::DgQuadrature::computeQuadraticFaceQuadrature2D(face, m_node_coord, quadrature);

  Real measure = 0.0;
  for (const auto& qp : quadrature)
    measure += qp.weight;
  if (!(measure > 0.0) || !std::isfinite(measure))
    ARCANE_FATAL("Face {0} has an invalid measure", face.uniqueId());
  return measure;
}

#endif
