// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* FemModule.h                                                 (C) 2022-2026 */
/*                                                                           */
/* FemModuleElasticityDG class definition.                                   */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
#ifndef ARCANEFEM_ELASTICITY_DG_FEMMODULE_H
#define ARCANEFEM_ELASTICITY_DG_FEMMODULE_H


#include "IArcaneFemBC.h"
#include "IDoFLinearSystemFactory.h"
#include "ArcaneFemFunctions.h"
#include "FemDoFsOnCells.h"
#include "FemUtilsGlobal.h"
#include "CsrFormatMatrix.h"
#include "MeshOperation.h"

#include "Fem_axl.h"


#include <arcane/ICaseMng.h>
#include <arcane/ITimeLoopMng.h>

#include <arcane/mesh/IncrementalItemConnectivity.h>

#include <arcane/utils/PlatformUtils.h>
#include <arcane/utils/NumMatrix.h>

#include <arcane/accelerator/core/IAcceleratorMng.h>
#include <arcane/accelerator/core/RunQueue.h>

using namespace Arcane;
using namespace Arcane::FemUtils;
namespace ax = Arcane::Accelerator;

class FemModuleElasticityDG
: public ArcaneFemObject
{
 public:

  explicit FemModuleElasticityDG(const ModuleBuildInfo& mbi)
  : ArcaneFemObject(mbi)
  , m_dofs_on_cells(mbi.subDomain()->traceMng())
  , m_csr_matrix(mbi.subDomain()->traceMng())
  {
    ICaseMng* cm = mbi.subDomain()->caseMng();
    cm->setTreatWarningAsError(true);
    cm->setAllowUnkownRootElelement(false);
  }

  void startInit() override;
  void compute() override;

 private:

  using QuadraturePoint = ArcaneFemFunctions::DgQuadraturePoint;

  DoFLinearSystem m_linear_system;
  IItemFamily* m_dof_family = nullptr;
  FemDoFsOnCells m_dofs_on_cells;
  CsrFormat m_csr_matrix;

  // Material parameters
  Real E;
  Real nu;
  Real mu;
  Real lambda;

  Real3 m_body_force;
  bool m_apply_body_force = false;

  // Other parameters
  Real m_penalty = 0.0;
  String m_matrix_format = "DOK";

  Int32 m_dimension = 2;
  Int32 m_nb_dof_per_cell = 3;

  RealMatrix<6, 2> _basisTractions2D(Real3 normal) const;
  Real _facePenalty(Real measure, Cell first, Cell second) const;
  Real _faceQuadrature(Face face, Array<QuadraturePoint>& quadrature) const;

  // Boolean flags to control the execution
  bool m_assemble_linear_system = true;
  bool m_solve_linear_system = true;
  bool m_cross_validation = false;

  // Internal computation methods
  void _getMaterialParameters();
  void _getOtherParameters();
  void _initializeLinearSystem();
  void _buildCsrSparsity();
  void _assembleLinearSystem();
  void _assembleCells();
  void _assembleInteriorFaces();
  void _assembleBoundaryFaces();
  void _solve();
  void _updateVariables();
  void _validateResults();
};

#endif
