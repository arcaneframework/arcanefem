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


#include "Fem_axl.h"

#include <arcane/ICaseMng.h>
#include <arcane/ITimeLoopMng.h>
#include <arcane/utils/PlatformUtils.h>


using namespace Arcane;
using namespace Arcane::FemUtils;
namespace ax = Arcane::Accelerator;

class FemModuleElasticityDG
: public ArcaneFemObject
{
 public:

  explicit FemModuleElasticityDG(const ModuleBuildInfo& mbi)
  : ArcaneFemObject(mbi)
  {
    ICaseMng* cm = mbi.subDomain()->caseMng();
    cm->setTreatWarningAsError(true);
    cm->setAllowUnkownRootElelement(false);
  }

  void startInit() override;
  void compute() override;

  private:

  // Material parameters
  Real E;
  Real nu;
  Real mu;
  Real lambda;

  // Other parameters
  Real m_penalty = 0.0;
  String m_matrix_format = "DOK";

  // Boolean flags to control the execution
  bool m_assemble_linear_system = true;
  bool m_solve_linear_system = true;
  bool m_cross_validation = false;

  // Internal computation methods
  void _getMaterialParameters();
  void _getOtherParameters();
  void _assembleLinearSystem();
  void _solve();
  void _updateVariables();
  void _validateResults();

};

#endif
