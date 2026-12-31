// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* CsrDoFLinearSystemImpl.h                                    (C) 2000-2026 */
/*                                                                           */
/* Implementation of IDoFLinearSystemImpl using a matrix with CSR format.    */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include "internal/CsrDoFLinearSystemImpl.h"

#include <arcane/utils/ITraceMng.h>
#include <arcane/core/IItemFamily.h>

#include <arcane/accelerator/core/RunQueue.h>
#include <arcane/accelerator/core/Runner.h>

#include <arcane/accelerator/NumArrayViews.h>
#include <arcane/accelerator/VariableViews.h>
#include <arcane/accelerator/RunCommandLoop.h>

#include "ArcaneFemFunctionsGpu.h"

// NOTE:
// DoF family must be compacted (i.e maxLocalId()==nbItem()) and sorted
// for this implementation to works.

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils
{
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

CsrDoFLinearSystemImpl::
CsrDoFLinearSystemImpl(IItemFamily* dof_family, const String& solver_name)
: DoFLinearSystemImplBase(dof_family, solver_name)
{}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
_applyForcedValuesToLhs()
{
  IItemFamily* dof_family = dofFamily();
  auto nb_dof = dof_family->nbItem();

  RunQueue queue = makeQueue(runner());
  auto command = makeCommand(queue);

  auto in_out_forced_info = Accelerator::viewInOut(command, getForcedInfo());
  auto in_out_forced_value = Accelerator::viewInOut(command, getForcedValue());
  auto csr_view = m_csr_view;

  command << RUNCOMMAND_LOOP1(iter, nb_dof)
  {
    auto [i] = iter();
    DoFLocalId dof_id(i);
    if (in_out_forced_info[dof_id]) {
      auto index = csr_view.tryFindColumnInRow(dof_id, dof_id);
      csr_view.value(index) = in_out_forced_value[dof_id];
    }
  };
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
_applyRowOrRowColumnEliminationOnMatrix()
{
  _applyRowEliminationOnMatrix();
  if (m_has_row_column_elimination)
    _applyRowColumnEliminationOnMatrix();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
_applyRowColumnEliminationOnMatrix()
{
  IItemFamily* dof_family = dofFamily();
  DoFInfoListView dof_infos(dof_family);

  auto nb_dof = dof_family->nbItem();

  RunQueue queue = makeQueue(runner());
  auto command = makeCommand(queue);

  auto in_elimination_info = Accelerator::viewIn(command, getEliminationInfo());

  auto csr_view = m_csr_view;
  command << RUNCOMMAND_LOOP1(iter, nb_dof)
  {
    auto [row_index] = iter();
    DoFLocalId dof_row(row_index);
    auto row_elimination_info = in_elimination_info[dof_row];
    bool is_row_elimination = (row_elimination_info == ELIMINATE_ROW) || (row_elimination_info == ELIMINATE_ROW_COLUMN);
    for (CsrRowColumnIndex csr_index : csr_view.rowRange(dof_row)) {
      Int32 column_index = csr_view.column(csr_index);
      if (column_index >= 0) {
        DoFLocalId dof_column(column_index);
        auto column_elimination_info = in_elimination_info[dof_column];
        bool is_column_elimination = column_elimination_info == ELIMINATE_ROW_COLUMN;
        if (is_row_elimination || is_column_elimination) {
          // A constrained diagonal must contribute exactly once across ranks.
          csr_view.value(csr_index) = (dof_column == dof_row && dof_infos.isOwn(dof_row)) ? 1.0 : 0.0;
        }
      }
    }
  };
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
_applyRowEliminationOnMatrix()
{
  IItemFamily* dof_family = dofFamily();
  DoFInfoListView dof_infos(dof_family);

  auto nb_dof = dof_family->nbItem();

  RunQueue queue = makeQueue(runner());
  auto command = makeCommand(queue);

  auto in_elimination_info = Accelerator::viewIn(command, getEliminationInfo());

  auto csr_view = m_csr_view;
  command << RUNCOMMAND_LOOP1(iter, nb_dof)
  {
    auto [thread_id] = iter();
    DoFLocalId dof_id(thread_id);
    auto elimination_info = in_elimination_info[dof_id];
    if (elimination_info == ELIMINATE_ROW) {
      for (CsrRowColumnIndex csr_index : csr_view.rowRange(dof_id))
        csr_view.value(csr_index) = (csr_view.column(csr_index) == dof_id && dof_infos.isOwn(dof_id)) ? 1.0 : 0.0;
    }
  };
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
_applyRowOrRowColumnEliminationOnRHS()
{
  IItemFamily* dof_family = dofFamily();

  auto nb_dof = dof_family->nbItem();

  RunQueue queue = makeQueue(runner());
  auto command = makeCommand(queue);

  auto in_elimination_info = Accelerator::viewIn(command, getEliminationInfo());
  auto in_elimination_value = Accelerator::viewIn(command, getEliminationValue());

  auto in_out_rhs_variable = Accelerator::viewInOut(command, rhsVariable());
  auto row_column_offsets = Accelerator::viewIn(command, m_row_column_offsets);
  auto row_column_entries = Accelerator::viewIn(command, m_row_column_entries);
  const bool has_correction = m_row_column_entries.extent0() != 0;
  command << RUNCOMMAND_LOOP1(iter, nb_dof)
  {
    auto [row_index] = iter();
    DoFLocalId dof_row(row_index);
    auto row_elimination_info = in_elimination_info[dof_row];
    bool is_row_elimination = (row_elimination_info == ELIMINATE_ROW) || (row_elimination_info == ELIMINATE_ROW_COLUMN);
    if (is_row_elimination) {
      auto elimination_value = in_elimination_value[dof_row];
      in_out_rhs_variable[dof_row] = elimination_value;
    }
    else if (has_correction && row_elimination_info == ELIMINATE_NONE) {
      const Int32 begin = row_column_offsets[row_index];
      const Int32 end = row_column_offsets[row_index + 1];
      if (begin == end)
        return;

      Real rhs = in_out_rhs_variable[dof_row];
      for (Int32 i = begin; i < end; ++i) {
        const RowColumnEntry entry = row_column_entries[i];
        const DoFLocalId column(entry.column);
        if (in_elimination_info[column] == ELIMINATE_ROW_COLUMN)
          rhs -= entry.value * in_elimination_value[column];
      }
      in_out_rhs_variable[dof_row] = rhs;
    }
  };
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
_fillRowColumnEliminationInfos()
{
  OrderedRowColumnMap& rc_elimination_map = _rowColumnEliminationMap();
  rc_elimination_map.clear();
  m_row_column_offsets.resize(0);
  m_row_column_entries.resize(0);
  DoFInfoListView item_list_view(dofFamily());

  auto& dof_elimination_info = getEliminationInfo();
  auto csr_view = m_csr_view;
  const Int32 nb_dof = dofFamily()->nbItem();

  m_has_row_column_elimination = false;
  for (Int32 i = 0; i < nb_dof; ++i) {
    DoFLocalId dof_row(i);
    Byte row_elimination_info = dof_elimination_info[dof_row];
    if (row_elimination_info == ELIMINATE_ROW_COLUMN) {
      m_has_row_column_elimination = true;
      break;
    }
  }
  if (!m_has_row_column_elimination)
    return;

  for (Int32 i = 0; i < nb_dof; ++i) {
    DoFLocalId dof_row(i);
    for (CsrRowColumnIndex csr_index : csr_view.rowRange(dof_row)) {
      Int32 col_index = csr_view.column(csr_index);
      if (col_index >= 0) {
        DoFLocalId dof_column(col_index);
        Byte row_elimination_info = dof_elimination_info[dof_row];
        Byte column_elimination_info = dof_elimination_info[dof_column];
        if (row_elimination_info == ELIMINATE_ROW_COLUMN || column_elimination_info == ELIMINATE_ROW_COLUMN) {
          Real value = csr_view.value(csr_index);
          rc_elimination_map.setValue({ i, col_index }, value);
        }
      }
    }
  }

  if (!runner().isInitialized() || !Accelerator::isAcceleratorPolicy(runner().executionPolicy()))
    return;

  // Keep the original coefficients in column order for each owned RHS row.
  m_row_column_offsets.resize(nb_dof + 1);
  m_row_column_offsets.fill(0);
  m_row_column_entries.resize(rc_elimination_map.size());
  Int32 nb_entries = 0;
  for (const auto& [entry, value] : rc_elimination_map) {
    if (entry.row_id == entry.column_id || !item_list_view.isOwn(DoFLocalId(entry.row_id)))
      continue;

    ++m_row_column_offsets(entry.row_id + 1);
    m_row_column_entries(nb_entries++) = { entry.column_id, value };
  }
  for (Int32 row = 0; row < nb_dof; ++row)
    m_row_column_offsets(row + 1) += m_row_column_offsets(row);
  m_row_column_entries.resize(nb_entries);
  rc_elimination_map.clear();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
applyMatrixTransformation()
{
  // Matrix transformation
  _fillRowColumnEliminationInfos();
  _applyRowOrRowColumnEliminationOnMatrix();
  _applyForcedValuesToLhs();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrDoFLinearSystemImpl::
applyRHSTransformation()
{
  // RHS transformation
  if (_rowColumnEliminationMap().size() != 0)
    _applyRowColumnEliminationToRHS(false);
  _applyRowOrRowColumnEliminationOnRHS();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane::FemUtils

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
