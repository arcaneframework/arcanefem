// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* CsrFormatMatrix.cc                                          (C) 2022-2026 */
/*                                                                           */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include <arcane/utils/FatalErrorException.h>
#include <arcane/utils/NumArray.h>
#include <arcane/utils/PlatformUtils.h>

#include <arcane/core/VariableTypes.h>
#include <arcane/core/IItemFamily.h>

#include <arcane/accelerator/core/RunQueue.h>
#include <arcane/accelerator/NumArrayViews.h>
#include <arcane/accelerator/Reduce.h>
#include <arcane/accelerator/RunCommandLoop.h>

#include "CsrFormatMatrix.h"
#include "DoFLinearSystem.h"

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils
{

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrFormat::
initialize(IItemFamily* dof_family, Int32 nnz, Int32 nb_row, RunQueue& queue)
{
  info() << "[CsrFormat-Info] Initialized CsrFormat: nb_non_zero=" << nnz << " nb_row=" << nb_row;
  eMemoryRessource mem_resource = queue.memoryResource();
  m_matrix_row = NumArray<Int32, MDDim1>(mem_resource);
  m_matrix_column = NumArray<Int32, MDDim1>(mem_resource);
  m_matrix_value = NumArray<Real, MDDim1>(mem_resource);

  m_matrix_row.resize(nb_row + 1);
  m_matrix_column.resize(nnz);
  m_matrix_value.resize(nnz);
  m_matrix_row.fill(-1, &queue);
  m_matrix_column.fill(-1, &queue);
  m_matrix_value.fill(0, &queue);
  m_dof_family = dof_family;
  m_nnz = nnz;
  m_nb_row = nb_row;
  info() << "[CsrFormat-Info] Filling CSR Matrix with zeros";
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrFormat::
initialize(IItemFamily* dof_family, NumArray<Int32, MDDim1>&& rows_index, NumArray<Int32, MDDim1>&& columns, RunQueue& queue)
{
  info() << "[CsrFormat-Info] Initialized with rows_index : nb_row=" << (rows_index.extent0() - 1);

  if (rows_index.extent0() == 0)
    ARCANE_FATAL("rows_index is empty");

  eMemoryRessource mem_resource = queue.memoryResource();
  if (rows_index.memoryResource() != mem_resource)
    ARCANE_FATAL("Bad memory resource '{0}' for 'rown_index' (expected={1})", rows_index.memoryResource(), mem_resource);
  if (columns.memoryResource() != mem_resource)
    ARCANE_FATAL("Bad memory resource '{0}' for 'columns' (expected={1})", columns.memoryResource(), mem_resource);

  Int32 nb_row = rows_index.extent0() - 1;
  Int32 nnz = rows_index[nb_row];
  if (nnz != columns.extent0())
    ARCANE_FATAL("Incoherent sizes for columns (from_rows={0} from_columns={1})", nnz, columns.extent0());

  m_nb_row = nb_row;

  m_matrix_row = rows_index;
  m_matrix_column = columns;

  m_matrix_value = NumArray<Real, MDDim1>(mem_resource);

  // TODO: Make the filling optional
  m_matrix_value.resize(nnz);
  m_matrix_value.fill(0, &queue);

  m_dof_family = dof_family;
  m_nnz = nnz;

  checkValid();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrFormat::
translateToLinearSystem(DoFLinearSystem& linear_system, const RunQueue& queue)
{
  bool do_set_csr = linear_system.hasSetCSRValues();
  info() << "[CsrFormat-Info] TranslateToLinearSystem this=" << this << " is_csr=" << do_set_csr;

  const Int32 nb_row = nbRow();
  const Int32 matrix_column_size = m_matrix_column.dim1Size();

  checkValid();

  if (do_set_csr) {
    CSRFormatView csr_view(view());
    linear_system.setCSRValues(csr_view);
    return;
  }

  for (Int32 i = 0; i < nb_row; i++) {
    Int32 begin = m_matrix_row[i];
    Int32 end = m_matrix_row[i + 1];
    for (Int32 z = begin; z < end; ++z) {
      if (DoFLocalId(m_matrix_column(z)).isNull())
        continue;
      //info() << "Add: (" << i << ", " << m_matrix_column(j) << " v=" << m_matrix_value(j);
      linear_system.matrixAddValue(DoFLocalId(i), DoFLocalId(m_matrix_column(z)), m_matrix_value(z));
    }
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

CsrFormatMatrixView CsrFormat::
view()
{
  return CSRFormatView(m_nb_row, m_matrix_row, m_matrix_column, m_matrix_value);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrFormat::
checkValid(bool force) const
{
  if (!arcaneIsCheck() && !force)
    return;
  Int32 nb_row = nbRow();
  Int32 n1 = m_matrix_row.extent0();
  if (n1 != (nb_row + 1))
    ARCCORE_FATAL("Bad size '{0}' for rowIndexes() (expected value = {1})", n1, nb_row + 1);
  Int32 nb_value = m_matrix_row[nb_row];
  Int32 n2 = m_matrix_column.extent0();
  Int32 n3 = m_matrix_value.extent0();
  if (n2 != nb_value)
    ARCCORE_FATAL("Bad size '{0}' for columns() (expected value = {1} nb_row={2})", n2, nb_value, nb_row);
  if (n3 != nb_value)
    ARCCORE_FATAL("Bad size '{0}' for values() (expected value = {1})", n3, nb_value);
  auto mem_resource = m_matrix_row.memoryResource();
  bool can_compare = (mem_resource != eMemoryResource::Device);
  if (can_compare) {
    for (Int32 i = 0; i < nb_row; ++i) {
      Int32 x0 = m_matrix_row[i + 1] - m_matrix_row[i];
      if (x0 == 0)
        ARCCORE_FATAL("Empty row row='{0}'", i);
    }
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrFormat::
checkValid(const RunQueue& queue, bool force) const
{
  if (!queue.isAcceleratorPolicy()) {
    checkValid(force);
    return;
  }
  if (!arcaneIsCheck() && !force)
    return;

  const Int32 nb_row = nbRow();
  const Int32 nb_value = m_matrix_value.extent0();
  if (m_matrix_row.extent0() != nb_row + 1)
    ARCCORE_FATAL("Bad size '{0}' for rowIndexes() (expected value = {1})", m_matrix_row.extent0(), nb_row + 1);
  if (m_matrix_column.extent0() != nb_value)
    ARCCORE_FATAL("Bad size '{0}' for columns() (expected value = {1})", m_matrix_column.extent0(), nb_value);

  auto command = makeCommand(queue);
  auto rows = viewIn(command, m_matrix_row);
  Accelerator::ReducerMin2<Int32> invalid_row(command);
  Accelerator::ReducerSum2<Int32> last_offset(command);
  command << RUNCOMMAND_LOOP1(iter, nb_row + 1, invalid_row, last_offset)
  {
    auto [row] = iter();
    if (row == nb_row)
      last_offset.combine(rows[row]);
    else if (rows[row + 1] == rows[row])
      invalid_row.combine(row);
  };

  const Int32 end = last_offset.reducedValue();
  if (end != nb_value)
    ARCCORE_FATAL("Last CSR row offset is {0} (expected value = {1})", end, nb_value);
  const Int32 empty_row = invalid_row.reducedValue();
  if (empty_row < nb_row)
    ARCCORE_FATAL("Empty row row='{0}'", empty_row);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void CsrFormat::
printMatrix(std::string fileName)
{
  ofstream file(fileName);
  file << "size :" << m_nnz << "\n";
  for (auto i = 0; i < m_matrix_row.dim1Size(); i++) {
    file << m_matrix_row(i) << " ";
    for (Int32 j = m_matrix_row(i) + 1; (i + 1 < m_matrix_row.dim1Size() && j < m_matrix_row(i + 1)) || (i + 1 == m_matrix_row.dim1Size() && j < m_matrix_column.dim1Size()); j++) {
      file << "  ";
    }
  }
  file << "\n";
  for (auto i = 0; i < m_nnz; i++) {
    file << m_matrix_column(i) << " ";
  }
  file << "\n";
  for (auto i = 0; i < m_nnz; i++) {
    file << m_matrix_value(i) << " ";
  }
  file << "\n";
  file.close();
}

} // namespace Arcane::FemUtils

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane
{
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
/*!
 * \brief Convert CSR format rows into COO format rows
 */
void FemUtils::
_translateCSRToCOO(Int32 nb_row, Span<const Int32> csr_rows, SmallSpan<Int32> coo_rows,
                   const RunQueue& queue)
{
  if (csr_rows.size() != (nb_row + 1))
    ARCANE_FATAL("Incoherent size nb_row+1={0} csr_rows size={1}", nb_row + 1, csr_rows.size());

  const Int32 nb_value = coo_rows.size();

  {
    auto command = makeCommand(queue);
    command << RUNCOMMAND_LOOP1(iter, nb_row)
    {
      auto [i] = iter();
      Int32 begin = csr_rows[i];
      Int32 end = csr_rows[i + 1];
      for (Int32 z = begin; z < end; ++z)
        coo_rows[z] = i;
    };
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
