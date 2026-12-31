// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* CsrFormatMatrix.h                                           (C) 2022-2026 */
/*                                                                           */
/* Container for Matrix using CSR format.                                    */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
#ifndef ARCANEFEM_FEMUTILS_CSRFORMATMATRIX_H
#define ARCANEFEM_FEMUTILS_CSRFORMATMATRIX_H
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include <arcane/utils/FatalErrorException.h>
#include <arcane/utils/NumArray.h>

#include <arcane/VariableTypes.h>
#include <arcane/IItemFamily.h>

#include "FemUtils.h"
#include "CsrFormatMatrixView.h"

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils
{
class DoFLinearSystem;

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
/*!
 * \brief Matrix using Compressed Sparse Row (CSR) format.
 *
 * You have to call initialize() before using this matrix.
 */
class CsrFormat
: public TraceAccessor
{
  friend class BSRMatrix;
  // TEMPORARY
  friend class FemModuleTestlab;

 public:

  explicit CsrFormat(Arcane::ITraceMng* tm)
  : TraceAccessor(tm)
  {
  }

 public:

  void initialize(IItemFamily* dof_family, Int32 nnz, Int32 nbRow, RunQueue& queue);

 public:

  /*!
   * \brief Initialize the matrix.
   *
   * The values of the arrays \a rows_index and \a columns will be moved into its class
   * and should not be user after. It should have be allocated using queue.memoryRessource().
   *
   * The number of rows of the matrix will be equal to `rows_index.size()-1` and
   * the number of column for a given \a row is `rows_index[row+1]-rows_index[row]`.
   * So the number of non-zero is equal to `rows_index[nb_row]` and should be
   * equal to `columns.size()`.
   */
  void initialize(IItemFamily* dof_family, NumArray<Int32, MDDim1>&& rows_index,
                  NumArray<Int32, MDDim1>&& columns, RunQueue& queue);

 public:

  [[nodiscard]] constexpr ARCCORE_HOST_DEVICE SmallSpan<const Int32> rowsIndex() const
  {
    return m_matrix_row;
  }
  [[nodiscard]] constexpr ARCCORE_HOST_DEVICE SmallSpan<const Int32> columns() const
  {
    return m_matrix_column;
  }
  [[nodiscard]] constexpr ARCCORE_HOST_DEVICE SmallSpan<const Real> values() const
  {
    return m_matrix_value;
  }
  [[nodiscard]] constexpr ARCCORE_HOST_DEVICE SmallSpan<Real> values()
  {
    return m_matrix_value;
  }

  /**
   * @brief
   *
   * @param row
   * @param column
   * @param value
   */
  void matrixAddValue(DoFLocalId row, DoFLocalId column, Real value)
  {
    if (row.isNull())
      ARCANE_FATAL("Row is null");
    if (column.isNull())
      ARCANE_FATAL("Column is null");
    if (value == 0.0)
      return;
    m_matrix_value(indexValue(row, column)) += value;
  }

  Int32 indexValue(DoFLocalId row, DoFLocalId column)
  {
    Int32 begin = m_matrix_row[row];
    Int32 end = m_matrix_row[row + 1];
    for (Int32 i = begin; i < end; i++) {
      if (m_matrix_column(i) == column)
        return i;
    }
    ARCANE_FATAL("Column {0} not found in row {1}", column, row);
  }

  //! Number of rows in the matrix
  constexpr Int32 nbRow() const { return m_nb_row; }

  /**
   * @brief
   *
   * @param linear_system
   */
  void translateToLinearSystem(DoFLinearSystem& linear_system, const RunQueue& queue);

  /**
   * @brief function to print the current content of the csr matrix
   *
   * @param fileName
   * @param nonzero if set to true, print only the non zero values
   */
  void printMatrix(std::string fileName);

  void matrixSetValue(DoFLocalId row, DoFLocalId column, Real value)
  {
    m_matrix_value(indexValue(row, column)) = value;
  }

  //! View of the matrix
  CsrFormatMatrixView view();

  /*!
   * \brief Check that sizes are valid:
   * - rowIndexes().size() = nbRow() + 1;
   * - columns().size() = rowIndexes[nbRow()];
   * - values().size() = rowIndexes[nbRow()];
   *
   * \note: At the moment theses properties are not always verified.
   */
  void checkValid(bool force = false) const;
  void checkValid(const RunQueue& queue, bool force = false) const;

 public:

  // TODO: make private
  NumArray<Int32, MDDim1> m_matrix_row;
  NumArray<Int32, MDDim1> m_matrix_column;
  NumArray<Real, MDDim1> m_matrix_value;

 private:

  Int32 m_nnz = 0;
  Int32 m_nb_row = 0;
  IItemFamily* m_dof_family = nullptr;
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane::FemUtils

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#endif
