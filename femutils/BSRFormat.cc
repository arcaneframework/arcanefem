// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* BSRFormat.cc                                                (C) 2000-2026 */
/*                                                                           */
/* Matrix format using Block Sparse Row.                                     */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include "BSRFormat.h"

#include <arcane/utils/ArgumentException.h>

#include <arcane/core/IIndexedIncrementalItemConnectivityMng.h>
#include <arcane/core/IIndexedIncrementalItemConnectivity.h>
#include <arcane/core/MeshUtils.h>

#include <arcane/accelerator/RunCommandLoop.h>
#include <arcane/accelerator/GenericSorter.h>
#include <arcane/accelerator/Scan.h>

#include "DoFLinearSystem.h"

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils
{

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

BSRMatrix::
BSRMatrix(ITraceMng* tm, const eMemoryRessource& mem_ressource, const RunQueue& queue)
: TraceAccessor(tm)
, m_values(mem_ressource)
, m_columns(mem_ressource)
, m_rows_index(mem_ressource)
, m_queue(queue) {};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRMatrix::
initialize(Int32 nb_non_zero_value, Int32 nb_col, Int32 nb_row, Int32 nb_block, bool order_values_per_block)
{
  if (nb_block <= 0 || nb_non_zero_value <= 0 || nb_row <= 0)
    ARCANE_THROW(ArgumentException, "BSRMatrix(initialize): arguments should be positive and not null (block_size={0}, nb_non_zero_value={1} and nb_row={2})", nb_block, nb_non_zero_value, nb_row);

  if (nb_block > nb_row)
    ARCANE_THROW(ArgumentException, "BSRMatrix(initialize): block_size should be less than nb_row");

  info() << "[BsrMatrix-Info] Initialized with nb_bs=" << nb_block
         << ", nb_nnz=" << nb_non_zero_value
         << ", nb_col=" << nb_col << ", nb_row=" << nb_row
         << ", order_per_block=" << std::boolalpha << order_values_per_block;

  m_order_values_per_block = order_values_per_block;

  m_nb_non_zero_value = nb_non_zero_value;
  m_nb_col = nb_col;
  m_nb_row = nb_row;
  m_nb_block = nb_block;

  m_values.resize(nb_non_zero_value);
  m_values.fill(0, &m_queue);
  m_columns.resize(nb_col);
  // We allocate one more element to make sure 'm_rows_index[row+1] - m_rows_index[row]' is valid
  m_rows_index.resize(nb_row + 1);
  m_nb_non_zero_per_rows.resize(nb_row);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

Int32 BSRMatrix::
findValueIndex(DoFLocalId row, DoFLocalId col) const
{
  auto block_row = row / m_nb_block;
  auto block_col = col / m_nb_block;

  auto block_start = m_rows_index[block_row];
  auto block_end = (block_row == m_nb_row - 1) ? m_nb_col : m_rows_index[block_row + 1];

  auto row_offset = row % m_nb_block;
  auto col_offset = col % m_nb_block;

  auto nb_block_sq = m_nb_block * m_nb_block;
  auto block_start_in_value = block_start * nb_block_sq;
  auto col_index = 0;
  while (block_start < block_end) {
    if (m_columns[block_start] == block_col) {
      if (!m_order_values_per_block)
        return block_start_in_value + (m_nb_block * col_index) + (row_offset * m_nb_block * m_nb_non_zero_per_rows[block_row]) + col_offset;
      else
        return (block_start * nb_block_sq) + ((row_offset * m_nb_block) + col_offset);
    }
    ++block_start;
    ++col_index;
  }

  ARCANE_FATAL("BSRMatrix(findValueIndex): Value not found");
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
void BSRMatrix::
_toCsrCpu(CsrFormat* csr_matrix)
{
  info() << "[BSRFormat-Info] Convert matrix to CSR";
  auto startTime = platform::getRealTime();

  auto nb_block_rows = m_nb_row;
  auto nb_rows = (nb_block_rows * m_nb_block);
  auto total_non_zero_elements = m_nb_non_zero_value;

  csr_matrix->initialize(nullptr, total_non_zero_elements, nb_rows, m_queue);

  if (m_nb_block == 1) {
    csr_matrix->m_matrix_row = m_rows_index;
    csr_matrix->m_matrix_column = m_columns;
  }
  else {
    // Translate `row_index`
    csr_matrix->m_matrix_row[0] = 0;
    auto offset = 1;
    for (auto i = 0; i < nb_block_rows; ++i) {
      for (auto j = 0; j < m_nb_block; ++j) {
        auto start = m_rows_index[i];
        auto end = m_rows_index[i + 1];
        auto nombre_de_dof_dans_la_rangee = (end - start) * m_nb_block;
        csr_matrix->m_matrix_row[offset] = csr_matrix->m_matrix_row[offset - 1] + nombre_de_dof_dans_la_rangee;
        offset++;
      }
    }
    // NOTE: The last entry calculation might not be needed now, but keep for safety
    // auto row_index_size = csr_matrix->m_matrix_row.extent0();
    debug() << "[BsrMatrix-Info] csr_row_ptr_index=" << offset << " total_non_zero=" << total_non_zero_elements << " nb_row=" << nb_rows;

    // Translate `columns`
    offset = 0;
    for (auto i = 0; i < m_rows_index.extent0(); ++i) {
      for (auto j = 0; j < m_nb_block; ++j) {
        auto start = m_rows_index[i];
        auto end = i == m_rows_index.extent0() - 1 ? m_nb_col : m_rows_index[i + 1];
        for (auto block_index = start; block_index < end; ++block_index) {
          for (auto k = 0; k < m_nb_block; ++k) {
            csr_matrix->m_matrix_column[offset] = m_columns[block_index] * m_nb_block + k;
            offset++;
          }
        }
      }
    }

    // Translate `nb_nz_per_row`
    offset = 0;
    for (auto i = 0; i < m_nb_non_zero_per_rows.extent0(); ++i) {
      for (auto j = 0; j < m_nb_block; ++j) {
        //csr_matrix->m_matrix_rows_nb_column[offset++] = m_nb_non_zero_per_rows[i] * m_nb_block;
      }
    }
  }

  // NOTE: If we don't want to keep bsr matrix coefficients we could move the data instead of copying it.
  csr_matrix->m_matrix_value = m_values;
  info() << std::left << std::setw(40) << "[BsrMatrix-Timer] convert-bsr-to-csr" << " = " << (platform::getRealTime() - startTime);
  csr_matrix->checkValid();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRMatrix::
toCsr(CsrFormat* csr_matrix)
{
  // The GPU path copies values directly when they are already in CSR order.
  if (!m_queue.isAcceleratorPolicy() || (m_order_values_per_block && m_nb_block != 1)) {
    _toCsrCpu(csr_matrix);
    return;
  }

  info() << "[BSRFormat-Info] Convert matrix to CSR on GPU";
  const Real start_time = platform::getRealTime();
  const Int32 block_size = m_nb_block;
  const Int32 nb_rows = m_nb_row * block_size;
  const Int32 nb_values = m_nb_non_zero_value;

  csr_matrix->initialize(nullptr, nb_values, nb_rows, m_queue);

  auto command = makeCommand(m_queue);
  auto bsr_rows = viewIn(command, m_rows_index);
  auto bsr_columns = viewIn(command, m_columns);
  auto csr_rows = viewOut(command, csr_matrix->m_matrix_row);
  auto csr_columns = viewOut(command, csr_matrix->m_matrix_column);

  command << RUNCOMMAND_LOOP1(iter, nb_rows + 1)
  {
    auto [row] = iter();
    if (row == nb_rows) {
      csr_rows[row] = nb_values;
      return;
    }

    const Int32 block_row = row / block_size;
    const Int32 component = row % block_size;
    const Int32 block_begin = bsr_rows[block_row];
    const Int32 block_end = bsr_rows[block_row + 1];
    Int32 offset = block_size * (block_size * block_begin + component * (block_end - block_begin));
    csr_rows[row] = offset;

    for (Int32 block = block_begin; block < block_end; ++block) {
      const Int32 first_column = bsr_columns[block] * block_size;
      for (Int32 j = 0; j < block_size; ++j)
        csr_columns[offset++] = first_column + j;
    }
  };

  csr_matrix->m_matrix_value.copy(m_values, &m_queue);
  m_queue.barrier();
  info() << std::left << std::setw(40) << "[BsrMatrix-Timer] convert-bsr-to-csr" << " = " << (platform::getRealTime() - start_time);
  csr_matrix->checkValid(m_queue);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRMatrix::
toLinearSystem(DoFLinearSystem& linear_system)
{
  info() << "[BsrMatrix-Info] Translate matrix to linear_system";

  for (auto row = 0; row < m_nb_row; ++row) {
    auto row_start = m_rows_index[row];
    auto row_end = (row + 1 < m_nb_row) ? m_rows_index[row + 1] : m_nb_col;
    for (auto block_idx = row_start; block_idx < row_end; ++block_idx) {
      auto col = m_columns[block_idx];
      for (auto i = 0; i < m_nb_block; ++i) {
        for (auto j = 0; j < m_nb_block; ++j) {
          auto global_row = (row * m_nb_block) + i;
          auto global_col = (col * m_nb_block) + j;
          auto value = getValue(DoFLocalId(global_row), DoFLocalId(global_col));
          linear_system.matrixAddValue(DoFLocalId(global_row), DoFLocalId(global_col), value);
        }
      }
    }
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRMatrix::
dump(const String& filename)
{
  info() << "[BsrMatrix-Info] Dump matrix in '" << filename << "'";
  ofstream file(filename.localstr());

  file << "size :" << nbNonZero() << "\n";
  for (auto i = 0; i < nbRow(); ++i) {
    file << m_rows_index(i) << " ";
    for (Int32 j = m_rows_index(i) + 1; (i + 1 < m_rows_index.dim1Size() && j < m_rows_index(i + 1)) || (i + 1 == m_rows_index.dim1Size() && j < m_columns.dim1Size()); j++)
      file << "  ";
  }
  file << "\n";

  for (auto i = 0; i < m_columns.extent0(); ++i)
    file << m_columns(i) << " ";
  file << "\n";

  for (auto i = 0; i < nbNonZero(); ++i)
    file << m_values(i) << " ";
  file << "\n";

  file.close();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

BSRFormat::
BSRFormat(ITraceMng* tm, RunQueue& queue, const FemDoFsOnNodes& dofs_on_nodes)
: TraceAccessor(tm)
, m_dofs_on_nodes(dofs_on_nodes)
, m_queue(queue)
, m_bsr_matrix(tm, queue.memoryRessource(), queue)
, m_csr_matrix(tm)
{}

/*---------------------------------------------------------------------------*/
/*
 * Computes the number of columns for the BSR matrix based on the mesh
 * and element type. We assume the mesh is uniform & that all elements
 * are of the same type.
 *
 * Methodology:
 * 1. For tria and tetra elements, number of columns is equal to the
 *    number of edges plus the number of nodes.
 * 2. For linear quad and hexa elements, topological connectivities provide
 *    the additional diagonal couplings.
 * 3. For high-order quads, all unique node pairs sharing a cell are counted.
 */
/*---------------------------------------------------------------------------*/
Int64 BSRFormat::
computeNbColumns(IMesh* mesh)
{
  ARCANE_CHECK_PTR(mesh);

  auto nn_via_edge_cv = MeshUtils::computeNodeNodeViaEdgeConnectivity(mesh, "NodeNodeViaEdge");
  UnstructuredMeshConnectivityView connectivity_view(mesh);

  IndexedNodeNodeConnectivityView nn_cv = nn_via_edge_cv->view();
  IndexedNodeCellConnectivityView nc_cv = connectivity_view.nodeCell();
  IndexedCellNodeConnectivityView cn_cv = connectivity_view.cellNode();
  IndexedNodeFaceConnectivityView nf_cv = connectivity_view.nodeFace();

  // Determine element type using the first cell
  CellLocalId first_cell_lid(0);
  auto nb_nodes = cn_cv.nbNode(first_cell_lid);

  auto command = makeCommand(m_queue);

  // Total number of columns will be computed using a reduction operation
  Accelerator::ReducerSum2<Int64> total_nb_col_reducer(command);

  if ((mesh->dimension() == 2 && nb_nodes == 3) || (mesh->dimension() == 3 && nb_nodes == 4)) { // Tria3 or Tetra4
    command << RUNCOMMAND_ENUMERATE(Node, node_id, mesh->allNodes(), total_nb_col_reducer)
    {
      total_nb_col_reducer.combine(nn_cv.nbNode(node_id) + 1); // nb_edges + 1 (for the node itself)
    };
  }
  else if (mesh->dimension() == 2 && nb_nodes == 4) { // Quad4
    command << RUNCOMMAND_ENUMERATE(Node, node_id, mesh->allNodes(), total_nb_col_reducer)
    {
      total_nb_col_reducer.combine((nn_cv.nbNode(node_id) + 1) + nc_cv.nbCell(node_id)); // nb_edges + 1 + nb_cells (1 diagonal/cell)
    };
  }
  else if (mesh->dimension() == 2 && (nb_nodes == 8 || nb_nodes == 9)) { // Quad8 or Quad9
    const Int8 dof_pairs_per_element = (nb_nodes * (nb_nodes - 1)) / 2;
    const Int64 nb_pair_total = mesh->nbCell() * dof_pairs_per_element;

    auto mem_ressource = m_queue.memoryRessource();
    NumArray<UInt64, MDDim1> sorted_pairs(mem_ressource);
    sorted_pairs.resize(nb_pair_total);
    auto sorted_pairs_ss = sorted_pairs.to1DSmallSpan();
    computeSortedEdges(dof_pairs_per_element, nb_pair_total, sorted_pairs_ss);

    auto pair_command = makeCommand(m_queue);
    Accelerator::ReducerSum2<Int64> unique_pair_reducer(pair_command);
    pair_command << RUNCOMMAND_LOOP1(iter, nb_pair_total, unique_pair_reducer)
    {
      auto [pair_index] = iter();
      if (pair_index == (nb_pair_total - 1) || sorted_pairs_ss[pair_index] != sorted_pairs_ss[pair_index + 1])
        unique_pair_reducer.combine(1);
    };

    return mesh->nbNode() + 2 * unique_pair_reducer.reducedValue();
  }
  else if (mesh->dimension() == 3 && nb_nodes == 8) { // Hexa8
    command << RUNCOMMAND_ENUMERATE(Node, node_id, mesh->allNodes(), total_nb_col_reducer)
    {
      // Hexahedron neighbors: nb_edges + 1 (self) + nb_faces (face diagonals) + nb_cells (body diagonals)
      total_nb_col_reducer.combine(nn_cv.nbNode(node_id) + 1 + nf_cv.nbFace(node_id) + nc_cv.nbCell(node_id));
    };
  }
  else if (mesh->dimension() == 3 && (nb_nodes == 20 || nb_nodes == 27)) { // Hexa20 or Hexa27
    const Int32 dof_pairs_per_element = (nb_nodes * (nb_nodes - 1)) / 2;
    const Int64 nb_pair_total = mesh->nbCell() * dof_pairs_per_element;

    auto mem_ressource = m_queue.memoryRessource();
    NumArray<UInt64, MDDim1> sorted_pairs(mem_ressource);
    sorted_pairs.resize(nb_pair_total);
    auto sorted_pairs_ss = sorted_pairs.to1DSmallSpan();
    computeSortedEdges(dof_pairs_per_element, nb_pair_total, sorted_pairs_ss);

    auto pair_command = makeCommand(m_queue);
    Accelerator::ReducerSum2<Int64> unique_pair_reducer(pair_command);
    pair_command << RUNCOMMAND_LOOP1(iter, nb_pair_total, unique_pair_reducer)
    {
      auto [pair_index] = iter();
      if (pair_index == (nb_pair_total - 1) || sorted_pairs_ss[pair_index] != sorted_pairs_ss[pair_index + 1])
        unique_pair_reducer.combine(1);
    };

    return mesh->nbNode() + 2 * unique_pair_reducer.reducedValue();
  }
  else {
    return 0; // Unsupported element type
  }

  // Return the total number of columns computed from the reduction
  return total_nb_col_reducer.reducedValue();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
initialize(IMesh* mesh, Int32 nb_dof, bool does_linear_system_use_csr, bool use_atomic_free)
{
  ARCANE_CHECK_POINTER(mesh);

  if (mesh->dimension() != 2 && mesh->dimension() != 3)
    ARCANE_THROW(NotImplementedException, "BSRFormat(initialize): Only supports 2D and 3D");

  auto startTime = platform::getRealTime();

  m_mesh = mesh;
  m_nb_dof = nb_dof;
  Int32 nb_node = m_mesh->nbNode();
  Int32 nb_col = computeNbColumns(m_mesh);
  Int32 nb_non_zero_value = (m_nb_dof * m_nb_dof) * (nb_col);

  m_use_csr_in_linear_system = does_linear_system_use_csr;
  m_has_cached_csr_sparsity = false;
  bool order_values_per_block = !does_linear_system_use_csr;
  m_bsr_matrix.initialize(nb_non_zero_value, nb_col, nb_node, m_nb_dof, order_values_per_block);
  m_use_atomic_free = use_atomic_free;

  info() << std::left << std::setw(40) << "[BsrMatrix-Timer] initialize-bsr-matrix" << " = " << (platform::getRealTime() - startTime);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
toLinearSystem(DoFLinearSystem& linear_system)
{
  auto startTime = platform::getRealTime();
  if (m_use_csr_in_linear_system) {
    if (!linear_system.hasSetCSRValues())
      ARCANE_THROW(ArgumentException, "BSRFormat(toLinearSystem): Linear system was set to use CSR but is incompatible");

    const bool constant_sparsity = linear_system.isMatrixSparsityConstant();
    if (constant_sparsity && m_has_cached_csr_sparsity) {
      // The solver can change CSR coefficients during boundary-condition elimination.
      // Refresh them from BSR while keeping the row offsets and column indices.
      m_csr_matrix.m_matrix_value.copy(m_bsr_matrix._values(), &m_queue);
      m_queue.barrier();
    }
    else {
      m_bsr_matrix.toCsr(&m_csr_matrix);
      m_has_cached_csr_sparsity = constant_sparsity;
    }

    info() << "[BsrMatrix-Info] Set CSR values into linear_system";
    CSRFormatView csr_view(m_csr_matrix.view());
    linear_system.setCSRValues(csr_view);
  }
  else
    m_bsr_matrix.toLinearSystem(linear_system);

  info() << std::left << std::setw(40) << "[BsrMatrix-Timer] setup-linear-systm" << " = " << (platform::getRealTime() - startTime);
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeNzPerRowArray()
{
  info() << "[BsrMatrix-Info] Compute nb_nz_per_row BSR matrix array";
  auto startTime = platform::getRealTime();

  auto command = makeCommand(m_queue);
  NumArray<Int32, MDDim1>& nb_nz_per_row = m_bsr_matrix._nbNonZeroPerRows();
  auto inout_nb_nz_per_row = viewInOut(command, nb_nz_per_row);
  auto inout_row_index = viewInOut(command, m_bsr_matrix._rowsIndex());

  auto nb_row = m_bsr_matrix.nbRow();
  // Copy `row_index` in `nz_per_row`
  // NOTE: Does Arcane provide a copy-on-gpu primitive ?
  {
    auto command = makeCommand(m_queue);
    command << RUNCOMMAND_LOOP1(iter, nb_row)
    {
      auto [i] = iter();
      inout_nb_nz_per_row[i] = inout_row_index[i];
    };
  }
  m_queue.barrier();

  {
    auto nb_col = m_bsr_matrix.nbColumn();
    auto command = makeCommand(m_queue);
    command << RUNCOMMAND_LOOP1(iter, nb_row)
    {
      auto [i] = iter();
      auto x = inout_nb_nz_per_row[i];
      if (i == nb_row - 1)
        inout_nb_nz_per_row[i] = nb_col - inout_row_index[i];
      else
        inout_nb_nz_per_row[i] = inout_row_index[i + 1] - x;
    };
  }
  m_queue.barrier();

  info() << std::left << std::setw(40) << "[BsrMatrix-Timer] compute-nnz-bsr" << " = " << (platform::getRealTime() - startTime);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeNeighborsAtomicFree(SmallSpan<Int32>& neighbors_ss)
{
  auto command = makeCommand(m_queue);
  if (m_mesh->dimension() == 2) {
    UnstructuredMeshConnectivityView connectivity_view(m_mesh);
    auto node_face_cv = connectivity_view.nodeFace();

    // Detect element type: quads need an extra diagonal neighbor per cell
    CellLocalId first_cell_lid(0);
    auto cn_cv = connectivity_view.cellNode();
    auto nb_nodes = cn_cv.nbNode(first_cell_lid);

    if (nb_nodes == 8 || nb_nodes == 9) { // High-order quad: all nodes sharing a cell
      auto node_cell_cv = connectivity_view.nodeCell();
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        Int32 nb_neighbor = 1; // The node itself.
        for (auto cell_lid : node_cell_cv.cellIds(node_id)) {
          for (auto candidate : cn_cv.nodeIds(cell_lid)) {
            if (candidate == node_id)
              continue;

            bool is_first_occurrence = true;
            for (auto previous_cell_lid : node_cell_cv.cellIds(node_id)) {
              if (previous_cell_lid >= cell_lid)
                continue;
              for (auto previous_candidate : cn_cv.nodeIds(previous_cell_lid)) {
                if (previous_candidate == candidate) {
                  is_first_occurrence = false;
                  break;
                }
              }
              if (!is_first_occurrence)
                break;
            }
            if (is_first_occurrence)
              ++nb_neighbor;
          }
        }
        neighbors_ss[node_id] = nb_neighbor;
      };
    }
    else if (nb_nodes == 4) { // Quad mesh: edge-neighbors + self + one diagonal per cell
      auto node_cell_cv = connectivity_view.nodeCell();
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        neighbors_ss[node_id] = node_face_cv.nbFace(node_id) + 1 + node_cell_cv.nbCell(node_id);
      };
    }
    else { // Triangle mesh: edge-neighbors + self
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        neighbors_ss[node_id] = node_face_cv.nbFace(node_id) + 1;
      };
    }
  }
  else { // 3D mesh
    UnstructuredMeshConnectivityView connectivity_view(m_mesh);
    auto cell_node_cv = connectivity_view.cellNode();
    auto node_cell_cv = connectivity_view.nodeCell();
    auto node_face_cv = connectivity_view.nodeFace();

    auto connectivity_mng = m_mesh->indexedConnectivityMng();
    auto connectivity_ptr = connectivity_mng->findOrCreateConnectivity(m_mesh->nodeFamily(), m_mesh->nodeFamily(), "NodeNodeViaEdge");
    IndexedNodeNodeConnectivityView node_node_cv = connectivity_ptr->view();

    CellLocalId first_cell_lid(0);
    auto nb_nodes = cell_node_cv.nbNode(first_cell_lid);

    if (nb_nodes == 8) { // Hexa8: edges + face diagonals + body diagonals + self
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        neighbors_ss[node_id] = node_node_cv.nbNode(node_id) + node_face_cv.nbFace(node_id) + node_cell_cv.nbCell(node_id) + 1;
      };
    }
    else if (nb_nodes == 20 || nb_nodes == 27) { // High-order hexa: all nodes sharing a cell
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        Int32 nb_neighbor = 1; // The node itself.
        for (auto cell_lid : node_cell_cv.cellIds(node_id)) {
          for (auto candidate : cell_node_cv.nodeIds(cell_lid)) {
            if (candidate == node_id)
              continue;

            bool is_first_occurrence = true;
            for (auto previous_cell_lid : node_cell_cv.cellIds(node_id)) {
              if (previous_cell_lid >= cell_lid)
                continue;
              for (auto previous_candidate : cell_node_cv.nodeIds(previous_cell_lid)) {
                if (previous_candidate == candidate) {
                  is_first_occurrence = false;
                  break;
                }
              }
              if (!is_first_occurrence)
                break;
            }
            if (is_first_occurrence)
              ++nb_neighbor;
          }
        }
        neighbors_ss[node_id] = nb_neighbor;
      };
    }
    else { // Tetra4: edge-neighbors + self
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        neighbors_ss[node_id] = node_node_cv.nbNode(node_id) + 1;
      };
    }
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeRowIndexAtomicFree()
{
  m_has_cached_csr_sparsity = false;
  auto mem_ressource = m_queue.memoryRessource();
  NumArray<Int32, MDDim1> neighbors(mem_ressource);

  Int32 nb_node = m_mesh->nbNode();
  // We need to allocate one more element because we are using an exclusive scan
  // and '_rowsIndex()[nb_node] will contains the last index.
  // The value of neighbors[nb_node] will not be used
  neighbors.resize(nb_node + 1);
  neighbors.fill(1, &m_queue);

  SmallSpan<Int32> neighbors_ss = neighbors.to1DSmallSpan();
  computeNeighborsAtomicFree(neighbors_ss); 
  debug() << "[BsrMatrix-Info] Neighbors size=" << neighbors.extent0() << " rows=" << m_bsr_matrix._rowsIndex().extent0();
  Accelerator::Scanner<Int32> scanner;
  scanner.exclusiveSum(&m_queue, neighbors_ss, m_bsr_matrix._rowsIndex().to1DSmallSpan());
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeColumnsAtomicFree()
{
  m_has_cached_csr_sparsity = false;
  auto command = makeCommand(m_queue);
  auto inout_columns = viewInOut(command, m_bsr_matrix._columns());
  auto row_index = m_bsr_matrix._rowsIndex().to1DSmallSpan();

  if (m_mesh->dimension() == 2) {
    UnstructuredMeshConnectivityView connectivity_view(m_mesh);
    auto node_face_cv = connectivity_view.nodeFace();
    auto face_node_cv = connectivity_view.faceNode();

    // Detect element type: quads require diagonal connections in addition to edge connections
    CellLocalId first_cell_lid(0);
    auto cn_cv = connectivity_view.cellNode();
    auto nb_nodes = cn_cv.nbNode(first_cell_lid);

    if (nb_nodes == 8 || nb_nodes == 9) { // High-order quad
      auto node_cell_cv = connectivity_view.nodeCell();
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        auto offset = row_index[node_id];

        for (auto cell_lid : node_cell_cv.cellIds(node_id)) {
          for (auto candidate : cn_cv.nodeIds(cell_lid)) {
            if (candidate == node_id)
              continue;

            bool is_first_occurrence = true;
            for (auto previous_cell_lid : node_cell_cv.cellIds(node_id)) {
              if (previous_cell_lid >= cell_lid)
                continue;
              for (auto previous_candidate : cn_cv.nodeIds(previous_cell_lid)) {
                if (previous_candidate == candidate) {
                  is_first_occurrence = false;
                  break;
                }
              }
              if (!is_first_occurrence)
                break;
            }
            if (is_first_occurrence) {
              inout_columns[offset] = candidate;
              ++offset;
            }
          }
        }

        inout_columns[offset] = node_id;
      };
    }
    else if (nb_nodes == 4) { // Quad mesh
      auto node_cell_cv = connectivity_view.nodeCell();
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        auto offset = row_index[node_id];

        // Add edge-adjacent neighbors via faces
        for (auto face_lid : node_face_cv.faceIds(node_id)) {
          auto nodes = face_node_cv.nodes(face_lid);
          inout_columns[offset] = nodes[0] == node_id ? nodes[1] : nodes[0];
          ++offset;
        }

        // Add diagonal neighbor from each cell (node at local position (k+2)%4)
        // In a quad n0-n1-n2-n3, n0's diagonal is n2, n1's diagonal is n3, etc.
        for (auto cell_lid : node_cell_cv.cellIds(node_id)) {
          for (Int32 k = 0; k < 4; ++k) {
            if (cn_cv.nodeId(cell_lid, k) == node_id) {
              inout_columns[offset] = cn_cv.nodeId(cell_lid, (k + 2) % 4);
              ++offset;
              break;
            }
          }
        }

        // Add self
        inout_columns[offset] = node_id;
      };
    }
    else { // Triangle mesh only edge-adjacent neighbors via faces
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        auto offset = row_index[node_id];

        for (auto face_lid : node_face_cv.faceIds(node_id)) {
          auto nodes = face_node_cv.nodes(face_lid);
          inout_columns[offset] = nodes[0] == node_id ? nodes[1] : nodes[0];
          ++offset;
        }

        // Add self
        inout_columns[offset] = node_id;
      };
    }
  }
  else {
    UnstructuredMeshConnectivityView connectivity_view(m_mesh);
    auto cell_node_cv = connectivity_view.cellNode();
    auto node_cell_cv = connectivity_view.nodeCell();
    auto face_node_cv = connectivity_view.faceNode();
    auto node_face_cv = connectivity_view.nodeFace();

    auto connectivity_mng = m_mesh->indexedConnectivityMng();
    auto connectivity_ptr = connectivity_mng->findOrCreateConnectivity(m_mesh->nodeFamily(), m_mesh->nodeFamily(), "NodeNodeViaEdge");
    IndexedNodeNodeConnectivityView node_node_cv = connectivity_ptr->view();

    CellLocalId first_cell_lid(0);
    auto nb_nodes = cell_node_cv.nbNode(first_cell_lid);

    if (nb_nodes == 8) { // Hexa8
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        auto offset = row_index[node_id];

        // Nodes joined to this node by a hexahedron edge.
        for (auto neighbor_idx : node_node_cv.nodeIds(node_id)) {
          inout_columns[offset] = neighbor_idx;
          ++offset;
        }

        // The opposite node of every incident quadrilateral face.
        for (auto face_lid : node_face_cv.faceIds(node_id)) {
          for (Int32 k = 0; k < 4; ++k) {
            if (face_node_cv.nodeId(face_lid, k) == node_id) {
              inout_columns[offset] = face_node_cv.nodeId(face_lid, (k + 2) % 4);
              ++offset;
              break;
            }
          }
        }

        // The opposite node of every incident hexahedron. Arcane's Hexa8
        // local numbering pairs (0,6), (1,7), (2,4), and (3,5).
        for (auto cell_lid : node_cell_cv.cellIds(node_id)) {
          for (Int32 k = 0; k < 8; ++k) {
            if (cell_node_cv.nodeId(cell_lid, k) == node_id) {
              inout_columns[offset] = cell_node_cv.nodeId(cell_lid, k ^ 6);
              ++offset;
              break;
            }
          }
        }

        inout_columns[offset] = node_id;
      };
    }
    else if (nb_nodes == 20 || nb_nodes == 27) { // High-order hexa
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        auto offset = row_index[node_id];

        for (auto cell_lid : node_cell_cv.cellIds(node_id)) {
          for (auto candidate : cell_node_cv.nodeIds(cell_lid)) {
            if (candidate == node_id)
              continue;

            bool is_first_occurrence = true;
            for (auto previous_cell_lid : node_cell_cv.cellIds(node_id)) {
              if (previous_cell_lid >= cell_lid)
                continue;
              for (auto previous_candidate : cell_node_cv.nodeIds(previous_cell_lid)) {
                if (previous_candidate == candidate) {
                  is_first_occurrence = false;
                  break;
                }
              }
              if (!is_first_occurrence)
                break;
            }
            if (is_first_occurrence) {
              inout_columns[offset] = candidate;
              ++offset;
            }
          }
        }

        inout_columns[offset] = node_id;
      };
    }
    else { // Tetra4
      command << RUNCOMMAND_ENUMERATE(Node, node_id, m_mesh->allNodes())
      {
        auto offset = row_index[node_id];

        for (auto neighbor_idx : node_node_cv.nodeIds(node_id)) {
          inout_columns[offset] = neighbor_idx;
          ++offset;
        }

        inout_columns[offset] = node_id;
      };
    }
  }
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeSparsityAtomicFree()
{
  info() << "[BsrMatrix-Info]: Computing sparsity using atomic-free operations";
  auto startTime = platform::getRealTime();

  computeRowIndexAtomicFree();
  computeColumnsAtomicFree();

  info() << std::left << std::setw(40) << "[BsrMatrix-Timer] build-sparsity-af_bsr" << " = " << (platform::getRealTime() - startTime);

  if (m_use_csr_in_linear_system)
    computeNzPerRowArray();
}

/*---------------------------------------------------------------------------*/
// TODO
// bad name should be computeSortedDofPairs or something like that since it's
// not really edges but dof-pairs, but keeping for now to avoid confusion with
// the previous version which was computeSortedEdges and was really about edges
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeSortedEdges(Int32 edges_per_element, Int64 nb_edge_total, SmallSpan<UInt64>& sorted_edges_ss)
{
  auto mem_ressource = m_queue.memoryRessource();
  NumArray<UInt64, MDDim1> edges(mem_ressource);
  edges.resize(nb_edge_total);

  UnstructuredMeshConnectivityView m_connectivity_view(m_mesh);
  auto cell_node_cv = m_connectivity_view.cellNode();

  CellLocalId first_cell_lid(0);
  Int32 nb_nodes = cell_node_cv.nbNode(first_cell_lid);

  {
    auto command = makeCommand(m_queue);
    auto inout_edges = viewInOut(command, edges);

    // Triangular element mesh
    if (m_mesh->dimension() == 2 && nb_nodes == 3) {
      command << RUNCOMMAND_ENUMERATE(CellLocalId, cell_lid, m_mesh->allCells())
      {
        auto start = cell_lid * edges_per_element;
        // Triangle (3 node-pairs)
        auto n0 = cell_node_cv.nodeId(cell_lid, 0);
        auto n1 = cell_node_cv.nodeId(cell_lid, 1);
        auto n2 = cell_node_cv.nodeId(cell_lid, 2);
        inout_edges[start] = pack(n0, n1);
        inout_edges[start + 1] = pack(n0, n2);
        inout_edges[start + 2] = pack(n1, n2);
      };
    }

    // Quadrangular element mesh
    if (m_mesh->dimension() == 2 && (nb_nodes == 4 || nb_nodes == 8 || nb_nodes == 9)) {
      command << RUNCOMMAND_ENUMERATE(CellLocalId, cell_lid, m_mesh->allCells())
      {
        auto start = cell_lid * edges_per_element;
        Int32 pair_index = 0;
        for (Int32 i = 0; i < nb_nodes; ++i) {
          for (Int32 j = i + 1; j < nb_nodes; ++j) {
            inout_edges[start + pair_index] = pack(cell_node_cv.nodeId(cell_lid, i), cell_node_cv.nodeId(cell_lid, j));
            ++pair_index;
          }
        }
      };
    }

    // Tetrahedral element mesh
    if (m_mesh->dimension() == 3 && nb_nodes == 4) {
      command << RUNCOMMAND_ENUMERATE(CellLocalId, cell_lid, m_mesh->allCells())
      {
        auto start = cell_lid * edges_per_element;
        // Tetra (6 node-pairs)
        auto n0 = cell_node_cv.nodeId(cell_lid, 0);
        auto n1 = cell_node_cv.nodeId(cell_lid, 1);
        auto n2 = cell_node_cv.nodeId(cell_lid, 2);
        auto n3 = cell_node_cv.nodeId(cell_lid, 3);
        inout_edges[start] = pack(n0, n1);
        inout_edges[start + 1] = pack(n0, n2);
        inout_edges[start + 2] = pack(n0, n3);
        inout_edges[start + 3] = pack(n1, n2);
        inout_edges[start + 4] = pack(n1, n3);
        inout_edges[start + 5] = pack(n2, n3);
      };
    }

    // Hexahedral element mesh: all element-local node pairs are coupled.
    if (m_mesh->dimension() == 3 && (nb_nodes == 8 || nb_nodes == 20 || nb_nodes == 27)) {
      command << RUNCOMMAND_ENUMERATE(CellLocalId, cell_lid, m_mesh->allCells())
      {
        auto start = cell_lid * edges_per_element;
        Int32 pair_index = 0;
        for (Int32 i = 0; i < nb_nodes; ++i) {
          for (Int32 j = i + 1; j < nb_nodes; ++j) {
            inout_edges[start + pair_index] = pack(cell_node_cv.nodeId(cell_lid, i), cell_node_cv.nodeId(cell_lid, j));
            ++pair_index;
          }
        }
      };
    }
  }
  m_queue.barrier();

  auto sorter = Accelerator::GenericSorter(m_queue);
  SmallSpan<const UInt64> edges_ss = edges.to1DSmallSpan();
  sorter.apply(edges_ss, sorted_edges_ss);
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeNeighbors(Int32 edges_per_element, Int64 nb_edge_total, NumArray<Int32, MDDim1>& neighbors, SmallSpan<UInt64>& sorted_edges_ss)
{
  auto command = makeCommand(m_queue);
  auto inout_neighbors = viewInOut(command, neighbors);

  command << RUNCOMMAND_LOOP1(iter, nb_edge_total)
  {
    auto [thread_id] = iter();
    auto cur_edge = sorted_edges_ss[thread_id];
    if (thread_id == (nb_edge_total - 1) || cur_edge != sorted_edges_ss[thread_id + 1]) {
      Int32 n0, n1 = 0;
      unpack(cur_edge, n0, n1);
      Accelerator::doAtomic<Accelerator::eAtomicOperation::Add>(inout_neighbors[n0], 1);
      Accelerator::doAtomic<Accelerator::eAtomicOperation::Add>(inout_neighbors[n1], 1);
    }
  };
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeRowIndex(Int32 edges_per_element, Int64 nb_edge_total, SmallSpan<UInt64>& sorted_edges_ss)
{
  m_has_cached_csr_sparsity = false;
  auto mem_ressource = m_queue.memoryRessource();
  NumArray<Int32, MDDim1> neighbors(mem_ressource);
  Int32 nb_node = m_mesh->nbNode();
  // We need to allocate one more element because we are using an exclusive scan
  // and '_rowsIndex()[nb_node] will contains the last index.
  // The value of neighbors[nb_node] will not be used
  neighbors.resize(nb_node + 1);
  neighbors.fill(1, &m_queue);
  computeNeighbors(edges_per_element, nb_edge_total, neighbors, sorted_edges_ss);

  Accelerator::Scanner<Int32> scanner;
  debug() << "[BsrMatrix-Info] neighbors=" << neighbors.extent0() << " rows=" << m_bsr_matrix._rowsIndex().extent0();
  scanner.exclusiveSum(&m_queue, neighbors, m_bsr_matrix._rowsIndex());
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeColumns(Int32 edges_per_element, Int64 nb_edge_total, SmallSpan<uint64_t>& sorted_edges_ss)
{
  m_has_cached_csr_sparsity = false;
  auto nb_node = m_mesh->nbNode();

  {
    auto command = makeCommand(m_queue);
    auto in_row_index = viewIn(command, m_bsr_matrix._rowsIndex());
    auto inout_columns = viewInOut(command, m_bsr_matrix._columns());

    command << RUNCOMMAND_LOOP1(iter, nb_node)
    {
      auto [n] = iter();
      auto start = in_row_index[n];
      inout_columns[start] = n;
    };
  }
  m_queue.barrier();

  auto mem_ressource = m_queue.memoryRessource();
  NumArray<Int32, MDDim1> offsets(mem_ressource);
  offsets.resize(nb_node);
  offsets.fill(1, &m_queue);

  {
    auto command = makeCommand(m_queue);
    auto inout_columns = viewInOut(command, m_bsr_matrix._columns());
    auto in_row_index = viewIn(command, m_bsr_matrix._rowsIndex());
    auto inout_offsets = viewInOut(command, offsets);

    command << RUNCOMMAND_LOOP1(iter, nb_edge_total)
    {
      auto [thread_id] = iter();
      auto cur_edge = sorted_edges_ss[thread_id];
      if (thread_id == (nb_edge_total - 1) || cur_edge != sorted_edges_ss[thread_id + 1]) {
        Int32 n0, n1 = 0;
        unpack(cur_edge, n0, n1);
        registerEdgeInColumns(n0, n1, inout_offsets, in_row_index, inout_columns);
        registerEdgeInColumns(n1, n0, inout_offsets, in_row_index, inout_columns);
      }
    };
  }
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeSparsityAtomic()
{
  info() << "[BsrMatrix-Info] Computing sparsity using atomic operations";
  auto startTime = platform::getRealTime();

  Int32 dof_pairs_per_element = 3; // dof-pairs per element, default is for triangle 3

  UnstructuredMeshConnectivityView m_connectivity_view(m_mesh);
  auto cell_node_cv = m_connectivity_view.cellNode();
  CellLocalId first_cell_lid(0);
  auto nb_nodes = cell_node_cv.nbNode(first_cell_lid);

  dof_pairs_per_element = (nb_nodes * (nb_nodes - 1)) / 2;

  auto nb_edge_total = m_mesh->nbCell() * dof_pairs_per_element;

  auto mem_ressource = m_queue.memoryRessource();
  NumArray<UInt64, MDDim1> sorted_edges(mem_ressource);
  sorted_edges.resize(nb_edge_total);
  auto sorted_edges_ss = sorted_edges.to1DSmallSpan();

  computeSortedEdges(dof_pairs_per_element, nb_edge_total, sorted_edges_ss);
  computeRowIndex(dof_pairs_per_element, nb_edge_total, sorted_edges_ss);
  computeColumns(dof_pairs_per_element, nb_edge_total, sorted_edges_ss);

  info() << std::left << std::setw(40) << "[BsrMatrix-Timer] build-sparsity-bsr" << " = " << (platform::getRealTime() - startTime);

  if (m_use_csr_in_linear_system)
    computeNzPerRowArray();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
computeSparsity()
{
  if (m_use_atomic_free)
    computeSparsityAtomicFree();
  else
    computeSparsityAtomic();
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

BSRMatrix& BSRFormat::
matrix()
{
  return m_bsr_matrix;
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
resetMatrixValues()
{
  m_bsr_matrix._values().fill(0, m_queue);
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void BSRFormat::
dumpMatrix(const String& filename)
{
  m_bsr_matrix.dump(filename);
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane::FemUtils

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
