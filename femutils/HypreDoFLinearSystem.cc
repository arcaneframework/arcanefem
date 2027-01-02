// -*- tab-width: 2; indent-tabs-mode: nil; coding: utf-8-with-signature -*-
//-----------------------------------------------------------------------------
// Copyright 2000-2026 CEA (www.cea.fr) IFPEN (www.ifpenergiesnouvelles.com)
// See the top-level COPYRIGHT file for details.
// SPDX-License-Identifier: Apache-2.0
//-----------------------------------------------------------------------------
/*---------------------------------------------------------------------------*/
/* HypreDoFLinearSystem.cc                                     (C) 2022-2026 */
/*                                                                           */
/* Linear system: Matrix A + Vector x + Vector b for Ax=b.                   */
/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

#include "DoFLinearSystem.h"

#include <arcane/accelerator/RunCommandEnumerate.h>
#include <arcane/accelerator/RunCommandLoop.h>
#include <arcane/utils/FatalErrorException.h>
#include <arcane/utils/PlatformUtils.h>
#include <arcane/utils/ArcaneGlobal.h>
#include <arcane/utils/MemoryUtils.h>
#include <arcane/utils/MemoryView.h>
#include <arcane/utils/ITraceMng.h>
#include <arcane/utils/Math.h>
#include <arcane/utils/NumArray.h>

#include <arcane/core/ServiceFactory.h>
#include <arcane/core/VariableTypes.h>
#include <arcane/core/BasicService.h>
#include <arcane/core/VariableUtils.h>
#include <arcane/core/IParallelMng.h>
#include <arcane/core/IItemFamily.h>
#include <arcane/core/ItemPrinter.h>
#include <arcane/core/Timer.h>

#include <arcane/accelerator/VariableViews.h>
#include <arcane/accelerator/NumArrayViews.h>
#include <arcane/accelerator/core/Memory.h>
#include <arcane/accelerator/core/DeviceMemoryInfo.h>

#include "IDoFLinearSystemFactory.h"
#include "internal/CsrDoFLinearSystemImpl.h"
#include "internal/DoKDoFLinearSystemImpl.h"

namespace Arcane::FemUtils
{
enum class solver
{
  CG,
  GMRES,
  FGMRES,
  BICGSTAB
};

enum class preconditioner
{
  AMG,
  JACOBI,
  BJACOBI
};
} // namespace Arcane::FemUtils

#include "HypreDoFLinearSystemFactory_axl.h"

#include <HYPRE.h>
#include <HYPRE_parcsr_ls.h>

#if HYPRE_RELEASE_NUMBER >= 30000
#include <_hypre_krylov.h>
#else
#include <krylov.h>
#endif


/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

namespace Arcane::FemUtils
{

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

using namespace Arcane;

namespace
{
  inline void
  check(const char* hypre_func, int error_code)
  {
    if (error_code == 0)
      return;
    char buf[8192];
    HYPRE_DescribeError(error_code, buf);
    cout << "\nXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
         << "\nHYPRE ERROR in function "
         << hypre_func
         << "\nError_code=" << error_code
         << "\nMessage=" << buf
         << "\nXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
         << "\n"
         << std::flush;
    throw Exception("HYPRE Check", hypre_func);
  }
  inline void
  hypreCheck(const char* hypre_func, int error_code)
  {
    check(hypre_func, error_code);
    int r = HYPRE_GetError();
    if (r != 0)
      cout << "HYPRE GET ERROR r=" << r
           << " error_code=" << error_code << " func=" << hypre_func << '\n';
  }
} // namespace


/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

class HypreSolver
: public TraceAccessor
{
 public:

  HypreSolver(IItemFamily* dof_family, const String& solver_name)
  : TraceAccessor(dof_family->traceMng())
  , m_dof_family(dof_family)
  , m_dof_matrix_numbering(VariableBuildInfo(dof_family, solver_name + "MatrixNumbering"))
  {
    info() << "[Hypre-Info] Creating HypreDoFLinearSystemImpl()";
  }

  void clearValues()
  {
    freeCachedObjects();
    m_first_own_row = -1;
    m_nb_own_row = -1;
  }

  //! Destroy the objects kept between two calls to solve()
  void freeCachedObjects()
  {
    if (!m_cached_solver)
      return;

    switch (m_solver) {
    case solver::CG:
      HYPRE_ParCSRPCGDestroy(m_cached_solver);
      break;
    case solver::GMRES:
      HYPRE_ParCSRGMRESDestroy(m_cached_solver);
      break;
    case solver::FGMRES:
      HYPRE_ParCSRFlexGMRESDestroy(m_cached_solver);
      break;
    case solver::BICGSTAB:
      HYPRE_ParCSRBiCGSTABDestroy(m_cached_solver);
      break;
    }
    if (m_preconditioner == preconditioner::AMG)
      HYPRE_BoomerAMGDestroy(m_cached_precond);
    else if (m_preconditioner == preconditioner::BJACOBI)
      HYPRE_ILUDestroy(m_cached_precond);

    for (HYPRE_IJVector vector : m_ij_near_null_vectors)
      HYPRE_IJVectorDestroy(vector);
    m_ij_near_null_vectors.clear();
    m_par_near_null_vectors.clear();
    HYPRE_IJMatrixDestroy(m_ij_A);
    HYPRE_IJVectorDestroy(m_ij_vector_b);
    HYPRE_IJVectorDestroy(m_ij_vector_x);
    m_ij_vector_b = nullptr;
    m_ij_vector_x = nullptr;

    m_ij_A = nullptr;
    m_parcsr_A = nullptr;
    m_cached_solver = nullptr;
    m_cached_precond = nullptr;
  }

  ~HypreSolver()
  {
    freeCachedObjects(); // must be done before HYPRE_Finalize
    info() << "[Hypre-Info] Calling HYPRE_Finalize";
#if HYPRE_RELEASE_NUMBER >= 21500
    HYPRE_Finalize(); // must be the last HYPRE function call //
#endif
  }

 public:

  void build()
  {
#if HYPRE_RELEASE_NUMBER >= 22700
    HYPRE_Init(); // must be the first HYPRE function call //
#endif
  }

 public:

  void solve(Runner runner, CSRFormatView matrix_view,
             VariableDoFReal& solution_variable, VariableDoFReal& rhs_variable,
             bool has_near_null_space, MDSpan<const Real, MDDim2> near_null_space_values,
             Int32 near_null_space_block_size, bool is_matrix_values_constant,
             bool is_matrix_sparsity_constant);

  void setSolverCommandLineArguments(const CommandLineArguments& args)
  {
  }

  void setMaxIter(Int32 v) { m_max_iter = v; }
  void setVerbosityLevel(Int32 v) { m_verbosity = v; }
  void setAmgCoarsener(Int32 v) { m_amg_coarsener = v; }
  void setAmgInterpType(Int32 v) { m_amg_interp_type = v; }
  void setAmgSmoother(Int32 v) { m_amg_smoother = v; }
  void setKrylovDim(Int32 v) { m_krylov_dim = v; }
  void setAmgAggLevels(Int32 v) { m_amg_agg_levels = v; }
  void setAmgBlockSize(Int32 v) { m_amg_block_size = v; }

  void setRelTolerance(Real v) { m_rtol = v; }
  void setAbsTolerance(Real v) { m_atol = v; }
  void setAmgThreshold(Real v) { m_amg_threshold = v; }

  void setSolver(solver v) { m_solver = v; }
  void setPreconditioner(preconditioner v) { m_preconditioner = v; }

  void _computeMatrixNumeration(const RunQueue& queue);

 private:

  IItemFamily* m_dof_family = nullptr;
  VariableDoFInt32 m_dof_matrix_numbering;

  NumArray<Int32, MDDim1> m_parallel_columns_index;
  NumArray<Int32, MDDim1> m_parallel_rows_index;
  //! Work array to store values of solution vector in parallel
  NumArray<Real, MDDim1> m_result_work_values;

  Int32 m_first_own_row = -1;
  Int32 m_nb_own_row = -1;
  Int32 m_max_iter = 1000;
  Int32 m_verbosity = 2;
  Int32 m_amg_coarsener = 8;
  Int32 m_amg_interp_type = 6;
  Int32 m_amg_smoother = 6;
  Int32 m_amg_agg_levels = 0;
  Int32 m_amg_block_size = 0;
  Int32 m_krylov_dim = 2;

  Real m_amg_threshold = 0.25;
  Real m_rtol = 1.0e-7;
  Real m_atol = 0.;

  solver m_solver = solver::CG;
  preconditioner m_preconditioner = preconditioner::AMG;

  //! Objects kept between calls when the matrix is constant
  HYPRE_IJMatrix m_ij_A = nullptr;
  HYPRE_ParCSRMatrix m_parcsr_A = nullptr;
  HYPRE_IJVector m_ij_vector_b = nullptr;
  HYPRE_IJVector m_ij_vector_x = nullptr;
  HYPRE_Solver m_cached_solver = nullptr;
  HYPRE_Solver m_cached_precond = nullptr;
  UniqueArray<HYPRE_IJVector> m_ij_near_null_vectors;
  UniqueArray<HYPRE_ParVector> m_par_near_null_vectors;

};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
/*!
 * \brief Compute global numeration of the matrix.
 *
 * Each rank owns consecutive rows of the matrix in increasing order.
 */
void HypreSolver::
_computeMatrixNumeration(const RunQueue& queue)
{
  IItemFamily* dof_family = m_dof_family;
  IParallelMng* pm = dof_family->parallelMng();

  DoFGroup all_dofs = dof_family->allItems();
  DoFGroup own_dofs = all_dofs.own();
  const Int32 nb_own_row = own_dofs.size();

  Int32 own_first_index = 0;

  if (pm->isParallel()) {
    Int64 inclusive_row_count = nb_own_row;
    pm->scan(Parallel::ReduceSum, ArrayView<Int64>(1, &inclusive_row_count));
    own_first_index = static_cast<Int32>(inclusive_row_count - nb_own_row);
  }

  debug() << "[Hypre-Info] OwnFirstIndex=" << own_first_index << " NbOwnRow=" << nb_own_row;

  m_first_own_row = own_first_index;
  m_nb_own_row = nb_own_row;

  {
    auto command = makeCommand(queue);
    auto numbering = Accelerator::viewOut(command, m_dof_matrix_numbering);
    command << RUNCOMMAND_ENUMERATE(IteratorWithIndex<DoFLocalId>, dof, own_dofs)
    {
      numbering[dof.value()] = own_first_index + dof.index();
    };
  }
  debug() << "[Hypre-Info] nb_own_row=" << nb_own_row << " nb_item=" << dof_family->nbItem();
  m_dof_matrix_numbering.synchronize();

  m_parallel_rows_index.resize(nb_own_row);
  m_result_work_values.resize(nb_own_row);
}

namespace
{
  template <typename DataType>
  void _doCopy(NumArray<DataType, MDDim1>& num_array, Span<const DataType> rhs, RunQueue* q)
  {
    num_array.resize(rhs.size());
    MemoryUtils::copy(num_array.to1DSpan(), rhs, q);
  }

} // namespace

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

void HypreSolver::
solve(Runner runner, CSRFormatView matrix_view,
      VariableDoFReal& solution_variable, VariableDoFReal& rhs_variable,
      bool has_near_null_space, MDSpan<const Real, MDDim2> near_null_space_values,
      Int32 near_null_space_block_size, bool is_matrix_values_constant,
      bool is_matrix_sparsity_constant)
{
  const bool do_debug_print = false;

  if (is_matrix_values_constant && !is_matrix_sparsity_constant)
    ARCANE_THROW(NotSupportedException, "Cannot have constant matrix values and variable matrix sparsity.");

  if (has_near_null_space && m_preconditioner != preconditioner::AMG)
    ARCANE_THROW(NotSupportedException, "Hypre near-null-space vectors require the BoomerAMG preconditioner");

#if HYPRE_RELEASE_NUMBER >= 22700
  HYPRE_MemoryLocation hypre_memory = HYPRE_MEMORY_HOST;
  HYPRE_ExecutionPolicy hypre_exec_policy = HYPRE_EXEC_HOST;
#endif

  // Récupère le communicateur MPI associé
  IItemFamily* dof_family = m_dof_family;
  IParallelMng* pm = dof_family->parallelMng();
  ITimeStats* tstat = pm->timeStats();
  Parallel::Communicator arcane_comm = pm->communicator();
  MPI_Comm mpi_comm = MPI_COMM_WORLD;
  if (arcane_comm.isValid())
    mpi_comm = static_cast<MPI_Comm>(arcane_comm);

  bool is_parallel = pm->isParallel();
  //const Int32 nb_rank = pm->commSize();
  const Int32 my_rank = pm->commRank();

  RunQueue q = makeQueue(runner);

  // Compute numbering at the first solve and after clearValues().
  // Call clearValues() on all ranks before solving with a changed DoF layout.
  if (m_first_own_row < 0)
    _computeMatrixNumeration(q);

  bool is_use_device = false;
  if (runner.isInitialized()) {
    is_use_device = isAcceleratorPolicy(runner.executionPolicy());
    info() << "[Hypre-Info] Runner for Hypre=" << runner.executionPolicy() << " wanted_is_device=" << is_use_device;
  }

  // Si HYPRE n'est pas compilé avec le support GPU, alors on utilise l'hôte.
  // (NOTE: a priori il n'y a pas besoin de faire cela. Si Hypre n'est pas compilé avec
  // support GPU alors HYPRE_MEMORY_DEVICE <=> HYPRE_MEMORY_HOST
  // TODO: détecter la cohérence entre le GPU de Hypre et le notre (.i.e les deux
  // utilisent CUDA ou ROCM)
#ifndef HYPRE_USING_GPU
  if (is_use_device) {
    info() << "[Hypre-Info] Hypre is not compiled with GPU support. Using host backend";
    is_use_device = false;
  }
#endif

  // Near-null-space vectors are currently supported on the CPU only (TODO: implement on GPU)
  if (is_use_device && has_near_null_space)
    ARCANE_THROW(NotSupportedException, "Hypre near-null-space vectors are currently supported on the CPU only");

#if HYPRE_RELEASE_NUMBER >= 22700
  if (is_use_device) {
    runner.setAsCurrentDevice();
    hypre_memory = HYPRE_MEMORY_DEVICE;
    hypre_exec_policy = HYPRE_EXEC_DEVICE;
  }

  hypreCheck("HYPRE_SetMemoryLocation", HYPRE_SetMemoryLocation(hypre_memory));
  // setup AMG on GPUs //
  hypreCheck("HYPRE_SetExecutionPolicy", HYPRE_SetExecutionPolicy(hypre_exec_policy));

  if (is_use_device) {
    // use hypre's SpGEMM instead of vendor implementation //
    HYPRE_SetSpGemmUseVendor(false);
    // use GPU RNG //
    HYPRE_SetUseGpuRand(true);
  }
#endif

  // Memory ressource used to copy values on device
  bool is_use_device_memory = false;
  eMemoryRessource mem_ressource = eMemoryRessource::Host;
  // Change to 'false' if we do not want to copy to device memory
  // In this case it will use UVM.
  const bool want_use_device_memory = true;
  if (is_use_device && want_use_device_memory) {
    mem_ressource = eMemoryRessource::Device;
    is_use_device_memory = true;
  }

  info() << "[Hypre-Info] is_device?=" << is_use_device << " use_device_memory?=" << is_use_device_memory;

  // use hypre's GPU memory pool //
  //HYPRE_SetGPUMemoryPoolSize(bin_growth, min_bin, max_bin, max_bytes);

  // setup IJ matrix A //

  // Reuse the matrix, solver and preconditioner if the matrix is constant
  const bool is_constant_matix_cached_solver = is_matrix_values_constant && m_cached_solver;
  if (!is_constant_matix_cached_solver)
    freeCachedObjects();

  HYPRE_IJMatrix& ij_A = m_ij_A;
  HYPRE_ParCSRMatrix& parcsr_A = m_parcsr_A;
  HYPRE_Solver& solver = m_cached_solver;
  HYPRE_Solver& precond = m_cached_precond;
  UniqueArray<HYPRE_IJVector>& ij_near_null_vectors = m_ij_near_null_vectors;
  UniqueArray<HYPRE_ParVector>& par_near_null_vectors = m_par_near_null_vectors;

  const bool do_dump_matrix = false;

  Span<const Int32> rows_index_span = m_dof_matrix_numbering.asArray();
  const Int32 nb_local_row = rows_index_span.size();

  CSRFormatView csr_view = matrix_view;
  const Int32 nb_row = csr_view.nbRow();
  if (do_debug_print) {
    info() << "ROWS_INDEX=" << rows_index_span;
    info() << "ROWS=" << csr_view.rows();
    info() << "COLUMNS=" << csr_view.columns();
    info() << "VALUE=" << csr_view.values();
  }
  const int first_row = m_first_own_row;
  const int last_row = m_first_own_row + m_nb_own_row - 1;

  info() << "[Hypre-Info] CreateMatrix first_row=" << first_row << " last_row " << last_row;
  if (!is_constant_matix_cached_solver)
    hypreCheck("IJMatrixCreate", HYPRE_IJMatrixCreate(mpi_comm, first_row, last_row, first_row, last_row, &ij_A));

  if (do_debug_print) {
    ENUMERATE_ (DoF, idof, dof_family->allItems().own()) {
      Real v = rhs_variable[idof];
      info() << "SET VECTOR VALUE (" << std::setw(4) << idof.itemLocalId() << ") = " << v;
    }
  }

  //int* rows_nb_column_data = const_cast<int*>(csr_view.rowsNbColumn().data());

  Real m1 = platform::getRealTime();
  if (!is_constant_matix_cached_solver) {
    hypreCheck("IJMatrixSetObjectType", HYPRE_IJMatrixSetObjectType(ij_A, HYPRE_PARCSR));
#if HYPRE_RELEASE_NUMBER >= 22700
    hypreCheck("IJMatrixInitialize_v2", HYPRE_IJMatrixInitialize_v2(ij_A, hypre_memory));
#else
    hypreCheck("IJMatrixInitialize", HYPRE_IJMatrixInitialize(ij_A));
#endif
  }
  // m_csr_view.columns() use matrix coordinates local to sub-domain
  // We need to translate them to global matrix coordinates
  Span<const Int32> columns_index_span = csr_view.columns();
  if (is_parallel && !is_constant_matix_cached_solver) {
    // TODO: Faire sur accélérateur et ne faire qu'une fois si la structure
    // ne change pas.
    Int64 nb_column = columns_index_span.size();
    m_parallel_columns_index.resize(nb_column);
    for (Int64 i = 0; i < nb_column; ++i) {
      DoFLocalId lid(columns_index_span[i]);
      //info() << "I=" << i << " index=" << columns_index_span[i];
      // Si lid correspond à une entité nulle, alors la valeur de la matrice
      // ne sera pas utilisée.
      if (!lid.isNull())
        m_parallel_columns_index[i] = m_dof_matrix_numbering[lid];
      else
        m_parallel_columns_index[i] = 0;
    }
    columns_index_span = m_parallel_columns_index.to1DSpan();
  }

  if (do_debug_print) {
    info() << "FINAL_COLUMNS=" << columns_index_span;
    info() << "NbValue=" << csr_view.nbValue();
  }

  Span<const Real> matrix_values = csr_view.values();

  if (do_debug_print) {
    ENUMERATE_ (DoF, idof, dof_family->allItems()) {
      DoF dof = *idof;
      Int32 nb_col = csr_view.nbColumnForRow(idof.index());
      Int32 row_csr_index = csr_view.rows()[idof.index()];
      info() << "DoF dof=" << ItemPrinter(dof) << " nb_col=" << nb_col << " row_csr_index=" << row_csr_index
             << " global_row=" << rows_index_span[idof.index()];
      for (Int32 i = 0; i < nb_col; ++i) {
        Int32 col_index = csr_view.columns()[row_csr_index + i];
        Real v = matrix_values[row_csr_index + i];
        if (v != 0.0) {
          if (col_index >= 0) {
            info() << "SET MATRIX VALUE (" << std::setw(4) << dof.localId()
                   << "," << std::setw(4) << col_index << ")"
                   << " v=" << std::setw(25) << v;

            //info() << "SET MATRIX VALUE(COL=" << col_index
            //       << " T_COL=" << m_dof_matrix_numbering[DoFLocalId(col_index)]
            //       << " V=" << v;
          }
          else
            info() << "COL=" << col_index
                   << " X_COL=" << columns_index_span[row_csr_index + i]
                   << " V=" << v;
        }
      }
      //if (dof.localId() > 10)
      //break;
    }
  }

  if (is_parallel && !is_constant_matix_cached_solver) {
    auto command = makeCommand(q);
    auto numbering = Accelerator::viewIn(command, m_dof_matrix_numbering);
    auto row_indices = Accelerator::viewOut(command, m_parallel_rows_index);
    command << RUNCOMMAND_ENUMERATE(IteratorWithIndex<DoFLocalId>, dof, dof_family->allItems().own())
    {
      row_indices[dof.index()] = numbering[dof.value()];
    };
  }

  // Prefetch the memory to the Device to make sure we are using
  // Device memory and not host memory when using UVM
  NumArray<Int32, MDDim1> na_rows_nb_column_data(mem_ressource);
  na_rows_nb_column_data.resize(nb_row);
  NumArray<Int32, MDDim1> na_rows_index(mem_ressource);
  NumArray<Int32, MDDim1> na_columns_index(mem_ressource);
  NumArray<Real, MDDim1> na_matrix_values(mem_ressource);

  const Int32* rows_index_data = rows_index_span.data();
  const Int32* columns_index_data = columns_index_span.data();
  const Real* matrix_values_data = matrix_values.data();

  VariableDoFReal& dof_variable = solution_variable;

  if (is_use_device) {
    info() << "[Hypre-Info] Prefetching memory";
    q.prefetchMemory(Accelerator::MemoryPrefetchArgs(ConstMemoryView(rows_index_span)).addAsync());
    if (!is_constant_matix_cached_solver) {
      q.prefetchMemory(Accelerator::MemoryPrefetchArgs(ConstMemoryView(columns_index_span)).addAsync());
      q.prefetchMemory(Accelerator::MemoryPrefetchArgs(ConstMemoryView(matrix_values)).addAsync());
    }

    VariableUtils::prefetchVariableAsync(rhs_variable, &q);
    VariableUtils::prefetchVariableAsync(dof_variable, &q);
  }
  //  Span<const Int32> rows_nb_column_span = csr_view.rowsNbColumn();
  if (is_use_device && is_use_device_memory) {
    _doCopy(na_rows_index, rows_index_span, &q);
    rows_index_data = na_rows_index.to1DSpan().data();

    if (!is_constant_matix_cached_solver) {
      _doCopy(na_columns_index, columns_index_span, &q);
      _doCopy(na_matrix_values, matrix_values, &q);
      columns_index_data = na_columns_index.to1DSpan().data();
      matrix_values_data = na_matrix_values.to1DSpan().data();
    }

    q.barrier();
  }

  if (!is_constant_matix_cached_solver) {
    // Fill the array containing the number of columns per row
    {
      auto command = makeCommand(q);
      auto rows_nb_column_data = viewOut(command, na_rows_nb_column_data);
      command << RUNCOMMAND_LOOP1(iter, nb_row)
      {
        auto [i] = iter(); // TODO: not needed in new Arcane versions
        rows_nb_column_data[i] = csr_view.nbColumnForRow(i);
      };
    }
  }
  if (!is_constant_matix_cached_solver) {
    Timer::Action ta1(tstat, "HypreLinearSystemBuildMatrix");
    // GPU pointers; efficient in large chunks //
    HYPRE_IJMatrixSetValues(ij_A,
                            nb_local_row,
                            na_rows_nb_column_data.to1DSpan().data(),
                            rows_index_data,
                            columns_index_data,
                            matrix_values_data);

    HYPRE_IJMatrixAssemble(ij_A);
    HYPRE_IJMatrixGetObject(ij_A, (void**)&parcsr_A);
    Real m2 = platform::getRealTime();
    info() << "[Hypre-Timer] Time to create matrix = " << (m2 - m1);
  }

  pm->traceMng()->flush();

  if (do_dump_matrix) {
    String file_name = String("dumpA.") + String::fromNumber(my_rank) + ".txt";
    HYPRE_IJMatrixPrint(ij_A, file_name.localstr());
    pm->traceMng()->flush();
    pm->barrier();
  }

  HYPRE_IJVector& ij_vector_b = m_ij_vector_b;
  HYPRE_ParVector parvector_b = nullptr;
  HYPRE_IJVector& ij_vector_x = m_ij_vector_x;
  HYPRE_ParVector parvector_x = nullptr;

  // Vectors are created once. Initialize() below allows to update their values.
  if (!is_constant_matix_cached_solver) {
    hypreCheck("IJVectorCreate", HYPRE_IJVectorCreate(mpi_comm, first_row, last_row, &ij_vector_b));
    hypreCheck("IJVectorSetObjectType", HYPRE_IJVectorSetObjectType(ij_vector_b, HYPRE_PARCSR));
    hypreCheck("IJVectorCreate", HYPRE_IJVectorCreate(mpi_comm, first_row, last_row, &ij_vector_x));
    hypreCheck("IJVectorSetObjectType", HYPRE_IJVectorSetObjectType(ij_vector_x, HYPRE_PARCSR));
  }
#if HYPRE_RELEASE_NUMBER >= 22700
  HYPRE_IJVectorInitialize_v2(ij_vector_b, hypre_memory);
#else
  HYPRE_IJVectorInitialize(ij_vector_b);
#endif

#if HYPRE_RELEASE_NUMBER >= 22700
  HYPRE_IJVectorInitialize_v2(ij_vector_x, hypre_memory);
#else
  HYPRE_IJVectorInitialize(ij_vector_x);
#endif

  const Real* rhs_data = rhs_variable.asArray().data();
  const Real* result_data = dof_variable.asArray().data();
  NumArray<Real, MDDim1> na_rhs_values(mem_ressource);
  NumArray<Real, MDDim1> na_result_values(mem_ressource);
  if (is_use_device) {
    _doCopy(na_rhs_values, Span<const Real>(rhs_variable.asArray()), &q);
    rhs_data = na_rhs_values.to1DSpan().data();
    // The previous solution is the initial guess of the Krylov solver
    _doCopy(na_result_values, Span<const Real>(dof_variable.asArray()), &q);
    result_data = na_result_values.to1DSpan().data();
    q.barrier();
  }

  Real v1 = platform::getRealTime();
  hypreCheck("HYPRE_IJVectorSetValues",
             HYPRE_IJVectorSetValues(ij_vector_b, nb_local_row, rows_index_data,
                                     rhs_data));

  hypreCheck("HYPRE_IJVectorSetValues",
             HYPRE_IJVectorSetValues(ij_vector_x, nb_local_row, rows_index_data,
                                     result_data));

  hypreCheck("HYPRE_IJVectorAssemble",
             HYPRE_IJVectorAssemble(ij_vector_b));
  HYPRE_IJVectorGetObject(ij_vector_b, (void**)&parvector_b);

  hypreCheck("HYPRE_IJVectorAssemble",
             HYPRE_IJVectorAssemble(ij_vector_x));
  HYPRE_IJVectorGetObject(ij_vector_x, (void**)&parvector_x);

  if (has_near_null_space && !is_constant_matix_cached_solver) {
    const auto& modes = near_null_space_values;
    const Int32 nb_mode = modes.extent0();
    ij_near_null_vectors.resize(nb_mode);
    par_near_null_vectors.resize(nb_mode);

    UniqueArray<Int32> mode_indices(m_nb_own_row);
    UniqueArray<Real> mode_values(m_nb_own_row);
    for (Int32 mode_index = 0; mode_index < nb_mode; ++mode_index) {
      Int32 index = 0;
      ENUMERATE_DOF (idof, dof_family->allItems().own()) {
        mode_indices[index] = m_dof_matrix_numbering[idof];
        mode_values[index] = modes(mode_index, idof.itemLocalId());
        ++index;
      }

      hypreCheck("IJVectorCreate",
                 HYPRE_IJVectorCreate(mpi_comm, first_row, last_row,
                                      &ij_near_null_vectors[mode_index]));
      hypreCheck("IJVectorSetObjectType",
                 HYPRE_IJVectorSetObjectType(ij_near_null_vectors[mode_index], HYPRE_PARCSR));
#if HYPRE_RELEASE_NUMBER >= 22700
      hypreCheck("IJVectorInitialize_v2",
                 HYPRE_IJVectorInitialize_v2(ij_near_null_vectors[mode_index], hypre_memory));
#else
      hypreCheck("IJVectorInitialize",
                 HYPRE_IJVectorInitialize(ij_near_null_vectors[mode_index]));
#endif

      const Int32* mode_indices_data = mode_indices.data();
      const Real* mode_values_data = mode_values.data();
      NumArray<Int32, MDDim1> device_mode_indices(mem_ressource);
      NumArray<Real, MDDim1> device_mode_values(mem_ressource);
      if (is_use_device && is_use_device_memory) {
        _doCopy(device_mode_indices, Span<const Int32>(mode_indices), &q);
        _doCopy(device_mode_values, Span<const Real>(mode_values), &q);
        q.barrier();
        mode_indices_data = device_mode_indices.to1DSpan().data();
        mode_values_data = device_mode_values.to1DSpan().data();
      }
      hypreCheck("HYPRE_IJVectorSetValues",
                 HYPRE_IJVectorSetValues(ij_near_null_vectors[mode_index], m_nb_own_row,
                                         mode_indices_data, mode_values_data));
      hypreCheck("HYPRE_IJVectorAssemble",
                 HYPRE_IJVectorAssemble(ij_near_null_vectors[mode_index]));
      hypreCheck("HYPRE_IJVectorGetObject",
                 HYPRE_IJVectorGetObject(ij_near_null_vectors[mode_index],
                                         (void**)&par_near_null_vectors[mode_index]));
    }
  }
  Real v2 = platform::getRealTime();
  info() << "[Hypre-Timer] Time to create vectors = " << (v2 - v1);
  pm->traceMng()->flush();

  if (do_dump_matrix) {
    String file_name_b = String("dumpB.") + String::fromNumber(my_rank) + ".txt";
    HYPRE_IJVectorPrint(ij_vector_b, file_name_b.localstr());
    String file_name_x = String("dumpX.") + String::fromNumber(my_rank) + ".txt";
    HYPRE_IJVectorPrint(ij_vector_x, file_name_x.localstr());
    pm->traceMng()->flush();
    pm->barrier();
  }

  if (!is_constant_matix_cached_solver) {
    Timer::Action ta1(tstat, "HypreSetSolver");

    switch (m_solver) {
    case solver::CG: // iter, rtol, atol
      HYPRE_ParCSRPCGCreate(mpi_comm, &solver);
      HYPRE_PCGSetMaxIter(solver, m_max_iter); // max iterations //
      HYPRE_PCGSetTol(solver, m_rtol); // relative conv. tolerance //
      HYPRE_PCGSetAbsoluteTol(solver, m_atol); // absolute conv. tolerance //
      HYPRE_PCGSetTwoNorm(solver, 1); // use the two norm as the stopping criteria //
      HYPRE_PCGSetPrintLevel(solver, m_verbosity); // print solve info //
      HYPRE_PCGSetLogging(solver, 1); // needed to get run info later //
      break;
    case solver::GMRES: // dimension, iter, rtol, atol
      HYPRE_ParCSRGMRESCreate(mpi_comm, &solver);
      HYPRE_GMRESSetKDim(solver, m_krylov_dim); // Krylov dimension //
      HYPRE_GMRESSetMaxIter(solver, m_max_iter); // max iterations //
      HYPRE_GMRESSetTol(solver, m_rtol); // relative conv. tolerance //
      HYPRE_GMRESSetAbsoluteTol(solver, m_atol); // absolute conv. tolerance //
      HYPRE_GMRESSetPrintLevel(solver, m_verbosity); // print solve info //
      HYPRE_GMRESSetLogging(solver, 1); // needed to get run info later //
      break;
    case solver::FGMRES: // dimension, iter, rtol, atol
      HYPRE_ParCSRFlexGMRESCreate(mpi_comm, &solver);
      HYPRE_FlexGMRESSetKDim(solver, m_krylov_dim); // Krylov dimension //
      HYPRE_FlexGMRESSetMaxIter(solver, m_max_iter); // max iterations //
      HYPRE_FlexGMRESSetTol(solver, m_rtol); // relative conv. tolerance //
      HYPRE_FlexGMRESSetAbsoluteTol(solver, m_atol); // absolute conv. tolerance //
      HYPRE_FlexGMRESSetPrintLevel(solver, m_verbosity); // print solve info //
      HYPRE_FlexGMRESSetLogging(solver, 1); // needed to get run info later //
      break;
    case solver::BICGSTAB: // iter, rtol, atol
      HYPRE_ParCSRBiCGSTABCreate(mpi_comm, &solver);
      HYPRE_BiCGSTABSetMaxIter(solver, m_max_iter); // max iterations //
      HYPRE_BiCGSTABSetTol(solver, m_rtol); // relative conv. tolerance //
      HYPRE_BiCGSTABSetAbsoluteTol(solver, m_atol); // absolute conv. tolerance //
      HYPRE_BiCGSTABSetPrintLevel(solver, m_verbosity); // print solve info //
      HYPRE_BiCGSTABSetLogging(solver, 1); // needed to get run info later //
      break;
    default:
      ARCANE_FATAL("Hypre solver type not correct use: cg|gmres|fgmres|bicgstab");
      break;
    }
  }

  if (!is_constant_matix_cached_solver) {
    Timer::Action ta1(tstat, "HypreSetPrecond");

    switch (m_preconditioner) {
    case preconditioner::AMG:
      // Set Boomer AMG preconditioner Note we try to add only GPU-CPU compatible ones//
      HYPRE_BoomerAMGCreate(&precond);
      HYPRE_BoomerAMGSetPrintLevel(precond, 1); // print amg solution info //
      HYPRE_BoomerAMGSetCoarsenType(precond, m_amg_coarsener); // GPU supported: 8(PMIS) //
      HYPRE_BoomerAMGSetInterpType(precond, m_amg_interp_type); // GPU supported: 3, 15, extended+i 6, 14, 18 //
      HYPRE_BoomerAMGSetRelaxType(precond, m_amg_smoother); // GPU support: 3, 4, 6 Sym G.S./Jacobi hybrid, 7, 18, 11, 12//
      HYPRE_BoomerAMGSetRelaxOrder(precond, 0); // must be false //
      HYPRE_BoomerAMGSetAggNumLevels(precond, m_amg_agg_levels); // set number of aggressive coarsening levels //
      HYPRE_BoomerAMGSetTol(precond, 0.0); // conv. tolerance zero //
      HYPRE_BoomerAMGSetMaxIter(precond, 1); // do only one iteration! //
      HYPRE_BoomerAMGSetStrongThreshold(precond, m_amg_threshold); // amg threshold strength //
      HYPRE_BoomerAMGSetKeepTranspose(precond, 1); // for GPU the local interp. trnsp saved//
      HYPRE_BoomerAMGSetRAP2(precond, 0); // RAP in two multiplications //

      {
        // The near-null-space block size describes the DoF layout of the module
        if (has_near_null_space && m_amg_block_size > 0 && m_amg_block_size != near_null_space_block_size)
          ARCANE_FATAL("amg-block-size={0} conflicts with the near-null-space block size {1}",
                       m_amg_block_size, near_null_space_block_size);
        const Int32 num_functions = has_near_null_space ? near_null_space_block_size
                                                        : math::max(m_amg_block_size, 1);
        hypreCheck("HYPRE_BoomerAMGSetNumFunctions",
                   HYPRE_BoomerAMGSetNumFunctions(precond, num_functions));
      }

      if (has_near_null_space) {
        hypreCheck("HYPRE_BoomerAMGSetNodal",
                   HYPRE_BoomerAMGSetNodal(precond, 1));
        hypreCheck("HYPRE_BoomerAMGSetInterpVectors",
                   HYPRE_BoomerAMGSetInterpVectors(precond, par_near_null_vectors.size(),
                                                   par_near_null_vectors.data()));
        hypreCheck("HYPRE_BoomerAMGSetInterpVecVariant",
                   HYPRE_BoomerAMGSetInterpVecVariant(precond, 2));
        info() << "[Hypre-Info] Attached " << par_near_null_vectors.size()
               << " near-null-space vectors";
      }

      switch (m_solver) {
      case solver::CG:
        hypreCheck("HYPRE_ParCSRPCGSetPrecond",
                   HYPRE_ParCSRPCGSetPrecond(solver, HYPRE_BoomerAMGSolve, HYPRE_BoomerAMGSetup, precond));
        break;
      case solver::GMRES:
        hypreCheck("HYPRE_ParCSRGMRESSetPrecond",
                   HYPRE_ParCSRGMRESSetPrecond(solver, HYPRE_BoomerAMGSolve, HYPRE_BoomerAMGSetup, precond));
        break;
      case solver::FGMRES:
        hypreCheck("HYPRE_ParCSRFlexGMRESSetPrecond",
                   HYPRE_ParCSRFlexGMRESSetPrecond(solver, HYPRE_BoomerAMGSolve, HYPRE_BoomerAMGSetup, precond));
        break;
      case solver::BICGSTAB:
        hypreCheck("HYPRE_ParCSRBiCGSTABSetPrecond",
                   HYPRE_ParCSRBiCGSTABSetPrecond(solver, HYPRE_BoomerAMGSolve, HYPRE_BoomerAMGSetup, precond));
        break;
      default:
        ARCANE_FATAL("Hypre solver type not correct use: cg|gmres|fgmres|bicgstab");
        break;
      }
      break;
    case preconditioner::JACOBI:
      switch (m_solver) {
      case solver::CG:
        hypreCheck("HYPRE_ParCSRPCGSetPrecond",
                   HYPRE_ParCSRPCGSetPrecond(solver, HYPRE_ParCSRDiagScale, HYPRE_ParCSRDiagScaleSetup, nullptr));
        break;
      case solver::GMRES:
        hypreCheck("HYPRE_ParCSRGMRESSetPrecond",
                   HYPRE_ParCSRGMRESSetPrecond(solver, HYPRE_ParCSRDiagScale, HYPRE_ParCSRDiagScaleSetup, nullptr));
        break;
      case solver::FGMRES:
        hypreCheck("HYPRE_ParCSRFlexGMRESSetPrecond",
                   HYPRE_ParCSRFlexGMRESSetPrecond(solver, HYPRE_ParCSRDiagScale, HYPRE_ParCSRDiagScaleSetup, nullptr));
        break;
      case solver::BICGSTAB:
        hypreCheck("HYPRE_ParCSRBiCGSTABSetPrecond",
                   HYPRE_ParCSRBiCGSTABSetPrecond(solver, HYPRE_ParCSRDiagScale, HYPRE_ParCSRDiagScaleSetup, nullptr));
        break;
      default:
        ARCANE_FATAL("Hypre solver type not correct use: cg|gmres|fgmres|bicgstab");
        break;
      }
      break;
    case preconditioner::BJACOBI:
      HYPRE_ILUCreate(&precond);
      HYPRE_ILUSetType(precond, 0); // GPU supported: 0(ILU0) //
      HYPRE_ILUSetMaxIter(precond, 1);
      HYPRE_ILUSetTol(precond, 0);
      HYPRE_ILUSetLocalReordering(precond, 1); // 0: none, 1: RCM
      HYPRE_ILUSetPrintLevel(precond, 1);

      switch (m_solver) {
      case solver::CG:
        hypreCheck("HYPRE_ParCSRPCGSetPrecond",
                   HYPRE_ParCSRPCGSetPrecond(solver, HYPRE_ILUSolve, HYPRE_ILUSetup, precond));
        break;
      case solver::GMRES:
        hypreCheck("HYPRE_ParCSRGMRESSetPrecond",
                   HYPRE_ParCSRGMRESSetPrecond(solver, HYPRE_ILUSolve, HYPRE_ILUSetup, precond));
        break;
      case solver::FGMRES:
        hypreCheck("HYPRE_ParCSRFlexGMRESSetPrecond",
                   HYPRE_ParCSRFlexGMRESSetPrecond(solver, HYPRE_ILUSolve, HYPRE_ILUSetup, precond));
        break;
      case solver::BICGSTAB:
        hypreCheck("HYPRE_ParCSRBiCGSTABSetPrecond",
                   HYPRE_ParCSRBiCGSTABSetPrecond(solver, HYPRE_ILUSolve, HYPRE_ILUSetup, precond));
        break;
      default:
        ARCANE_FATAL("Hypre solver type not correct use: cg|gmres|fgmres|bicgstab");
        break;
      }
      break;
    default:
      ARCANE_FATAL("Hypre preconditioner type not correct use: amg|jacobi|bjacobi");
      break;
    }
  }

  Real a1 = platform::getRealTime();
  if (!is_constant_matix_cached_solver) {
    Timer::Action ta1(tstat, "HypreSetup");

    switch (m_solver) {
    case solver::CG:
      hypreCheck("HYPRE_PCGSetup",
                 HYPRE_ParCSRPCGSetup(solver, parcsr_A, parvector_b, parvector_x));
      break;
    case solver::GMRES:
      hypreCheck("HYPRE_ParCSRGMRESSetup",
                 HYPRE_ParCSRGMRESSetup(solver, parcsr_A, parvector_b, parvector_x));
      break;
    case solver::FGMRES:
      hypreCheck("HYPRE_ParFlesxCSRGMRESSetup",
                 HYPRE_ParCSRFlexGMRESSetup(solver, parcsr_A, parvector_b, parvector_x));
      break;
    case solver::BICGSTAB:
      hypreCheck("HYPRE_ParCSRBiCGSTABSetup",
                 HYPRE_ParCSRBiCGSTABSetup(solver, parcsr_A, parvector_b, parvector_x));
      break;
    default:
      ARCANE_FATAL("Hypre solver type not correct use: cg|gmres|fgmres|bicgstab");
      break;
    }
  }

  Real a2 = platform::getRealTime();
  info() << "[Hypre-Timer] Time to setup = " << (a2 - a1);
  pm->traceMng()->flush();

  {
    Timer::Action ta1(tstat, "HypreLinearSystemSolve");

    switch (m_solver) {
    case solver::CG:
      hypreCheck("HYPRE_PCGSolve",
                 HYPRE_ParCSRPCGSolve(solver, parcsr_A, parvector_b, parvector_x));
      break;
    case solver::GMRES:
      hypreCheck("HYPRE_ParCSRGMRESSolve",
                 HYPRE_ParCSRGMRESSolve(solver, parcsr_A, parvector_b, parvector_x));
      break;
    case solver::FGMRES:
      hypreCheck("HYPRE_ParCSRFlexGMRESSolve",
                 HYPRE_ParCSRFlexGMRESSolve(solver, parcsr_A, parvector_b, parvector_x));
      break;
    case solver::BICGSTAB:
      hypreCheck("HYPRE_ParCSRBiCGSTABSolve",
                 HYPRE_ParCSRBiCGSTABSolve(solver, parcsr_A, parvector_b, parvector_x));
      break;
    default:
      ARCANE_FATAL("Hypre solver type not correct use: cg|gmres|fgmres|bicgstab");
      break;
    }
  }
  Real b1 = platform::getRealTime();
  info() << "[Hypre-Timer] Time to solve = " << (b1 - a2);

  auto a = runner.deviceMemoryInfo();
  info() << "[Hypre-Info] Device memory allocation (Mo): " << (a.totalMemory() - a.freeMemory()) / 1e6;
  info() << "[Hypre-Info] Host memory allocation (Mo): " << Platform::getMemoryUsed() / 1.0e6;

  HYPRE_Int iterations;

  switch (m_solver) {
  case solver::CG:
    hypreCheck("HYPRE_ParCSRPCGGetNumIterations",
               HYPRE_ParCSRPCGGetNumIterations(solver, &iterations));
    break;
  case solver::GMRES:
    hypreCheck("HYPRE_ParCSRGMRESGetNumIterations",
               HYPRE_ParCSRGMRESGetNumIterations(solver, &iterations));
    break;
  case solver::FGMRES:
    hypreCheck("HYPRE_ParCSRFlexGMRESGetNumIterations",
               HYPRE_ParCSRFlexGMRESGetNumIterations(solver, &iterations));
    break;
  case solver::BICGSTAB:
    hypreCheck("HYPRE_ParCSRBiCGSTABGetNumIterations",
               HYPRE_ParCSRBiCGSTABGetNumIterations(solver, &iterations));
    break;
  default:
    ARCANE_FATAL("Hypre solver type not correct use: cg|gmres|fgmres|bicgstab");
    break;
  }

  info() << "[Hypre-Info] Converged in " << iterations << " iterations";
  pm->traceMng()->flush();

  if (is_parallel) {
    Int32 nb_wanted_row = m_parallel_rows_index.extent0();
    hypreCheck("HYPRE_IJVectorGetValues",
               HYPRE_IJVectorGetValues(ij_vector_x, nb_wanted_row,
                                       m_parallel_rows_index.to1DSpan().data(),
                                       m_result_work_values.to1DSpan().data()));
    auto command = makeCommand(q);
    auto result_values = Accelerator::viewIn(command, m_result_work_values);
    auto solution = Accelerator::viewOut(command, dof_variable);
    command << RUNCOMMAND_ENUMERATE(IteratorWithIndex<DoFLocalId>, dof, dof_family->allItems().own())
    {
      solution[dof.value()] = result_values[dof.index()];
    };
  }
  else {
    hypreCheck("HYPRE_IJVectorGetValues",
               HYPRE_IJVectorGetValues(ij_vector_x, nb_local_row, rows_index_span.data(),
                                       dof_variable.asArray().data()));
  }

  // The matrix, vectors, solver and preconditioner are kept: see freeCachedObjects()
}

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

class HypreDoFLinearSystemImpl
: public CsrDoFLinearSystemImpl
{
 public:

  HypreDoFLinearSystemImpl(IItemFamily* dof_family, const String& solver_name)
  : CsrDoFLinearSystemImpl(dof_family, solver_name)
  {
    m_hypre_solver = new HypreSolver(dof_family, solver_name);
  }

  ~HypreDoFLinearSystemImpl() override
  {
    delete m_hypre_solver;
  }

 public:

  void build() {}

 public:

  void solve() override
  {
    m_hypre_solver->solve(runner(), this->getCSRValues(), solutionVariable(), rhsVariable(),
                          hasNearNullSpace(), nearNullSpaceValues(), nearNullSpaceBlockSize(),
                          isMatrixValuesConstant(), isMatrixSparsityConstant());
  }

  void clearValues() override
  {
    m_hypre_solver->clearValues();
    CsrDoFLinearSystemImpl::clearValues();
  }

  void setSolverCommandLineArguments(const CommandLineArguments& args) override
  {
    m_hypre_solver->setSolverCommandLineArguments(args);
  }

  HypreSolver* underlyingHypreSolver() const { return m_hypre_solver; }

 private:

  HypreSolver* m_hypre_solver = nullptr;
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

class HypreDoKDoFLinearSystemImpl
: public DoKDoFLinearSystemImpl
{
 public:

  HypreDoKDoFLinearSystemImpl(IItemFamily* dof_family, const String& solver_name)
  : DoKDoFLinearSystemImpl(dof_family, solver_name)
  {
    m_hypre_solver = new HypreSolver(dof_family, solver_name);
  }

  ~HypreDoKDoFLinearSystemImpl() override
  {
    delete m_hypre_solver;
  }

 public:

  void build() {}

 public:

  void solve() override
  {
    convertToCSRMatrix();
    CsrFormatMatrixView csr_view = getCsrFormatMatrixView();
    m_hypre_solver->solve(runner(), csr_view, solutionVariable(), rhsVariable(),
                          hasNearNullSpace(), nearNullSpaceValues(), nearNullSpaceBlockSize(),
                          isMatrixValuesConstant(), isMatrixSparsityConstant());
  }

  void clearValues() override
  {
    m_hypre_solver->clearValues();
    DoKDoFLinearSystemImpl::clearValues();
  }

  void setSolverCommandLineArguments(const CommandLineArguments& args) override
  {
    m_hypre_solver->setSolverCommandLineArguments(args);
  }

  void applyMatrixTransformation() override
  {
    fillRowColumnEliminationInfos();
  }

  HypreSolver* underlyingHypreSolver() const { return m_hypre_solver; }

 private:

  HypreSolver* m_hypre_solver = nullptr;
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

class HypreDoFLinearSystemFactoryService
: public ArcaneHypreDoFLinearSystemFactoryObject
{
 public:

  explicit HypreDoFLinearSystemFactoryService(const ServiceBuildInfo& sbi)
  : ArcaneHypreDoFLinearSystemFactoryObject(sbi)
  {
    info() << "[Hypre-Info] Create HypreDoF";
  }

  bool amgNearNullSpace() override
  {
    return options()->amgNearNullSpace();
  }

  IDoFLinearSystemImpl*
  createInstance(ISubDomain* sd, IItemFamily* dof_family, const String& solver_name) override
  {
    return _createInstance(dof_family, solver_name, eLinearSystemMatrixFormat::Csr);
  }

  IDoFLinearSystemImpl*
  createInstance(ISubDomain* sd, IItemFamily* dof_family, const String& solver_name,
                 eLinearSystemMatrixFormat matrix_format) override
  {
    return _createInstance(dof_family, solver_name, matrix_format);
  }

 private:

  IDoFLinearSystemImpl*
  _createInstance(IItemFamily* dof_family,
                  const String& solver_name, eLinearSystemMatrixFormat matrix_format)
  {
    HypreSolver* x = nullptr;
    IDoFLinearSystemImpl* linear_system = nullptr;
    if (matrix_format == eLinearSystemMatrixFormat::DoK) {
      info() << "Using DoK format Hypre linear system";
      auto* v = new HypreDoKDoFLinearSystemImpl(dof_family, solver_name);
      linear_system = v;
      x = v->underlyingHypreSolver();
    }
    else if (matrix_format == eLinearSystemMatrixFormat::Csr) {
      auto* v = new HypreDoFLinearSystemImpl(dof_family, solver_name);
      linear_system = v;
      x = v->underlyingHypreSolver();
    }
    else
      ARCANE_FATAL("Unsupported matrix_format '{0}'", static_cast<int>(matrix_format));
    _initializeHypreSolver(x);
    return linear_system;
  }

  void _initializeHypreSolver(HypreSolver* x)
  {
    x->build();
    x->setRelTolerance(options()->rtol());
    x->setAbsTolerance(options()->atol());
    x->setAmgThreshold(options()->amgThreshold());
    x->setMaxIter(options()->maxIter());
    x->setAmgCoarsener(options()->amgCoarsener());
    x->setAmgInterpType(options()->amgInterpType());
    x->setAmgSmoother(options()->amgSmoother());
    x->setAmgAggLevels(options()->amgAggLevels());
    x->setAmgBlockSize(options()->amgBlockSize());
    x->setKrylovDim(options()->krylovDim());
    x->setVerbosityLevel(options()->verbosity());
    x->setSolver(options()->solver());
    x->setPreconditioner(options()->preconditioner());
  }
};

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

ARCANE_REGISTER_SERVICE_HYPREDOFLINEARSYSTEMFACTORY(HypreLinearSystem,
                                                    HypreDoFLinearSystemFactoryService);

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/

} // namespace Arcane::FemUtils

/*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*/
