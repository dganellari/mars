#pragma once
#include "device.hpp"
#include <HYPRE.h>
#include <HYPRE_IJ_mv.h>
#include <HYPRE_parcsr_ls.h>
#include <HYPRE_parcsr_mv.h>
#include <HYPRE_utilities.h>
#ifdef __CUDACC__
extern "C" HYPRE_Int hypre_ForceSyncComputeStream();
#endif

namespace tet_solve
{
inline void hypre_ok(HYPRE_Int error)
{
    if (error)
    {
        char message[256]{};
        HYPRE_DescribeError(error, message);
        throw std::runtime_error(message);
    }
}

class Coarse
{
    HYPRE_IJMatrix matrix = nullptr;
    HYPRE_IJVector b = nullptr, x = nullptr;
    HYPRE_ParCSRMatrix a = nullptr;
    HYPRE_ParVector pb = nullptr, px = nullptr;
    HYPRE_Solver solver = nullptr;
    Array<HYPRE_BigInt> ids;

    void set_rhs(const double* rhs)
    {
        ready();
        hypre_ok(HYPRE_IJVectorSetValues(b, ids.size(), ptr(ids), rhs));
        // On the device hypre queues IJ updates until assembly makes them visible to AMG.
        hypre_ok(HYPRE_IJVectorAssemble(b));
    }

public:
    explicit Coarse(const Mesh& m)
    {
        HYPRE_BigInt first = m.first_row, last = first + m.rows - 1;
        hypre_ok(HYPRE_IJMatrixCreate(MPI_COMM_WORLD, first, last, first, last, &matrix));
        hypre_ok(HYPRE_IJMatrixSetObjectType(matrix, HYPRE_PARCSR));
        hypre_ok(HYPRE_IJMatrixInitialize_v2(matrix, HYPRE_MEMORY_HOST));
        std::vector<HYPRE_BigInt> rows(m.rows), cols;
        std::iota(rows.begin(), rows.end(), first);
        std::vector<HYPRE_Int> counts(m.rows);
        Real values;
        for (int r = 0; r < m.rows; ++r)
            for (auto [col, value] : m.coarse_matrix[r])
            {
                if (std::abs(value) < 1e-14 / m.n) continue;
                cols.push_back(col);
                values.push_back(value);
                ++counts[r];
            }
        hypre_ok(HYPRE_IJMatrixSetValues(matrix, m.rows, counts.data(), rows.data(), cols.data(), values.data()));
        hypre_ok(HYPRE_IJMatrixAssemble(matrix));
#ifdef __CUDACC__
        constexpr auto location = HYPRE_MEMORY_DEVICE;
        hypre_ok(HYPRE_IJMatrixMigrate(matrix, location));
#else
        constexpr auto location = HYPRE_MEMORY_HOST;
#endif
        hypre_ok(HYPRE_IJMatrixGetObject(matrix, reinterpret_cast<void**>(&a)));
        for (auto ij : {&b, &x})
        {
            hypre_ok(HYPRE_IJVectorCreate(MPI_COMM_WORLD, first, last, ij));
            hypre_ok(HYPRE_IJVectorSetObjectType(*ij, HYPRE_PARCSR));
            hypre_ok(HYPRE_IJVectorInitialize_v2(*ij, location));
            hypre_ok(HYPRE_IJVectorAssemble(*ij));
        }
        ids = rows;
        hypre_ok(HYPRE_IJVectorGetObject(b, reinterpret_cast<void**>(&pb)));
        hypre_ok(HYPRE_IJVectorGetObject(x, reinterpret_cast<void**>(&px)));
        hypre_ok(HYPRE_BoomerAMGCreate(&solver));
        hypre_ok(HYPRE_BoomerAMGSetCoarsenType(solver, 8));
        hypre_ok(HYPRE_BoomerAMGSetInterpType(solver, 6));
        hypre_ok(HYPRE_BoomerAMGSetRelaxType(solver, 18));
        hypre_ok(HYPRE_BoomerAMGSetCycleRelaxType(solver, 18, 3));
        hypre_ok(HYPRE_BoomerAMGSetCycleNumSweeps(solver, 4, 3));
        hypre_ok(HYPRE_BoomerAMGSetTol(solver, 0.));
        hypre_ok(HYPRE_BoomerAMGSetMaxIter(solver, 3));
        hypre_ok(HYPRE_BoomerAMGSetPrintLevel(solver, 0));
        hypre_ok(HYPRE_BoomerAMGSetup(solver, a, pb, px));

        // Verify the RHS handoff independently of how well smoothing alone solves a small mesh.
        Real probe(m.rows);
        std::iota(probe.begin(), probe.end(), static_cast<double>(first) + 1.);
        Array<double> input(probe), observed(m.rows);
        set_rhs(ptr(input));
        hypre_ok(HYPRE_IJVectorGetValues(b, ids.size(), ptr(ids), ptr(observed)));
#ifdef __CUDACC__
        hypre_ok(hypre_ForceSyncComputeStream());
#endif
        if (download(observed) != probe) throw std::runtime_error("coarse RHS differs after hypre assembly");
    }
    Coarse(const Coarse&) = delete;
    ~Coarse()
    {
        HYPRE_BoomerAMGDestroy(solver);
        HYPRE_IJVectorDestroy(x);
        HYPRE_IJVectorDestroy(b);
        HYPRE_IJMatrixDestroy(matrix);
    }
    void apply(const double* rhs, double* out)
    {
        set_rhs(rhs);
        hypre_ok(HYPRE_ParVectorSetConstantValues(px, 0.));
        hypre_ok(HYPRE_BoomerAMGSolve(solver, a, pb, px));
        hypre_ok(HYPRE_IJVectorGetValues(x, ids.size(), ptr(ids), out));
#ifdef __CUDACC__
        hypre_ok(hypre_ForceSyncComputeStream());
#endif
    }
};
} // namespace tet_solve
