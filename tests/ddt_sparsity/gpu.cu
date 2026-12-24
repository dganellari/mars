#include "backend/distributed/unstructured/domain.hpp"
#include "backend/distributed/unstructured/fem/mars_sparsity_builder.hpp"

#include <array>
#include <cstdlib>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

#ifndef MARS_ENABLE_MPI
#error "The tet DDT sparsity check needs an MPI build of MARS"
#endif

// The Tet4 DDT sparsity (buildDDTSparsityTet) with the exact-size scratch, the default, and the dense
// one (MARS_DDT_TET_DENSE=1): the same rowPtr, colInd and diagonal positions, equal to a reference built
// on the host. Each rank builds a mesh of its own, the last of several ranks an empty one; one node in
// seven has no DOF. MARS_SETUP_MEM=1 throughout: its probe and checksum reduce over all ranks, so a rank
// without columns must take part, or the others wait for it (the test then times out).

using Key     = uint64_t;
using Builder = mars::fem::CvfemSparsityBuilder<Key>;

void require(bool pass, const char* message)
{
    int bad = pass ? 0 : 1, global = 0;
    MPI_Allreduce(&bad, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (global) throw std::runtime_error(message);
}
template<class T>
std::vector<T> host(const cstone::DeviceVector<T>& d)
{
    std::vector<T> h(d.size());
    if (!h.empty()) cudaCheckCall(cudaMemcpy(h.data(), d.data(), h.size() * sizeof(T), cudaMemcpyDeviceToHost));
    return h;
}
template<class T>
void upload(const std::vector<T>& h, cstone::DeviceVector<T>& d)
{
    d.resize(h.size());
    if (!h.empty()) cudaCheckCall(cudaMemcpy(d.data(), h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice));
}

// cells^3 cubes of five tets each (the tests/outlet_pressure pattern); cells = 0: nothing.
struct Mesh
{
    size_t nodes = 0;
    int dofs     = 0;
    std::vector<Key> conn[4], offsets, list;
    std::vector<int> node_to_dof;
    explicit Mesh(int cells)
    {
        const int width = cells + 1;
        nodes           = cells > 0 ? size_t(width) * width * width : 0;
        const int pattern[5][4] = {{1, 2, 4, 7}, {0, 1, 2, 4}, {3, 1, 2, 7}, {5, 1, 4, 7}, {6, 2, 4, 7}};
        for (int z = 0; z < cells; ++z)
            for (int y = 0; y < cells; ++y)
                for (int x = 0; x < cells; ++x)
                    for (auto& cell : pattern)
                        for (int a = 0; a < 4; ++a)
                        {
                            const int c = cell[a] ^ ((x + y + z) & 1);
                            conn[a].push_back(Key(x + (c & 1) + width * (y + ((c >> 1) & 1) + width * (z + ((c >> 2) & 1)))));
                        }
        std::vector<std::vector<Key>> elements(nodes);
        for (size_t e = 0; e < conn[0].size(); ++e)
            for (int a = 0; a < 4; ++a) elements[conn[a][e]].push_back(e);
        offsets.push_back(0);
        for (const auto& l : elements)
        {
            list.insert(list.end(), l.begin(), l.end());
            offsets.push_back(list.size());
        }
        for (size_t i = 0; i < nodes; ++i) node_to_dof.push_back(i % 7 == 3 ? -1 : dofs++);
    }
};

struct Csr
{
    std::vector<int> row_ptr, col_ind, diag;
    bool operator==(const Csr& b) const { return row_ptr == b.row_ptr && col_ind == b.col_ind && diag == b.diag; }
};

// The two-call set-up of the pump solver: the rows, then the columns and the diagonal.
Csr build(const Mesh& m)
{
    cstone::DeviceVector<Key> c[4], offsets, list;
    cstone::DeviceVector<int> n2d, row_ptr(m.dofs + 1), diag(m.dofs), col_ind;
    for (int a = 0; a < 4; ++a) upload(m.conn[a], c[a]);
    upload(m.offsets, offsets);
    upload(m.list, list);
    upload(m.node_to_dof, n2d);
    const int nnz = Builder::buildDDTSparsityTet(c[0].data(), c[1].data(), c[2].data(), c[3].data(), m.conn[0].size(),
                                                 m.nodes, offsets.data(), list.data(), n2d.data(), m.dofs, row_ptr.data(),
                                                 nullptr, nullptr, 0);
    col_ind.resize(nnz);
    Builder::buildDDTSparsityTet(c[0].data(), c[1].data(), c[2].data(), c[3].data(), m.conn[0].size(), m.nodes,
                                 offsets.data(), list.data(), n2d.data(), m.dofs, row_ptr.data(),
                                 nnz ? col_ind.data() : nullptr, diag.data(), 0);
    cudaCheckCall(cudaDeviceSynchronize());
    return {host(row_ptr), host(col_ind), host(diag)};
}

// Row r couples to every DOF that shares a neighbour (or itself) with it: for each node with a DOF, all
// pairs over its own DOF and its neighbours'.
Csr reference(const Mesh& m)
{
    std::vector<std::set<int>> rows(m.dofs);
    for (size_t i = 0; i < m.nodes; ++i)
    {
        if (m.node_to_dof[i] < 0) continue;
        std::set<int> ring{m.node_to_dof[i]};
        for (Key k = m.offsets[i]; k < m.offsets[i + 1]; ++k)
            for (int a = 0; a < 4; ++a)
            {
                const int d = m.node_to_dof[m.conn[a][m.list[k]]];
                if (d >= 0) ring.insert(d);
            }
        for (int r : ring) rows[r].insert(ring.begin(), ring.end());
    }
    Csr csr;
    csr.row_ptr.push_back(0);
    for (int r = 0; r < m.dofs; ++r)
    {
        csr.diag.push_back(int(csr.col_ind.size() + std::distance(rows[r].begin(), rows[r].find(r))));
        csr.col_ind.insert(csr.col_ind.end(), rows[r].begin(), rows[r].end());
        csr.row_ptr.push_back(int(csr.col_ind.size()));
    }
    return csr;
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    try
    {
        MPI_Comm local;
        MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &local);
        int local_rank, devices;
        MPI_Comm_rank(local, &local_rank);
        MPI_Comm_free(&local);
        cudaCheckCall(cudaGetDeviceCount(&devices));
        require(devices > 0, "Expected a GPU");
        cudaCheckCall(cudaSetDevice(local_rank % devices));
        setenv("MARS_SETUP_MEM", "1", 1);

        const Mesh mesh(ranks > 1 && rank == ranks - 1 ? 0 : 5 + rank);
        const Csr expected = reference(mesh);
        unsetenv("MARS_DDT_TET_DENSE");
        const Csr exact = build(mesh);
        setenv("MARS_DDT_TET_DENSE", "1", 1);
        const Csr dense = build(mesh);
        unsetenv("MARS_DDT_TET_DENSE");
        require(exact.row_ptr.size() == size_t(mesh.dofs) + 1 && exact.row_ptr[0] == 0, "The row pointers are not set");
        require(exact == dense, "The exact-size and the dense scratch give different sparsities");
        require(exact == expected, "The sparsity is not the reference's");
        if (rank == 0) std::cout << "PASS: tet DDT sparsity ranks=" << ranks << ", nnz " << expected.col_ind.size() << " on rank 0\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << "\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
}
