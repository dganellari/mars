#pragma once
#include "direct_halo.hpp"

namespace mars::fem::q21
{
class OwnerExchange final : public Exchange
{
public:
    int ranks;
    int corners;
    HoHalo<double> velocity, pressure;
    OwnerExchange(Ownership o, int n)
        : Exchange(o)
        , corners(n)
    {
        require(MPI_Comm_size(MPI_COMM_WORLD, &ranks) == MPI_SUCCESS, "MPI communicator size");
    }
    OwnerExchange(const OwnerExchange&)            = delete;
    OwnerExchange& operator=(const OwnerExchange&) = delete;
    ~OwnerExchange() override
    {
#ifdef __CUDACC__
        velocity.freeDevice();
        pressure.freeDevice();
#endif
    }
    void assemble(double* x, int components, bool q1) const override
    {
        if (ranks == 1) return;
        const auto& halo = q1 ? pressure : velocity;
        const int n      = q1 ? corners : owned.stride;
        for (int i = 0; i < components; i++)
        {
#ifdef __CUDACC__
            halo.reverseAddDevice(x + i * n);
            halo.forwardDevice(x + i * n);
            check(cudaGetLastError());
#else
            std::vector<double> field(x + i * n, x + (i + 1) * n);
            halo.reverseAdd(field);
            halo.forward(field);
            std::copy(field.begin(), field.end(), x + i * n);
#endif
        }
    }
    void reduce(double* values, int count) const override
    {
        if (ranks == 1) return;
#ifdef __CUDACC__
        // MPI consumes the reduced coefficients directly from device memory.
        check(cudaStreamSynchronize(0));
#endif
        require(MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD) == MPI_SUCCESS,
                "Q2/Q1 reduction failed");
    }
};

enum class HaloMode
{
    owner,
    direct,
    overlap
};

// Build after the ownership maps are complete. Reuse the plans until repartitioning.
class HaloExchange final : public Exchange
{
    const OwnerExchange& owners;
    const HaloMode mode;
    std::unique_ptr<direct::Plan> velocity, pressure;

public:
    explicit HaloExchange(const OwnerExchange& topology, HaloMode choice = HaloMode::direct)
        : Exchange(topology.owned)
        , owners(topology)
        , mode(choice)
    {
        if (mode == HaloMode::owner || owners.ranks == 1) return;
        velocity = std::make_unique<direct::Plan>(owners.velocity, owned.stride, owned.rank, 3);
        pressure = std::make_unique<direct::Plan>(owners.pressure, owners.corners, owned.rank, 1);
    }
    void assemble(double* x, int components, bool q1) const override
    {
        if (!velocity) return owners.assemble(x, components, q1);
        (q1 ? pressure : velocity)->sum(x, components);
    }
    SharedNodes pressure_boundary() const override
    {
        return pressure && mode == HaloMode::overlap ? pressure->shared() : SharedNodes{};
    }
    void start_pressure(double* x) const override
    {
        if (pressure)
            pressure->start(x, 1);
        else
            owners.assemble(x, 1, true);
    }
    void finish_pressure(double* x) const override
    {
        if (pressure) pressure->finish(x);
    }
    void reduce(double* values, int count) const override { owners.reduce(values, count); }
};
} // namespace mars::fem::q21
