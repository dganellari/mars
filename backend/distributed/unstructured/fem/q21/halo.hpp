#pragma once
#include "direct_halo.hpp"

namespace mars::fem::q21
{
namespace direct
{
MARS_Q21_KERNEL void add_grid(int count, double* values, const double* other)
{
    MARS_Q21_LOOP(i, count) values[i] += other[i];
}

// Pairwise doubling for the replicated grid. Each peer receives a complete
// partial sum in scratch, separate from the buffer MPI is still reading.
inline void sum_grid(int rank, int ranks, double* values, double* scratch, int count)
{
    if (ranks == 1) return;
    auto transfer = [count](int peer, double* send, double* recv)
    {
#ifdef __CUDACC__
        // Finish the previous addition before reusing either buffer.
        check(cudaStreamSynchronize(0));
#endif
        constexpr int tag = 20214;
        MPI_Request requests[2];
        int n = 0;
        if (recv)
            require(MPI_Irecv(recv, count, MPI_DOUBLE, peer, tag, MPI_COMM_WORLD, &requests[n++]) == MPI_SUCCESS,
                    "receive pressure grid");
        if (send)
            require(MPI_Isend(send, count, MPI_DOUBLE, peer, tag, MPI_COMM_WORLD, &requests[n++]) == MPI_SUCCESS,
                    "send pressure grid");
        require(MPI_Waitall(n, requests, MPI_STATUSES_IGNORE) == MPI_SUCCESS, "wait for pressure grid");
    };
    // First fold excess ranks into distinct partners. They rejoin once
    // the largest power-of-two group has the full sum.
    int core = 1;
    while (core <= ranks / 2) core *= 2;
    if (rank >= core)
    {
        transfer(rank - core, values, nullptr);
        transfer(rank - core, nullptr, values);
        return;
    }
    const bool paired = rank < ranks - core;
    if (paired)
    {
        transfer(rank + core, nullptr, scratch);
        MARS_Q21_RUN(add_grid, count, count, values, scratch);
    }
    for (int bit = 1; bit < core; bit *= 2)
    {
        transfer(rank ^ bit, values, scratch);
        MARS_Q21_RUN(add_grid, count, count, values, scratch);
    }
    if (paired) transfer(rank + core, values, nullptr);
}
} // namespace direct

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
    void synchronize(double* u, double* q) const override
    {
        exchange_fields(velocity, u, 3, owned.stride, false);
        exchange_fields(pressure, q, 1, corners, false);
    }
    void assemble(double* x, int components, bool q1) const override
    {
        exchange_fields(q1 ? pressure : velocity, x, components, q1 ? corners : owned.stride, true);
    }
    void sum_grid(double* values, double* scratch, int count) const override
    {
        direct::sum_grid(owned.rank, ranks, values, scratch, count);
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

private:
    void exchange_fields(const HoHalo<double>& halo, double* x, int components, int n, bool sum) const
    {
        if (ranks == 1) return;
        for (int i = 0; i < components; i++)
        {
#ifdef __CUDACC__
            if (sum) halo.reverseAddDevice(x + i * n);
            halo.forwardDevice(x + i * n);
            check(cudaGetLastError());
#else
            std::vector<double> field(x + i * n, x + (i + 1) * n);
            if (sum) halo.reverseAdd(field);
            halo.forward(field);
            std::copy(field.begin(), field.end(), x + i * n);
#endif
        }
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
    std::unique_ptr<direct::Plan> free_velocity;
    bool trim=false;
    void prescribed(const int* wall)
    {
        if (velocity) free_velocity=std::make_unique<direct::Plan>(owners.velocity,owned.stride,owned.rank,3,wall);
    }
    const std::unique_ptr<direct::Plan>& vector_plan() const { return trim ? free_velocity : velocity; }
    void tune(bool early,bool filter)
    {
        if (velocity) velocity->early=pressure->early=free_velocity->early=early;
        trim=filter;
    }
    void report(double* sizes) const
    {
        if (!velocity) return;
        sizes[0]=velocity->shared().count;
        sizes[1]=free_velocity->shared().count;
        sizes[2]=pressure->shared().count;
        sizes[3]=velocity->neighbours().size();
        sizes[4]=free_velocity->neighbours().size();
        sizes[5]=pressure->neighbours().size();
    }
    explicit HaloExchange(const OwnerExchange& topology, HaloMode choice = HaloMode::direct)
        : Exchange(topology.owned)
        , owners(topology)
        , mode(choice)
    {
        if (mode == HaloMode::owner || owners.ranks == 1) return;
        velocity = std::make_unique<direct::Plan>(owners.velocity, owned.stride, owned.rank, 3);
        pressure = std::make_unique<direct::Plan>(owners.pressure, owners.corners, owned.rank, 1);
    }
    void synchronize(double* u, double* q) const override { owners.synchronize(u, q); }
    void assemble(double* x, int components, bool q1) const override
    {
        if (!velocity) return owners.assemble(x, components, q1);
        (q1 ? pressure : (components==3 ? vector_plan() : velocity))->sum(x, components);
    }
    SharedNodes velocity_boundary() const override
    {
        return velocity ? velocity->shared() : SharedNodes{};
    }
    void start_velocity(double* x) const override
    {
        if (velocity)
            vector_plan()->start(x, 3);
        else
            owners.assemble(x, 3, false);
    }
    void finish_velocity(double* x) const override
    {
        if (velocity) vector_plan()->finish(x);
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
    void sum_grid(double* values, double* scratch, int count) const override
    {
        owners.sum_grid(values,scratch,count);
    }
    void reduce(double* values, int count) const override { owners.reduce(values, count); }
};
} // namespace mars::fem::q21
