#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <thread>
#include <vector>

#include "emu_cellwise_mesh.h"
#include "emu_warp_runtime.h"

#ifdef MIR_EMU_F32
using Real = float;
#define K(name) name##_f32
#else
using Real = double;
#define K(name) name
#endif
#define CI(name) K(_mlir_ciface_##name)
#define CAT_(a, b) a##b
#define CAT(a, b) CAT_(a, b)
#define TH(name) CAT(K(name), __threads)

using DR = Desc<Real>;
using D64 = Desc<double>;
using D32 = Desc<int32_t>;
using D8 = Desc<int8_t>;

namespace {

template <typename T>
Desc<T> desc(std::vector<T>& v)
{
    return {v.data(), v.data(), 0, {(int64_t)v.size()}, {1}};
}

template <typename F>
void emulate(int64_t threads, long long grid, F&& kernel)
{
    Warp w;
    w.bar.threads = (int)threads;
    warp = &w;
    for (long long b = 0; b < grid; ++b) {
        std::vector<std::thread> lanes;
        for (int L = 0; L < threads; ++L)
            lanes.emplace_back([&, L, b] {
                tlLane = L;
                tlBlock = b;
                tlGrid = grid;
                kernel();
            });
        for (auto& t : lanes) t.join();
    }
}

template <typename T>
long long differ(const std::vector<T>& a, const std::vector<T>& b)
{
    long long bad = 0;
    for (size_t i = 0; i < a.size(); ++i)
        if (memcmp(&a[i], &b[i], sizeof(T)) != 0) ++bad;
    return bad;
}

int failed = 0;
void report(const char* what, int p, long long bad, size_t total)
{
    printf("  %-14s p=%d  %lld of %zu values differ\n", what, p, bad, total);
    failed |= bad != 0;
}

template <typename T = Real>
std::vector<T> random_vector(long long size, unsigned seed)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> val(-1.0, 1.0);
    std::vector<T> v(size);
    for (auto& x : v) x = (T)val(rng);
    return v;
}
} // namespace
