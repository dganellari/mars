#pragma once

#include "emu_warp_runtime.h"
#include <thread>
#include <vector>
#include <cstdio>
#include <cstdlib>

template<class T>
Desc<T> descriptor(std::vector<T>& v)
{
    return {v.data(), v.data(), 0, {static_cast<int64_t>(v.size())}, {1}};
}

template<class F>
void blocks(int threads, int grid, F kernel)
{
    Warp w;
    w.bar.threads = threads;
    warp          = &w;
    for (int b = 0; b < grid; ++b)
    {
        std::vector<std::thread> lanes;
        for (int i = 0; i < threads; ++i)
            lanes.emplace_back(
                [&, b, i]
                {
                    tlBlock = b;
                    tlGrid  = grid;
                    tlLane  = i;
                    kernel();
                });
        for (auto& lane : lanes)
            lane.join();
    }
}

inline void equal(double got, double expected, const char* stage)
{
    if (got != expected)
    {
        std::fprintf(stderr, "%s: got %.17g, expected %.17g\n", stage, got, expected);
        std::exit(1);
    }
}
