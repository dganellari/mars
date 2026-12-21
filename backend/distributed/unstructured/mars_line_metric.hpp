#pragma once
#include <cmath>
#include "cstone/cuda/annotation.hpp"
#include "solvers/mars_cellwise_hex.hpp"

namespace mars::line_sfc
{
enum class Mode { corner, centre, density, line };
constexpr int bins = 1024;
constexpr int stride = bins + 3; // lower bound, inverse bin width, then bins + 1 breakpoints

// Same shortest of the three mean edge lengths as the node-line smoother.
// The two face centres give its direction in physical space, including rotated hexes.
HOST_DEVICE_FUN inline int direction(const double (&p)[8][3])
{
    double shortest = 0;
    int normal = 0;
    for (int axis = 0; axis < 3; ++axis)
    {
        double edge_sum = 0, step[3] = {};
        for (int i = 0; i < 4; ++i)
        {
            int a = cellwise::face_corner(2 * axis, i);
            int b = cellwise::face_corner(2 * axis + 1, i);
            double length2 = 0;
            for (int j = 0; j < 3; ++j)
            {
                double d = p[b][j] - p[a][j];
                step[j] += d;
                length2 += d * d;
            }
            edge_sum += ::sqrt(length2);
        }
        if (axis == 0 || edge_sum < shortest)
        {
            shortest = edge_sum;
            normal = 0;
            for (int d = 1; d < 3; ++d)
                if (::fabs(step[d]) > ::fabs(step[normal])) normal = d;
        }
    }
    return normal;
}

HOST_DEVICE_FUN inline int index(double position)
{
    return position <= 0 ? 0 : (position >= bins ? bins - 1 : int(position));
}

// A cut across the local line direction breaks the smoother's coupling. Give the
// corresponding slab less room on the curve. A small floor keeps empty slabs ordered.
HOST_DEVICE_FUN inline double weight(double cells, double aligned, double mean, bool line)
{
    double fraction = cells > 0 && line ? aligned / cells : 0;
    return (cells + mean / 128) / (1 + 16 * fraction);
}

// Limit the effect of a long bounding box on the number of Hilbert bits per axis.
HOST_DEVICE_FUN inline double map_extent(double length, double longest)
{
    return 2 * length < longest ? 2 * length : longest;
}

HOST_DEVICE_FUN inline double project(const double* table, int axis, double x)
{
    const double* a = table + axis * stride;
    double pos = (x - a[0]) * a[1];
    // Physical vertices at the wall can lie outside the box of cell centres.
    if (pos <= 0) return a[2];
    if (pos >= bins) return a[bins + 2];
    int k = int(pos);
    return a[2 + k] + (pos - k) * (a[3 + k] - a[2 + k]);
}
} // namespace mars::line_sfc
