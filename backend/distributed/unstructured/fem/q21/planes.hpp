#pragma once
#include "transport.hpp"

namespace mars::fem::q21::planes
{
#ifdef __CUDACC__
#define Q21_FN __host__ __device__ inline
#else
#define Q21_FN inline
#endif
// The three Q1 cuts 0, 1/2, 1 already coincide with Q2 nodal planes.
// Interpolate only the other two planes in each direction.
struct Planes
{
    Vec u[54];
};

Q21_FN void project(const Element& e, Planes& t, int i)
{
    const int d = i / 18, b = i / 3 % 3, c = i % 3;
    const int l = index(3, d, 0, b, c), m = index(3, d, 1, b, c), r = index(3, d, 2, b, c);
    const double a = cut(1 + 2 * (i / 9 % 2));
    t.u[i]         = interpolate(e.advector[l], e.advector[m], e.advector[r], a);
}

struct Line
{
    Vec lo, mid, hi;
    Q21_FN Vec at(double c) const { return interpolate(lo, mid, hi, c); }
};

Q21_FN Line sample(const Vec* f, double b)
{
    return {interpolate(f[0], f[3], f[6], b), interpolate(f[1], f[4], f[7], b), interpolate(f[2], f[5], f[8], b)};
}
Q21_FN double abscissa(int i)
{
    return i == 0 ? .06943184420297371 : i == 1 ? .33000947820757187 : i == 2 ? .6699905217924281 : .9305681557970262;
}
Q21_FN double weight(int i) { return i == 0 || i == 3 ? .17392742256872693 : .32607257743127307; }

struct Section
{
    Vec normal, db, dc;
    Q21_FN Vec at(double b, double c) const { return normal + db * b + dc * c; }
};
Q21_FN Section section(const Element& e, int d, int p)
{
    Vec x[4];
    for (int i = 0; i < 4; i++)
        x[i] = interpolate(e.vertices[index(2, d, 0, i / 2, i % 2)], e.vertices[index(2, d, 1, i / 2, i % 2)], cut(p));
    // For X = x0 + B b + C c + D b c, the bc term of X_b cross X_c vanishes.
    const Vec B = x[2] - x[0], C = x[1] - x[0], D = x[3] - x[2] - C;
    return {cross(B, C), cross(B, D), cross(D, C)};
}

// Two points per direction integrate the Q2 velocity times the bilinear face metric.
Q21_FN void outer_mass(Element& e, int face)
{
    const int d = face / 48, a = face / 16 % 3, j = face / 4 % 4, k = face % 4;
    const double db = cut(j + 1) - cut(j), dc = cut(k + 1) - cut(k);
    const Section s = section(e, d, 2 * a);
    double mass     = 0.;
    for (int i = 0; i < 2; ++i)
    {
        const double b = cut(j) + db * cut(1 + 2 * i);
        const Vec* f   = e.advector;
        Vec line[3];
        for (int z = 0; z < 3; ++z)
            line[z] = interpolate(f[index(3, d, a, 0, z)], f[index(3, d, a, 1, z)], f[index(3, d, a, 2, z)], b);
        const Line u{line[0], line[1], line[2]};
        for (int l = 0; l < 2; ++l)
        {
            const double c = cut(k) + dc * cut(1 + 2 * l);
            mass += dot(u.at(c), s.at(b, c) * (db * dc * .25));
        }
    }
    e.flux[panel(d, 2 * a, j, k)] = mass;
}
#undef Q21_FN
} // namespace mars::fem::q21::planes
