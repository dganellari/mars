#pragma once

// CVFEM diffusion on one Hex8, including the faces where it meets four finer hexes.
//
// The element flux is MARS's: 12 sub-control surfaces (SCS), each between two corners that share an edge, with
// the trilinear gradient at the shifted point (the edge midpoint) and the exact area vector of the SCS quad.
//
// On a split face (one coarse face against four fine faces) the coarse side of each quarter belongs to the
// control volume of one coarse corner a, the fine side to four fine nodes: a, two edge midpoints and the face
// centre. The three pieces of the quarter next to the other nodes carry no element flux, so each is added here:
// flux -grad(u).A with the coarse element's gradient at the piece centre, out of a and into the fine node j. The
// fine nodes hang, u_j = sum_p w_p u_p over the corners of their edge (w = 1/2) or face (w = 1/4), and their rows
// are summed into those corners with the same weights (P^T). Both land on this element's corners, so the whole
// correction is part of this element's 8 x 8 matrix. docs/design/cvfem_hanging_nodes_2026-12-15.md derives it and
// docs/design/cvfem_hanging_ref.py checks it.

#ifndef MARS_HD
#if defined(__CUDACC__) || defined(__HIPCC__)
#define MARS_HD __host__ __device__
#else
#define MARS_HD
#endif
#endif

namespace mars
{
namespace fem
{
namespace cvfem_hex
{

// Corner c of the reference cube [-1/2, 1/2]^3 sits at sign(c, k) / 2 along axis k (MARS and MFEM Hex8 order).
MARS_HD constexpr int sign(int c, int k)
{
    return ((k == 0) ? ((c & 3) == 1 || (c & 3) == 2) : (k == 1) ? ((c & 3) >= 2) : (c >= 4)) ? 1 : -1;
}

// The corner with the signs s (each +1 or -1)
MARS_HD constexpr int corner(int s0, int s1, int s2)
{
    return (s2 > 0 ? 4 : 0) + (s1 > 0 ? (s0 > 0 ? 2 : 3) : (s0 > 0 ? 1 : 0));
}

MARS_HD inline void map(const double X[8][3], const double s[3], double x[3])
{
    x[0] = x[1] = x[2] = 0;
    for (int c = 0; c < 8; ++c)
    {
        const double n = (0.5 + sign(c, 0) * s[0]) * (0.5 + sign(c, 1) * s[1]) * (0.5 + sign(c, 2) * s[2]);
        for (int k = 0; k < 3; ++k)
            x[k] += n * X[c][k];
    }
}

// Physical gradients of the 8 shape functions at s; returns det J.
MARS_HD inline double gradients(const double X[8][3], const double s[3], double g[8][3])
{
    double dn[8][3];
    for (int c = 0; c < 8; ++c)
    {
        const double f[3] = {0.5 + sign(c, 0) * s[0], 0.5 + sign(c, 1) * s[1], 0.5 + sign(c, 2) * s[2]};
        dn[c][0]          = sign(c, 0) * f[1] * f[2];
        dn[c][1]          = sign(c, 1) * f[0] * f[2];
        dn[c][2]          = sign(c, 2) * f[0] * f[1];
    }
    double J[3][3] = {}; // J[i][j] = dx_i / ds_j
    for (int c = 0; c < 8; ++c)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                J[i][j] += X[c][i] * dn[c][j];
    const double det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
                       J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
                       J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
    const double r = 1.0 / det;
    // inverse, inv[j][i] = ds_j / dx_i
    double inv[3][3];
    inv[0][0] = (J[1][1] * J[2][2] - J[1][2] * J[2][1]) * r;
    inv[0][1] = (J[0][2] * J[2][1] - J[0][1] * J[2][2]) * r;
    inv[0][2] = (J[0][1] * J[1][2] - J[0][2] * J[1][1]) * r;
    inv[1][0] = (J[1][2] * J[2][0] - J[1][0] * J[2][2]) * r;
    inv[1][1] = (J[0][0] * J[2][2] - J[0][2] * J[2][0]) * r;
    inv[1][2] = (J[0][2] * J[1][0] - J[0][0] * J[1][2]) * r;
    inv[2][0] = (J[1][0] * J[2][1] - J[1][1] * J[2][0]) * r;
    inv[2][1] = (J[0][1] * J[2][0] - J[0][0] * J[2][1]) * r;
    inv[2][2] = (J[0][0] * J[1][1] - J[0][1] * J[1][0]) * r;
    for (int c = 0; c < 8; ++c)
        for (int i = 0; i < 3; ++i)
            g[c][i] = dn[c][0] * inv[0][i] + dn[c][1] * inv[1][i] + dn[c][2] * inv[2][i];
    return det;
}

// Area vector of the bilinear quad with reference corners q[0..3] in cyclic order: half the cross product of the
// diagonals, exact for a bilinear surface.
MARS_HD inline void area(const double X[8][3], const double q[4][3], double A[3])
{
    double p[4][3];
    for (int i = 0; i < 4; ++i)
        map(X, q[i], p[i]);
    const double d1[3] = {p[2][0] - p[0][0], p[2][1] - p[0][1], p[2][2] - p[0][2]};
    const double d2[3] = {p[3][0] - p[1][0], p[3][1] - p[1][1], p[3][2] - p[1][2]};
    A[0]               = 0.5 * (d1[1] * d2[2] - d1[2] * d2[1]);
    A[1]               = 0.5 * (d1[2] * d2[0] - d1[0] * d2[2]);
    A[2]               = 0.5 * (d1[0] * d2[1] - d1[1] * d2[0]);
}

// A turned to point like the image of +e_d at the reference point s (dir = +1) or against it (dir = -1).
MARS_HD inline void orient(const double X[8][3], const double s[3], int d, int dir, double A[3])
{
    double lo[3] = {s[0], s[1], s[2]}, hi[3] = {s[0], s[1], s[2]}, a[3], b[3];
    lo[d] = -0.5;
    hi[d] = 0.5;
    map(X, lo, a);
    map(X, hi, b);
    const double dot = A[0] * (b[0] - a[0]) + A[1] * (b[1] - a[1]) + A[2] * (b[2] - a[2]);
    if (dot * dir < 0) A[0] = -A[0], A[1] = -A[1], A[2] = -A[2];
}

// K: the element's flux operator (row i: outflow of corner i's control volume per unit gamma), V: the volumes
// of its sub-control volumes. splitFaces: bit 2 d + (side > 0) for the faces at s_d = -1/2 (side 0) or +1/2
// (side 1) that meet four finer hexes.
MARS_HD inline void diffusion(const double X[8][3], unsigned splitFaces, double K[8][8], double V[8])
{
    for (int i = 0; i < 8; ++i)
    {
        V[i] = 0;
        for (int j = 0; j < 8; ++j)
            K[i][j] = 0;
    }
    // Sub-control volume of corner c: its octant, 2 x 2 x 2 Gauss points.
    const double gp[2] = {0.21132486540518711775, 0.78867513459481288225};
    for (int c = 0; c < 8; ++c)
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b)
                for (int e = 0; e < 2; ++e)
                {
                    const double t[3] = {gp[a], gp[b], gp[e]};
                    double s[3], g[8][3];
                    for (int k = 0; k < 3; ++k)
                        s[k] = 0.5 * sign(c, k) * t[k];
                    const double det = gradients(X, s, g);
                    V[c] += (det < 0 ? -det : det) / 64.0;
                }

    // The 12 SCS: the edge between L and R along axis d, the surface s_d = 0 over L's quadrant of the other two.
    for (int L = 0; L < 8; ++L)
        for (int d = 0; d < 3; ++d)
        {
            if (sign(L, d) > 0) continue;
            const int R = corner(d == 0 ? 1 : sign(L, 0), d == 1 ? 1 : sign(L, 1), d == 2 ? 1 : sign(L, 2));
            const int t0 = d == 0 ? 1 : 0, t1 = d == 2 ? 1 : 2;
            const double a0 = 0.5 * sign(L, t0), a1 = 0.5 * sign(L, t1);
            double q[4][3];
            const double u[4] = {0, a0, a0, 0}, v[4] = {0, 0, a1, a1};
            for (int i = 0; i < 4; ++i)
            {
                q[i][d]  = 0;
                q[i][t0] = u[i];
                q[i][t1] = v[i];
            }
            double A[3], s[3], g[8][3];
            area(X, q, A);
            s[d]  = 0;
            s[t0] = a0;
            s[t1] = a1;
            orient(X, s, d, 1, A);
            gradients(X, s, g);
            for (int c = 0; c < 8; ++c)
            {
                const double coef = -(g[c][0] * A[0] + g[c][1] * A[1] + g[c][2] * A[2]);
                K[L][c] += coef;
                K[R][c] -= coef;
            }
        }

    // The pieces of each split face
    for (int d = 0; d < 3; ++d)
        for (int side = 0; side < 2; ++side)
        {
            if (!(splitFaces >> (2 * d + side) & 1u)) continue;
            const int t0 = d == 0 ? 1 : 0, t1 = d == 2 ? 1 : 2;
            const double sd = side ? 0.5 : -0.5;
            for (int qa0 = -1; qa0 <= 1; qa0 += 2)
                for (int qa1 = -1; qa1 <= 1; qa1 += 2)
                {
                    int sa[3];
                    sa[d]           = side ? 1 : -1;
                    sa[t0]          = qa0;
                    sa[t1]          = qa1;
                    const int a     = corner(sa[0], sa[1], sa[2]);
                    int sb0[3]      = {sa[0], sa[1], sa[2]};
                    int sb1[3]      = {sa[0], sa[1], sa[2]};
                    int sc[3]       = {sa[0], sa[1], sa[2]};
                    sb0[t0]         = -qa0;
                    sb1[t1]         = -qa1;
                    sc[t0]          = -qa0;
                    sc[t1]          = -qa1;
                    const int b0    = corner(sb0[0], sb0[1], sb0[2]);
                    const int b1    = corner(sb1[0], sb1[1], sb1[2]);
                    const int cc    = corner(sc[0], sc[1], sc[2]);
                    for (int w0 = 0; w0 < 2; ++w0)
                        for (int w1 = 0; w1 < 2; ++w1)
                        {
                            if (!w0 && !w1) continue; // the piece of a's own fine control volume
                            // The piece: from a towards the face centre, the w-th half of the quarter in each axis
                            const double lo0 = 0.5 * qa0 * (1 - 0.5 * w0), hi0 = 0.5 * qa0 * (0.5 - 0.5 * w0);
                            const double lo1 = 0.5 * qa1 * (1 - 0.5 * w1), hi1 = 0.5 * qa1 * (0.5 - 0.5 * w1);
                            double q[4][3];
                            const double u[4] = {lo0, hi0, hi0, lo0}, v[4] = {lo1, lo1, hi1, hi1};
                            for (int i = 0; i < 4; ++i)
                            {
                                q[i][d]  = sd;
                                q[i][t0] = u[i];
                                q[i][t1] = v[i];
                            }
                            double A[3], s[3], g[8][3];
                            area(X, q, A);
                            s[d]  = sd;
                            s[t0] = 0.5 * (lo0 + hi0);
                            s[t1] = 0.5 * (lo1 + hi1);
                            orient(X, s, d, side ? 1 : -1, A); // out of this element
                            gradients(X, s, g);
                            // The fine node of the piece and the corners it hangs on
                            int parent[4], n = 0;
                            double w = 0;
                            if (w0 && w1) parent[0] = a, parent[1] = b0, parent[2] = b1, parent[3] = cc, n = 4, w = 0.25;
                            else if (w0) parent[0] = a, parent[1] = b0, n = 2, w = 0.5;
                            else parent[0] = a, parent[1] = b1, n = 2, w = 0.5;
                            for (int c = 0; c < 8; ++c)
                            {
                                const double coef = -(g[c][0] * A[0] + g[c][1] * A[1] + g[c][2] * A[2]);
                                K[a][c] += coef;
                                for (int p = 0; p < n; ++p)
                                    K[parent[p]][c] -= w * coef;
                            }
                        }
                }
        }
}

} // namespace cvfem_hex
} // namespace fem
} // namespace mars
