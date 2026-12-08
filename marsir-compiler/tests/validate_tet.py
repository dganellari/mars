#!/usr/bin/env python3
"""Local proof of the MARSIR tet collapsed sum-factorization apply.

Emits mars::marsir::tet_laplacian_apply_host (the generated B^T G_c B sweep) and checks it, for
p = 2..5 on one affine tet, against two oracles built only from MARS's own tet code
(backend/distributed/unstructured/fem/mars_ho_tet_basis.hpp, mars_ho_laplacian_tet.hpp):

  dense  the operator assembled mode by mode from grad_x psi_m at every quad point, the ground
         truth (no sum factorization)
  hand   applyHoLaplacianTetElement, MARS's hand-written host apply (the CUDA kernel's reference)

and requires A.1 = 0 and symmetry. The PKD tables and the collapse metric come from
buildHoTetOps / computeHoTetMetric, the same code the hand-written path uses; the external
tet_ho_ref library this check used before is no longer needed.

It also checks the host Helmholtz apply K + M (the operator of the NektarIR comparison): against
the dense oracle with the mass term, and on Nektar++'s collapsed quadrature (P+2 Gauss-Lobatto-
Legendre, P+1 Gauss-Radau-Jacobi (1,0) and (2,0); buildHoTetOpsNektar) against the default P+1
Gauss-Jacobi rule. Both rules integrate the affine element exactly, so the two must agree.

Run from marsir-compiler/:  python3 tests/validate_tet.py   (MARSIR_WORK: output directory)
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FEM = os.path.join(os.path.dirname(ROOT), "backend", "distributed", "unstructured", "fem")
# CTest sets MARSIR_WORK, so the generated header and driver stay in the build tree.
GEN = os.environ.get("MARSIR_WORK", os.path.join(ROOT, "generated"))

sys.path.insert(0, ROOT)
from marsir.backends import tet_galerkin          # noqa: E402

DRIVER = r"""
#include "mars_ho_laplacian_tet.hpp"
#include "tet_laplacian_apply_host.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>
using namespace mars::fem;

int main() {
    const double V[4][3] = {{0.1,0.2,0.3},{2.1,0.3,0.4},{0.6,1.7,0.1},{0.4,0.5,1.5}};
    double Bm[9];
    for (int d = 0; d < 3; ++d) { Bm[d*3+0]=V[1][d]-V[0][d]; Bm[d*3+1]=V[2][d]-V[0][d]; Bm[d*3+2]=V[3][d]-V[0][d]; }
    const double detB = std::fabs(Bm[0]*(Bm[4]*Bm[8]-Bm[5]*Bm[7]) - Bm[1]*(Bm[3]*Bm[8]-Bm[5]*Bm[6])
                                  + Bm[2]*(Bm[3]*Bm[7]-Bm[4]*Bm[6]));
    std::vector<double> Minv;
    if (!invertDense(std::vector<double>(Bm, Bm + 9), 3, Minv)) { std::printf("singular tet\n"); return 1; }

    std::printf(" p | modes | max|gen - dense| | max|gen - hand| |  A.1=0   | symmetry | K+M vs dense | K+M rules\n");
    std::printf("---+-------+------------------+-----------------+----------+----------+--------------+----------\n");
    int fails = 0;
    for (int D = 2; D <= 5; ++D) {
        const HoTetOps<double> o = buildHoTetOps<double>(D);
        const int n = o.n, W_ = o.W, NQ = o.nq, Mn = o.nModes;
        const std::vector<double> G6 = computeHoTetMetric<double>(V, o);
        // The generated apply reads the full 3x3 metric; give it the same symmetric one.
        std::vector<std::array<double, 9>> Gc(NQ);
        for (int x = 0; x < NQ; ++x) {
            const double* g = &G6[(size_t)x * 6];
            Gc[x] = {g[0], g[1], g[2], g[1], g[3], g[4], g[2], g[4], g[5]};
        }

        // DENSE per-mode oracle: grad_x psi_m at every quad point.
        std::vector<double> GX((size_t)Mn * NQ * 3, 0.0), Wq(NQ);
        for (int m = 0; m < Mn; ++m) {
            const int p = o.modes[m][0], q = o.modes[m][1], r = o.modes[m][2];
            for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k) {
                const size_t x = ((size_t)i*n + j)*n + k;
                const double Ai = o.A[(size_t)p*n+i], Adi = o.Ad[(size_t)p*n+i];
                const double Bj = o.B[((size_t)p*W_+q)*n+j], Bdj = o.Bd[((size_t)p*W_+q)*n+j];
                const double Ck = o.C[(((size_t)p*W_+q)*W_+r)*n+k], Cdk = o.Cd[(((size_t)p*W_+q)*W_+r)*n+k];
                const double gcv[3] = {Adi*Bj*Ck, Ai*Bdj*Ck, Ai*Bj*Cdk};
                const double a = 0.5*(1+o.ga.x[i]), b = 0.5*(1+o.gb.x[j]), c = 0.5*(1+o.gc.x[k]);
                const double rr = a*(1-b)*(1-c), ss = b*(1-c), D1 = 1.0-ss-c, D2 = 1.0-c;
                const double Jc[9] = {1.0/D1, rr/(D1*D1), rr/(D1*D1), 0.0, 1.0/D2, ss/(D2*D2), 0.0, 0.0, 1.0};
                double gref[3], gx[3];
                for (int d = 0; d < 3; ++d) { double v = 0; for (int u = 0; u < 3; ++u) v += Jc[u*3+d]*gcv[u]; gref[d] = v; }
                for (int d = 0; d < 3; ++d) { double v = 0; for (int u = 0; u < 3; ++u) v += Minv[u*3+d]*gref[u]; gx[d] = v; }
                for (int d = 0; d < 3; ++d) GX[((size_t)m*NQ + x)*3 + d] = gx[d];
                if (m == 0) Wq[x] = (0.5*o.ga.w[i])*(0.25*o.gb.w[j])*(0.125*o.gc.w[k])*detB;
            }
        }
        auto slot = [&](int m) { return ((size_t)o.modes[m][0]*W_ + o.modes[m][1])*W_ + o.modes[m][2]; };
        auto Aden = [&](const std::vector<double>& u, std::vector<double>& y) {
            std::vector<std::array<double,3>> gxu(NQ, {0, 0, 0});
            for (int m = 0; m < Mn; ++m) { const double um = u[slot(m)];
                for (int x = 0; x < NQ; ++x) for (int d = 0; d < 3; ++d) gxu[x][d] += um*GX[((size_t)m*NQ + x)*3 + d]; }
            y.assign((size_t)W_*W_*W_, 0.0);
            for (int m = 0; m < Mn; ++m) { double s = 0;
                for (int x = 0; x < NQ; ++x) { double d = 0; for (int c = 0; c < 3; ++c) d += GX[((size_t)m*NQ + x)*3 + c]*gxu[x][c]; s += Wq[x]*d; }
                y[slot(m)] = s; }
        };
        auto Agen = [&](const std::vector<double>& u, std::vector<double>& y) {
            mars::marsir::tet_laplacian_apply_host(D, o.A, o.Ad, o.B, o.Bd, o.C, o.Cd, Gc, u, y);
        };
        auto Ahand = [&](const std::vector<double>& u, std::vector<double>& y) {
            y.assign((size_t)W_*W_*W_, 0.0);
            applyHoLaplacianTetElement<double>(o, G6.data(), u.data(), y.data());
        };

        const size_t N = (size_t)W_*W_*W_;
        std::vector<double> u(N, 0.0), v(N, 0.0), y1(N), y2(N), y3(N);
        for (int m = 0; m < Mn; ++m) { u[slot(m)] = std::sin(0.9*m + 0.4); v[slot(m)] = std::cos(0.5*m + 1.1); }
        Agen(u, y1); Aden(u, y2); Ahand(u, y3);
        double scale = 0, err_dense = 0, err_hand = 0;
        for (int m = 0; m < Mn; ++m) {
            const size_t x = slot(m);
            if (!std::isfinite(y1[x]) || !std::isfinite(y2[x]) || !std::isfinite(y3[x])) {
                std::fprintf(stderr, "Nonfinite tet output at degree %d, mode %d: generated %g, dense %g, hand %g\n",
                             D, m, y1[x], y2[x], y3[x]);
                return 1;
            }
            scale = std::max(scale, std::fabs(y2[x]));
            err_dense = std::max(err_dense, std::fabs(y1[x] - y2[x]));
            err_hand = std::max(err_hand, std::fabs(y1[x] - y3[x]));
        }

        std::vector<double> one(N, 0.0), yo(N); one[0] = 1.0; Agen(one, yo);   // psi_000 is the constant mode
        double a1 = 0;
        for (int m = 0; m < Mn; ++m) {
            const double y = yo[slot(m)];
            if (!std::isfinite(y)) {
                std::fprintf(stderr, "Nonfinite constant-mode result at degree %d, mode %d\n", D, m);
                return 1;
            }
            a1 = std::max(a1, std::fabs(y));
        }

        std::vector<double> Av(N), Au(N); Agen(v, Av); Agen(u, Au);
        double uAv = 0, vAu = 0; for (int m = 0; m < Mn; ++m) { uAv += u[slot(m)]*Av[slot(m)]; vAu += v[slot(m)]*Au[slot(m)]; }
        const double sym = std::fabs(uAv - vAu);

        // Helmholtz K + M: the dense oracle adds psi_m psi_l at the same points; the host apply runs
        // on this rule and on Nektar++'s collapsed rule.
        std::vector<double> PSI((size_t)Mn * NQ);
        for (int m = 0; m < Mn; ++m) {
            const int p = o.modes[m][0], q = o.modes[m][1], r = o.modes[m][2];
            for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < n; ++k)
                PSI[(size_t)m*NQ + ((size_t)i*n + j)*n + k] =
                    o.A[(size_t)p*n+i] * o.B[((size_t)p*W_+q)*n+j] * o.C[(((size_t)p*W_+q)*W_+r)*n+k];
        }
        std::vector<double> yhd, yh(N), yn(N);
        Aden(u, yhd);
        std::vector<double> uq(NQ, 0.0);
        for (int m = 0; m < Mn; ++m) for (int x = 0; x < NQ; ++x) uq[x] += u[slot(m)]*PSI[(size_t)m*NQ + x];
        for (int m = 0; m < Mn; ++m) { double s = 0;
            for (int x = 0; x < NQ; ++x) s += Wq[x]*PSI[(size_t)m*NQ + x]*uq[x];
            yhd[slot(m)] += s; }
        const std::vector<double> Wm = computeHoTetMassWeights<double>(V, o);
        applyHoHelmholtzTetElement<double>(o, G6.data(), Wm.data(), 1.0, u.data(), yh.data());
        const HoTetOps<double> on = buildHoTetOpsNektar<double>(D);
        const std::vector<double> G6n = computeHoTetMetric<double>(V, on), Wmn = computeHoTetMassWeights<double>(V, on);
        applyHoHelmholtzTetElement<double>(on, G6n.data(), Wmn.data(), 1.0, u.data(), yn.data());
        double scale_h = 0, err_helm = 0, err_rule = 0;
        for (int m = 0; m < Mn; ++m) {
            const size_t x = slot(m);
            if (!std::isfinite(yhd[x]) || !std::isfinite(yh[x]) || !std::isfinite(yn[x])) {
                std::fprintf(stderr, "Nonfinite Helmholtz output at degree %d, mode %d\n", D, m);
                return 1;
            }
            scale_h = std::max(scale_h, std::fabs(yhd[x]));
            err_helm = std::max(err_helm, std::fabs(yh[x] - yhd[x]));
            err_rule = std::max(err_rule, std::fabs(yn[x] - yh[x]));
        }
        const bool ok = err_dense < 1e-11*scale && err_hand < 1e-12*scale && a1 < 1e-12*scale && sym < 1e-11*scale &&
                        err_helm < 1e-11*scale_h && err_rule < 1e-12*scale_h;
        std::printf(" %d | %5d |     %.2e     |    %.2e     | %.1e  | %.1e  |   %.2e   | %.2e  %s\n", D, Mn, err_dense,
                    err_hand, a1, sym, err_helm, err_rule, ok ? "OK" : "FAIL");
        if (!ok) ++fails;
    }
    std::printf(fails ? "\n%d FAILED\n" : "\nALL PASS (generated tet apply == dense oracle == hand apply)\n", fails);
    return fails ? 1 : 0;
}
"""


def main():
    os.makedirs(GEN, exist_ok=True)
    with open(os.path.join(GEN, "tet_laplacian_apply_host.hpp"), "w") as f:
        f.write(tet_galerkin.emit("tet_laplacian"))
    drv = os.path.join(GEN, "validate_tet_driver.cpp")
    with open(drv, "w") as f:
        f.write(DRIVER)
    exe = os.path.join(GEN, "validate_tet_driver")
    cc = os.environ.get("CXX", "c++")
    cmd = [cc, "-std=c++17", "-O2", f"-I{FEM}", f"-I{GEN}", drv, "-o", exe]
    print("compile:", " ".join(cmd))
    subprocess.run(cmd, check=True)
    print("run:", exe)
    sys.exit(subprocess.run([exe]).returncode)


if __name__ == "__main__":
    main()
