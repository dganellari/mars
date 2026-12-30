#pragma once
#include "pressure_pc.hpp"
#include <cfloat>
namespace mars::fem::q21
{
#ifdef __CUDACC__
constexpr int lanes = 128;
#define MARS_Q21_LANE int tid = threadIdx.x
#define MARS_Q21_SYNC() __syncthreads()
#define MARS_Q21_SCRATCH __shared__ double tmp[lanes]
#else
constexpr int lanes = 1;
#define MARS_Q21_LANE int tid = 0
#define MARS_Q21_SYNC() ((void)0)
#define MARS_Q21_SCRATCH double tmp[lanes]
#endif
// Only failures determined from global residuals are common to every rank.
struct SolveFailure : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

constexpr int restart = 40;
struct Krylov
{
    double R[restart][restart], cs[restart], sn[restart], g[restart + 1];
    double tolerance, initial, norm;
    int stop;
    double defect[restart][restart], defect_squared;
};
MARS_Q21_DEV double sum(int tid, double* tmp, double v)
{
    tmp[tid] = v;
    MARS_Q21_SYNC();
    for (int k = lanes / 2; k; k /= 2)
    {
        if (tid < k) tmp[tid] += tmp[tid + k];
        MARS_Q21_SYNC();
    }
    const double r = tmp[0];
    MARS_Q21_SYNC();
    return r;
}
MARS_Q21_DEV void rotate_column(int j, double sub, Krylov* h)
{
    for (int k = 0; k < j; k++)
    {
        const double a = h->R[k][j], b = h->R[k + 1][j];
        h->R[k][j]     = h->cs[k] * a + h->sn[k] * b;
        h->R[k + 1][j] = h->cs[k] * b - h->sn[k] * a;
    }
    const double a = h->R[j][j], diag = ::sqrt(a * a + sub * sub);
    if (!(diag > 0. && diag <= DBL_MAX))
    {
        h->stop = -1;
        return;
    }
    h->R[j][j]  = diag;
    h->cs[j]    = a / diag;
    h->sn[j]    = sub / diag;
    h->g[j + 1] = -h->sn[j] * h->g[j];
    h->g[j] *= h->cs[j];
    h->stop = ::fabs(h->g[j + 1]) <= h->tolerance * .65;
}
// Twice-classical Gram-Schmidt. Recompute the second set of coefficients
// from the first residual, and accumulate both in the Hessenberg column.
constexpr int tile_size = 1024;
template<bool include_norm>
MARS_Q21_KERNEL void
tile_dots(Ownership own, int n, int tiles, int columns, const double* v, const double* w, double* partial)
{
    MARS_Q21_LANE;
    MARS_Q21_SCRATCH;
#ifdef __CUDACC__
    int tile = blockIdx.x;
    {
#else
    for (int tile = 0; tile < tiles * columns; ++tile)
    {
#endif
        int k = tile / tiles, base = (tile % tiles) * tile_size;
        const double* column = include_norm && k == columns - 1 ? w : v + k * n;
        double value         = 0.;
        for (int i = base + tid; i < n && i < base + tile_size; i += lanes)
            if (own.owns(i)) value += column[i] * w[i];
        double d = sum(tid, tmp, value);
        if (!tid) partial[tile] = d;
    }
}
MARS_Q21_KERNEL void finish_dots(int tiles, int j, const double* partial, double* alpha)
{
    MARS_Q21_LANE;
    MARS_Q21_SCRATCH;
#ifdef __CUDACC__
    int k = blockIdx.x;
    {
#else
    for (int k = 0; k <= j; k++)
    {
#endif
        double value = 0.;
        for (int t = tid; t < tiles; t += lanes)
            value += partial[k * tiles + t];
        double d = sum(tid, tmp, value);
        if (!tid) { alpha[k] = d; }
    }
}
MARS_Q21_KERNEL void save_column(int j, const double* alpha, Krylov* h, bool second)
{
    MARS_Q21_LOOP(k, j + 1) h->R[k][j] = (second ? h->R[k][j] : 0.) + alpha[k];
}
template<bool normalize>
MARS_Q21_KERNEL void subtract_columns(int n, int j, double* v, const double* alpha, double* w)
{
    MARS_Q21_LOOP(i, n)
    {
        double r = w[i];
        for (int k = 0; k <= j; k++)
            r -= alpha[k] * v[k * n + i];
        if (normalize && alpha[j + 1] > 0.)
            v[(j + 1) * n + i] = r / alpha[j + 1];
        else
            w[i] = r;
    }
}
MARS_Q21_KERNEL void normalize_column(int n, const double* norm, const double* w, double* v)
{
    MARS_Q21_LOOP(i, n) v[i] = *norm > 0. ? w[i] / (*norm) : 0.;
}
MARS_Q21_KERNEL void column_norm(double* norm, int j, Krylov* h)
{
    MARS_Q21_LANE;
    if (!tid)
    {
        *norm = ::sqrt(*norm);
        rotate_column(j, *norm, h);
    }
}
enum class ArnoldiNorm
{
    explicit_norm,
    pythagorean,
    gram
};
constexpr int retry_norm = 2;
// Read each basis column once for both V^T w and the new column of V^T V.
// Twice the tile length keeps the workspace close to that of a single dot pass.
MARS_Q21_KERNEL void
gram_tiles(Ownership own, int n, int tiles, int count, const double* basis, const double* w, double* partial)
{
    MARS_Q21_LANE;
    MARS_Q21_SCRATCH;
    const double* last = basis + (count - 1) * n;
#ifdef __CUDACC__
    int tile = blockIdx.x;
    {
#else
    for (int tile = 0; tile < tiles * (count + 1); ++tile)
    {
#endif
        const int col = tile / tiles, base = (tile % tiles) * (2 * tile_size);
        const double* x = col == count ? w : basis + col * n;
        double b = 0., gram = 0.;
        for (int i = base + tid; i < n && i < base + 2 * tile_size; i += lanes)
        {
            if (!own.owns(i)) continue;
            b += x[i] * w[i];
            if (col < count) gram += x[i] * last[i];
        }
        b = sum(tid, tmp, b);
        if (!tid) partial[col == count ? tile + count * tiles : tile] = b;
        if (col < count)
        {
            gram = sum(tid, tmp, gram);
            if (!tid) partial[tile + count * tiles] = gram;
        }
    }
}

MARS_Q21_KERNEL void gram_column(int j, double* alpha, Krylov* h)
{
    MARS_Q21_LANE;
    MARS_Q21_SCRATCH;
    const int count = j + 1;
    double change   = 0.;
    for (int k = tid; k < count; k += lanes)
    {
        const double d  = double(k == j) - alpha[count + k];
        h->defect[k][j] = h->defect[j][k] = d;
        change += (k == j ? 1. : 2.) * d * d;
    }
    change = sum(tid, tmp, change);
    // The second projection gives V^T(w - Vb) = (I - V^T V)b for b = V^T w.
    double projected = 0.;
    for (int k = tid; k < count; k += lanes)
    {
        double correction = 0.;
        for (int i = 0; i < count; ++i)
            correction += h->defect[k][i] * alpha[i];
        h->R[k][j] = alpha[k] + correction;
        projected += alpha[k] * h->R[k][j];
    }
    projected = sum(tid, tmp, projected);
    if (!tid)
    {
        h->defect_squared   = (j ? h->defect_squared : 0.) + change;
        const double square = alpha[2 * count], residual = square - projected;
        // The omitted norm terms are quadratic in the Gram defect. Recompute
        // the second pass explicitly if the basis drifts or cancellation is large.
        const bool safe = h->defect_squared <= DBL_EPSILON && square <= DBL_MAX && residual >= DBL_MIN &&
                          residual <= square && residual > square / 4096.;
        alpha[count] = safe ? ::sqrt(residual) : 0.;
    }
    MARS_Q21_SYNC();
    for (int k = tid; k < count; k += lanes)
    {
        if (alpha[count] > 0.)
            alpha[k] = h->R[k][j];
        else
            h->R[k][j] = alpha[k];
    }
    MARS_Q21_SYNC();
    if (!tid)
    {
        if (alpha[count] > 0.)
            rotate_column(j, alpha[count], h);
        else
            h->stop = retry_norm;
    }
}

MARS_Q21_KERNEL void second_pass_norm(int j, double* alpha, Krylov* h)
{
    MARS_Q21_LANE;
    if (tid) return;
    double correction = 0.;
    for (int k = 0; k <= j; ++k)
    {
        h->R[k][j] += alpha[k];
        correction += alpha[k] * alpha[k];
    }
    // For orthonormal V and c = V^T y, ||y - Vc||^2 = ||y||^2 - ||c||^2.
    // Trust this only for a tiny second correction. All ranks use the same reduced data.
    const double square = alpha[j + 1];
    if (!(square >= DBL_MIN && square <= DBL_MAX && correction <= 64. * DBL_EPSILON * square))
    {
        alpha[j + 1] = 0.;
        h->stop      = retry_norm;
        return;
    }
    alpha[j + 1] = ::sqrt(square - correction);
    rotate_column(j, alpha[j + 1], h);
}
template<class T>
T scalar(const T* x)
{
#ifdef __CUDACC__
    T result;
    check(cudaMemcpy(&result, x, sizeof(T), cudaMemcpyDeviceToHost));
    return result;
#else
    return *x;
#endif
}
MARS_Q21_KERNEL void lift_residual(int n, int stride, const double* scale, double* v)
{
    MARS_Q21_LOOP(i,n) v[i] *= scale[i%stride];
}
struct ParallelArnoldi
{

    Buffer<> partial, alpha;
    ArnoldiNorm norm           = ArnoldiNorm::pythagorean;
    unsigned long long retries = 0;
    explicit ParallelArnoldi(int n)
        : partial(((n + tile_size - 1) / tile_size + 1) * (4*restart + 3))
        , alpha(4 * restart + 3)
    {
    }
    template<bool include_norm>
    void dots(const Exchange& ex, Ownership inner, int n, int count, const double* v, const double* w)
    {
        const int tiles   = (n + tile_size - 1) / tile_size;
        const int columns = count + int(include_norm);
        MARS_Q21_RUN(tile_dots<include_norm>, 128 * tiles * columns, inner, n, tiles, columns, v, w, partial.p);
        MARS_Q21_RUN(finish_dots, 128 * columns, tiles, columns - 1, partial.p, alpha.p);
        ex.reduce(alpha.p, columns);
    }
    int apply(const Exchange& ex, int n, int j, double* basis, double* w, Krylov* h, const int* copies=nullptr)
    {
        Ownership inner=ex.owned;
        if(copies) inner.owner=copies;
        if (norm == ArnoldiNorm::gram)
        {
            const int tiles = (n + 2 * tile_size - 1) / (2 * tile_size);
            const int count = j + 1, columns = 2 * count + 1;
            MARS_Q21_RUN(gram_tiles, 128 * tiles * (count + 1), inner, n, tiles, count, basis, w, partial.p);
            MARS_Q21_RUN(finish_dots, 128 * columns, tiles, columns - 1, partial.p, alpha.p);
            ex.reduce(alpha.p, columns);
            MARS_Q21_RUN(gram_column, 1, j, alpha.p, h);
            MARS_Q21_RUN(subtract_columns<true>, n, n, j, basis, alpha.p, w);
            const int stop = scalar(&h->stop);
            if (stop != retry_norm) return stop;
            // The first pass is already in w and its coefficients are in R.
            ++retries;
        }
        else
        {
            dots<false>(ex, inner, n, j + 1, basis, w);
            MARS_Q21_RUN(save_column, j + 1, j, alpha.p, h, false);
            MARS_Q21_RUN(subtract_columns<false>, n, n, j, basis, alpha.p, w);
        }
        if (norm != ArnoldiNorm::explicit_norm)
        {
            dots<true>(ex, inner, n, j + 1, basis, w);
            MARS_Q21_RUN(second_pass_norm, 1, j, alpha.p, h);
            MARS_Q21_RUN(subtract_columns<true>, n, n, j, basis, alpha.p, w);
            const int stop = scalar(&h->stop);
            if (stop != retry_norm) return stop;
            // The unnormalized residual is in w. No rotation has been applied yet.
            ++retries;
        }
        else
        {
            dots<false>(ex, inner, n, j + 1, basis, w);
            MARS_Q21_RUN(save_column, j + 1, j, alpha.p, h, true);
            MARS_Q21_RUN(subtract_columns<false>, n, n, j, basis, alpha.p, w);
        }
        dots<false>(ex, inner, n, 1, w, w);
        MARS_Q21_RUN(column_norm, 1, alpha.p, j, h);
        MARS_Q21_RUN(normalize_column, n, n, alpha.p, w, basis + (j + 1) * n);
        return scalar(&h->stop);
    }
};
template<bool mean>
MARS_Q21_KERNEL void
restart_tiles(Ownership own, int n, int tiles, double* x, const double* b, const double* ax, double* partial)
{
    MARS_Q21_LANE;
    MARS_Q21_SCRATCH;
#ifdef __CUDACC__
    int tile = blockIdx.x;
    {
#else
    for (int tile = 0; tile < tiles; ++tile)
    {
#endif
        double num = 0., den = 0.;
        const int base = tile * tile_size;
        for (int i = base + tid; i < n && i < base + tile_size; i += lanes)
        {
            if constexpr (mean)
            {
                const double w = own.owns(i) ? (b ? b[i] : 1.) : 0.;
                num += w * x[i];
                den += w;
            }
            else
            {
                const double r = b[i] - ax[i];
                x[i]           = r;
                if (own.owns(i)) num += r * r;
            }
        }
        const double a = sum(tid, tmp, num);
        if (!tid) partial[tile] = a;
        if constexpr (mean)
        {
            const double bsum = sum(tid, tmp, den);
            if (!tid) partial[tiles + tile] = bsum;
        }
    }
}
MARS_Q21_KERNEL void finish_mean(double* value, int* compatible)
{
    MARS_Q21_LANE;
    if (!tid)
    {
        if (compatible) *compatible = ::fabs(value[0]) < 1.e-12;
        value[0] /= value[1];
    }
}
MARS_Q21_KERNEL void subtract_mean(int n, double* x, const double* value) { MARS_Q21_LOOP(i, n) x[i] -= *value; }
MARS_Q21_KERNEL void finish_restart(const double* norm2, Krylov* h, bool first, bool pressure)
{
    MARS_Q21_LANE;
    if (!tid)
    {
        const double norm = ::sqrt(*norm2);
        if (first)
        {
            h->initial   = norm;
            h->tolerance = (pressure ? 3.e-16 : 2.e-15) + 4.e-14 * norm;
            // A fixed absolute floor can leave a large fraction of a small
            // pressure residual uncorrected as the velocity decays.
            if (pressure && h->tolerance > 1.e-12 * norm) h->tolerance = 1.e-12 * norm;
        }
        h->norm = norm;
        h->stop = norm <= h->tolerance;
        h->g[0] = norm;
    }
}
// The triangular system has at most 40 rows. Its solution is consumed
// by all blocks in the next launch, in the same stream.
MARS_Q21_KERNEL void coefficients(int k, Krylov* h)
{
    MARS_Q21_LANE;
    if (tid) return;
    for (int i = k - 1; i >= 0; i--)
    {
        for (int j = i + 1; j < k; j++)
            h->g[i] -= h->R[i][j] * h->g[j];
        h->g[i] /= h->R[i][i];
    }
}
MARS_Q21_KERNEL void add_directions(int n, int k, const double* basis, double* x, const Krylov* h)
{
    MARS_Q21_LOOP(i, n)
    {
        double t = x[i];
        for (int j = 0; j < k; j++)
            t += h->g[j] * basis[j * n + i];
        x[i] = t;
    }
}

// Each rank updates its own small Hessenberg system from global dot products.
MARS_Q21_KERNEL void shifted(int n,const double* w,const double* v,double s,double* t){
 MARS_Q21_LOOP(i,n) t[i]=w[i]-s*v[i];
}
MARS_Q21_KERNEL void pair_products(Ownership own,int n,int tiles,int c,const double* v,const double* w,const double* y,double* p){
 MARS_Q21_LANE;
 MARS_Q21_SCRATCH;
#ifdef __CUDACC__
 int tile=blockIdx.x;
 {
#else
 for(int tile=0;tile<(c+1)*tiles;++tile){
#endif
  int j=tile/tiles,base=tile%tiles*tile_size;
  double a=0.,b=0.,d=0.,e=0.;
  for(int i=base+tid;i<n && i<base+tile_size;i+=lanes){
   if(!own.owns(i))continue;
   if(j==c){a+=w[i]*w[i];b+=w[i]*y[i];d+=y[i]*y[i];}
   else{
    double x=v[j*n+i];
    a+=x*w[i]; b+=x*y[i]; d+=x*v[(c-1)*n+i];
    if(c>1)e+=x*v[(c-2)*n+i];
   }
  }
  a=sum(tid,tmp,a); b=sum(tid,tmp,b); d=sum(tid,tmp,d); e=sum(tid,tmp,e);
  if(!tid){
   p[tile]=a;p[tile+(c+1)*tiles]=b;p[tile+2*(c+1)*tiles]=d;
   if(j<c)p[tile+3*(c+1)*tiles]=e;
  }
 }
}
MARS_Q21_KERNEL void pair_qr(int j,double* p,Krylov* h){
 MARS_Q21_LANE;
 if(tid)return;
 int c=j+1;
 double* q=p+c+1;
 double aa=p[c],ab=q[c],bb=p[3*c+2],d2=j?h->defect_squared:0.;
 for(int l=j?j-1:0;l<=j;l++)for(int i=0;i<=l;++i){
  double d=double(i==l)-p[(l==j?2:3)*(c+1)+i];
  h->defect[i][l]=h->defect[l][i]=d;
  d2+=(i==l?1.:2.)*d*d;
 }
 double a=aa,b=ab,d=bb;
 for(int i=0;i<c;i++){
  double u=p[i],v=q[i];
  for(int l=0;l<c;l++){u+=h->defect[i][l]*p[l];v+=h->defect[i][l]*q[l];}
  h->R[i][j]=u;h->R[i][j+1]=v;
  a-=p[i]*u;b-=p[i]*v;d-=q[i]*v;
 }
 h->stop=retry_norm;
 if(!(d2<=DBL_EPSILON && a>=DBL_MIN && a>aa/4096. && aa<=DBL_MAX))return;
 double r=::sqrt(a),t=b/r;
 d-=t*t;
 if(!(d>=DBL_MIN && d>bb/4096. && bb<=DBL_MAX))return;
 h->defect_squared=d2;
 for(int i=0;i<c;i++){p[i]=h->R[i][j];q[i]=h->R[i][j+1];}
 p[c]=r;q[c]=h->R[c][c]=t;q[c+1]=::sqrt(d);
 rotate_column(j,r,h);
 if(h->stop){if(h->stop>0)h->stop=3;return;}
 rotate_column(c,q[c+1],h);
}
MARS_Q21_KERNEL void pair_basis(int n,int c,double* v,const double* w,double* y,const double* p,const Krylov* h){
 if(h->stop==retry_norm)return;
 const double* q=p+c+1;
 MARS_Q21_LOOP(i,n){
  double a=w[i],b=y[i];
  for(int j=0;j<c;j++){double x=v[j*n+i];a-=x*p[j];b-=x*q[j];}
  a/=p[c]; v[c*n+i]=a; y[i]=(b-q[c]*a)/q[c+1];
 }
}
struct GMRES
{
    double shift=-1., pressure_shift=-1.;
    int ppairs=0, pfailed=0, pextra=0;
    int pairs=0, failed=0, extra=0;

    const Exchange& ex;
    ParallelArnoldi parallel;
    const double* lift=nullptr;
    const int* all_copies=nullptr;
    Buffer<> basis, work;
    Buffer<Krylov> state;
    int iterations = 0;
    GMRES(int n, const Exchange& exchange)
        : ex(exchange)
        , parallel(n)
        , basis((restart + 1) * n)
        , work(n)
        , state(1)
    {
    }
    void remove_mean(int n, double* x, const double* weights, int* compatible)
    {
        const int tiles = (n + tile_size - 1) / tile_size;
        MARS_Q21_RUN(restart_tiles<true>, 128 * tiles, ex.owned, n, tiles, x, weights, nullptr, parallel.partial.p);
        MARS_Q21_RUN(finish_dots, 256, tiles, 1, parallel.partial.p, parallel.alpha.p);
        ex.reduce(parallel.alpha.p, 2);
        MARS_Q21_RUN(finish_mean, 1, parallel.alpha.p, compatible);
        MARS_Q21_RUN(subtract_mean, n, n, x, parallel.alpha.p);
    }
    template<class Apply, class PC>
    void solve(int n, const double* b, double* x, Apply apply, const double* weights, PC& pc)
    {
        solve(n, b, x, apply, weights, pc, [&](const double* r, double* z, double* y) {
            pc.apply(r, z);
            apply(z, y);
        });
    }
    // A preconditioned action may overlap its two exchanges. The restart
    // residual must always use the original, unpreconditioned operator.
    template<class Apply, class PC, class Action>
    void solve(int n, const double* b, double* x, Apply apply, const double* weights, PC& pc, Action action)
    {
        require(n <= work.n, "Krylov workspace too small");
        Ownership inner=ex.owned;
        if(!weights && lift) inner.owner=all_copies;
        zero(x, n);
        zero(work.p, n);
        iterations      = 0;
        auto h          = state.p;
        const int tiles = (n + tile_size - 1) / tile_size;
        for (int cycle = 0; cycle <= 60; cycle++)
        {
            // Stop only on the explicit residual, including after gauge fixing.
            MARS_Q21_RUN(restart_tiles<false>, 128 * tiles, ex.owned, n, tiles, basis.p, b, work.p, parallel.partial.p);
            MARS_Q21_RUN(finish_dots, 128, tiles, 0, parallel.partial.p, parallel.alpha.p);
            ex.reduce(parallel.alpha.p, 1);
            MARS_Q21_RUN(finish_restart, 1, parallel.alpha.p, h, cycle == 0, weights != nullptr);
            MARS_Q21_RUN(normalize_column, n, n, &h->norm, basis.p, basis.p);
            if (scalar(&h->stop)) return;
            if (cycle == 60) break;
            if(!weights && lift)
                MARS_Q21_RUN(lift_residual,n,n,ex.owned.stride,lift,basis.p);
            int k = 0;
            const double offset=weights?pressure_shift:shift;
            bool paired=offset>=0. && parallel.norm==ArnoldiNorm::gram;
            while (k < restart)
            {
                double* z = pc.directions.p + n * k;
                action(basis.p + n * k, z, work.p);
                if(paired && k+1<restart){
                    const int c=k+1, cols=4*c+3;
                    double *t=basis.p+c*n,*y=t+n;
                    MARS_Q21_RUN(shifted,n,n,work.p,t-n,offset,t);
                    action(t,z+n,y);
                    MARS_Q21_RUN(pair_products,128*tiles*(c+1),inner,n,tiles,c,basis.p,work.p,y,parallel.partial.p);
                    MARS_Q21_RUN(finish_dots,128*cols,tiles,cols-1,parallel.partial.p,parallel.alpha.p);
                    ex.reduce(parallel.alpha.p,cols);
                    MARS_Q21_RUN(pair_qr,1,k,parallel.alpha.p,h);
                    MARS_Q21_RUN(pair_basis,n,n,c,basis.p,work.p,y,parallel.alpha.p,h);
                    const int flag=scalar(&h->stop);
                    if(flag<0)throw SolveFailure("pair breakdown");
                    if(flag!=retry_norm){
                        ++(weights?ppairs:pairs);
                        if(flag==3)++(weights?pextra:extra);
                        int used=flag==3?1:2;
                        k+=used;iterations+=used;
                        if(flag)break;
                        continue;
                    }
                    paired=false;++(weights?pfailed:failed);++(weights?pextra:extra);
                }
                const int stop = parallel.apply(ex, n, k, basis.p, work.p, h, inner.owner);
                ++k;
                ++iterations;
                if (stop < 0) throw SolveFailure("GMRES breakdown");
                if (stop) break;
            }
            MARS_Q21_RUN(coefficients, 1, k, h);
            MARS_Q21_RUN(add_directions, n, n, k, pc.directions.p, x, h);
            if (weights) remove_mean(n, x, weights, nullptr);
            apply(x, work.p);
        }
        throw SolveFailure("Q2/Q1 GMRES failed to converge");
    }
};
} // namespace mars::fem::q21
