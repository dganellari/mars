// One more Q1 level after the whole-root gather on an aligned Dirichlet cube.
#pragma once

#ifdef BP3_CONSOLIDATE_CUDA
#define BP3_ROW __host__ __device__
#else
#define BP3_ROW
#endif

BP3_ROW inline int interpolation_row(int cell_count, int node, int* columns, double* values)
{
    const int side=cell_count-1, coarse_side=cell_count/2-1;
    const int x=node/(side*side)+1, y=node/side%side+1, z=node%side+1;
    const double weight=1.0/(1<<((x%2)+(y%2)+(z%2)));
    int count=0;
    for (int i=x/2;i<=(x+1)/2;++i)
        for (int j=y/2;j<=(y+1)/2;++j)
            for (int k=z/2;k<=(z+1)/2;++k) {
                if (i==0 || j==0 || k==0 || i>coarse_side || j>coarse_side || k>coarse_side) continue;
                if (columns) {
                    columns[count]=((i-1)*coarse_side+j-1)*coarse_side+k-1;
                    values[count]=weight;
                }
                ++count;
            }
    return count;
}

BP3_ROW inline double check_matrix_row(int i,int n,int side,const int* logical,
                                       const int* offsets,const int* columns,const double* values,double* diagonal)
{
    const int pos=logical[i], x=pos/(side*side), y=pos/side%side, z=pos%side;
    const int count=(3-(x==0)-(x==side-1))*(3-(y==0)-(y==side-1))*(3-(z==0)-(z==side-1));
    if (offsets[i+1]-offsets[i]!=count) return HUGE_VAL;
    unsigned seen=0;
    double sum=0, d=0;
    for (int j=offsets[i];j<offsets[i+1];++j) {
        int col=columns[j];
        if (col<0 || col>=n) return HUGE_VAL;
        int p=logical[col], dx=p/(side*side)-x, dy=p/side%side-y, dz=p%side-z;
        if (dx < -1 || dx>1 || dy < -1 || dy>1 || dz < -1 || dz>1) return HUGE_VAL;
        unsigned bit=1u<<((dx+1)*9+(dy+1)*3+dz+1);
        if ((bit&seen) || !std::isfinite(values[j])) return HUGE_VAL;
        seen|=bit;
        sum+=fabs(values[j]);
        if (col==i) d=values[j];
    }
    diagonal[i]=d;
    return d>0 ? sum/d : HUGE_VAL;
}
#undef BP3_ROW

#ifdef BP3_CONSOLIDATE_CUDA
__global__ void root_rows(int n,int cells,const int* logical,const int* ai,const int* aj,const double* av,
                          double* diagonal,double* bounds,int* pi)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<n) {
        bounds[i]=check_matrix_row(i,n,cells-1,logical,ai,aj,av,diagonal);
        pi[i]=interpolation_row(cells,logical[i],nullptr,nullptr);
    } else if (i==n) pi[i]=0;
}
__global__ void root_interpolation(int n,int cells,const int* logical,const int* offsets,int* cols,double* values)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<n) interpolation_row(cells,logical[i],cols+offsets[i],values+offsets[i]);
}
#endif

#ifdef BP3_CONSOLIDATE_CUDA
// Only setup converts the three assembled matrices, keeping the rank-major ordering.
// Zero padding always addresses a valid entry. Neither x nor the residual is updated in place.
__global__ void store_columns(int n,int width,int cols,const int* row_ptr,const int* col,
                              const double* val,int* ids,double* weights,int* invalid)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    const int first=row_ptr[i], count=row_ptr[i+1]-first;
    if (count<1 || count>width) { atomicExch(invalid,1); return; }
    for (int s=0;s<width;++s) {
        const int j=s<count ? col[first+s] : 0;
        const double a=s<count ? val[first+s] : 0.;
        if (j<0 || j>=cols || !std::isfinite(a)) atomicExch(invalid,1);
        ids[i+s*n]=j;
        weights[i+s*n]=a;
    }
}

struct RootRows {
    const int n;
    Buffer<int> ids;
    Buffer<double> values;
    RootRows(hypre_ParCSRMatrix* a,int width,int* invalid):
        n(int(hypre_ParCSRMatrixGlobalNumRows(a))),ids(n*width),values(n*width)
    {
        auto* d=hypre_ParCSRMatrixDiag(a);
        const int cols=int(hypre_ParCSRMatrixGlobalNumCols(a));
        check(n>0 && hypre_CSRMatrixNumRows(d)==n && hypre_CSRMatrixNumCols(d)==cols,
              "expected single-rank coarse matrix");
        store_columns<<<(n+127)/128,128,0,stream()>>>(n,width,cols,hypre_CSRMatrixI(d),hypre_CSRMatrixJ(d),
                    hypre_CSRMatrixData(d),ids.data,values.data,invalid);
        gpu(cudaGetLastError());
    }
};

struct RootKernels {
    CUmodule module=nullptr;
    CUfunction pre,res,restrict_rhs,prolong,post;
    std::unique_ptr<RootRows> a,p,r;
    int calls=0;

    static void driver(CUresult rc)
    {
        if (rc==CUDA_SUCCESS) return;
        const char* message=nullptr;
        cuGetErrorString(rc,&message);
        fail(message ? message : "CUDA driver error in MLIR root kernels");
    }

    RootKernels(const char* file,hypre_ParCSRMatrix* fine,hypre_ParCSRMatrix* prolongation,
                hypre_ParCSRMatrix* restriction)
    {
        driver(cuModuleLoad(&module,file));
        driver(cuModuleGetFunction(&pre,module,"bp3_pre"));
        driver(cuModuleGetFunction(&res,module,"bp3_residual"));
        driver(cuModuleGetFunction(&restrict_rhs,module,"bp3_restrict"));
        driver(cuModuleGetFunction(&prolong,module,"bp3_prolong"));
        driver(cuModuleGetFunction(&post,module,"bp3_post"));
        Buffer<int> bad(1);
        gpu(cudaMemsetAsync(bad.data,0,sizeof(int),stream()));
        a=std::make_unique<RootRows>(fine,27,bad.data);
        p=std::make_unique<RootRows>(prolongation,8,bad.data);
        r=std::make_unique<RootRows>(restriction,27,bad.data);
        int invalid=0;
        gpu(cudaMemcpyAsync(&invalid,bad.data,sizeof(int),cudaMemcpyDeviceToHost,stream()));
        sync();
        check(!invalid,"invalid Q1 matrix or transfer row");
    }
    template<typename... Args>
    static void launch(CUfunction f,int n,Args... args)
    {
        void* params[]={&n,static_cast<void*>(&args)...};
        driver(cuLaunchKernel(f,(n+127)/128,1,1,128,1,1,0,stream(),params,nullptr));
    }
    void down(double* b,double* w,double* x,double* scratch,double* coarse)
    {
        launch(pre,a->n,b,w,x);
        launch(res,a->n,a->ids.data,a->values.data,x,b,scratch);
        launch(restrict_rhs,r->n,r->ids.data,r->values.data,scratch,coarse);
    }
    void up(double* b,double* w,double* x,double* scratch,double* correction)
    {
        // Every post-smoothing row reads neighbours. Keep the prolonged values in scratch
        // until the entire row update has finished.
        launch(prolong,p->n,p->ids.data,p->values.data,correction,x,scratch);
        launch(post,a->n,a->ids.data,a->values.data,scratch,b,w,x);
        ++calls;
    }
    ~RootKernels()
    {
        std::printf("BP3 MLIR root rows=%d coarse=%d calls=%d launches=%d\n",a->n,r->n,calls,5*calls);
        driver(cuModuleUnload(module));
    }
};
#endif

struct RootGeometricLevel {
#ifdef BP3_CONSOLIDATE_CUDA
    std::unique_ptr<RootKernels> kernels;
#endif
    hypre_ParCSRMatrix *fine, *p, *r, *coarse;
    hypre_ParVector *w, *residual, *bc, *xc;
    static hypre_ParVector* vector(int n)
    {
        HYPRE_BigInt range[]={0,n};
        auto* v=hypre_ParVectorCreate(MPI_COMM_SELF,n,range);
        hypre(hypre_ParVectorInitialize_v2(v,location));
        return v;
    }

    RootGeometricLevel(hypre_ParCSRMatrix* a,const std::vector<int>& counts,const std::vector<int>& offsets):fine(a)
    {
        const int n=hypre_ParCSRMatrixGlobalNumRows(a);
        int side=int(std::lround(std::cbrt(double(n)))),cells=side+1,cs=cells/2-1,m=cs*cs*cs;
        check(side*side*side==n && cells>=4 && cells%2==0,"extra root level requires an even cube");
        int dims[3]={0,0,0};
        mpi(MPI_Dims_create(int(counts.size()),3,dims));
        for (int d:dims) check(cells%d==0,"bottom cells do not align with rank grid");
        // These are the same counting copies used by P1Amg. Check every row's
        // neighbors against this numbering before using it to interpolate.
        std::vector<int> logical;
        logical.reserve(n);
        for (int rank=0;rank<int(counts.size());++rank) {
            int xyz[3]={rank/(dims[1]*dims[2]),rank/dims[2]%dims[1],rank%dims[2]};
            int lo[3],hi[3];
            for (int k=0;k<3;++k) {
                lo[k]=xyz[k]*(cells/dims[k]);
                hi[k]=std::min(side,(xyz[k]+1)*(cells/dims[k]));
            }
            check(int(logical.size())==offsets[rank],"root rank offset mismatch");
            for (int x=lo[0];x<hi[0];++x) for (int y=lo[1];y<hi[1];++y) for (int z=lo[2];z<hi[2];++z)
                logical.push_back((x*side+y)*side+z);
            check(int(logical.size())==offsets[rank]+counts[rank],"root rank row count mismatch");
        }
        check(int(logical.size())==n,"incomplete root grid");
        w=vector(n); residual=vector(n); bc=vector(m); xc=vector(m);
        auto* d=hypre_ParCSRMatrixDiag(a);
        auto* diag=hypre_VectorData(hypre_ParVectorLocalVector(w));
        auto* ai=hypre_CSRMatrixI(d); auto* aj=hypre_CSRMatrixJ(d); auto* av=hypre_CSRMatrixData(d);
        Buffer<int> pi(n+1);
        int entries=0;
        double bound=0;
#ifdef BP3_CONSOLIDATE_CUDA
        Buffer<int> coords(n);
        Buffer<double> bounds(n);
        gpu(cudaMemcpyAsync(coords.data,logical.data(),n*sizeof(int),cudaMemcpyHostToDevice,stream()));
        root_rows<<<(n+256)/256,256,0,stream()>>>(n,cells,coords.data,ai,aj,av,diag,bounds.data,pi.data);
        gpu(cudaGetLastError());
        auto policy=thrust::cuda::par.on(stream());
        bound=thrust::reduce(policy,bounds.data,bounds.data+n,0.,thrust::maximum<double>());
        thrust::exclusive_scan(policy,pi.data,pi.data+n+1,pi.data);
        gpu(cudaMemcpyAsync(&entries,pi.data+n,sizeof(int),cudaMemcpyDeviceToHost,stream()));
        sync();
#else
        for (int i=0;i<n;++i) {
            bound=std::max(bound,check_matrix_row(i,n,side,logical.data(),ai,aj,av,diag));
            pi.data[i]=entries;
            entries+=interpolation_row(cells,logical[i],nullptr,nullptr);
        }
        pi.data[n]=entries;
#endif
        check(std::isfinite(bound) && bound>=1,"root matrix fails Q1 graph or diagonal check");
        check(entries==(3*cs)*(3*cs)*(3*cs),"incomplete trilinear interpolation");
        hypre(hypre_ParVectorScale(3*bound/4,w));
        HYPRE_BigInt fi[]={0,n},ci[]={0,m};
        p=hypre_ParCSRMatrixCreate(MPI_COMM_SELF,n,m,fi,ci,0,entries,0);
        hypre(hypre_ParCSRMatrixInitialize_v2(p,location));
        auto* pd=hypre_ParCSRMatrixDiag(p);
        copy(hypre_CSRMatrixI(pd),pi.data,(n+1)*sizeof(int));
        auto* pj=hypre_CSRMatrixJ(pd); auto* pv=hypre_CSRMatrixData(pd);
#ifdef BP3_CONSOLIDATE_CUDA
        root_interpolation<<<(n+255)/256,256,0,stream()>>>(n,cells,coords.data,pi.data,pj,pv);
        gpu(cudaGetLastError());
#else
        for (int i=0;i<n;++i) interpolation_row(cells,logical[i],pj+pi.data[i],pv+pi.data[i]);
#endif
        hypre(hypre_ParCSRMatrixSetNumNonzeros(p));
        hypre(hypre_ParCSRMatrixSetDNumNonzeros(p));
        hypre(hypre_ParCSRMatrixTranspose(p,&r,1));
        auto* ap=hypre_ParCSRMatMat(fine,p);
        check(ap!=nullptr,"root A P failed");
        coarse=hypre_ParCSRMatMat(r,ap);
        check(coarse!=nullptr,"root Galerkin product failed");
        hypre(hypre_CSRMatrixReorder(hypre_ParCSRMatrixDiag(coarse)));
        hypre(hypre_ParCSRMatrixDestroy(ap));
#ifdef BP3_CONSOLIDATE_CUDA
        if (const char* module=std::getenv("BP3_ROOT_PTX"))
            kernels=std::make_unique<RootKernels>(module,fine,p,r);
#endif
        sync();
        std::printf("BP3 extra root level: %d -> %d rows; Jacobi damping %.12g\n",n,m,4/(3*bound));
    }
    void apply(HYPRE_Solver solver,hypre_ParVector* b,hypre_ParVector* x)
    {
#ifdef BP3_CONSOLIDATE_CUDA
        if (kernels) {
            auto data=[](hypre_ParVector* v) { return hypre_VectorData(hypre_ParVectorLocalVector(v)); };
            kernels->down(data(b),data(w),data(x),data(residual),data(bc));
            hypre(hypre_ParVectorSetConstantValues(xc,0));
            hypre(HYPRE_BoomerAMGSolve(solver,(HYPRE_ParCSRMatrix)coarse,(HYPRE_ParVector)bc,(HYPRE_ParVector)xc));
            kernels->up(data(b),data(w),data(x),data(residual),data(xc));
            return;
        }
#endif
        // Caller zeros x. The same damped Jacobi step brackets the coarse correction.
        hypre(hypre_ParVectorElmdivpy(b,w,x));
        hypre(hypre_ParVectorCopy(b,residual));
        hypre(hypre_ParCSRMatrixMatvec(-1,fine,x,1,residual));
        hypre(hypre_ParCSRMatrixMatvec(1,r,residual,0,bc));
        hypre(hypre_ParVectorSetConstantValues(xc,0));
        hypre(HYPRE_BoomerAMGSolve(solver,(HYPRE_ParCSRMatrix)coarse,(HYPRE_ParVector)bc,(HYPRE_ParVector)xc));
        hypre(hypre_ParCSRMatrixMatvec(1,p,xc,1,x));
        hypre(hypre_ParVectorCopy(b,residual));
        hypre(hypre_ParCSRMatrixMatvec(-1,fine,x,1,residual));
        hypre(hypre_ParVectorElmdivpy(residual,w,x));
    }
    ~RootGeometricLevel()
    {
        for (auto* v:{w,residual,bc,xc}) hypre(hypre_ParVectorDestroy(v));
        for (auto* a:{coarse,r,p}) hypre(hypre_ParCSRMatrixDestroy(a));
    }
};
