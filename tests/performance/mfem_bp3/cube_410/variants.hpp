#pragma once
#include <array>
#include <map>
#include <string>

namespace sensitivity {
using namespace mfem;

// The degree-two Chebyshev correction is a D^-1 r + b D^-1 A D^-1 r.
// Use MFEM's power estimator and device vector operations for both intervals.
class Polynomial : public Solver {
    const Operator& A;
    Vector inverse;
    mutable Vector z, w;
    double a, b;
public:
    Polynomial(const Operator& op, const Vector& d, const Array<int>& ess, MPI_Comm comm, const std::string& interval)
        : Solver(d.Size()), A(op), inverse(d.Size()), z(d.Size()), w(d.Size()) {
        OperatorJacobiSmoother jacobi(d,ess,1.0);
        ProductOperator scaled(&jacobi, &A, false, false);
        Vector ev(A.Width());
        PowerMethod power(comm);
        const bool wide=interval!="control";
        const double lambda=power.EstimateLargestEigenvalue(scaled,ev,interval=="wide" ? 30 : 10,1.e-8,12345);
        MFEM_VERIFY(lambda>0 && std::isfinite(lambda),"Invalid power estimate");
        const double upper=(wide ? 1.1 : 1.2)*lambda;
        const double lower=wide ? upper/15. : 0.3*lambda;
        const double theta=(upper+lower)*0.5, delta=(upper-lower)*0.5;
        const double denom=2*theta*theta-delta*delta;
        a=4*theta/denom;
        b=-2/denom;
        inverse.UseDevice(true);
        z.UseDevice(true);
        w.UseDevice(true);
        inverse=d;
        inverse.SetSubVector(ess,1.);
        inverse.Reciprocal();
    }
    void Mult(const Vector& x, Vector& y) const override {
        MFEM_VERIFY(!iterative_mode,"Expected a correction");
        z=x;
        z*=inverse;
        A.Mult(z,w);
        w*=inverse;
        y.UseDevice(true);
        add(a,z,b,w,y);
    }
    void MultTranspose(const Vector& x, Vector& y) const override { Mult(x,y); }
    void SetOperator(const Operator&) override { MFEM_ABORT("Fixed operator"); }
};

using Point=std::array<int,3>;
inline Point point(ParMesh& mesh,int i,int cells) {
    Point xyz;
    for (int d=0;d<3;++d) {
        double v=cells*mesh.GetVertex(i)[d];
        xyz[d]=int(std::round(v));
        MFEM_VERIFY(std::abs(xyz[d]-v)<1.e-8,"Expected the undeformed Cartesian grid");
    }
    return xyz;
}
inline int dof(ParFiniteElementSpace& space,int v) {
    Array<int> index;
    space.GetVertexDofs(v,index);
    MFEM_VERIFY(index.Size()==1 && index[0]>=0,"Expected scalar Q1 vertices");
    return index[0];
}
inline void check_transfer(ParFiniteElementSpace& low, ParFiniteElementSpace& high,
                           HypreParMatrix& P, int cells) {
    auto values=[](ParFiniteElementSpace& space,int n,int seed,Vector& v) {
        auto& m=*space.GetParMesh();
        auto* ptr=v.HostWrite();
        int count=0;
        for(int i=0;i<m.GetNV();++i) {
            const int row=space.GetLocalTDofNumber(dof(space,i));
            if(row<0)continue;
            auto x=point(m,i,n);
            double val=1;
            for(int d=0;d<3;++d)if(seed&(1<<d))val*=double(x[d])/n;
            ptr[row]=val;
            ++count;
        }
        MFEM_VERIFY(count==space.GetTrueVSize(),"Missing true vertices");
    };
    Vector x(P.Width()),y(P.Height()),u(P.Height()),v(P.Width());
    for(auto* vec : {&x,&y,&u,&v})vec->UseDevice(true);
    double err=0;
    for(int m=0;m<8;++m) {
        values(low,cells,m,x);
        values(high,cells*2,m,y);
        P.Mult(x,u);
        u-=y;
        err=std::max(err,u.Normlinf());
    }
    MPI_Comm comm=low.GetComm();
    x.Randomize(973+Mpi::WorldRank());
    y.Randomize(231+Mpi::WorldRank());
    P.Mult(x,u);
    P.MultTranspose(y,v);
    const double a=InnerProduct(comm,y,u),b=InnerProduct(comm,x,v);
    MPI_Allreduce(MPI_IN_PLACE,&err,1,MPI_DOUBLE,MPI_MAX,comm);
    const double defect=std::abs(a-b)/std::max(1.,std::abs(a));
    MFEM_VERIFY(err<1.e-12 && defect<1.e-12,"Trilinear or transpose test failed");
    if (Mpi::WorldRank()==0)printf("Q1 test: interpolation %.5g transpose %.5g PASS\n",err,defect);
}

// When two x-neighbours share an odd number of parent cells, only their
// parent vertices need exchanging. The finer mesh keeps its equal boxes.
inline void add_split_level(ParFiniteElementSpaceHierarchy& spaces, int cells, int* dims, bool verify) {
    auto& low=spaces.GetFinestFESpace();
    auto& parent=*low.GetParMesh();
    auto comm=low.GetComm();
    auto child=[&]() {
        Mesh serial=Mesh::MakeCartesian3D(2*cells,2*cells,2*cells,Element::HEXAHEDRON,1.,1.,1.,false);
        std::unique_ptr<int[]> part(serial.CartesianPartitioning(dims));
        return std::make_unique<ParMesh>(comm,serial,part.get());
    }();
    auto high=std::make_unique<ParFiniteElementSpace>(child.get(),low.FEColl());
    std::vector<long long> ids;
    for(int i=0;i<parent.GetNV();++i) {
        auto x=point(parent,i,cells);
        ids.insert(ids.end(),{x[0],x[1],x[2],low.GetGlobalTDofNumber(dof(low,i))});
    }
    int count=int(ids.size()), other=0;
    const int peer=Mpi::WorldRank()^1;
    MFEM_VERIFY(MPI_Sendrecv(&count,1,MPI_INT,peer,81,&other,1,MPI_INT,peer,81,comm,MPI_STATUS_IGNORE)==MPI_SUCCESS,"Q1 peer sizes");
    ids.resize(count+other);
    MFEM_VERIFY(MPI_Sendrecv(ids.data(),count,MPI_LONG_LONG_INT,peer,82,ids.data()+count,other,MPI_LONG_LONG_INT,peer,82,comm,MPI_STATUS_IGNORE)==MPI_SUCCESS,"Q1 peer vertices");
    std::map<Point,HYPRE_BigInt> col;
    for(size_t i=0;i<ids.size();i+=4) {
        Point p={int(ids[i]),int(ids[i+1]),int(ids[i+2])};
        auto entry=col.emplace(p,ids[i+3]);
        MFEM_VERIFY(entry.first->second==ids[i+3],"Inconsistent shared true DoF");
    }
    const int rows=high->GetTrueVSize();
    std::vector<int> vertex(rows,-1);
    for(int i=0;i<child->GetNV();++i) {
        const int row=high->GetLocalTDofNumber(dof(*high,i));
        if(row>=0)vertex.at(row)=i;
    }
    std::vector<int> offsets(1,0);
    std::vector<HYPRE_BigInt> columns;
    std::vector<double> weights;
    for(int v:vertex) {
        MFEM_VERIFY(v>=0,"Missing fine vertex");
        auto p=point(*child,v,2*cells);
        const int nx=1+p[0]%2, ny=1+p[1]%2, nz=1+p[2]%2;
        for(int z=0;z<nz;z++)for(int y=0;y<ny;y++)for(int x=0;x<nx;x++) {
            Point q={p[0]/2+x,p[1]/2+y,p[2]/2+z};
            auto it=col.find(q);
            MFEM_VERIFY(it!=col.end(),"Missing parent column");
            columns.push_back(it->second);
            weights.push_back(1./(nx*ny*nz));
        }
        offsets.push_back(int(columns.size()));
    }
    auto P=std::make_unique<HypreParMatrix>(comm,rows,high->GlobalTrueVSize(),low.GlobalTrueVSize(),
        offsets.data(),columns.data(),weights.data(),high->GetTrueDofOffsets(),low.GetTrueDofOffsets());
    if(verify)check_transfer(low,*high,*P,cells);
    spaces.AddLevel(child.get(),high.get(),P.get(),true,true,true);
    child.release(); high.release(); P.release();
}
}
