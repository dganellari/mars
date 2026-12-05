#define BP3_CONSOLIDATE_TEST
#include "backend/distributed/unstructured/solvers/mars_cellwise_amg_consolidate.cu"
#include <string>

void write_values(double* out, const std::vector<double>& values)
{
    if (values.empty()) return;
#ifdef BP3_CONSOLIDATE_CUDA
    bp3::gpu(cudaMemcpyAsync(out,values.data(),values.size()*sizeof(double),cudaMemcpyHostToDevice,bp3::stream()));
    bp3::sync();
#else
    bp3::copy(out,values.data(),values.size()*sizeof(double));
#endif
}
std::vector<double> read_values(const double* in, int n)
{
    std::vector<double> values(n);
    if (!n) return values;
#ifdef BP3_CONSOLIDATE_CUDA
    bp3::gpu(cudaMemcpyAsync(values.data(),in,n*sizeof(double),cudaMemcpyDeviceToHost,bp3::stream()));
    bp3::sync();
#else
    bp3::copy(values.data(),in,n*sizeof(double));
#endif
    return values;
}

int main(int argc,char** argv)
{
    MPI_Init(&argc,&argv);
    int world_rank=0,size=0;MPI_Comm_rank(MPI_COMM_WORLD,&world_rank);MPI_Comm_size(MPI_COMM_WORLD,&size);
#ifdef BP3_CONSOLIDATE_CUDA
    MPI_Comm local;bp3::mpi(MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,world_rank,MPI_INFO_NULL,&local));
    int local_rank=0,devices=0;bp3::mpi(MPI_Comm_rank(local,&local_rank));
    bp3::gpu(cudaGetDeviceCount(&devices));bp3::check(devices>0,"test has no GPU");
    bp3::gpu(cudaSetDevice(devices==1 ? 0 : local_rank%devices));bp3::mpi(MPI_Comm_free(&local));
#endif
    bp3::hypre(HYPRE_Initialize());
    int cases=0;
    for (int reverse=0;reverse<2;++reverse) {
        MPI_Comm comm;bp3::mpi(MPI_Comm_split(MPI_COMM_WORLD,0,reverse ? size-1-world_rank : world_rank,&comm));
        int rank=0;bp3::mpi(MPI_Comm_rank(comm,&rank));
        // Topology 3 gives every rank its own group, the production host mode.
        for (int host=0;host<2;++host)
        for (int topology=0;topology<4;++topology) for (int partition=0;partition<4;++partition) {
            const int rows=511;
            int active=size,slot=rank;
            if (partition==1 && size>1) {active=size-1;slot=rank-1;}
            if (partition==2) active=1;
            if (partition==3) {active=1;slot=rank-(size-1);}
            const int first=slot<0 ? 0 : (slot>=active ? rows : rows*slot/active);
            const int end=slot<0 ? 0 : (slot>=active ? rows : rows*(slot+1)/active);
            const int count=end-first;
            std::vector<int> counts(rank==0 ? size : 0),offsets(rank==0 ? size : 0);
            bp3::mpi(MPI_Gather(&count,1,MPI_INT,counts.data(),1,MPI_INT,0,comm));
            bp3::mpi(MPI_Gather(&first,1,MPI_INT,offsets.data(),1,MPI_INT,0,comm));
            MPI_Comm group=MPI_COMM_NULL;
            if (topology==1 || topology==2) bp3::mpi(MPI_Comm_split(comm,topology==1 ? rank/2 : rank%2,rank,&group));
            if (topology==3) group=MPI_COMM_SELF;
            {
                bp3::Buffer<double> f0(count),f1(count),u0(count),u1(count);
                bp3::Buffer<double> root_f(rank==0 ? rows : 0),root_u(rank==0 ? rows : 0);
                bp3::NodeExchange exchange(comm,count,rows,counts,offsets,root_f.data,root_u.data,group,host==1);
                for (int repeat=0;repeat<6;++repeat) {
                    auto* f=repeat%2 ? f1.data : f0.data;
                    auto* u=repeat==5 ? f : (repeat%3 ? u1.data : u0.data);
                    std::vector<double> input(count);
                    for (int i=0;i<count;++i) input[i]=first+i+1024*repeat;
                    write_values(f,input);
                    exchange.gather(f,u);
                    if (rank==0) {
                        auto gathered=read_values(root_f.data,rows);
                        for (int i=0;i<rows;++i) {
                            bp3::check(gathered[i]==i+1024*repeat,"node gather changed global row order");
                            gathered[i]=3*gathered[i]-2;
                        }
                        write_values(root_u.data,gathered);
                    }
                    exchange.scatter();bp3::sync();
                    auto result=read_values(u,count);
                    for (int i=0;i<count;++i) bp3::check(result[i]==3*input[i]-2,"node scatter changed a correction");
                }
            }
            if (group!=MPI_COMM_NULL && group!=MPI_COMM_SELF) bp3::mpi(MPI_Comm_free(&group));
            ++cases;
        }
        bp3::mpi(MPI_Comm_free(&comm));
    }
    if (world_rank==0) std::printf("PASS node exchange ranks=%d cases=%d applications=%d\n",size,cases,6*cases);
    bp3::hypre(HYPRE_Finalize());MPI_Finalize();return 0;
}
