#pragma once

// Included inside bp3, after its checked memory and MPI helpers.
#ifdef BP3_CONSOLIDATE_CUDA
__global__ void root_permute(int n, const int* order, const double* from, double* to, bool unpack)
{
    const int i = int(blockIdx.x * blockDim.x + threadIdx.x);
    if (i < n) {
        if (unpack) to[order[i]] = from[i];
        else to[i] = from[order[i]];
    }
}
#endif

// Pinned host memory for the inter-group messages when they are staged through the host.
struct Pinned {
    double* data = nullptr;
    explicit Pinned(size_t count)
    {
        if (!count) return;
#ifdef BP3_CONSOLIDATE_CUDA
        gpu(cudaMallocHost(&data, count * sizeof(double)));
#else
        data = new double[count];
#endif
    }
    ~Pinned()
    {
#ifdef BP3_CONSOLIDATE_CUDA
        if (data) cudaFreeHost(data);
#else
        delete[] data;
#endif
    }
    Pinned(const Pinned&) = delete;
    Pinned& operator=(const Pinned&) = delete;
};

class NodeExchange {
    MPI_Comm comm_, node_ = MPI_COMM_NULL;
    int rank_ = 0, size_ = 0, node_rank_ = 0, node_size_ = 0, local_ = 0, rows_ = 0;
    int leader_ = 0, node_rows_ = 0;
    bool permuted_ = false, bound_ = false, host_ = false;
    // Root's own group fills the first root_rows_ of the packed root vectors.
    int root_rows_ = 0;
    std::unique_ptr<Pinned> host_f_, host_u_;
    double* f_ = nullptr;
    double* u_ = nullptr;
    double* root_f_ = nullptr;
    double* root_u_ = nullptr;
    double* group_f_ = nullptr;
    double* group_u_ = nullptr;
    double* packed_f_ = nullptr;
    double* packed_u_ = nullptr;
    std::unique_ptr<Buffer<double>> storage_f_, storage_u_;
    std::unique_ptr<Buffer<int>> order_;
    std::vector<int> counts_, offsets_;
    std::vector<MPI_Request> local_gather_, local_scatter_, global_gather_, global_scatter_;

    static void start(std::vector<MPI_Request>& r)
    { if (!r.empty()) mpi(MPI_Startall(int(r.size()), r.data())); }
    static void wait(std::vector<MPI_Request>& r)
    { if (!r.empty()) mpi(MPI_Waitall(int(r.size()), r.data(), MPI_STATUSES_IGNORE)); }
    static void release(std::vector<MPI_Request>& r)
    { for (auto& request : r) mpi(MPI_Request_free(&request)); r.clear(); }
    static void request(std::vector<MPI_Request>& list, double* p, int n, int peer,
                        int tag, MPI_Comm comm, bool receive)
    {
        if (!n) return;
        check(p != nullptr, "nonempty node exchange has no buffer");
        MPI_Request r;
        if (receive) mpi(MPI_Recv_init(p,n,MPI_DOUBLE,peer,tag,comm,&r));
        else mpi(MPI_Send_init(p,n,MPI_DOUBLE,peer,tag,comm,&r));
        list.push_back(r);
    }
    void permute(bool unpack)
    {
        if (!permuted_) return;
        const auto* from = unpack ? packed_f_ : root_u_;
        auto* to = unpack ? root_f_ : packed_u_;
#ifdef BP3_CONSOLIDATE_CUDA
        root_permute<<<(rows_+127)/128,128,0,stream()>>>(rows_,order_->data,from,to,unpack);
        gpu(cudaGetLastError());
#else
        for (int i=0;i<rows_;++i) {
            if (unpack) to[order_->data[i]]=from[i];
            else to[i]=from[order_->data[i]];
        }
#endif
    }
    void bind(double* f, double* u)
    {
        if (bound_ && f==f_ && u==u_) return;
        // Only the leaf requests depend on the caller's changing Krylov vectors.
        release(local_gather_); release(local_scatter_);
        f_=f; u_=u; bound_=true;
        if (node_rank_==0) {
            for (int peer=1;peer<node_size_;++peer) if (counts_[peer]) {
                request(local_gather_,group_f_+offsets_[peer],counts_[peer],peer,30,node_,true);
                request(local_scatter_,group_u_+offsets_[peer],counts_[peer],peer,31,node_,false);
            }
        } else if (local_) {
            request(local_gather_,f_,local_,0,30,node_,false);
            request(local_scatter_,u_,local_,0,31,node_,true);
        }
    }
public:
    // Without a group, ranks are grouped by physical node. MPI_COMM_SELF makes every rank
    // its own group (one message per rank, as in the direct exchange). Other groupings are
    // for the standalone topology tests. With host staging, only the messages between group
    // leaders and root go through pinned host memory; messages inside a group stay on devices.
    NodeExchange(MPI_Comm comm, int local, int rows, const std::vector<int>& world_counts,
                 const std::vector<int>& world_offsets, double* root_f, double* root_u,
                 MPI_Comm group = MPI_COMM_NULL, bool host = false)
        : comm_(comm), local_(local), rows_(rows), host_(host), root_f_(root_f), root_u_(root_u)
    {
        mpi(MPI_Comm_rank(comm_,&rank_)); mpi(MPI_Comm_size(comm_,&size_));
        if (group==MPI_COMM_NULL)
            mpi(MPI_Comm_split_type(comm_,MPI_COMM_TYPE_SHARED,rank_,MPI_INFO_NULL,&node_));
        else mpi(MPI_Comm_dup(group,&node_));
        mpi(MPI_Comm_rank(node_,&node_rank_)); mpi(MPI_Comm_size(node_,&node_size_));
        leader_=rank_;
        mpi(MPI_Bcast(&leader_,1,MPI_INT,0,node_));
        check((rank_==leader_)==(node_rank_==0),"node leader differs from its communicator");
        if (rank_==0) check(node_rank_==0,"global root must lead its node group");
        if (node_rank_==0) { counts_.resize(node_size_); offsets_.resize(node_size_); }
        mpi(MPI_Gather(&local_,1,MPI_INT,counts_.data(),1,MPI_INT,0,node_));
        if (node_rank_==0) {
            for (int i=0;i<node_size_;++i) {
                check(counts_[i]>=0 && counts_[i]<=rows_-node_rows_,"invalid node row count");
                offsets_[i]=node_rows_; node_rows_+=counts_[i];
            }
        }
        // Only root needs the rank-to-node map; vector data stays on devices.
        std::vector<int> leaders(rank_==0 ? size_ : 0);
        mpi(MPI_Gather(&leader_,1,MPI_INT,leaders.data(),1,MPI_INT,0,comm_));
        std::vector<int> node_counts, node_offsets, order;
        int groups=0, active_remote=0;
        if (rank_==0) {
            check(int(world_counts.size())==size_ && int(world_offsets.size())==size_,"missing root partitions");
            node_counts.resize(size_); node_offsets.resize(size_);
            for (int i=0;i<size_;++i)
                check(leaders[i]>=0 && leaders[i]<=i && leaders[leaders[i]]==leaders[i],"node groups are not rank ordered");
            for (int lead=0;lead<size_;++lead) if (leaders[lead]==lead) {
                ++groups; node_offsets[lead]=int(order.size());
                for (int peer=0;peer<size_;++peer) if (leaders[peer]==lead) {
                    check(world_counts[peer]>=0 && world_offsets[peer]>=0 &&
                          world_counts[peer]<=rows_-world_offsets[peer],"invalid root partition");
                    for (int j=0;j<world_counts[peer];++j) order.push_back(world_offsets[peer]+j);
                    node_counts[lead]+=world_counts[peer];
                }
                if (lead!=0 && node_counts[lead]) ++active_remote;
            }
            check(int(order.size())==rows_,"node mapping does not cover the root vector");
            std::vector<unsigned char> seen(rows_,0);
            for (int i=0;i<rows_;++i) {
                check(!seen[order[i]],"node mapping repeats a row"); seen[order[i]]=1;
                permuted_ = permuted_ || order[i]!=i;
            }
            if (permuted_) {
                order_=std::make_unique<Buffer<int>>(rows_);
#ifdef BP3_CONSOLIDATE_CUDA
                gpu(cudaMemcpyAsync(order_->data,order.data(),rows_*sizeof(int),cudaMemcpyHostToDevice,stream()));
                sync(); // The setup-only host permutation is released below.
#else
                copy(order_->data,order.data(),rows_*sizeof(int));
#endif
                storage_f_=std::make_unique<Buffer<double>>(rows_);
                storage_u_=std::make_unique<Buffer<double>>(rows_);
                packed_f_=storage_f_->data; packed_u_=storage_u_->data;
            } else { packed_f_=root_f_; packed_u_=root_u_; }
            check(packed_f_ && packed_u_,"missing root vectors");
            group_f_=packed_f_; group_u_=packed_u_;
            root_rows_=node_counts[0];
            if (host_) {
                host_f_=std::make_unique<Pinned>(rows_);
                host_u_=std::make_unique<Pinned>(rows_);
            }
            double* gather_to=host_ ? host_f_->data : packed_f_;
            double* scatter_from=host_ ? host_u_->data : packed_u_;
            for (int lead=1;lead<size_;++lead) if (node_counts[lead]) {
                request(global_gather_,gather_to+node_offsets[lead],node_counts[lead],lead,40,comm_,true);
                request(global_scatter_,scatter_from+node_offsets[lead],node_counts[lead],lead,41,comm_,false);
            }
            std::printf("BP3 node exchange: groups=%d remote=%d permutation=%d rows=%d host=%d\n",
                        groups,active_remote,int(permuted_),rows_,int(host_));
        } else if (node_rank_==0) {
            storage_f_=std::make_unique<Buffer<double>>(node_rows_);
            storage_u_=std::make_unique<Buffer<double>>(node_rows_);
            group_f_=storage_f_->data; group_u_=storage_u_->data;
            if (host_) {
                host_f_=std::make_unique<Pinned>(node_rows_);
                host_u_=std::make_unique<Pinned>(node_rows_);
            }
            request(global_gather_,host_ ? host_f_->data : group_f_,node_rows_,0,40,comm_,false);
            request(global_scatter_,host_ ? host_u_->data : group_u_,node_rows_,0,41,comm_,true);
        }
    }
    void gather(double* f, double* u)
    {
        bind(f,u);
        sync(); // MPI must not read unfinished vector producers.
        start(local_gather_);
        if (node_rank_!=0) start(local_scatter_);
        else if (local_) copy(group_f_,f_,local_*sizeof(double));
        wait(local_gather_);
        if (node_rank_==0) {
            // Root consumes its own copy on the same stream; only senders need a wait.
            if (rank_!=0 && host_ && node_rows_) {
                to_host(host_f_->data,group_f_,node_rows_);
                sync();
            } else if (rank_!=0 && local_) sync();
            start(global_gather_);
            if (rank_!=0) start(global_scatter_);
            wait(global_gather_);
            if (rank_==0) {
                // One copy brings every remote group's rows to the device.
                if (host_) to_device(packed_f_+root_rows_,host_f_->data+root_rows_,rows_-root_rows_);
                permute(true);
            }
        }
    }
    void scatter()
    {
        if (node_rank_==0) {
            if (rank_==0) {
                permute(false);
                if (host_) to_host(host_u_->data+root_rows_,packed_u_+root_rows_,rows_-root_rows_);
                sync(); // MPI consumes either the root solution or the packed permutation.
                start(global_scatter_);
            } else {
                wait(global_scatter_);
                if (host_ && node_rows_) {
                    to_device(group_u_,host_u_->data,node_rows_);
                    // MPI reads the group buffer for the other group members.
                    if (!local_scatter_.empty()) sync();
                }
            }
            start(local_scatter_);
            if (local_) copy(u_,group_u_,local_*sizeof(double));
        }
        wait(local_scatter_);
        if (rank_==0) wait(global_scatter_);
    }
    int root_messages() const { return int(global_gather_.size()); }
    int group_messages() const { return int(local_gather_.size()); }
    ~NodeExchange()
    {
        sync();
        release(local_gather_); release(local_scatter_);
        release(global_gather_); release(global_scatter_);
        if (node_!=MPI_COMM_NULL) mpi(MPI_Comm_free(&node_));
    }
    NodeExchange(const NodeExchange&)=delete;
    NodeExchange& operator=(const NodeExchange&)=delete;
};
