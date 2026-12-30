#pragma once
// An independent ledger of GTV energy by 50-packet block. The mask uses the
// dose grid, with z fastest and little-endian bit numbering. The grid size is
// supplied by the caller so native CT dimensions are never hard coded here.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace studio_target {
constexpr double to_microgray=160217.6634;

inline std::vector<unsigned char> read_bytes(char const* name,std::size_t expected) {
    std::ifstream fp(name,std::ios::binary|std::ios::ate);
    if (!fp || fp.tellg()!=static_cast<std::streamoff>(expected))
        throw std::runtime_error("Wrong CT input size");
    std::vector<unsigned char> v(expected);
    fp.seekg(0);
    if (expected && !fp.read(reinterpret_cast<char*>(v.data()),
                             static_cast<std::streamsize>(expected)))
        throw std::runtime_error("Could not read CT input");
    return v;
}

struct Moment {
    double total,mean,m2,rse;
    // 'n' is one-based, the incoming value is the cumulative energy.
#ifdef __CUDACC__
    __host__ __device__
#endif
    void add(double cumulative,int n) {
        double value=cumulative-total;
        total=cumulative;
        double d=value-mean;
        mean+=d/n;
        m2+=d*(value-mean);
        rse=(n>1 && mean>0.) ? ::sqrt(m2/(double(n)*(n-1)))/mean : -1.;
    }
};

// Validate a GTV bitmap for a grid of `voxels` dose cells. Only the first
// `voxels` little-endian bits may be set: unused high bits of the last byte
// must be zero and are not counted. Returns the population (1..voxels-1).
inline std::size_t validate_mask(std::vector<unsigned char> const& bits,std::size_t voxels) {
    std::size_t const bytes=(voxels+7)/8;
    if (bits.size()!=bytes) throw std::runtime_error("Missing GTV bits");
    std::size_t population=0;
    for (std::size_t i=0;i<bytes;++i) {
        unsigned int byte=bits[i];
        if (i+1==bytes && voxels%8) {
            unsigned int const keep=(1u<<(voxels%8))-1u;
            if (byte & ~keep)
                throw std::runtime_error("GTV mask padding bits are not zero");
            byte&=keep;
        }
        population+=static_cast<std::size_t>(__builtin_popcount(byte));
    }
    if (population<1 || population>=voxels)
        throw std::runtime_error("Invalid GTV volume");
    return population;
}

inline void write_blocks(Moment const* data,int blocks,std::size_t count,
                         std::size_t voxels,int engine) {
    if (!data || blocks<2 || count<1 || count>=voxels)
        throw std::runtime_error("Invalid GTV tally size");
    std::ofstream fp;
    fp.exceptions(std::ios::badbit|std::ios::failbit);
    fp.open("gtv-blocks.csv");
    fp<<"block,voxels,cumulative_MeV,rse\n"<<std::setprecision(17);
    Moment ref{};
    for (int i=0;i<blocks;++i) {
        auto const& v=data[i];
        if (!(v.total>=ref.total && std::isfinite(v.total) && std::isfinite(v.rse)
              && v.m2>=0. && (v.rse>=0. || v.rse==-1.)))
            throw std::runtime_error("Invalid GTV history");
        ref.add(v.total,i+1);
        if (std::abs(ref.rse-v.rse)>1.e-10*std::max(1.,std::abs(ref.rse)))
            throw std::runtime_error("GTV moment mismatch");
        fp<<i+1<<','<<count<<','<<v.total<<','<<v.rse<<'\n';
    }
    fp.close();
    std::cout<<"gtv_engine="<<engine<<" gtv_blocks="<<blocks
             <<" gtv_cells="<<count<<" gtv_record_bytes="<<blocks*sizeof(Moment)<<'\n';
}

class Reference {
    // Different Geant4 workers own distinct event rows. Read only after
    // the final BeamOn barrier, in global event number order.
    struct alignas(64) Event { double deposit{}; };
    std::vector<unsigned char> bits_;
    std::vector<Event> events_;
    std::size_t grid_{},voxels_{};
  public:
    // `voxels` is the number of dose voxels (grid.shape.count()).
    void prepare(int events,std::size_t voxels) {
        if (events<100 || events%50!=0)
            throw std::runtime_error("Invalid Geant4 event count for CT");
        bits_=read_bytes("ct-target.bits",(voxels+7)/8);
        grid_=voxels;
        voxels_=validate_mask(bits_,voxels);
        events_.resize(events);
    }
    bool enabled() const { return !bits_.empty(); }
    void add(int event,int index,double deposit) {
        if (index<0 || std::size_t(index)>=grid_)
            throw std::runtime_error("GTV voxel index out of range");
        if (event<0 || std::size_t(event)>=events_.size())
            throw std::runtime_error("GTV event index out of range");
        if ((bits_[std::size_t(index)>>3]>>(index&7))&1) events_[event].deposit+=deposit;
    }
    void write(int done) const {
        if (done<100 || done%50 || done>int(events_.size()))
            throw std::runtime_error("Bad GTV prefix");
        std::vector<Moment> history(done/50);
        Moment running{};
        double sum=0.;
        for (int b=0;b<done/50;++b) {
            double energy=0.;
            for (int j=b*50;j<(b+1)*50;++j) energy+=events_[j].deposit;
            sum+=energy;
            running.add(sum,b+1);
            history[b]=running;
        }
        write_blocks(history.data(),done/50,voxels_,grid_,1);
    }
};
} // namespace studio_target
