// Read the dose grid only after each complete 50-packet batch. No per-step
// atomics, host polling or trajectory changes are needed for individual sites.
#include "RunLimits.hh"
#include "SitePrecision.hh"
#include <cuda_runtime.h>
#include <math_constants.h>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace lattice_sites {
static_assert(sizeof(Range)==12 && sizeof(int)==4 && sizeof(Reading)==32,
              "Unexpected site table ABI");
namespace {
void check(cudaError_t code) {
  if(code!=cudaSuccess)
    throw std::runtime_error(std::string("Site precision: ")+cudaGetErrorString(code));
}
constexpr int threads=128;

__global__ void measure_sites(int const* event,double const* volume,unsigned char const* region,
                              Range const* ranges,int const* indices,int count,Reading* out) {
  int site=int(blockIdx.x);
  int id=int(threadIdx.x);
  int b=*event;
  auto r=ranges[site];
  double energy=0.;
  for(int i=r.begin+id;i<r.end;i+=threads) {
    int voxel=indices[i];
    double x=volume[voxel];
    // A within-target midpoint is an independent read-only mask. Its
    // voxels can be background, either shell, or another target's core.
    auto tag=region[voxel];
    bool ok=r.region==4 ? tag<=3 : tag==r.region;
    energy=ok && x>=0. && isfinite(x)
               ? __dadd_rn(energy,x) : CUDART_NAN;
  }
  __shared__ double a[threads];
  a[id]=energy;
  __syncthreads();
  for(int stride=threads/2;stride;stride/=2) {
    if(id<stride) a[id]=__dadd_rn(a[id],a[id+stride]);
    __syncthreads();
  }
  if(id) return;
  int index=b*count+site;
  Reading prior=b ? out[index-count] : Reading{};
  // The reduction tree is fixed. All voxels and all increments are nonnegative.
  double x=__dsub_rn(a[0],prior.cumulative);
  double delta=__dsub_rn(x,prior.mean);
  double mean=__dadd_rn(prior.mean,__ddiv_rn(delta,double(b+1)));
  double m2=__dadd_rn(prior.m2,__dmul_rn(delta,__dsub_rn(x,mean)));
  double rse=-1.; // Undefined for one batch or zero average, always fails a target.
  if(b>0 && mean>0.)
    rse=__ddiv_rn(__dsqrt_rn(__ddiv_rn(m2>0. ? m2 : 0.,double(b*(b+1)))),mean);
  if(!(x>=0. && isfinite(x) && mean>=0. && isfinite(mean) &&
       m2>=0. && isfinite(m2) && isfinite(rse) && prior.rse>=-1.))
    rse=-2.;
  out[index]=Reading{a[0],mean,m2,rse};
}

// The group operation is confined to one warp at the end of each batch.
// It reads the original estimates without changing any particle or grid.
__global__ void measure_groups(int const* event,Reading const* raw,int site_count,
                               Orbit const* groups,int count,Reading* out) {
  int j=int(threadIdx.x);
  if(j>=count) return;
  int b=*event;
  int pos=b*count+j;
  auto prior=b ? out[pos-count] : Reading{};
  out[pos]=estimate_orbit(groups[j],raw+b*site_count,prior,b);
}

// assess() has written the regional streak using the previous JOINT streak.
// In this same stream, a failed individual-site test resets the new streak
// before the outer WHILE reads it. A zero goal requests observation only.
__global__ void gate(int const* event,int count,int goal,Reading const* records,Checkpoint* history,
                     int ordinary,int mid_goal) {
  int n=*event+1;
  if(n<12 || n%2) return;
  auto& h=history[n/2-6];
  double limit=__ddiv_rn(double(goal),10000.);
  double mid_limit=__ddiv_rn(double(mid_goal),10000.);
  for(int j=0;j<count;++j) {
    if(j<ordinary ? !goal : mid_goal<=0) continue;
    double r=records[(n-1)*count+j].rse;
    if(!(r>=-1. && isfinite(r))) h.blocks=-3;
    if(!(r>=0. && r<=(j<ordinary ? limit : mid_limit))) h.streak=0;
  }
}
} // namespace

Monitor::~Monitor() noexcept {
  if(groups_device_) cudaFree(groups_device_);
  if(orbit_records_) cudaFree(orbit_records_);
  if(orbit_host_) cudaFreeHost(orbit_host_);
  if(records_) cudaFree(records_);
  if(ranges_) cudaFree(ranges_);
  if(indices_) cudaFree(indices_);
  if(host_) cudaFreeHost(host_);
}

void Monitor::prepare(Grid const& grid,CUstream_st* stream) {
  if(!stream || !grid.energy || !grid.regions || grid.batch_count<1 || grid.batch_count>lattice_limits::max_blocks ||
     grid_ || grid.site_bp<0 || grid.site_bp>1000 || grid.orbit_bp < -1 ||
     grid.orbit_bp>1000 || (grid.orbit_bp>=0 && grid.site_bp!=0))
    throw std::runtime_error("Invalid CUDA site monitor");
  grid_=&grid;
  layout_=make(grid.shape,grid.lattice,grid.point_set);
  ordinary_=int(layout_.ranges.size());
  if(grid.mid_bp < -1 || grid.mid_bp>1000) throw std::runtime_error("Invalid midpoint goal");
  if(grid.mid_bp>=0) {
    if(!grid.point_set || grid.orbit_bp>=0)
      throw std::runtime_error("Invalid GPU midpoint geometry");
    edges_=append_midpoints(layout_,*grid.point_set,grid.shape);
  }
  count_=int(layout_.ranges.size());
  capacity_=grid.batch_count;
  size_=sizeof(Reading)*count_*capacity_;
  std::size_t masks=sizeof(int)*layout_.indices.size(),ranges=sizeof(Range)*count_;
  check(cudaMalloc(&ranges_,ranges));
  check(cudaMalloc(&indices_,masks));
  check(cudaMalloc(&records_,size_));
  check(cudaMallocHost(&host_,size_));
  check(cudaMemcpyAsync(ranges_,layout_.ranges.data(),ranges,cudaMemcpyHostToDevice,stream));
  check(cudaMemcpyAsync(indices_,layout_.indices.data(),masks,cudaMemcpyHostToDevice,stream));
  check(cudaMemsetAsync(records_,0,size_,stream));
  if(grid.orbit_bp>=0) {
    groups_=orbits(grid.lattice,layout_);
    orbit_bytes_=sizeof(Reading)*groups_.size()*capacity_;
    auto bytes=sizeof(Orbit)*groups_.size();
    check(cudaMalloc(&groups_device_,bytes));
    check(cudaMalloc(&orbit_records_,orbit_bytes_));
    check(cudaMallocHost(&orbit_host_,orbit_bytes_));
    check(cudaMemcpyAsync(groups_device_,groups_.data(),bytes,cudaMemcpyHostToDevice,stream));
    check(cudaMemsetAsync(orbit_records_,0,orbit_bytes_,stream));
  }
}

void Monitor::capture(CUstream_st* stream,int const* event,Checkpoint* checkpoints) {
  if(!stream || !event || !grid_ || ((grid_->site_bp>0 || grid_->orbit_bp>0 || grid_->mid_bp>0) && !checkpoints))
    throw std::runtime_error("Invalid site checkpoint capture");
  measure_sites<<<count_,threads,0,stream>>>(event,grid_->energy,grid_->regions,ranges_,indices_,
                                             count_,records_);
  check(cudaPeekAtLastError());
  if(grid_->orbit_bp>=0) {
    auto n=int(groups_.size());
    measure_groups<<<1,32,0,stream>>>(event,records_,count_,groups_device_,n,orbit_records_);
    check(cudaPeekAtLastError());
    if(grid_->orbit_bp>0) {
      gate<<<1,1,0,stream>>>(event,n,grid_->orbit_bp,orbit_records_,checkpoints,n,-1);
      check(cudaPeekAtLastError());
    }
  } else if(grid_->site_bp>0 || grid_->mid_bp>0) {
    gate<<<1,1,0,stream>>>(event,count_,grid_->site_bp,records_,checkpoints,ordinary_,grid_->mid_bp);
    check(cudaPeekAtLastError());
  }
}

void Monitor::transfer(CUstream_st* stream) {
  check(cudaMemcpyAsync(host_,records_,size_,cudaMemcpyDeviceToHost,stream));
  if(orbit_host_)
    check(cudaMemcpyAsync(orbit_host_,orbit_records_,orbit_bytes_,cudaMemcpyDeviceToHost,stream));
}

void Monitor::write(int done) const {
  if(!grid_ || done<1 || done>capacity_) throw std::runtime_error("Invalid site report size");
  std::ofstream fp;
  fp.exceptions(std::ios::badbit|std::ios::failbit);
  fp.open("site-blocks.csv");
  fp<<"block,site,region,voxels,cumulative_MeV,rse\n"<<std::setprecision(17);
  for(int b=0;b<capacity_;++b) for(int j=0;j<ordinary_;++j) {
    auto const& r=layout_.ranges[j];
    auto const& v=host_[b*count_+j];
    if(b>=done) {
      if(v.cumulative || v.mean || v.m2 || v.rse)
        throw std::runtime_error("Unexpected site record after stopping");
    } else {
      if(!(v.rse>=-1. && std::isfinite(v.rse) && v.cumulative>=0. && std::isfinite(v.cumulative)))
        throw std::runtime_error("Invalid site tally or disagreement with region map");
      fp<<b+1<<','<<j+1<<','<<r.region<<','<<r.end-r.begin<<','<<v.cumulative<<','<<v.rse<<'\n';
    }
  }
  fp.close();
  fp.open("site-control.csv");
  fp<<"sites,planned,completed,site_bp,mask_bytes,report_bytes\n"
    <<ordinary_<<','<<capacity_<<','<<done<<','<<grid_->site_bp<<','
    <<sizeof(Range)*ordinary_+sizeof(int)*layout_.ranges[ordinary_-1].end<<','
    <<sizeof(Reading)*capacity_*ordinary_<<'\n';
  fp.close();
  if(grid_->mid_bp>=0)
    write_midpoints(edges_,layout_.ranges,host_,done,capacity_,grid_->mid_bp,true);
  if(orbit_host_)
    write_orbits(groups_,orbit_host_,done,capacity_,grid_->orbit_bp,true);
}
} // namespace lattice_sites
