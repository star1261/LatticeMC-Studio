#include "RunLimits.hh"
#include "VoxelPrecision.hh"
#include <cuda_runtime.h>
#include <math_constants.h>
#include <fstream>
#include <stdexcept>
#include <string>

namespace lattice_precision {
namespace {
constexpr int threads=256;
void checked(cudaError_t error) {
  if(error!=cudaSuccess)
    throw std::runtime_error(std::string("Voxel precision: ")+cudaGetErrorString(error));
}

// The previous block mean is the previous accumulated voxel energy / b.
// Adding a new batch x increases M2 by b/(b+1) times (x - old mean)^2.
__global__ void update_voxels(int const* event,int count,int capacity,
                              double const* dose,double* previous,double* m2) {
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=count) return;
  int b=*event;
  double total=dose[i];
  double old=b ? previous[i] : 0.;
  double v=0.;
  if(b>0) {
    double x=total-old;
    double delta=x-old/double(b);
    v=m2[i]+delta*delta*(double(b)/double(b+1));
  }
  if(!(b>=0 && b<capacity && total>=old && old>=0. && isfinite(total) &&
       v>=0. && isfinite(v))) v=CUDART_NAN;
  previous[i]=total;
  m2[i]=v;
}

__global__ void finish_voxels(int const* done,int count,int capacity,
                              double const* total,double const* m2,float* result) {
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=count) return;
  int n=*done;
  double y=total[i], v=m2[i];
  float r=-2.f; // Corruption sentinel, rejected before publishing the file.
  if(n>=2 && n<=capacity && v>=0. && isfinite(v) && isfinite(y)) {
    if(!y && !v) r=-1.f;
    if(y>0.) {
      double value=sqrt(v*(double(n)/double(n-1)))/y;
      // Nonnegative samples have SE/mean <= 1, up to rounding.
      if(value>=0. && value<=1.+1.e-12) r=__double2float_rn(value);
    }
  }
  result[i]=r;
}
} // namespace

VoxelMonitor::~VoxelMonitor() noexcept {
  if(previous_) cudaFree(previous_);
  if(m2_) cudaFree(m2_);
  if(map_) cudaFree(map_);
  if(host_) cudaFreeHost(host_);
}

void VoxelMonitor::prepare(Grid const& g) {
  if(grid_ || !g.energy || (g.bins!=120 && g.bins!=300) || g.batch_count<2 || g.batch_count>lattice_limits::max_blocks)
    throw std::runtime_error("Bad voxel precision configuration");
  grid_=&g;
  size_=g.bins*g.bins*g.bins;
  checked(cudaMalloc(&previous_,sizeof(double)*size_));
  checked(cudaMalloc(&m2_,sizeof(double)*size_));
  checked(cudaMalloc(&map_,sizeof(float)*size_));
  checked(cudaMallocHost(&host_,sizeof(float)*size_));
}

void VoxelMonitor::capture(CUstream_st* stream,int const* cursor) {
  if(!grid_ || !stream || !cursor) throw std::runtime_error("Bad voxel accumulation");
  update_voxels<<<(size_+threads-1)/threads,threads,0,stream>>>(
      cursor,size_,grid_->batch_count,grid_->energy,previous_,m2_);
  checked(cudaPeekAtLastError());
}

void VoxelMonitor::finish(CUstream_st* stream,int const* completed) {
  if(!grid_ || !stream || !completed) throw std::runtime_error("Bad voxel finalization");
  finish_voxels<<<(size_+threads-1)/threads,threads,0,stream>>>(
      completed,size_,grid_->batch_count,previous_,m2_,map_);
  checked(cudaPeekAtLastError());
}

void VoxelMonitor::transfer(CUstream_st* stream) {
  checked(cudaMemcpyAsync(host_,map_,sizeof(float)*size_,cudaMemcpyDeviceToHost,stream));
}

void VoxelMonitor::write(int done) const {
  static_assert(sizeof(float)==4 && sizeof(double)==8,"Unexpected floating point sizes");
  if(!grid_ || done<2 || done>grid_->batch_count)
    throw std::runtime_error("Invalid final voxel tally");
  int empty=0,under5=0,under10=0,under20=0;
  for(int i=0;i<size_;++i) {
    float v=host_[i];
    if(v==-1.f) {++empty;continue;}
    if(!(v>=0.f && v<=1.f)) throw std::runtime_error("Invalid voxel uncertainty");
    under5+=v<=.05f;
    under10+=v<=.1f;
    under20+=v<=.2f;
  }
  std::ofstream fp;
  fp.exceptions(std::ios::badbit|std::ios::failbit);
  fp.open("voxel-rse.f32",std::ios::binary);
  fp.write(reinterpret_cast<char const*>(host_),sizeof(float)*size_);
  fp.close();
  fp.open("voxel-control.csv");
  fp<<"bins,blocks,voxels,undefined,le5,le10,le20,device_bytes,report_bytes\n"
    <<grid_->bins<<','<<done<<','<<size_<<','<<empty<<','<<under5<<','<<under10
    <<','<<under20<<','<<size_*(sizeof(double)*2+sizeof(float))<<','<<size_*sizeof(float)<<'\n';
  fp.close();
}
} // namespace lattice_precision
