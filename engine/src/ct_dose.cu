#include "CtDose.hh"
#include "StudioMedia.hh"
#include "Score.hh"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cuda_runtime.h>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <string>

namespace studio_target {
namespace {
constexpr int lanes=256, groups=1024, media=5;
__device__ __constant__ double rho[studio::media];
static_assert(studio::media<=lanes);

// The retained 3 mm and 6 mm material regression path maps onto the fixed
// 300 mm, 1 mm dose cube. Native CT grids never use these constants.
constexpr int legacy_bins=300;
constexpr int legacy_cells=legacy_bins*legacy_bins*legacy_bins;

void checked(cudaError_t rc) {
    if (rc!=cudaSuccess)
        throw std::runtime_error(std::string("CT dose: ")+cudaGetErrorString(rc));
}

__device__ double reduce_block(double value,double* scratch) {
    int tid=threadIdx.x;
    scratch[tid]=value;
    __syncthreads();
    for (int stride=lanes/2;stride;stride/=2) {
        if (tid<stride) scratch[tid]+=scratch[tid+stride];
        __syncthreads();
    }
    double result=scratch[0];
    __syncthreads();
    return result;
}

// The transport graph calls these two kernels after the last energy
// deposit of each completed batch. No polling, host copy or early stop
// depends on the GTV statistics. `cells` is the dose grid size and `bytes`
// its bitmap size ceil(cells/8); bits past `cells` are ignored here as well.
__global__ void sum_target(double const* energy,unsigned char const* mask,double* partial,
                           std::size_t cells,std::size_t bytes) {
    std::size_t const start=std::size_t(blockIdx.x)*lanes+threadIdx.x;
    double e=0.;
    for (std::size_t j=start;j<bytes;j+=std::size_t(lanes)*groups) {
        unsigned int bits=mask[j];
        while (bits) {
            int k=__ffs(bits)-1;
            std::size_t const index=j*8+std::size_t(k);
            if (index<cells) e+=energy[index];
            bits&=bits-1;
        }
    }
    __shared__ double work[lanes];
    auto total=reduce_block(e,work);
    if (!threadIdx.x) partial[blockIdx.x]=total;
}

__global__ void update_moment(double const* partial,Moment* out,int const* event) {
    double e=0.;
    for (int j=threadIdx.x;j<groups;j+=lanes) e+=partial[j];
    __shared__ double work[lanes];
    double total=reduce_block(e,work);
    if (!threadIdx.x) {
        int b=*event;
        Moment item=b ? out[b-1] : Moment{};
        item.add(total,b+1);
        out[b]=item;
    }
}

// Legacy 3 mm / 6 mm material grid on the fixed 300 mm, 1 mm dose cube.
// Each dose voxel has volume 1 mm^3. The arithmetic is retained unchanged
// so historical 3/6 mm outputs remain bit-identical.
template<int pitch>
__global__ void convert(double const* energy, unsigned char const* mat,float* dose,
                        int primaries_per_block,int const* done,double* partial) {
    constexpr int n=legacy_bins/pitch;
    double subtotal[media]={};
    if (*done<=0) return;
    double factor=to_microgray/(double(primaries_per_block)*double(*done));
    for (int i=blockIdx.x*lanes+threadIdx.x;i<legacy_cells;i+=lanes*groups) {
        int x=i/(legacy_bins*legacy_bins),y=i/legacy_bins%legacy_bins,z=i%legacy_bins;
        unsigned int m=mat[((x/pitch)*n+(y/pitch))*n+(z/pitch)];
        double e=energy[i];
        dose[i]=static_cast<float>(e*factor/rho[m]);
        #pragma unroll
        for (int a=0;a<media;++a)
            if (m==unsigned(a)) subtotal[a]+=e;
    }
    __shared__ double work[lanes];
    #pragma unroll
    for (int a=0;a<media;++a) {
        double total=reduce_block(subtotal[a],work);
        if (!threadIdx.x) partial[a*groups+blockIdx.x]=total;
    }
}

// Native CT (and the retained legacy 1 mm option): material and dose share
// one grid, so material voxel i is dose voxel i of volume `volume` mm^3.
// factor = to_microgray / (primaries_per_block * done * volume); the V=1
// case is arithmetically identical to the historical 1 mm cube formula.
__global__ void convert_native(double const* energy, unsigned char const* mat,float* dose,
                               std::size_t cells,int primaries_per_block,int const* done,
                               double volume,double* partial) {
    double subtotal[media]={};
    if (*done<=0) return;
    double factor=to_microgray/(double(primaries_per_block)*double(*done)*volume);
    for (std::size_t i=std::size_t(blockIdx.x)*lanes+threadIdx.x;i<cells;
         i+=std::size_t(lanes)*groups) {
        unsigned int m=mat[i];
        double e=energy[i];
        dose[i]=static_cast<float>(e*factor/rho[m]);
        #pragma unroll
        for (int a=0;a<media;++a)
            if (m==unsigned(a)) subtotal[a]+=e;
    }
    __shared__ double work[lanes];
    #pragma unroll
    for (int a=0;a<media;++a) {
        double total=reduce_block(subtotal[a],work);
        if (!threadIdx.x) partial[a*groups+blockIdx.x]=total;
    }
}

// A calibrated scan may have 256 media. Keep one bin per block and
// medium rather than hundreds of per-thread accumulators. Record the raw
// energy for each actual medium, retaining the voxel's exact mass in dose.
__global__ void convert_indexed(double const* energy,unsigned char const* mat,float* dose,
                                std::size_t cells,int primaries_per_block,int const* done,
                                double volume,unsigned count,double* partial) {
    if (*done<=0) return;
    __shared__ double bins[studio::media];
    if (threadIdx.x<count) bins[threadIdx.x]=0.;
    __syncthreads();
    double const factor=to_microgray/(double(primaries_per_block)*double(*done)*volume);
    for (std::size_t i=std::size_t(blockIdx.x)*lanes+threadIdx.x;i<cells;
         i+=std::size_t(lanes)*groups) {
        auto const m=mat[i];
        auto const e=energy[i];
        dose[i]=static_cast<float>(e*factor/rho[m]);
        if (e!=0.) atomicAdd(bins+m,e);
    }
    __syncthreads();
    if (threadIdx.x<count) partial[threadIdx.x*groups+blockIdx.x]=bins[threadIdx.x];
}

__global__ void sum_media(double const* values,double* totals) {
    double e=0.;
    for (int i=threadIdx.x;i<groups;i+=lanes)
        e+=values[blockIdx.x*groups+i];
    __shared__ double work[lanes];
    double total=reduce_block(e,work);
    if (!threadIdx.x) totals[blockIdx.x]=total;
}
} // namespace

Device::~Device() noexcept {
    if (bits_) cudaFree(bits_);
    if (materials_) cudaFree(materials_);
    if (partial_) cudaFree(partial_);
    if (totals_) cudaFree(totals_);
    if (dose_) cudaFree(dose_);
    if (records_) cudaFree(records_);
    if (host_) cudaFreeHost(host_);
    if (totals_host_) cudaFreeHost(totals_host_);
    if (dose_host_) cudaFreeHost(dose_host_);
}

void Device::prepare(Grid& grid,CUstream_st* stream) {
    if (grid_ || !grid.energy || grid.batch_count<2 || grid.ct_mode<1 || grid.ct_mode>2 ||
        grid.ct_primaries<=0 || !stream)
        throw std::runtime_error("Invalid CUDA CT tally");
    if (grid.shape.nx<1 || grid.shape.ny<1 || grid.shape.nz<1)
        throw std::runtime_error("Invalid CT dose grid");
    cells_=grid.shape.count();
    mask_bytes_=(cells_+7)/8;
    auto bits=read_bytes("ct-target.bits",mask_bytes_);
    voxels_=validate_mask(bits,cells_);
    std::size_t const material_cells=grid.material.count();
    if (material_cells<1) throw std::runtime_error("Invalid CT material grid");
    native_=material_cells==cells_;
    if (native_) {
        if (!grid.material.same(grid.shape))
            throw std::runtime_error("CT material grid does not match dose grid");
        if (!(std::isfinite(grid.voxel_volume_mm3) && grid.voxel_volume_mm3>0.))
            throw std::runtime_error("Invalid CT voxel volume");
        pitch_=1;
    } else {
        if (grid.ct_native)
            throw std::runtime_error("Native CT material grid does not match dose grid");
        if (grid.shape.nx!=legacy_bins || grid.shape.ny!=legacy_bins || grid.shape.nz!=legacy_bins)
            throw std::runtime_error("Unsupported CT material grid");
        if (grid.material.cubic() && grid.material.nx==100) pitch_=3;
        else if (grid.material.cubic() && grid.material.nx==50) pitch_=6;
        else throw std::runtime_error("Unsupported CT material grid");
    }
    auto labels=read_bytes("ct-material.u8",material_cells);
    auto const& catalog=studio::ct_media();
    medium_count_=catalog.count;
    if ((!native_ && medium_count_!=media) || *std::max_element(labels.begin(),labels.end())>=medium_count_)
        throw std::runtime_error("Unknown CT material in dose kernel");
    checked(cudaMemcpyToSymbol(rho,catalog.density.data(),sizeof(double)*medium_count_));
    grid_=&grid;
    checked(cudaMalloc(&bits_,mask_bytes_));
    checked(cudaMalloc(&materials_,material_cells));
    checked(cudaMalloc(&partial_,sizeof(double)*medium_count_*groups));
    checked(cudaMalloc(&totals_,sizeof(double)*medium_count_));
    checked(cudaMalloc(&records_,sizeof(Moment)*grid.batch_count));
    checked(cudaMalloc(&dose_,sizeof(float)*cells_));
    checked(cudaMallocHost(&host_,sizeof(Moment)*grid.batch_count));
    checked(cudaMallocHost(&totals_host_,sizeof(double)*medium_count_));
    checked(cudaMallocHost(&dose_host_,sizeof(float)*cells_));
    checked(cudaMemcpyAsync(bits_,bits.data(),bits.size(),cudaMemcpyHostToDevice,stream));
    checked(cudaMemcpyAsync(materials_,labels.data(),labels.size(),cudaMemcpyHostToDevice,stream));
    checked(cudaMemsetAsync(records_,0,sizeof(Moment)*grid.batch_count,stream));
    // Complete the two short-lived host vectors before graph construction.
    checked(cudaStreamSynchronize(stream));
}
void Device::capture(CUstream_st* stream,int const* cursor) {
    sum_target<<<groups,lanes,0,stream>>>(grid_->energy,bits_,partial_,cells_,mask_bytes_);
    update_moment<<<1,lanes,0,stream>>>(partial_,records_,cursor);
    checked(cudaPeekAtLastError());
}
void Device::finish(CUstream_st* stream,int const* done) {
    if (medium_count_>media)
        convert_indexed<<<groups,lanes,0,stream>>>(grid_->energy,materials_,dose_,cells_,
            grid_->ct_primaries,done,grid_->voxel_volume_mm3,medium_count_,partial_);
    else if (native_)
        convert_native<<<groups,lanes,0,stream>>>(grid_->energy,materials_,dose_,cells_,
            grid_->ct_primaries,done,grid_->voxel_volume_mm3,partial_);
    else if (pitch_==3)
        convert<3><<<groups,lanes,0,stream>>>(grid_->energy,materials_,dose_,grid_->ct_primaries,done,partial_);
    else
        convert<6><<<groups,lanes,0,stream>>>(grid_->energy,materials_,dose_,grid_->ct_primaries,done,partial_);
    sum_media<<<medium_count_,lanes,0,stream>>>(partial_,totals_);
    checked(cudaPeekAtLastError());
}
void Device::transfer(CUstream_st* stream) {
    checked(cudaMemcpyAsync(host_,records_,sizeof(Moment)*grid_->batch_count,cudaMemcpyDeviceToHost,stream));
    checked(cudaMemcpyAsync(totals_host_,totals_,sizeof(double)*medium_count_,cudaMemcpyDeviceToHost,stream));
    checked(cudaMemcpyAsync(dose_host_,dose_,sizeof(float)*cells_,cudaMemcpyDeviceToHost,stream));
}
void Device::write(int done) {
    if (done<2 || done>grid_->batch_count) throw std::runtime_error("Invalid dose prefix");
    write_blocks(host_,done,voxels_,cells_,2);
    grid_->ct_mev=std::accumulate(totals_host_,totals_host_+medium_count_,0.);
    if (!(grid_->ct_mev>0. && std::isfinite(grid_->ct_mev) && host_[done-1].total<=grid_->ct_mev*1.000000001))
        throw std::runtime_error("Invalid dose integral");
    std::ofstream table,dose;
    table.exceptions(std::ios::badbit|std::ios::failbit);
    table.open("ct-dose.csv");
    table<<"material,density_g_cm3,energy_MeV\n"<<std::setprecision(17);
    for (unsigned m=0;m<medium_count_;++m) {
        if (!(totals_host_[m]>=0.)) throw std::runtime_error("Negative material energy");
        table<<m<<','<<studio::ct_media().density[m]<<','<<totals_host_[m]<<'\n';
    }
    table.close();
    dose.exceptions(std::ios::badbit|std::ios::failbit);
    dose.open("dose.f32",std::ios::binary);
    dose.write(reinterpret_cast<char const*>(dose_host_),cells_*sizeof(float));
    dose.close();
    std::ostringstream spacing;
    if (native_) {
        auto const& d=grid_->shape;
        auto const& m=grid_->material;
        spacing<<std::setprecision(17)
               <<" dose_spacing_mm="<<d.dx<<','<<d.dy<<','<<d.dz
               <<" material_spacing_mm="<<m.dx<<','<<m.dy<<','<<m.dz;
    } else {
        spacing<<" dose_pitch_mm=1 material_pitch_mm="<<pitch_;
    }
    std::cout<<"ct_dose_engine=2 dose_cells="<<cells_<<spacing.str()
             <<" dose_primaries="<<std::uint64_t(grid_->ct_primaries)*done
             <<" dose_map_d2h="<<cells_*sizeof(float)
             <<" energy_map_d2h="<<(grid_->ct_mode==2 ? cells_*sizeof(double) : 0)
             <<" gtv_trace_d2h="<<grid_->batch_count*sizeof(Moment)
             <<" material_totals_d2h="<<medium_count_*sizeof(double)<<'\n';
}
} // namespace studio_target
