#pragma once
// Included in score.cu after check(cudaError_t). Use only the inactive
// double buffer when it is available. Full readback remains a fallback.
namespace sparse_return {
static_assert(sizeof(unsigned)==4 && sizeof(double)==8);
constexpr unsigned threads=256;

// One bit per FP64 word. Even a negative zero or an invalid NaN is
// preserved bit-for-bit for the same downstream validation as before.
__global__ void mark(const double* input,unsigned cells,unsigned* mask,unsigned* offsets) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  unsigned active=__ballot_sync(0xffffffffu,i<cells && __double_as_longlong(input[i])!=0);
  if(!(i&31u) && i<cells) {
    mask[i>>5]=active;
    offsets[i>>5]=__popc(active);
  }
}

__global__ void pack(const double* input,unsigned cells,unsigned const* mask,
                     unsigned const* ends,double* output) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=cells) return;
  unsigned word=i>>5;
  unsigned lane=i&31u;
  unsigned bits=mask[word];
  if(bits&(1u<<lane)) {
    unsigned before=word ? ends[word-1] : 0;
    output[before+__popc(bits&((1u<<lane)-1u))]=input[i];
  }
}

inline std::size_t download(Grid& g) {
  auto const n=g.independent.entries();
  auto mode=std::getenv("LAB_CT_ACCEL");
  if(!mode || std::string_view(mode)!="fast-grouped") return 0;
  if(!g.ct_spare || !g.pool_primaries || !g.history_rng || n<(1u<<20) || n>(1u<<30))
    return 0;
  unsigned cells=static_cast<unsigned>(n);
  unsigned groups=(cells+31u)/32u;
  std::size_t words=(groups+1u)/2u;
  auto mask=reinterpret_cast<unsigned*>(g.ct_spare);
  auto out=g.ct_spare+words;
  constexpr std::size_t align=256/sizeof(double);
  auto cap=n/2;
  auto index=((words+cap+align-1)/align)*align;
  auto end=((index+words+align-1)/align)*align;
  if(end>=n) return 0;
  auto offsets=reinterpret_cast<unsigned*>(g.ct_spare+index);
  void* scratch=g.ct_spare+end;
  std::size_t bytes{};
  check(cub::DeviceScan::InclusiveSum(nullptr,bytes,offsets,offsets,groups));
  if(bytes>(n-end)*sizeof(double)) return 0;
  auto stream=static_cast<cudaStream_t>(g.ct_clear_stream);
  auto grid=(cells+threads-1)/threads;
  if(groups%2) check(cudaMemsetAsync(mask+groups,0,sizeof(unsigned),stream));
  mark<<<grid,threads,0,stream>>>(g.independent.energy,cells,mask,offsets);
  check(cudaGetLastError());
  check(cub::DeviceScan::InclusiveSum(scratch,bytes,offsets,offsets,groups,stream));
  unsigned used=0;
  check(cudaMemcpyAsync(&used,offsets+groups-1,sizeof(used),cudaMemcpyDeviceToHost,stream));
  check(cudaStreamSynchronize(stream));
  if(!used || used>cap) return 0;
  pack<<<grid,threads,0,stream>>>(g.independent.energy,cells,mask,offsets,out);
  check(cudaGetLastError());
  // Store at the end of the existing host allocation. The background writer
  // can expand forward in place, with no second dense CPU or GPU allocation.
  auto const total=words+used;
  check(cudaMemcpyAsync(g.independent_host+n-total,g.ct_spare,total*sizeof(double),
                        cudaMemcpyDeviceToHost,stream));
  check(cudaStreamSynchronize(stream));
  return used;
}
} // namespace sparse_return
