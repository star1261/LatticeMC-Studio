// Included in the opt-in scoring translation unit only. The ordinary
// executable has no component memory, device operations or output files.
// One process serves exactly one immutable CT job. Graphs retain all device
// pointers across segments, so clear the table in place after each readback.
namespace influence {
constexpr unsigned empty=~0u;
// Error-free transformation of an individual rounded addition. The
// operands are the exact old value returned by atomicAdd and its increment.
// Explicit round-to-nearest operations keep compiler reassociation out.
__device__ inline double residue(double a,double b) {
  double sum=__dadd_rn(a,b);
  double z=__dsub_rn(sum,a);
  return __dadd_rn(__dsub_rn(a,__dsub_rn(sum,z)),__dsub_rn(b,z));
}
struct Map {
  unsigned *lookup{}, *keys{}, *failed{}, *hits{};
  double *energy{}, *rounding{};
  unsigned columns{}, mask{}, photons{}, rays{};
  __device__ void score(unsigned owner, unsigned cell, double mev, double grid_old) const {
    unsigned col=lookup[cell];
    if (col==empty || !mev) return;
    // device_source.cu numbers primaries from the back of each source stack.
    // Secondary particles retain that ID. One uniform packet is exactly
    // [angle, sphere, ray-within-sphere] and the batch has 50 whole packets.
    unsigned row=(photons-1-owner%photons)/rays;
    unsigned key=row*columns+col;
    // The full key is compared on every insertion. A full cluster invalidates
    // the whole launch, never a silently truncated column or partial proposal.
    unsigned h=key;
    h=(h^(h>>16))*0x7feb352du;
    h=(h^(h>>15))*0x846ca68bu;
    h^=h>>16;
    for (unsigned j=0;j<512;++j) {
      unsigned slot=(h+j)&mask;
      unsigned found=atomicCAS(keys+slot,empty,key);
      if (found==empty || found==key) {
        double const old=atomicAdd(energy+slot,mev);
        // Only diagnostics. Neither tally nor the transport sees these values.
        double const delta=__dsub_rn(residue(grid_old,mev),residue(old,mev));
        if (delta!=0.) atomicAdd(rounding+col,delta);
        if (atomicAdd(hits+col,1u)==empty) atomicExch(failed,2u);
        return;
      }
    }
    atomicExch(failed,1u);
  }
};

Map active{};
void reset() {
  check(cudaMemset(active.keys,0xff,(active.mask+1)*sizeof(unsigned)));
  check(cudaMemset(active.energy,0,(active.mask+1)*sizeof(double)));
  check(cudaMemset(active.rounding,0,active.columns*sizeof(double)));
  check(cudaMemset(active.hits,0,active.columns*sizeof(unsigned)));
  check(cudaMemset(active.failed,0,sizeof(unsigned)));
}
void prepare(Grid const& g) {
  static_assert(sizeof(unsigned)==4 && sizeof(double)==8);
  auto const* p=g.point_set;
  auto const& mesh=g.independent;
  auto mode=std::getenv("LAB_CT_ACCEL");
  auto cells=mesh.shape.count();
  if (active.lookup || !p || !p->planned || p->variable_spots || p->n_arcs ||
      p->n_directions || p->size<2 || p->size>64 || !g.history_rng ||
      mesh.blocks!=2 || !g.ct_capacity || !full_centered_box(g.shape,mesh) ||
      !mode || std::string_view(mode)!="fast-grouped" ||
      !cells || cells!=g.shape.count() || cells>(128ull<<20))
    throw std::runtime_error("Invalid component source, grid or engine");
  auto& m=active;
  m.rays=(400+p->size-1)/p->size;
  m.photons=24*p->size*m.rays;
  if (g.pool_primaries!=50*m.photons)
    throw std::runtime_error("Unexpected source layout for component scoring");
  std::ifstream input("support.u32",std::ios::binary|std::ios::ate);
  auto size=input.tellg();
  if (!input || size<=0 || std::size_t(size)>cells*sizeof(unsigned) || std::size_t(size)%sizeof(unsigned))
    throw std::runtime_error("Invalid component support length");
  m.columns=static_cast<unsigned>(std::size_t(size)/sizeof(unsigned));
  auto keys=std::size_t(24)*p->size*m.columns;
  if (keys>empty) throw std::runtime_error("Component support exceeds key capacity");
  std::vector<unsigned> support(m.columns), lookup(cells,empty);
  input.seekg(0);
  if (!input.read(reinterpret_cast<char*>(support.data()),std::streamsize(size)))
    throw std::runtime_error("Truncated component support");
  for (unsigned i=0;i<m.columns;++i) {
    auto at=support[i];
    if (at>=cells || (i && at<=support[i-1]))
      throw std::runtime_error("Invalid component support index");
    lookup[at]=i;
  }
  unsigned slots=4096;
  while (slots<2*keys && slots<(1u<<25)) slots*=2;
  m.mask=slots-1;
  check(cudaMalloc(&m.lookup,cells*sizeof(unsigned)));
  check(cudaMemcpy(m.lookup,lookup.data(),cells*sizeof(unsigned),cudaMemcpyHostToDevice));
  check(cudaMalloc(&m.keys,slots*sizeof(unsigned)));
  check(cudaMalloc(&m.energy,slots*sizeof(double)));
  check(cudaMalloc(&m.failed,sizeof(unsigned)));
  check(cudaMalloc(&m.rounding,m.columns*sizeof(double)));
  check(cudaMalloc(&m.hits,m.columns*sizeof(unsigned)));
  reset();
}
template<class T> void write(std::FILE* f, T const* values, std::size_t n) {
  if (std::fwrite(values,sizeof(T),n,f)!=n)
    throw std::runtime_error("Component write failed");
}
template<class T>
void emit_vector(char const* path,T const* device,unsigned count) {
  using File=std::unique_ptr<std::FILE,decltype(&std::fclose)>;
  File out(std::fopen(path,"wbx"),std::fclose);
  if (!out) throw std::runtime_error("Component audit already exists or unavailable");
  unsigned tile=std::min(1u<<18,count);
  std::vector<T> host(tile);
  for (unsigned first=0;first<count;first+=tile) {
    unsigned n=std::min(tile,count-first);
    check(cudaMemcpy(host.data(),device+first,n*sizeof(T),cudaMemcpyDeviceToHost));
    write(out.get(),host.data(),n);
  }
  if (std::fclose(out.release())) throw std::runtime_error("Incomplete component audit");
}
void snapshot() {
  auto& m=active;
  if (!m.lookup) throw std::runtime_error("Component scoring not initialized");
  unsigned failed=0;
  check(cudaMemcpy(&failed,m.failed,sizeof(unsigned),cudaMemcpyDeviceToHost));
  if (failed) throw std::runtime_error("Component table or deposit count overflow");
  using File=std::unique_ptr<std::FILE,decltype(&std::fclose)>;
  File indices(std::fopen("components.u32","wbx"),std::fclose);
  File energies(std::fopen("components.f64","wbx"),std::fclose);
  if (!indices || !energies) throw std::runtime_error("Component output already exists or unavailable");
  unsigned slots=m.mask+1, tile=slots>(1u<<19)?(1u<<19):slots;
  std::vector<unsigned> key(tile);
  std::vector<double> value(tile);
  std::size_t nonzero=0;
  for (unsigned offset=0;offset<slots;offset+=tile) {
    check(cudaMemcpy(key.data(),m.keys+offset,tile*sizeof(unsigned),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(value.data(),m.energy+offset,tile*sizeof(double),cudaMemcpyDeviceToHost));
    unsigned n=0;
    for (unsigned j=0;j<tile;++j) {
      if (key[j]==empty) continue;
      if (!(value[j]>0) || !std::isfinite(value[j]))
        throw std::runtime_error("Invalid component deposit");
      key[n]=key[j];
      value[n++]=value[j];
    }
    write(indices.get(),key.data(),n);
    write(energies.get(),value.data(),n);
    nonzero+=n;
  }
  int a=std::fclose(indices.release()),b=std::fclose(energies.release());
  if (a || b) throw std::runtime_error("Incomplete component output");
  emit_vector("rounding.f64",m.rounding,m.columns);
  emit_vector("deposits.u32",m.hits,m.columns);
  std::cout<<"component_columns="<<m.columns<<" component_entries="<<nonzero
           <<" component_slots="<<slots<<" component_photons="<<m.rays*100<<'\n';
  reset();
}
void release() {
  check(cudaFree(active.hits));
  check(cudaFree(active.rounding));
  check(cudaFree(active.failed));
  check(cudaFree(active.energy));
  check(cudaFree(active.keys));
  check(cudaFree(active.lookup));
  active=Map{};
}
} // namespace influence
