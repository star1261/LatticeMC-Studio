// Compare the ORANGE conservative distance-to-boundary calculator against
// an analytic cube. This diagnostic is independent of particle transport.
#include "corecel/Config.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/Units.hh"
#include "geocel/VolumeParams.hh"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

#if CELERITAS_CORE_GEO == CELERITAS_CORE_GEO_ORANGE
#include "orange/OrangeParams.hh"
#include "orange/univ/SimpleUnitTracker.hh"

namespace {
struct DistanceTest {
  int n=0,low=0,high=0;
  double worst_low=0,worst_high=0;
  void add(double actual,double reference) {
    if (!(actual>=0. && reference>0. && std::isfinite(actual)))
      throw std::runtime_error("Bad geometric safety value");
    ++n;
    low+=actual<reference-1e-8;
    high+=actual>reference+1e-8;
    worst_low=std::max(reference-actual,worst_low);
    worst_high=std::max(actual-reference,worst_high);
  }
};
}

void check_geometry(celeritas::CoreParams const& core) {
  using namespace celeritas;
  auto const& geo=*core.geometry();
  auto const& p=geo.host_ref();
  if (p.simple_units.size()!=1 || !p.rect_arrays.empty() || geo.impl_volumes().size()!=3)
    throw std::runtime_error("Diagnostic assumes one universe and two physical regions");
  SimpleUnitTracker tracker(p,SimpleUnitId{0});
  auto const& unit=tracker.unit_record();
  LocalVolumeId local[2]{};
  auto const& labels=core.volume()->volume_labels();
  for (unsigned i=0;i<3;++i) {
    auto id=geo.volume_id(ImplVolumeId{i});
    if (id==labels.find_unique("World")) local[0]=LocalVolumeId{i};
    if (id==labels.find_unique("Water")) local[1]=LocalVolumeId{i};
  }
  if (!local[0] || !local[1] || local[0]==local[1])
    throw std::runtime_error("Cannot locate both analytic volumes");
  double mm=units::millimeter.value();
  auto bound=[&](double x,double y,double z,bool water) {
    return tracker.safety(Real3{x*mm,y*mm,z*mm},local[water],1000*mm)/mm;
  };
  DistanceTest stats[2];
  for (int x=-295;x<300;x+=10)
    for (int y=-295;y<300;y+=10)
      for (int z=-295;z<300;z+=10) {
        int m=std::max({std::abs(x),std::abs(y),std::abs(z)});
        double d2=0.;
        for (int q : {x,y,z}) {
          double extra=std::max(0,std::abs(q)-150);
          d2+=extra*extra;
        }
        bool water=m<150;
        double exact=water ? 150.-m : std::min(300.-m,std::sqrt(d2));
        stats[water].add(bound(x,y,z,water),exact);
      }
  std::ofstream out("geometry_check.csv");
  out<<std::setprecision(15)
     <<"region,local_id,faces,internal,simple,n,low,high,max_low_mm,max_high_mm,witness_exact_mm,witness_bound_mm\n";
  for (int i=0;i<2;++i) {
    auto const& vol=p.volume_records[unit.volumes[local[i]]];
    auto const& s=stats[i];
    out<<(i ? "water" : "air")<<','<<local[i].get()<<','<<vol.faces.size()<<','
       <<int(bool(vol.flags & LocalVolumeRecord::internal_surfaces))<<','
       <<int(bool(vol.flags & LocalVolumeRecord::simple_safety))<<','
       <<s.n<<','<<s.low<<','<<s.high<<','<<s.worst_low<<','<<s.worst_high<<','
       <<(i ? 150 : 70)<<','<<(i ? bound(0,0,0,true) : bound(150,220,0,false))<<'\n';
  }
  out.close();
  if (!out || stats[1].n!=27000 || stats[1].low || stats[1].high || stats[0].high)
    throw std::runtime_error("Unexpected geometric safety bound");
}
#else
void check_geometry(celeritas::CoreParams const&) {
  throw std::runtime_error("Distance check requires the ORANGE backend");
}
#endif

#include "CtReference.hh"
#ifdef STUDIO_CT_NAV
#  include "Guard.hh"
#endif
#include "celeritas/geo/GeoMaterialParams.hh"
#include "celeritas/mat/MaterialParams.hh"
#include <iostream>

// Reject a material catalogue without a real CT navigation lattice. Validate
// every imported cell and resolve every terminal volume to its physics table.
void check_ct_geometry(celeritas::CoreParams const& core) {
#if CELERITAS_CORE_GEO == CELERITAS_CORE_GEO_ORANGE
  using namespace celeritas;
  auto const& geo=*core.geometry();
  auto const& p=geo.host_ref();
  bool generic=false;
#ifdef STUDIO_CT_NAV
  studio_ct_nav::validate_geometry(geo);
  generic=studio_ct_nav::is_generic(geo);
  if (generic)
#ifdef STUDIO_CT_DENSITY_NAV
    std::cout<<"ct_navigator=studio-rect-3 ct_abi=5a100003 g4_box_safety=1"<<std::endl;
#else
    std::cout<<"ct_navigator=studio-rect-2 ct_abi=5a100002 g4_box_safety=1"<<std::endl;
#endif
  else
    std::cout<<"ct_navigator=studio-rect-1 ct_abi=5a100001 g4_box_safety=1"<<std::endl;
#else
  throw std::runtime_error("CT geometry requires Studio CT navigation");
#endif
  auto src=studio::ct_reference::read_input();
  if(p.rect_arrays.size()!=1 || p.simple_units.size()!=studio::media_count()+1 ||
     p.volume_ids.size()!=geo.impl_volumes().size())
    throw std::runtime_error("CT must navigate one rectarray and the declared terminal media");
  auto const& r=p.rect_arrays[RectArrayId{0}];
  if (r.daughters.size()!=src.xyz.size()) throw std::runtime_error("Imported CT dimensions");
  if (generic) {
    // The shared geometry is in millimetres; ORANGE stores native cm. The
    // outer edges are replaced by infinities by RectArrayInserter, so only
    // internal planes are compared.
    auto const& g=studio::geometry();
    for (int k=0;k<3;++k) {
      int const count=g.grid.dim(k);
      if(static_cast<std::size_t>(r.dims[k])!=static_cast<std::size_t>(count))
        throw std::runtime_error("Imported CT shape");
      auto edges=p.reals[r.grid[k]];
      if(edges.size()!=static_cast<std::size_t>(count+1))
        throw std::runtime_error("Wrong CT boundaries");
      for(int j=1;j<count;++j) {
        double const expected=-g.grid.half(k)+static_cast<double>(j)*g.grid.spacing(k);
        if(!(std::abs(edges[j]/units::millimeter.value()-expected)<1e-7))
          throw std::runtime_error("Wrong CT length units or axis");
      }
    }
  } else {
    for (int k=0;k<3;++k) {
      if(r.dims[k]!=src.n) throw std::runtime_error("Imported CT shape");
      auto edges=p.reals[r.grid[k]];
      if(edges.size()!=src.n+1) throw std::runtime_error("Wrong CT boundaries");
      for(unsigned j=1;j<src.n;++j) {
        double expected=-150.+(300.*j/src.n);
        if(!(std::abs(edges[j]/units::millimeter.value()-expected)<1e-7))
          throw std::runtime_error("Wrong CT length units or axis");
      }
    }
  }
  std::vector<unsigned> counts(studio::media_count(),0u);
  for(unsigned i=0;i<src.xyz.size();++i) {
    auto child=r.daughters[LocalVolumeId{i}];
    auto code=src.xyz[i];
    if (!child || p.daughters[child].univ_id.get()!=code+2u)
      throw std::runtime_error("Geometry does not reproduce the CT material file");
    ++counts[code];
  }
  if (generic) {
    auto const& s=src.shape;
    auto const old=std::cout.precision();
    std::cout<<std::setprecision(17)
             <<"ct_gpu_nx="<<s.nx<<" ct_gpu_ny="<<s.ny<<" ct_gpu_nz="<<s.nz
             <<" ct_gpu_spacing_mm="<<s.dx<<","<<s.dy<<","<<s.dz
             <<" ct_gpu_copies="<<src.xyz.size()
             <<" ct_gpu_materials="<<counts.size()<<"\n";
    std::cout.precision(old);
  } else {
    std::cout<<"ct_gpu_n="<<src.n<<" ct_gpu_pitch_mm="<<300/src.n
             <<" ct_gpu_copies="<<src.xyz.size()<<" ct_gpu_materials="<<counts.size()<<"\n";
  }
  for(unsigned k=0;k<counts.size();++k) {
    auto uid=UnivId{k+2};
    auto first=p.univ_indexer_data.volumes[uid].get();
    auto last=p.univ_indexer_data.volumes[UnivId{k+3}].get();
    if(last!=first+2) throw std::runtime_error("CT terminal volume shape");
    auto impl=ImplVolumeId{first+1};
    auto label=k?studio::volume_name(k):"AirInsert";
    auto mid=core.geomaterial()->material_id(impl);
    if(geo.volume_id(impl)!=core.volume()->volume_labels().find_unique(label) ||
       !mid || core.material()->id_to_label(mid).name!=studio::medium_name(k))
      throw std::runtime_error("CT canonical material mismatch");
    std::cout<<"ct_medium="<<k<<" label="<<label<<" cells="<<counts[k]<<"\n";
  }
#else
  throw std::runtime_error("Expected ORANGE in CT mode");
#endif
}
