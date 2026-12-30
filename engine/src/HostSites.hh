#pragma once
// Independent site scoring on MT Geant4. No extra BeamOn, atomic updates,
// sorting of hits or reductions over unfinished events. A worker owns its
// event row until the run barrier. The master consumes completed rows in
// event order, using the same 50-packet blocks and joint gate as the GPU.
#include "RunLimits.hh"
#include "Precision.hh"
#include "SiteLayout.hh"
#include "Orbit.hh"
#include "Midpoints.hh"
#include <unordered_map>
#include <fstream>
#include <iomanip>

namespace lattice_sites {
class HostSites {
  struct alignas(64) Event { double value[max_local_scores]{}; };
  std::vector<unsigned char> label_;
  std::vector<Range> ranges_;
  std::vector<Event> events_;
  std::vector<Reading> summary_;
  std::vector<Orbit> groups_;
  std::vector<Reading> orbit_values_;
  // A marked voxel retains its original core/shell ID plus all midpoint
  // memberships. The lookup is immutable while Geant4 workers are running.
  static constexpr unsigned char shared_voxel=255;
  static_assert(max_local_scores<shared_voxel,"Reserved overlapping-voxel mark");
  struct Extra { unsigned ordinary; std::vector<int> edge; };
  std::unordered_map<int,Extra> overlap_;
  std::vector<Midpoint> edges_;
  std::vector<double> mid_events_;
  int ordinary_{},stride_{},mid_bp_;
  int orbit_bp_;
  int goal_,completed_{};
 public:
  HostSites(studio::GridShape const& shape,Lattice const& spec,int events,int bp,int orbit_bp=-1,
            lattice_points::Set const* points=nullptr,int mid_bp=-1)
      : mid_bp_(mid_bp),orbit_bp_(orbit_bp),goal_(bp) {
    if(events<50 || events>lattice_limits::max_packets || events%50 || bp<0 || bp>1000)
      throw std::runtime_error("Bad site tally size");
    auto layout=make(shape,spec,points);
    if(orbit_bp_ < -1 || orbit_bp_>1000 || (orbit_bp_>=0 && bp!=0))
      throw std::runtime_error("Incompatible orbit target");
    if(orbit_bp_>=0) {
      groups_=orbits(spec,layout);
      orbit_values_.resize(groups_.size()*(events/50));
    }
    ranges_=layout.ranges;
    if(ranges_.size()>max_local_scores) throw std::runtime_error("Unsupported Geant4 site count");
    label_.resize(shape.count());
    for(std::size_t j=0;j<ranges_.size();++j)
      for(int i=ranges_[j].begin;i<ranges_[j].end;++i)
        label_.at(layout.indices.at(i))=static_cast<unsigned char>(j+1);
    ordinary_=int(ranges_.size());
    if(mid_bp_< -1 || mid_bp_>1000) throw std::runtime_error("Bad midpoint goal");
    if(mid_bp_>=0) {
      if(!points || orbit_bp_>=0) throw std::runtime_error("Bad midpoint geometry");
      edges_=append_midpoints(layout,*points,shape);
      ranges_=layout.ranges;
      for(int j=ordinary_;j<int(ranges_.size());++j) {
        auto r=ranges_[j];
        for(int i=r.begin;i<r.end;++i) {
          auto id=layout.indices.at(i);
          auto& label=label_.at(id);
          // A different target can have a core on this segment. Retain its
          // ordinary site ID alongside every independent midpoint sample.
          auto [it,added]=overlap_.try_emplace(id,Extra{label,{}});
          if(added!=(label!=shared_voxel)) throw std::runtime_error("Invalid shared voxel");
          it->second.edge.push_back(j-ordinary_);
          label=shared_voxel;
        }
      }
      stride_=(int(edges_.size())+7)/8*8;
      mid_events_.resize(events*stride_);
    }
    events_.resize(events);
    summary_.resize(ranges_.size()*(events/50));
  }
  // Source compatibility for legacy callers that only know n.
  HostSites(int n,Lattice const& spec,int events,int bp,int orbit_bp=-1,
            lattice_points::Set const* points=nullptr,int mid_bp=-1)
      : HostSites(studio::GridShape::cubic(n),spec,events,bp,orbit_bp,points,mid_bp) {}

  // The caller has already verified the event and nonnegative voxel index.
  inline void add(int event,Voxel v,double e) {
    unsigned id=label_[v.index];
    if(mid_bp_>=0) {
      if(id==shared_voxel) {
        auto const& map=overlap_;
        auto const& entry=map.at(v.index);
        for(int j:entry.edge) mid_events_[event*stride_+j]+=e;
        id=entry.ordinary;
      }
      if(!v.region && !id) return;
    }
    if(!id || ranges_[id-1].region!=v.region)
      throw std::runtime_error("Unexpected site in Geant4 scoring");
    events_[event].value[id-1]+=e;
  }

  bool update(int finished) {
    if(finished<50 || finished%50 || finished>int(events_.size()) || finished/50<completed_)
      throw std::runtime_error("Invalid Geant4 site boundary");
    const int count=int(ranges_.size());
    for(;completed_<finished/50;++completed_) {
      const int b=completed_;
      for(int j=0;j<count;++j) {
        auto& v=summary_[b*count+j];
        if(b) v=summary_[(b-1)*count+j];
        double sum=0.;
        for(int i=b*50;i<(b+1)*50;++i)
          sum+=j<ordinary_ ? events_[i].value[j] : mid_events_[i*stride_+j-ordinary_];
        v.cumulative+=sum;
        double delta=sum-v.mean;
        v.mean+=delta/(b+1);
        v.m2+=delta*(sum-v.mean);
        v.rse=(b && v.mean>0.) ? std::sqrt(v.m2/(b*(b+1)))/v.mean : -1.;
        if(!(sum>=0. && v.m2>=0. && std::isfinite(v.cumulative) && std::isfinite(v.rse)))
          throw std::runtime_error("Invalid Geant4 site statistics");
      }
      for(int j=0;j<int(groups_.size());++j) {
        int group_count=int(groups_.size());
        int pos=b*group_count+j;
        auto prior=b ? orbit_values_[pos-group_count] : Reading{};
        auto v=estimate_orbit(groups_[j],summary_.data()+b*count,prior,b);
        if(v.rse < -1.) throw std::runtime_error("Invalid Geant4 orbit statistics");
        orbit_values_[pos]=v;
      }
    }
    if(orbit_bp_>0) {
      int group_count=int(groups_.size());
      for(int j=0;j<group_count;++j) {
        auto r=orbit_values_[(completed_-1)*group_count+j].rse;
        if(!(r>=0. && r<=orbit_bp_/10000.)) return false;
      }
      return true;
    }
    for(int j=0;j<count;++j) {
      int goal=j<ordinary_ ? goal_ : mid_bp_;
      if(!goal) continue;
      double r=summary_[(completed_-1)*count+j].rse;
      if(!(r>=0. && r<=goal/10000.)) return false;
    }
    return true;
  }

  void write(int finished) {
    update(finished);
    std::ofstream fp;
    fp.exceptions(std::ios::badbit|std::ios::failbit);
    fp.open("site-blocks.csv");
    fp<<"block,site,region,voxels,cumulative_MeV,rse\n"<<std::setprecision(17);
    for(int b=0;b<completed_;++b) for(int j=0;j<ordinary_;++j) {
      auto const& r=ranges_[j];
      auto const& v=summary_[b*ranges_.size()+j];
      fp<<b+1<<','<<j+1<<','<<r.region<<','<<r.end-r.begin<<','<<v.cumulative<<','<<v.rse<<'\n';
    }
    fp.close();
    fp.open("site-control.csv");
    // The last two fields count transfers across the device boundary only.
    fp<<"sites,planned,completed,site_bp,mask_bytes,report_bytes\n"
      <<ordinary_<<','<<events_.size()/50<<','<<completed_<<','<<goal_<<",0,0\n";
    fp.close();
    if(mid_bp_>=0)
      write_midpoints(edges_,ranges_,summary_.data(),completed_,int(events_.size()/50),mid_bp_,false);
    if(orbit_bp_>=0)
      write_orbits(groups_,orbit_values_.data(),completed_,int(events_.size())/50,orbit_bp_,false);
  }
};
} // namespace lattice_sites
