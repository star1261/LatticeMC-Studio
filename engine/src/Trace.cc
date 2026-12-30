#include "Trace.hh"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <tuple>

namespace trace {
struct Attr {
  double mean=0, m2=0;
  void add(double x, unsigned long n) {
    if (!std::isfinite(x)) throw std::runtime_error("Non-finite trace");
    double d=x-mean;
    mean+=d/n;
    m2+=d*(x-mean);
  }
};
struct Bucket {
  unsigned long n=0;
  std::array<Attr,12> stats{};
  void add(Row const& r) {
    ++n;
    std::size_t k=0;
    double eps=r.pre_energy-r.post_energy-r.edep;
    for (double x:std::initializer_list<double>{
          r.pre_energy,r.post_energy,r.edep,eps,r.true_step,r.chord,r.cosine,
          r.cosine*r.cosine,r.z0,r.z1,r.r1_sq,r.end_z_cosine}) stats[k++].add(x,n);
  }
};
void save(int primaries) {
  std::map<std::tuple<unsigned,int,int>,Bucket> sums;
  long long first=0;
  for (auto const& event : rows) for (auto const& r : event) {
    unsigned step=unsigned(r.step);
    if (step==1) ++first;
    // Categories 0 all, 1 surviving and no measurable energy to secondaries,
    // 2 surviving with outgoing secondaries, 3 stopped, 4 deflection > 90 deg,
    // 5 surviving clean steps subdivided into 0.25 mm true-path bins,
    // 6 separate post-step action. Do not sum across categories.
    sums[{step,0,0}].add(r);
    bool survives=r.post_energy>1.e-6f;
    bool clean=std::abs(r.pre_energy-r.post_energy-r.edep)<1.e-5;
    sums[{step,survives ? (clean?1:2) :3,0}].add(r);
    if (survives && r.cosine<0) sums[{step,4,0}].add(r);
    if (survives && clean && step<=6) sums[{step,5,int(r.true_step*4)}].add(r);
    sums[{step,6,int(r.action)}].add(r);
    if (step==1 && int(r.action)==brems) {
      // Category 7 separates reactions with net outgoing energy from
      // post-step calls that did not transfer energy. Category 8 uses
      // 50 keV bins in the energy before the discrete interaction.
      sums[{step,7,int(!clean)}].add(r);
      if (!clean) sums[{step,8,int((r.pre_energy-r.edep)*20)}].add(r);
    }
  }
  if (first!=primaries)
    throw std::runtime_error("Primary count mismatch, first="+std::to_string(first)+
                             ", primaries="+std::to_string(primaries));
  std::ofstream f("trace.csv");
  f<<"step,category,bin,count";
  for (auto name:{"pre","post","edep","to_secondaries","true_mm","chord_mm","cos","cos2",
                  "z0","z1","r2","uz1"})
    f<<","<<name<<","<<name<<"_sd";
  f<<"\n"<<std::setprecision(16);
  for (auto const& [key,b]:sums) {
    auto [step,cat,bin]=key;
    f<<step<<','<<cat<<','<<bin<<','<<b.n;
    for (auto const& s:b.stats)
      f<<','<<s.mean<<','<<(b.n>1?std::sqrt(std::max(0.,s.m2)/(b.n-1)):0.);
    f<<'\n';
  }
  f.close();
  if (!f) throw std::runtime_error("Trace write failed");
  std::ofstream names("actions.csv");
  names<<"id,label\n";
  for (std::size_t i=0;i<labels.size();++i) names<<i<<','<<labels[i]<<'\n';
  names.close();
  if (!names) throw std::runtime_error("Action labels write failed");
}
}
