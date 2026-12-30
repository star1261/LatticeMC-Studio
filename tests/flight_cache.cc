// CPU-only contract for the same inline function used by the CUDA stepper.
// Does not initialize CUDA, Geant4 or a patient geometry.
#include "GeneralGamma.hh"
#include "FlightBands.hh"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>

namespace {
using namespace lattice_gamma;
void require(bool condition,char const* why) {
  if (!condition) throw std::runtime_error(why);
}

template<int N>
void nodes(Band<N>& band,double first,double last,double offset) {
  band.log_min=std::log(first);
  band.inv_width=(N-1)/(std::log(last)-band.log_min);
  for (int i=0;i<N;++i) {
    double e=std::exp(band.log_min+i/band.inv_width);
    band.grid[i]={e,.01+offset+.001*e,.1+.0001*e,.7+.0001*e};
  }
}
void init(Tables& tables,unsigned m) {
  auto& medium=tables.medium[m];
  double offset=.0001*m;
  nodes(medium.low,.15,tables.pair_threshold,offset);
  nodes(medium.high,tables.pair_threshold,100.,offset);
  auto& soft=medium.soft;
  soft.n=1;
  auto& a=soft.atoms[0];
  a.density=1.+offset;
  a.binding=.0002;
  a.high={0.,{.0003,0.,0.,0.,0.,0.}};
  soft.other.n=soft.rayleigh_fraction.n=2;
  soft.other.data[0]={.0001,.21+offset,.002};
  soft.other.data[1]={.15,.11+offset,.004};
  soft.rayleigh_fraction.data[0]={.0001,.28,.001};
  soft.rayleigh_fraction.data[1]={.15,.1,.002};
}

template<FlightCache Mode>
void exercise(Tables const& tables) {
  Cached slots[2]{};
  unsigned refreshes=0,hits=0;
  auto step=[&](int slot,unsigned m,double e,bool expect_hit,double remaining_mfp) {
    auto& last=slots[slot];
    bool reused=false;
    Prob result{};
    require(flight_probability<Mode>(tables,m,e,last,result,reused),"verification failed");
    require(reused==expect_hit,"wrong cache key or wrong slot");
    if (!reused) {
      last=Cached{e,m,result};
      ++refreshes;
    } else ++hits;
    auto expected=tables.lookup(m,e);
    require(same_prob(expected,result),"table changed");
    require(same_bits(expected.length_mm(remaining_mfp),result.length_mm(remaining_mfp)),
            "optical depth changed");
    for (double q:{0.,expected.cdf1,std::nextafter(expected.cdf1,1.),expected.cdf2,
                   std::nextafter(expected.cdf2,1.),.99})
      require(result.sample(q)==expected.sample(q),"process changed");
  };
  constexpr unsigned last=studio::media-1;
  // The same energy in another slot must miss. Reusing a slot for the
  // same table key is valid even after reseeding because no RNG state is held.
  step(0,0,6.,false,3.);
  step(1,0,6.,false,5.);
  step(0,0,6.,true,.03125);
  step(0,last,6.,false,.5);
  step(0,0,6.,false,.25);
  step(1,0,6.,true,.125);
  step(0,0,std::nextafter(6.,7.),false,.75);
  for (double e:{.0001,.003,std::nextafter(.15,0.),.15,std::nextafter(.15,1.),
                 std::nextafter(tables.pair_threshold,0.),tables.pair_threshold,
                 std::nextafter(tables.pair_threshold,2.),10.000000001}) {
    step(1,last,e,false,2.);
    step(1,last,e,true,.0002);
    step(1,0,e,false,3.);
    step(1,last,e,false,.125);
  }
  require(hits==11 && refreshes==32,"unexpected cache counts");
  require(!slots[1].matches(last,0.) && !slots[1].matches(last,11.) &&
          !slots[1].matches(last,std::numeric_limits<double>::quiet_NaN()),"invalid key");
}

void reject_corruption(Tables const& tables) {
  for (double e:{.05,.8,1.5}) {
    auto baseline=tables.lookup(0,e);
    auto reject=[&](Prob changed) {
      bool reused=false;
      Prob result{};
      require(!flight_probability<FlightCache::verify>(
                  tables,0,e,Cached{e,0,changed},result,reused) && reused,
              "modified probability did not fail verification");
    };
    for (auto field:{&Prob::mu,&Prob::cdf1,&Prob::cdf2,&Prob::local_photo,&Prob::ray}) {
      auto altered=baseline;
      altered.*field=std::nextafter(altered.*field,2.);
      reject(altered);
    }
    baseline.upper=!baseline.upper;
    reject(baseline);
  }
  require(!same_bits(0.,-0.),"lost bitwise comparison");
}
void check_layout(Tables& t) {
  // Touch only the two linear bands on the intermediate density rows.
  for (unsigned m=1;m+1<t.count;++m) {
    nodes(t.medium[m].low,.15,t.pair_threshold,.0001*m);
    nodes(t.medium[m].high,t.pair_threshold,100.,.0001*m);
  }
  auto packed=std::make_unique<FlightBands>(t);
  unsigned count=0;
  auto compare=[&](unsigned m,double e) {
    if (!Tables::inside(e)) return;
    require(same_prob(t.lookup(m,e),packed->lookup(t,m,e)),"packed lookup mismatch");
    ++count;
  };
  auto around=[&](double e) {
    for (unsigned m:{0u,t.count-1})
      for (double a:{std::nextafter(e,0.),e,std::nextafter(e,100.)}) compare(m,a);
  };
  for (auto& node:t.medium[0].low.grid) around(node.mev);
  for (auto& node:t.medium[0].high.grid) around(node.mev);
  for (double e:{.0001,.15,t.pair_threshold,10.000000001}) around(e);
  for (int i=0;i<224;++i) around(std::ldexp(1.+(i%32)/32.,i/32-3));
  for (unsigned i=0;i<100000;++i) compare(i%t.count,.15+9.85*i/100000.);
  auto& knot=t.medium[t.count-1].low.grid[5].mev;
  const double saved=knot;
  knot=std::nextafter(knot,1.);
  bool failed=false;
  try { auto unused=std::make_unique<FlightBands>(t); }
  catch(std::runtime_error const&) {failed=true;}
  knot=saved;
  require(failed,"incompatible grid accepted");
  std::cout<<"Packed flight checks "<<count<<" media="<<t.count<<"\n";
}
} // namespace

int main() {
  // Large extended tables stay on the heap. Only initialize the rows used.
  std::unique_ptr<lattice_gamma::Tables> t(new lattice_gamma::Tables);
  t->count=studio::media;
  t->pair_threshold=1.0219979;
  init(*t,0);
  init(*t,studio::media-1);
  exercise<lattice_gamma::FlightCache::reuse>(*t);
  exercise<lattice_gamma::FlightCache::verify>(*t);
  reject_corruption(*t);
  check_layout(*t);
  std::cout<<"flight cache host checks passed for "<<studio::media<<" media\n";
}
