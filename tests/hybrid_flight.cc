// CPU-only proof of the exact maximum used for Woodcock proposal rates.
// Run with five and 256 rows. Optional argument: an exported gamma-nodes.csv.
#include "HybridFlight.hh"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
using namespace lattice_gamma;

static void require(bool ok,char const* why) {
  if (!ok) throw std::runtime_error(why);
}
struct Stats {
  unsigned long long checks=0,rows=0,all=0;
  template<unsigned N>
  void check(FlightBand<N> const& band,MajorantRows<N> const& list,Segment at,unsigned count) {
    double full=0.;
    for(unsigned m=0;m<count;++m)
      full=std::max(full,band.value(band.mu,at,m)/.1);
    double got=list.maximum(band,at,count)/.1;
    require(same_bits(full,got),"Majorant mismatch");
    ++checks;
    rows+=at.fraction>=0. && at.fraction<=1. ? list.size[at.i] : count;
    all+=count;
  }
};
template<unsigned N>
static void test(FlightBand<N> const& band,unsigned count,Stats& stats) {
  MajorantRows<N> rows(band,count);
  for(unsigned i=0;i<N-1;++i) {
    require(rows.size[i] && rows.size[i]<=count,"No possible maximum");
    for(double u:{-1.e-15,0.,std::nextafter(0.,1.),.25,.5,.75,
                  std::nextafter(1.,0.),1.,std::nextafter(1.,2.)})
      stats.check(band,rows,{i,u},count);
    double e=band.energy[i];
    for(double v:{std::nextafter(e,0.),e,std::nextafter(e,1000.)})
      stats.check(band,rows,band.locate(v),count);
  }
  std::mt19937_64 rng(620417);
  for(unsigned i=0;i<50000;++i)
    stats.check(band,rows,{unsigned(rng()%(N-1)),std::generate_canonical<double,53>(rng)},count);
}
template<unsigned N>
static void synthetic(FlightBand<N>& b,Stats& stats) {
  b.log_min=std::log(.15);
  b.inv_width=(N-1)/(std::log(10.)-b.log_min);
  for(unsigned i=0;i<N;++i) {
    b.energy[i]=std::exp(b.log_min+i/b.inv_width);
    for(unsigned j=0;j<studio::media;++j)
      b.mu[i][j]=.001*(1+j);
    unsigned last=studio::media-1;
    // Opposite slopes and an intermediate winner, plus exact ties.
    b.mu[i][last]=i%2 ? .25 : .75;
    b.mu[i][last-1]=i%2 ? .75 : .25;
    b.mu[i][0]=.6;
    if (i==3 || i==4)for(auto& x:b.mu[i])x=.01;
    if (i==5)b.mu[i][0]=std::nextafter(.01,1.);
  }
  MajorantRows<N> list(b,studio::media);
  require(list.size[3]==studio::media,"Equal rows were discarded");
  require(same_bits(list.maximum(b,{0,.5},studio::media),.6),"Interior winner dropped");
  test(b,studio::media,stats);
  test(b,1,stats);
  b.mu[4][0]=std::numeric_limits<double>::quiet_NaN();
  bool rejected=false;
  try { MajorantRows<N> invalid(b,studio::media); }
  catch(std::runtime_error const&){ rejected=true; }
  require(rejected,"Invalid attenuation accepted");
}
template<int N> static void scales(Band<N>& b) {
  b.log_min=std::log(b.grid[0].mev);
  b.inv_width=(N-1)/(std::log(b.grid[N-1].mev)-b.log_min);
}
int main(int argc,char** argv) {
  Stats synth;
  auto b=std::make_unique<FlightBand<41>>();
  synthetic(*b,synth);
  std::cout<<"Synthetic rows="<<studio::media<<" checks="<<synth.checks<<"\n";
  if(argc==1)return 0;
  std::ifstream in(argv[1]);
  std::string line;
  require(bool(std::getline(in,line)) && line=="medium,band,node,mev,mu_mm_inv,cdf1,cdf2","Bad nodes");
  std::unique_ptr<Tables> t(new Tables);
  unsigned n=0;
  while(std::getline(in,line)) {
    std::replace(line.begin(),line.end(),',',' ');
    std::istringstream row(line);
    unsigned m,band,i;
    Node x;
    require(bool(row>>m>>band>>i>>x.mev>>x.mu>>x.cdf1>>x.cdf2),"Missing node");
    require(m<studio::media && m==n/92 && (band==1 || band==2) &&
            (band==1 ? i<41 && i==n%92 : i<51 && i+41==n%92),"Unexpected node");
    (band==1 ? t->medium[m].low.grid[i] : t->medium[m].high.grid[i])=x;
    ++n;
  }
  require(n && n%92==0,"Incomplete bands");
  t->count=n/92;
  for(unsigned m=0;m<t->count;++m){
    scales(t->medium[m].low);
    scales(t->medium[m].high);
  }
  t->pair_threshold=t->medium[0].high.grid[0].mev;
  auto bands=std::make_unique<FlightBands>(*t);
  Stats original;
  test(bands->low,t->count,original);
  test(bands->high,t->count,original);
  for(double e:{.15,std::nextafter(.15,1.),std::nextafter(t->pair_threshold,0.),
                t->pair_threshold,std::nextafter(t->pair_threshold,2.),10.000000001})
    for(unsigned m=0;m<t->count;++m)
      require(same_prob(bands->lookup(*t,m,e),t->lookup(m,e)),"Packed probabilities");
  std::cout<<"Archived tables checks="<<original.checks<<" inspected rows="<<original.rows
           <<" full scan="<<original.all<<"\n";
}
