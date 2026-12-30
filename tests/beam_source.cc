// Verify source geometry and fluence independently of transport.
#include "CounterSource.hh"
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool v) {
    if (!v) throw std::runtime_error("Source probe mismatch");
}
double norm(double x,double y,double z){return std::sqrt(x*x+y*y+z*z);}
}
int main() {
    using namespace lattice_source;
    lattice_points::Set s{};
    s.size=2;
    s.p[0]={-45.,0.,0.};
    s.p[1]={ 45.,0.,0.};
    auto p=irregular(171003529,s);
    auto old=s;
    auto save=[](char const* body){
        std::ofstream out("beams.txt");
        out<<body;
    };
    save("10 10 1\n10 10 1\n0 0 0\n");
    lattice_points::load_apertures(s,"beams.txt");
    for(u32 ray=0;ray<100000;++ray) {
        int bin=-1;
        auto a=generate(p,ray,&old),b=generate(p,ray,&s,&bin);
        require(bin==int((ray%p.photons)/p.rays/s.size) && angle_bins(s)==24);
        require(fingerprint(a,ray)==fingerprint(b,ray));
    }
    save("8 6 1\n12 16 3\n2 3 0\n0 1 0 1\n0 -1 0 2\n1 2 3 5\n");
    lattice_points::load_apertures(s,"beams.txt");
    require(s.variable_spots);
    u32 energies[]={500,2000,6000};
    u32 cdf[]={1,4,5};
    p=irregular(171003529,s,energies,cdf,3);
    std::array<int,3> directions{},energy{};
    std::array<int,2> spots{};
    std::array<double,2> squared{};
    constexpr int count=960000;
    for(u32 ray=0;ray<count;++ray) {
        int bin=-1;
        auto a=generate(p,ray,&s,&bin);
        require(std::abs(norm(a.dx,a.dy,a.dz)-1.)<1.e-12);
        double most=std::max({std::abs(a.x),std::abs(a.y),std::abs(a.z)});
        require(most>150. && most<300.);
        int kind=a.dy==1.?0:a.dy==-1.?1:2;
        require(kind==bin && angle_bins(s)==3);
        ++directions[kind];++energy[a.bin];
        int chosen=-1;
        for(int i=0;i<2;++i) {
            double x=s.p[i].x-a.x,y=s.p[i].y-a.y,z=s.p[i].z-a.z;
            double t=x*a.dx+y*a.dy+z*a.dz;
            double r=norm(x-a.dx*t,y-a.dy*t,z-a.dz*t);
            if (t>=0 && r<=s.beam_radius[i]) {
                require(chosen==-1);chosen=i;
                double u=r/s.beam_radius[i];
                squared[i]+=u*u;
                ++spots[i];
            }
        }
        require(chosen>=0);
    }
    for(int i=0;i<2;++i) require(std::abs(squared[i]/spots[i]-.5)<.004);
    auto near=[](int n,double r){require(std::abs(double(n)/count-r)<.0025);};
    near(spots[0],.25);
    near(directions[0],.125);near(directions[1],.25);near(directions[2],.625);
    near(energy[0],.2);near(energy[1],.6);near(energy[2],.2);
    std::cout<<"PASS rays="<<count<<" spots="<<spots[0]<<","<<spots[1]
             <<" directions="<<directions[0]<<","<<directions[1]<<","<<directions[2]
             <<" spectrum="<<energy[0]<<","<<energy[1]<<","<<energy[2]<<"\n";
    save("8 6 1\n12 16 1\n1 360 -90\n");
    lattice_points::load_apertures(s,"beams.txt");
    require(s.n_directions==360 && !s.variable_spots);
    for(int i=0;i<360;++i) {
        auto const& d=s.directions[i];
        require(std::abs(norm(d.x,d.y,d.z)-1.)<1.e-12 && d.y==0.);
        require(std::abs(d.x*d.ux+d.y*d.uy+d.z*d.uz)<1.e-12);
    }
    for(int k=-20000;k<=20000;++k) {
        double t=k/10000.;
        auto a=azimuth(t);
        require(std::abs(a.x-std::sin(t*2*3.141592653589793))<3.e-15);
        require(std::abs(a.y-std::cos(t*2*3.141592653589793))<3.e-15);
    }
    save("8 6 1\n12 16 1\n3 1 0\n0 -13 360 -90 90 1\n");
    lattice_points::load_apertures(s,"beams.txt");
    require(s.n_arcs==1 && s.n_directions==0);
    double sum[3]{},second[3]{},r2=0.;
    for(u32 ray=0;ray<count;++ray) {
        auto a=generate(p,ray,&s);
        auto c=s.p[((ray%p.photons)/p.rays)%s.size];
        double x=c.x-a.x,y=c.y-a.y,z=c.z-a.z;
        double t=x*a.dx+y*a.dy+z*a.dz;
        double r=norm(x-a.dx*t,y-a.dy*t,z-a.dz*t)/(c.x<0?3.:8.);
        require(t>0. && r<=1. && std::abs(norm(a.dx,a.dy,a.dz)-1.)<1.e-14);
        double edge=std::max({std::abs(a.x),std::abs(a.y),std::abs(a.z)});
        require(edge>150. && edge<300.);
        r2+=r*r;
        double u[3]={a.dx,a.dy,a.dz};
        for(int j=0;j<3;++j){sum[j]+=u[j];second[j]+=u[j]*u[j];}
    }
    require(std::abs(r2/count-.5)<.002);
    for(int j=0;j<3;++j) {
        require(std::abs(sum[j]/count)<.0025);
        require(std::abs(second[j]/count-1./3.)<.0025);
    }
    // Two crossing partial arcs, a signed sweep, and a pole. Also check
    // that the measured mixture is independent of the aperture.
    save("8 6 1\n12 16 3\n3 3 0\n1 350 20 0 0 1\n2 0 -90 0 0 2\n0 0 360 -90 -90 5\n");
    lattice_points::load_apertures(s,"beams.txt");
    int arc_counts[3]{};
    for(u32 i=0;i<count;++i) {
        int bin=-1;
        auto r=generate(p,i,&s,&bin);
        require(fingerprint(r,i)==fingerprint(generate(p,i,&s),i));
        require(bin>=0 && bin<angle_bins(s) && bin%arc_el_bins==0);
        require(bin/arc_bins==(r.dy==-1.?2:r.dz==0.?0:1));
        if(r.dy==-1.){require(r.dx==0. && r.dz==0.);++arc_counts[2];}
        else if(r.dz==0.){require(r.dy>.9848);++arc_counts[0];}
        else {require(r.dx==0. && r.dy<0. && r.dz>0.);++arc_counts[1];}
    }
    near(arc_counts[0],.125);near(arc_counts[1],.25);near(arc_counts[2],.625);
    std::cout<<"PASS continuous arcs "<<arc_counts[0]<<","<<arc_counts[1]<<","<<arc_counts[2]<<"\n";
    // The three positive sectors of a two-arc path after expansion. The
    // zero-intensity sector [60,120) is absent. Check the identified bin
    // against the outgoing direction, independently of the random words.
    save("8 6 1\n12 16 3\n4 3 0\n0 0 60 0 0 1 30 0\n0 120 60 0 0 3 30 0\n"
         "1 15 -360 -45 45 4 -40 73\n");
    lattice_points::load_apertures(s,"beams.txt");
    require(angle_bins(s)==3*arc_bins);
    std::array<int,3*arc_bins> histogram{};
    unsigned long long digest=0;
    for(u32 i=0;i<count;++i) {
        int bin=-1,again=-1;
        auto r=generate(p,i,&s,&bin);
        auto replay=generate(p,i,&s,&again);
        require(bin>=0 && bin<angle_bins(s) && again==bin &&
                fingerprint(r,i)==fingerprint(replay,i));
        ++histogram[bin];
        digest^=fingerprint(r,i);
        int j=bin/arc_bins;
        auto d=arc_direction(s.arcs[j],p.seed,i);
        require(d.x==r.dx && d.y==r.dy && d.z==r.dz);
        require(std::abs(norm(d.x,d.y,d.z)-1.)<1.e-14 &&
                std::abs(norm(d.ux,d.uy,d.uz)-1.)<1.e-14 &&
                std::abs(norm(d.vx,d.vy,d.vz)-1.)<1.e-14 &&
                std::abs(d.x*d.ux+d.y*d.uy+d.z*d.uz)<1.e-14 &&
                std::abs(d.x*d.vx+d.y*d.vy+d.z*d.vz)<1.e-14 &&
                std::abs(d.ux*d.vx+d.uy*d.vy+d.uz*d.vz)<1.e-14);
        if(j<2) {
            require(std::abs(r.dy*std::sqrt(3.)-r.dz)<1.e-14);
            const double theta=std::atan2(r.dx,r.dz*2./std::sqrt(3.))*180./std::acos(-1.);
            require(theta>=120*j && theta<120*j+60.);
            require(bin%arc_bins==arc_el_bins*int((theta-120*j)/5.));
        }
    }
    for(int k=0;k<angle_bins(s);++k) {
        double expected=k<arc_bins?.125/12:k<2*arc_bins?.375/12:.5/72;
        if(k<2*arc_bins && k%arc_el_bins)require(histogram[k]==0);
        else require(std::abs(histogram[k]-expected*count)<6.*std::sqrt(expected*count));
    }
    require(digest!=0);
    std::cout<<"PASS tilted paths + sector bins "<<count<<" rays, signature "<<digest<<"\n";
    save("8 6 1\n12 16 3\n4 1 0\n0 0 360 0 0 1 91 0\n");
    bool rejected=false;
    try {lattice_points::load_apertures(s,"beams.txt");}
    catch(std::runtime_error const&) {rejected=true;}
    require(rejected);
    save("8 6 1\n12 16 3\n2 1 0\n0 0 0 1\n");
    try {lattice_points::load_apertures(s,"beams.txt");}
    catch(std::runtime_error const&) {return 0;}
    return 1;
}
