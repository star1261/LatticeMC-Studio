// Independent readback. No transport headers or scorer lookup functions.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
// In units (d/4, sqrt(2/3)*d/2, sqrt(3)*d/12) all peaks and edge
// midpoints have integer coordinates. Squared distances are exact in d²/48.
struct Site { int x,y,z; };
int separation(Site a, Site b) {
    int x=a.x-b.x, y=a.y-b.y, z=a.z-b.z;
    return 3*x*x+8*y*y+z*z;
}

std::vector<unsigned char> hcp_mask(int n, double pitch, double radius) {
    std::vector<Site> sites={{0,0,0},{-4,0,0},{4,0,0},
                             {-2,0,-6},{2,0,-6},{-2,0,6},{2,0,6}};
    for (int y : {-2,2}) {
        sites.insert(sites.end(),{{-2,y,2},{2,y,2},{0,y,-4},
                                  {0,y,8},{-4,y,-4},{4,y,-4}});
    }
    const int peaks=static_cast<int>(sites.size());
    std::vector<unsigned char> regions(peaks,1);
    int within=0, between=0;
    for (int i=0; i<peaks; ++i) for (int j=0; j<i; ++j) {
        const Site a=sites[i], b=sites[j];
        const int metric=separation(a,b);
        if (metric<48) throw std::runtime_error("HCP centers closer than pitch");
        if (metric!=48) continue;
        sites.push_back({(a.x+b.x)/2,(a.y+b.y)/2,(a.z+b.z)/2});
        regions.push_back(a.y==b.y ? 2 : 3);
        if (a.y==b.y) ++within; else ++between;
    }
    if (peaks!=19 || within!=30 || between!=30)
        throw std::runtime_error("Incorrect HCP neighbor graph");

    // The minimum allowed center spacing is d/2. Tangent spheres are legal
    // at the limiting diameter, but no sampled voxel may belong to both.
    std::vector<unsigned char> mask(n*n*n,0);
    const long double width=300.L/n;
    for (std::size_t s=0; s<sites.size(); ++s) {
        const Site v=sites[s];
        for (std::size_t t=0; t<s; ++t)
            if (separation(v,sites[t])<12)
                throw std::runtime_error("Duplicate or overlapping HCP sites");
        const long double center[]={v.x*pitch/4.L, v.y*pitch*std::sqrt(2.L/3)/2,
                                    v.z*pitch*std::sqrt(3.L)/12};
        int lo[3],hi[3];
        for (int a=0; a<3; ++a) {
            lo[a]=static_cast<int>(std::floor((center[a]-radius+150)/width));
            hi[a]=static_cast<int>(std::floor((center[a]+radius+150)/width));
            if (lo[a]<0 || hi[a]>=n) throw std::runtime_error("HCP sphere outside grid");
        }
        int occupied=0;
        for (int x=lo[0]; x<=hi[0]; ++x)
        for (int y=lo[1]; y<=hi[1]; ++y)
        for (int z=lo[2]; z<=hi[2]; ++z) {
            const long double dx=(x+.5L)*width-150-center[0];
            const long double dy=(y+.5L)*width-150-center[1];
            const long double dz=(z+.5L)*width-150-center[2];
            if (dx*dx+dy*dy+dz*dz>static_cast<long double>(radius)*radius) continue;
            auto& label=mask[(x*n+y)*n+z];
            if (label) throw std::runtime_error("Overlapping HCP voxel masks");
            label=regions[s];
            ++occupied;
        }
        if (!occupied) throw std::runtime_error("Empty HCP sphere");
    }
    return mask;
}

using Center=std::array<double,3>;
using Points=std::vector<Center>;
Points read_centers(std::filesystem::path const& grid) {
    std::ifstream in(grid.parent_path()/"centers.txt");
    if(!in) throw std::runtime_error("Missing point file for irregular evidence");
    Points points;
    while(in>>std::ws && !in.eof()) {
        Center c{};
        if(!(in>>c[0]>>c[1]>>c[2]) || points.size()>=64)
            throw std::runtime_error("Malformed point file");
        for(auto x:c)
            if(!(std::abs(x)<=130.)) throw std::runtime_error("Point out of range");
        for(auto const& p:points)
            if(std::hypot(c[0]-p[0],c[1]-p[1],c[2]-p[2])<25.9-1.e-12)
                throw std::runtime_error("Inadequate spacing");
        points.push_back(c);
    }
    if(points.empty() || !in.eof()) throw std::runtime_error("Bad center data");
    return points;
}

std::vector<unsigned char> radial_mask(Points const& points) {
    std::vector<unsigned char> labels(300*300*300,0);
    for(auto const& c:points) {
        int lo[3],hi[3];
        for(int k=0;k<3;++k) {
            lo[k]=int(std::floor(c[k]+149.5-12.5));
            hi[k]=int(std::ceil(c[k]+149.5+12.5));
        }
        for(int x=lo[0];x<=hi[0];++x) for(int y=lo[1];y<=hi[1];++y) for(int z=lo[2];z<=hi[2];++z) {
            double i=x+.5-150.-c[0],j=y+.5-150.-c[1],k=z+.5-150.-c[2];
            double d=i*i+j*j+k*k;
            if(d>12.5*12.5) continue;
            auto& v=labels.at((x*300+y)*300+z);
            if(v) throw std::runtime_error("Reused radial voxel");
            v=1+(d>5.*5.)+(d>10.*10.);
        }
    }
    return labels;
}

std::vector<double> distances(int n, double spacing, int count) {
    std::vector<double> out(n, 1.e10);
    for (int i=0; i<n; ++i) {
        const double x = (i + 0.5) * (300.0/n) - 150.;
        for (int k=0; k<count; ++k) {
            const double d = x - spacing*(k - (count-1)/2.0);
            out[i] = std::min(out[i], d*d);
        }
    }
    return out;
}
void read_plane(std::ifstream& file, std::vector<double>& dest) {
    if (!file.read(reinterpret_cast<char*>(dest.data()), dest.size()*sizeof(double)))
        throw std::runtime_error("Missing or truncated grid");
}
}

int main(int argc, char** argv) try {
    if (argc!=6 && argc!=7)
        throw std::runtime_error("grid_audit bins side spacing roi_diameter grid [peer]");
    int n=std::stoi(argv[1]), side=std::stoi(argv[2]);
    double d=std::stod(argv[3]), r=std::stod(argv[4])/2;
    bool compare=argc==7;
    const bool hcp=side==19;
    const bool radial=side==0;
    if ((n!=120 && n!=300) || (side!=2 && side!=3 && !hcp && !radial))
        throw std::runtime_error("Invalid grid or lattice type");
    std::vector<unsigned char> mask;
    std::vector<double> v,m;
    if (radial) {
        if(n!=300 || d!=26 || r!=5) throw std::runtime_error("Wrong radial grid");
        auto centers=read_centers(argv[5]);
        if(compare && read_centers(argv[6])!=centers)
            throw std::runtime_error("Unequal layouts in paired volumes");
        mask=radial_mask(centers);
    } else if (hcp) {
        if (!(d>=20 && d<=50 && d==std::floor(d) && r>=3 && r<=10 && 4*r<=d))
            throw std::runtime_error("Invalid HCP spacing or ROI");
        mask=hcp_mask(n,d,r);
    } else {
        if (!(r>0 && (d>4*r || (d==4*r && std::floor(2*r)==2*r))))
            throw std::runtime_error("Invalid lattice");
        v=distances(n,d,side);
        m=distances(n,d,side-1);
    }
    std::ifstream a(argv[5], std::ios::binary), b;
    if (compare) b.open(argv[6], std::ios::binary);
    std::vector<double> plane(n*n), peer(n*n);
    std::array<long double,4> energy{};
    std::array<int,4> counts{};
    double maxdiff=0.;
    for (int i=0; i<n; ++i) {
        read_plane(a,plane);
        if (compare) read_plane(b,peer);
        for (int j=0; j<n; ++j) for (int k=0; k<n; ++k) {
            double e=plane[j*n+k], t=peer[j*n+k];
            if (!std::isfinite(e) || e<0 || !std::isfinite(t) || t<0)
                throw std::runtime_error("Invalid voxel energy");
            if (compare) maxdiff=std::max(maxdiff, std::abs(e-t));
            int region=0;
            if (hcp || radial) region=mask[(i*n+j)*n+k];
            else if (v[i]+v[j]+v[k]<=r*r) region=1;
            else if (m[i]+v[j]+v[k]<=r*r || v[i]+v[j]+m[k]<=r*r) region=2;
            else if (v[i]+m[j]+v[k]<=r*r) region=3;
            ++counts[region];
            energy[region]+=e;
        }
    }
    if (a.peek()!=EOF || (compare && b.peek()!=EOF))
        throw std::runtime_error("Trailing grid data");
    std::cout << std::setprecision(17) << maxdiff;
    for (int g=0; g<4; ++g) std::cout << " " << counts[g] << " " << energy[g];
    std::cout << "\n";
    return 0;
} catch (std::exception const& e) {
    std::cerr << e.what() << "\n";
    return 1;
}
