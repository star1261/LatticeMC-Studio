// Read a finished, standard 1 mm 300^3 double grid. A separate implementation
// re-bins the energy for every depth and radius. No transport/scoring headers.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
constexpr int n=300;
struct Band {
    std::array<double,31> mev{};  // 0-1, 1-2, ..., 29-30, overflow
    double energy=0, core=0, r2=0;
};
}

int main(int argc, char** argv) try {
    if (argc!=3) throw std::runtime_error("profile_water energy.f64 output.csv");
    std::ifstream f(argv[1],std::ios::binary);
    if (!f) throw std::runtime_error("Grid missing");
    std::array<Band,n> bands{};
    std::array<double,n*n> plane;
    for (int i=0;i<n;++i) {
        if (!f.read(reinterpret_cast<char*>(plane.data()),sizeof(plane)))
            throw std::runtime_error("Grid truncated");
        for (int j=0;j<n;++j) {
            double x=i+0.5-150., y=j+0.5-150.;
            const double rr=x*x+y*y;
            int b=std::min(30,static_cast<int>(std::sqrt(rr)));
            for (int k=0;k<n;++k) {
                double e=plane[j*n+k];
                if (!std::isfinite(e) || e<0) throw std::runtime_error("Invalid grid value");
                auto& a=bands[k];
                a.mev[b]+=e;
                a.energy+=e;
                if (b<20) {
                    a.core+=e;
                    a.r2+=rr*e;
                }
            }
        }
    }
    if (f.peek()!=EOF) throw std::runtime_error("Grid too long");
    std::ofstream out(argv[2]);
    out << "z_mm,all_MeV,r_lt20_MeV,r2_MeV_mm2";
    for (int b=0;b<30;++b) out<<",r"<<b;
    out << ",r_ge30\n" << std::setprecision(17);
    for (int k=0;k<n;++k) {
        auto const& a=bands[k];
        out << k+0.5-150. << ',' << a.energy << ',' << a.core << ',' << a.r2;
        for (auto e:a.mev) out<<','<<e;
        out<<'\n';
    }
    out.close();
    if (!out) throw std::runtime_error("Cannot write profile file");
    return 0;
} catch (std::exception const& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
