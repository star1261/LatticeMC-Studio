#pragma once
// Optional group averages for equal-weight, centred cubic water fields.
// One observation per GROUP PER BATCH. Never count group members as independent.
#include "SiteLayout.hh"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <vector>

namespace lattice_sites {
struct Reading {
    double cumulative, mean, m2, rse;
};

struct Orbit {
    int count{};
    int member[16]{};
};
static_assert(sizeof(Orbit) == 68 && sizeof(Reading) == 32, "Unexpected precision record size");

inline std::vector<Orbit> orbits(Lattice const& c, Layout const& layout)
{
    if ((c.side != 2 && c.side != 3) || c.pencil)
        throw std::runtime_error("Orbits require a centred cubic lattice");
    auto sites = centers(c);
    if (layout.ranges.size() != sites.size())
        throw std::runtime_error("Orbit mask length mismatch");
    auto equivalent = [](hcp::Point a, hcp::Point b) {
        return std::abs(a.y) == std::abs(b.y) &&
               ((std::abs(a.x) == std::abs(b.x) && std::abs(a.z) == std::abs(b.z)) ||
                (std::abs(a.x) == std::abs(b.z) && std::abs(a.z) == std::abs(b.x)));
    };
    std::vector<Orbit> out;
    for (int j = 0; j < int(sites.size()); ++j) {
        auto const& p = sites[j];
        auto r = layout.ranges[j];
        if (p.group != r.region || r.end <= r.begin)
            throw std::runtime_error("Missing orbit member");
        auto it = std::find_if(out.begin(),out.end(),[&](Orbit const& g) {
            auto const& a = sites[g.member[0]];
            return a.group == p.group && equivalent(a.center,p.center);
        });
        if (it == out.end()) {
            out.push_back(Orbit{});
            it = out.end()-1;
            it->member[0] = j;
        }
        auto other = layout.ranges[it->member[0]];
        if (it->count >= 16 || r.end-r.begin != other.end-other.begin)
            throw std::runtime_error("Unequal orbit size or voxel mass");
        it->member[it->count++] = j;
    }
    if (out.size() != (c.side == 2 ? 3u : 13u))
        throw std::runtime_error("Unexpected number of cubic orbits");
    return out;
}

// A fixed ordering on host and device. Every member has equal water mass.
// Differencing the two consecutive cumulative sums keeps the within-batch
// covariance, including interactions that deposit energy in multiple spheres.
#if defined(__CUDACC__)
__host__ __device__
#endif
inline Reading estimate_orbit(Orbit const& orbit, Reading const* sites,
                              Reading prior, int batch)
{
    double sum = 0.;
    bool good = prior.rse >= -1.;
    for (int i = 0; i < orbit.count; ++i) {
        auto const& v = sites[orbit.member[i]];
        good = good && v.rse >= -1. && v.cumulative >= 0.;
        sum += v.cumulative;
    }
    double now = sum / orbit.count;
    double value = now - prior.cumulative;
    double diff = value - prior.mean;
    double mean = prior.mean + diff / (batch+1);
    double m2 = prior.m2 + diff * (value-mean);
    double error = -1.;
    if (batch > 0 && mean > 0.)
        error = ::sqrt(m2 / (batch * (batch+1))) / mean;
    if (!(good && value >= 0. && m2 >= 0. && std::isfinite(now)
          && std::isfinite(m2) && std::isfinite(error)))
        error = -2.;
    return {now,mean,m2,error};
}

inline void write_orbits(std::vector<Orbit> const& groups, Reading const* records,
                         int done, int planned, int bp, bool device)
{
    auto count = int(groups.size());
    if (!records || count < 1 || done < 1 || done > planned || bp < 0)
        throw std::runtime_error("Invalid orbit report");
    std::ofstream fp;
    fp.exceptions(std::ios::badbit|std::ios::failbit);
    fp.open("orbit-groups.csv");
    fp << "orbit,site\n";
    for (int j=0; j<count; ++j)
        for (int i=0; i<groups[j].count; ++i)
            fp << j+1 << ',' << groups[j].member[i]+1 << '\n';
    fp.close();
    fp.open("orbit-blocks.csv");
    fp << "block,orbit,members,mean_cumulative_MeV,rse\n" << std::setprecision(17);
    for (int b=0; b<planned; ++b) {
        for (int j=0; j<count; ++j) {
            auto const& r=records[b*count+j];
            if (b>=done) {
                if (r.cumulative || r.mean || r.m2 || r.rse)
                    throw std::runtime_error("Orbit record beyond stop");
                continue;
            }
            if (!(r.rse >= -1. && std::isfinite(r.rse) && r.cumulative >= 0.
                  && std::isfinite(r.cumulative)))
                throw std::runtime_error("Invalid orbit estimate");
            fp << b+1 << ',' << j+1 << ',' << groups[j].count << ','
               << r.cumulative << ',' << r.rse << '\n';
        }
    }
    fp.close();
    fp.open("orbit-control.csv");
    fp << "groups,planned,completed,orbit_bp,group_bytes,report_bytes\n"
       << count << ',' << planned << ',' << done << ',' << bp << ','
       << (device ? sizeof(Orbit)*count : 0) << ','
       << (device ? sizeof(Reading)*count*planned : 0) << '\n';
    fp.close();
}
} // namespace lattice_sites
