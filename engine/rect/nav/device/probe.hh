#pragma once

#include "orange/OrangeParams.hh"

#include <vector>

namespace ct_device {
using celeritas::Real3;

// Only these initial conditions are uploaded. The reference trajectory and
// expected cells are never arguments to a device kernel. Native units are cm.
struct Ray {
    Real3 pos, dir;
};
struct Cell {
    int flat, volume, instance, impl, material, depth;
};
struct Step {
    Cell cell;
    Real3 endpoint;
    double length, initial_safety, midpoint_safety, capped_safety;
};
struct Result {
    int done, failed_line, steps;
};
struct Turn {
    Result status;
    Cell changed, child, reused;
    double length;
};
struct Witness {
    Real3 pos;
    double safety, cap;
    int done;
};
struct Output {
    std::vector<Result> results;
    std::vector<Step> segments; // ray-major, bounded by max_steps(n)
    std::vector<Turn> turns;
    std::vector<Witness> shell;
};
constexpr double safety_cap = .0375;
constexpr int max_steps(int n) { return 3*n+10; }
constexpr int turn_count = 8*26;
constexpr int done_token = 0x5a1001;
Output launch(celeritas::OrangeParams const& geo, int n,
              std::vector<Ray> const& rays, std::vector<Real3> const& shell);
} // namespace ct_device
