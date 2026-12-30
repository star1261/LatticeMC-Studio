#pragma once
// Shared voxel-grid dimensions and spacing for host and device code.
// The dose grid is always centred on the simulation origin; voxel centres are
// -half + (i + 0.5) * spacing and storage is [x][y][z] with z fastest.
#include <array>
#include <cmath>
#include <cstddef>

#if defined(__CUDACC__)
#  define GRID_SHAPE_BOTH __host__ __device__
#else
#  define GRID_SHAPE_BOTH
#endif

namespace studio {

struct GridShape {
  int nx{300}, ny{300}, nz{300};
  double dx{1.}, dy{1.}, dz{1.}; // millimetres

  GRID_SHAPE_BOTH static GridShape cubic(int n) {
    GridShape s;
    s.nx = s.ny = s.nz = n;
    s.dx = s.dy = s.dz = 300.0 / n;
    return s;
  }
  GRID_SHAPE_BOTH static GridShape make(int nx, int ny, int nz,
                                        double dx, double dy, double dz) {
    GridShape s;
    s.nx = nx; s.ny = ny; s.nz = nz;
    s.dx = dx; s.dy = dy; s.dz = dz;
    return s;
  }

  GRID_SHAPE_BOTH int dim(int a) const { return a == 0 ? nx : (a == 1 ? ny : nz); }
  GRID_SHAPE_BOTH double spacing(int a) const { return a == 0 ? dx : (a == 1 ? dy : dz); }
  GRID_SHAPE_BOTH double half(int a) const { return dim(a) * spacing(a) * 0.5; }
  GRID_SHAPE_BOTH double center(int a, int i) const {
    return -half(a) + (i + 0.5) * spacing(a);
  }
  GRID_SHAPE_BOTH std::size_t count() const {
    return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)
           * static_cast<std::size_t>(nz);
  }
  GRID_SHAPE_BOTH bool cubic() const { return nx == ny && ny == nz && dx == dy && dy == dz; }
  GRID_SHAPE_BOTH bool same(GridShape const& o) const {
    return nx == o.nx && ny == o.ny && nz == o.nz
           && dx == o.dx && dy == o.dy && dz == o.dz;
  }
};

} // namespace studio

#undef GRID_SHAPE_BOTH
