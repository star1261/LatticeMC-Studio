#pragma once
// Host-side loader for the shared CT geometry (ct-geometry.json).
// Device code only sees the plain GridShape value propagated through Grid.
#include "GridShape.hh"
#include <nlohmann/json.hpp>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

namespace studio {

struct Geometry {
  GridShape grid{};                 // dose grid = CT grid for native mode
  GridShape material{};             // material grid (same as grid when native)
  bool native{false};               // true when a geometry file was supplied
  std::string kind{"legacy-cube-300"};
  double world_half[3]{300., 300., 300.};
  double source_half[2]{225., 225.}; // x and z launch-square half extents
  double voxel_volume_mm3{1.0};
  double center_mm[3]{0., 0., 0.};
  std::size_t material_count{0};
  bool ct{false};

  std::size_t dose_count() const { return grid.count(); }
  std::size_t material_count_value() const { return material_count; }
};

inline Geometry parse_ct_geometry(nlohmann::json const& root) {
  auto const& j = root.contains("geometry") ? root.at("geometry") : root;
  auto require = [](bool ok) {
    if (!ok) throw std::runtime_error("Invalid or inconsistent CT geometry");
  };
  auto vector3 = [&](nlohmann::json const& v) {
    require(v.is_array() && v.size() == 3);
    std::array<double,3> out{};
    for (int i = 0; i < 3; ++i) {
      require(v[i].is_number());
      out[i] = v[i].get<double>();
      require(std::isfinite(out[i]));
    }
    return out;
  };
  auto read_shape = [&](nlohmann::json const& obj) {
    auto const& dim = obj.at("shape");
    require(dim.is_array() && dim.size() == 3);
    auto d = vector3(obj.at("spacing_mm"));
    for (int a = 0; a < 3; ++a) {
      require(dim[a].is_number_integer() && dim[a] >= 1 && dim[a] <= 1000000 && d[a] > 0.);
      require(std::isfinite(d[a]*dim[a].get<int>()));
    }
    auto shape = GridShape::make(dim[0].get<int>(),dim[1].get<int>(),dim[2].get<int>(),
                                 d[0],d[1],d[2]);
    require(shape.count() <= 2000000000ULL);
    return shape;
  };
  Geometry g;
  g.native = true;
  g.ct = true;
  g.kind = j.at("kind").get<std::string>();
  require((g.kind == "ct-native" || g.kind == "legacy-cube-300") &&
          j.at("coord") == "LPS" && j.at("units") == "mm" && j.at("order") == "xyz-z-fastest");
  auto const& direction = j.at("direction");
  require(direction.at("tilted") == false &&
          direction.at("axis_vectors") == nlohmann::json::array({{1,0,0},{0,1,0},{0,0,1}}) &&
          direction.at("dicom_iop") == nlohmann::json::array({1,0,0,0,1,0}));
  g.grid = read_shape(j);
  g.material = read_shape(j.at("material"));
  require(g.grid.same(read_shape(j.at("dose"))));
  g.material_count = g.material.count();
  if (g.kind == "ct-native") {
    require(g.grid.same(g.material));
  } else {
    auto const& pitch = j.at("legacy_pitch_mm");
    require(pitch.is_number_integer() && (pitch == 1 || pitch == 3 || pitch == 6));
    require(g.grid.same(GridShape::cubic(300)) &&
            g.material.same(GridShape::cubic(300/pitch.get<int>())));
  }
  auto const& repeat = j.at("material").at("repeat");
  require(repeat.is_array() && repeat.size() == 3);
  auto world = vector3(j.at("world_half_mm"));
  auto center = vector3(j.at("center_mm"));
  auto first = vector3(j.at("first_center_mm"));
  auto mfirst = vector3(j.at("material").at("first_center_mm"));
  require(first == vector3(j.at("dose").at("first_center_mm")));
  for (int i = 0; i < 3; ++i) {
    require(repeat[i].is_number_integer() && repeat[i] == g.grid.dim(i)/g.material.dim(i));
    g.center_mm[i] = center[i];
    g.world_half[i] = g.grid.half(i) + 150.;
    require(std::abs(world[i] - g.world_half[i]) < 1.e-7 &&
            std::abs(first[i] - center[i] - g.grid.center(i,0)) < 1.e-7 &&
            std::abs(mfirst[i] - center[i] - g.material.center(i,0)) < 1.e-7);
  }
  auto const& source = j.at("source_square_half_mm");
  require(source.is_array() && source.size() == 2);
  for (int i = 0; i < 2; ++i) {
    g.source_half[i] = g.grid.half(i*2) + 75.;
    require(source[i].is_number() && std::abs(source[i].get<double>() - g.source_half[i]) < 1.e-7);
  }
  g.voxel_volume_mm3 = g.grid.dx*g.grid.dy*g.grid.dz;
  require(g.voxel_volume_mm3 > 0 && std::isfinite(g.voxel_volume_mm3) &&
          j.at("voxel_volume_mm3").is_number() &&
          std::abs(j.at("voxel_volume_mm3").get<double>()/g.voxel_volume_mm3 - 1.) < 1.e-10);
  return g;
}

inline Geometry read_ct_geometry(std::string const& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open CT geometry file");
  nlohmann::json root;
  in >> root;
  return parse_ct_geometry(root);
}

// Load once per process.  Without LAB_CT_GEOMETRY the historical 300 mm cube
// with 1 mm dose grid is assumed (material pitch is inferred from file size).
inline Geometry const& geometry() {
  static Geometry g = [] {
    char const* path = std::getenv("LAB_CT_GEOMETRY");
    if (path && *path) return read_ct_geometry(path);
    Geometry legacy;
    legacy.grid = GridShape::cubic(300);
    legacy.material = GridShape::cubic(300);
    legacy.native = false;
    legacy.ct = false;
    legacy.world_half[0] = legacy.world_half[1] = legacy.world_half[2] = 300.;
    legacy.source_half[0] = legacy.source_half[1] = 225.;
    legacy.voxel_volume_mm3 = 1.0;
    return legacy;
  }();
  return g;
}

inline bool has_ct_geometry_file() {
  char const* path = std::getenv("LAB_CT_GEOMETRY");
  return path && *path;
}

} // namespace studio
