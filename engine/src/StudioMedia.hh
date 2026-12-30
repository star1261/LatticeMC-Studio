#pragma once

// Own the mapping between Geant4 names and the dense, stable indices used
// by physics tables. A Celeritas material id must first be translated.
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>

namespace studio {
inline constexpr unsigned base_media = 5;
#ifdef STUDIO_CT_EXTENDED_MEDIA
inline constexpr unsigned media = 256;
#else
inline constexpr unsigned media = base_media;
#endif
inline constexpr double base_density[base_media]={.00120479,1.,.30,1.03,1.92};
inline constexpr unsigned elements = 16;
inline constexpr unsigned max_z = 30;
inline constexpr char const* names[base_media] = {
  "G4_AIR", "G4_WATER", "StudioLung030", "G4_TISSUE_SOFT_ICRP",
  "G4_BONE_CORTICAL_ICRP"
};
inline constexpr char const* volumes[base_media] = {
  "World", "Water", "LungInsert", "SoftInsert", "BoneInsert"
};

inline bool is_ct() {
  auto value = std::getenv("LAB_PHANTOM");
  return value && std::string_view(value) == "ct";
}
// One read per subprocess, prior to creating the material-cuts couples.
// Material IDs, not tissue IDs, are used throughout particle transport.
struct CtMedia {
  unsigned count=base_media;
  std::array<double,media> density{};
  std::array<unsigned,media> tissue{};
  std::array<std::string,media> material,volume;
  CtMedia() {
    for (unsigned i=0;i<base_media;++i) {
      density[i]=base_density[i];
      tissue[i]=i;
      material[i]=names[i];
      volume[i]=volumes[i];
    }
    auto flag=std::getenv("LAB_CT_DENSITY");
    if (!flag) return;
    constexpr char path[]="ct-densities.txt";
    if (!is_ct() || !std::getenv("LAB_CT_GEOMETRY") || std::string_view(flag)!="1" ||
        media<=base_media || !std::filesystem::is_regular_file(std::filesystem::symlink_status(path)))
      throw std::runtime_error("Calibrated CT requires native input and indexed navigation");
    std::ifstream in(path);
    if (!(in>>count) || count<base_media || count>media)
      throw std::runtime_error("Invalid number of CT density bins");
    for (unsigned i=0;i<count;++i) {
      unsigned index,code;
      double rho;
      if (!(in>>index>>code>>rho) || i!=index || code>=base_media || !std::isfinite(rho) ||
          rho<=0. || (i<base_media && (code!=i || rho!=base_density[i])))
        throw std::runtime_error("Invalid CT material, tissue or density");
      if (i>=base_media) {
        material[i]="StudioDensity"+std::to_string(i);
        volume[i]="DensityCell"+std::to_string(i);
        tissue[i]=code;
        density[i]=rho;
      }
    }
    in>>std::ws;
    if (!in.eof() || in.bad()) throw std::runtime_error("Trailing CT density data");
  }
};
inline CtMedia const& ct_media() {
  static CtMedia const catalog;
  return catalog;
}
inline unsigned media_count() {
  auto value = std::getenv("LAB_PHANTOM");
  if (!value || std::string_view(value) == "water") return 2;
  if (is_ct()) return ct_media().count;
  if (std::string_view(value) == "layers") return base_media;
  throw std::runtime_error("LAB_PHANTOM must be water, layers or ct");
}
inline char const* medium_name(unsigned i) {
  if (i >= ct_media().count) throw std::out_of_range("Unknown studio medium");
  return ct_media().material[i].c_str();
}
inline char const* volume_name(unsigned i) {
  if (i >= ct_media().count) throw std::out_of_range("Unknown studio volume");
  return ct_media().volume[i].c_str();
}
inline unsigned medium_index(std::string_view name) {
  for (unsigned k = 0; k < ct_media().count; ++k)
    if (name == ct_media().material[k]) return k;
  throw std::runtime_error("Unrecognized medium: " + std::string(name));
}
} // namespace studio
