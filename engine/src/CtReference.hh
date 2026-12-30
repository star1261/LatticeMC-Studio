#pragma once

// Geant4 CPU geometry for the Studio CT material map. The file and the
// scoring lattice use X,Y,Z with Z contiguous. G4PhantomParameterisation
// numbers physical copies in the opposite order, with X contiguous.
#include "StudioMedia.hh"
#include "CtGeometry.hh"
#include "GridShape.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4PVParameterised.hh"
#include "G4PhantomParameterisation.hh"
#include "G4SystemOfUnits.hh"
#include "G4VVolumeMaterialScanner.hh"

#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace studio {
namespace ct_reference {

using Materials = std::vector<G4Material*>;

struct Input {
  // Legacy cubic width used by the old 50/100 synthetic checks. Zero when
  // the generic grid is non-cubic.
  std::size_t n{};
  GridShape shape{};                 // material grid; z-fastest storage
  std::vector<unsigned char> xyz;    // [x][y][z], z contiguous
  bool generic{};                    // true when LAB_CT_GEOMETRY is in use
};

inline Input read_input() {
  constexpr char name[]="ct-material.u8";
  if (!std::filesystem::is_regular_file(std::filesystem::symlink_status(name)))
    throw std::runtime_error("Expected a regular ct-material.u8 file");
  std::ifstream in(name,std::ios::binary|std::ios::ate);
  if (!in) throw std::runtime_error("Cannot read ct-material.u8");
  auto size=static_cast<std::streamoff>(in.tellg());
  auto const& geo=studio::geometry();
  Input v;
  if (geo.native) {
    // Native grids and the retained 300 mm / 1 mm option use the shared
    // geometry file. Material and dose grids coincide on this path.
    if (!geo.material.same(geo.grid))
      throw std::runtime_error("Generic CT geometry requires matching material and dose grids");
    v.generic=true;
    v.shape=geo.material;
    v.n=(v.shape.nx==v.shape.ny && v.shape.ny==v.shape.nz)
        ? static_cast<std::size_t>(v.shape.nx) : 0;
    if (size!=static_cast<std::streamoff>(v.shape.count()))
      throw std::runtime_error("Generic CT material file does not match the geometry grid");
  } else {
    for (std::size_t k=2;k<=300;++k) {
      if (300%k==0 && size==static_cast<std::streamoff>(k*k*k)) {
        v.n=k;
        break;
      }
    }
    if (!v.n)
      throw std::runtime_error("ct-material.u8 must be N cubed bytes, N divides 300 and 2 <= N <= 300");
    v.shape=GridShape::cubic(static_cast<int>(v.n));
  }
  v.xyz.resize(v.shape.count());
  in.seekg(0,std::ios::beg);
  in.read(reinterpret_cast<char*>(v.xyz.data()),static_cast<std::streamsize>(v.xyz.size()));
  if (!in || in.gcount()!=static_cast<std::streamsize>(v.xyz.size()) ||
      in.peek()!=std::char_traits<char>::eof() || in.bad())
    throw std::runtime_error("Incomplete or changing CT material map");
  auto const count=media_count();
  for (auto code : v.xyz)
    if (code>=count) throw std::runtime_error("CT material absent from density table");
  return v;
}

// G4Region::ScanVolumeTree consumes this list before cuts tables are built.
// Register all declared materials, even for a map with an absent tissue class.
class Scanner final : public G4VVolumeMaterialScanner {
 public:
  explicit Scanner(Materials const& materials) : materials_(materials) {}
  G4int GetNumberOfMaterials() const override {return static_cast<G4int>(materials_.size());}
  G4Material* GetMaterial(G4int index) const override {
    return materials_.at(static_cast<std::size_t>(index));
  }
 private:
  Materials materials_;
};

class Parameterisation final : public G4PhantomParameterisation {
 public:
  Parameterisation(G4Box* container,Materials const& materials,Input const& v)
      : scanner_(materials), slots_(v.xyz.size()), shape_(v.shape), generic_(v.generic) {
    auto const& s=shape_;
    SetVoxelDimensions(s.dx*mm*.5,s.dy*mm*.5,s.dz*mm*.5);
    SetNoVoxels(static_cast<std::size_t>(s.nx),static_cast<std::size_t>(s.ny),
                static_cast<std::size_t>(s.nz));
    std::vector<G4Material*> list(materials.begin(),materials.end());
    SetMaterials(list);
    // Store the index array in the parameterisation itself. The base class
    // borrows its address, and workers access the shared, immutable buffer.
    // G4 copy numbers are x-fastest while the input file is z-fastest.
    for (std::size_t z=0;z<static_cast<std::size_t>(s.nz);++z)
      for (std::size_t y=0;y<static_cast<std::size_t>(s.ny);++y)
        for (std::size_t x=0;x<static_cast<std::size_t>(s.nx);++x)
          slots_[x+static_cast<std::size_t>(s.nx)*(y+static_cast<std::size_t>(s.ny)*z)]
            =v.xyz[(x*static_cast<std::size_t>(s.ny)+y)*static_cast<std::size_t>(s.nz)+z];
    SetMaterialIndices(slots_.data());
    SetSkipEqualMaterials(false);
    BuildContainerSolid(container);
    CheckVoxelsFillContainer(container->GetXHalfLength(),container->GetYHalfLength(),
                             container->GetZHalfLength());
    if (GetNoVoxels()!=v.xyz.size() || SkipEqualMaterials())
      throw std::runtime_error("Inconsistent CT voxel count or boundary policy");
    validate(v,materials);
  }
  Parameterisation(Parameterisation const&)=delete;
  Parameterisation& operator=(Parameterisation const&)=delete;

  G4VVolumeMaterialScanner* GetMaterialScanner() override {return &scanner_;}

  G4int GetReplicaNo(G4ThreeVector const& point,G4ThreeVector const& direction) override {
    // The old 3/6 mm regressions keep Geant4's own lookup. All generic grids
    // (including the 300 x 1 mm option and every native spacing) use the
    // physical-length tolerance below. Geant4 11.4.3 compares the shifted
    // fractional index with tolerance * half-width, which misses exact
    // negative-going faces at small pitches (1 mm and below).
    if (!generic_ && GetNoVoxelsX()!=300)
      return G4PhantomParameterisation::GetReplicaNo(point,direction);
    auto const& s=shape_;
    G4int copy=0;
    for (int axis=2;axis>=0;--axis) {
      int const count=s.dim(axis);
      double const half=s.half(axis)*mm;
      double const width=s.spacing(axis)*mm;
      double const distance=point[axis]+half;
      if (!std::isfinite(distance) || distance < -kCarTolerance ||
          distance > 2.*half+kCarTolerance)
        return G4PhantomParameterisation::GetReplicaNo(point,direction);
      double const signed_tol=direction[axis]<0 ? -kCarTolerance : kCarTolerance;
      int i=static_cast<int>(std::floor((distance+signed_tol)/width));
      copy=copy*count+(i<0 ? 0 : i>=count ? count-1 : i);
    }
    return copy;
  }

 private:
  void validate(Input const& v,Materials const& materials) {
    // Check X,Y,Z independently, including directed face ties. The probes
    // use increasing world coordinates, independent of storage order.
    auto const& s=shape_;
    auto flat=[&](std::size_t x,std::size_t y,std::size_t z) {
      return (x*static_cast<std::size_t>(s.ny)+y)*static_cast<std::size_t>(s.nz)+z;
    };
    auto xyz=[&](int x,int y,int z) {
      G4ThreeVector p(s.center(0,x)*mm,s.center(1,y)*mm,s.center(2,z)*mm);
      return p;
    };
    for (int axis=0;axis<3;++axis) {
      std::size_t const count=static_cast<std::size_t>(s.dim(axis));
      std::array<std::size_t,3> base{
        static_cast<std::size_t>(s.nx/3),
        static_cast<std::size_t>(s.ny/2),
        static_cast<std::size_t>(s.nz-1)};
      for (std::size_t i=0;i<count;++i) {
        std::array<std::size_t,3> ijk=base;
        ijk[axis]=i;
        auto x=ijk[0],y=ijk[1],z=ijk[2];
        G4ThreeVector p=xyz(static_cast<int>(x),static_cast<int>(y),static_cast<int>(z)),d;
        d[axis]=1.;
        G4int copy=GetReplicaNo(p,d);
        if (copy<0 || static_cast<std::size_t>(copy)>=slots_.size() ||
            (GetTranslation(copy)-p).mag()>kCarTolerance ||
            ComputeMaterial(copy,nullptr)!=materials[v.xyz[flat(x,y,z)]])
          throw std::runtime_error("CT coordinate or material lookup mismatch");
        if (!i) continue;
        p[axis]=-s.half(axis)*mm+static_cast<double>(i)*s.spacing(axis)*mm;
        G4int const stride=axis==0 ? 1 : axis==1 ? s.nx : s.nx*s.ny;
        if (GetReplicaNo(p,d)!=copy || GetReplicaNo(p,-d)!=copy-stride)
          throw std::runtime_error("CT voxel face direction mismatch");
      }
    }
  }

  Scanner scanner_;
  std::vector<std::size_t> slots_;
  GridShape shape_;
  bool generic_{};
};

// G4PVParameterised borrows the parameterisation. Tie its lifetime to the
// placement in the Geant4 geometry store, including MT workspace teardown.
class Placement final : public G4PVParameterised {
 public:
  Placement(G4LogicalVolume* grid,G4LogicalVolume* parent,
            std::unique_ptr<Parameterisation> param)
      : G4PVParameterised("CTVoxel",grid,parent,kXAxis,
                          static_cast<G4int>(param->GetNoVoxels()),param.get(),false),
        owner_(std::move(param)) {
    SetRegularStructureId(1);
  }
 private:
  std::unique_ptr<Parameterisation> owner_;
};

} // namespace ct_reference

inline void install_ct_reference(G4LogicalVolume* phantom,
                                 ct_reference::Materials const& materials) {
  if (materials.size()!=media_count() || !phantom || phantom->GetNoDaughters()!=0 || phantom->GetMaterial()!=materials[1])
    throw std::runtime_error("CT needs an empty water container");
  for (unsigned m=0;m<materials.size();++m)
    if (!materials[m] || materials[m]->GetName()!=medium_name(m))
      throw std::runtime_error("CT material slot mismatch");
  auto v=ct_reference::read_input();
  auto const& shape=v.shape;
  auto* box=dynamic_cast<G4Box*>(phantom->GetSolid());
  if (!box || box->GetXHalfLength()!=shape.half(0)*mm ||
      box->GetYHalfLength()!=shape.half(1)*mm ||
      box->GetZHalfLength()!=shape.half(2)*mm)
    throw std::runtime_error("CT container half extents do not match the material grid");
  auto parameter=std::make_unique<ct_reference::Parameterisation>(box,materials,v);
  double const hx=shape.dx*mm*.5,hy=shape.dy*mm*.5,hz=shape.dz*mm*.5;
  auto* voxel=new G4LogicalVolume(new G4Box("CTVoxel",hx,hy,hz),materials[1],"CTVoxel");
  new ct_reference::Placement(voxel,phantom,std::move(parameter));
  if (v.generic) {
    auto const old=std::cout.precision();
    std::cout<<std::setprecision(17)
             <<"ct_cpu_nx="<<shape.nx<<" ct_cpu_ny="<<shape.ny<<" ct_cpu_nz="<<shape.nz
             <<" ct_cpu_spacing_mm="<<shape.dx<<","<<shape.dy<<","<<shape.dz
             <<" ct_cpu_copies="<<v.xyz.size()<<" ct_cpu_skip_equal=0"
             <<" ct_cpu_materials="<<materials.size()<<'\n';
    std::cout.precision(old);
  } else {
    std::cout<<"ct_cpu_n="<<v.n<<" ct_cpu_pitch_mm="<<300/v.n
             <<" ct_cpu_copies="<<v.xyz.size()<<" ct_cpu_skip_equal=0"
             <<" ct_cpu_materials="<<materials.size()<<" ct_cpu_directed_1mm="<<(v.n==300 ? 1 : 0)<<'\n';
  }
}
} // namespace studio
