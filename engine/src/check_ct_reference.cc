// Standalone CPU navigation check. No particle simulation. Run in a synthetic
// fixture directory with LAB_PHANTOM=ct. With LAB_CT_GEOMETRY set the grid is
// read from the shared geometry (native or 300 mm / 1 mm); otherwise the
// historical cubic test pattern must have byte (x/2 + 2*y + 3*z) % 5 at
// (x*N + y)*N + z. Adjacent X cells deliberately share tissue.
#include "WaterPhantom.hh"
#include "G4GeometryManager.hh"
#include "G4Navigator.hh"
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool test,char const* reason) {
  if (!test) throw std::runtime_error(reason);
}
int tissue(int x,int y,int z) { return (x/2+2*y+3*z)%5; }
}

int main() try {
  require(studio::is_ct(),"Use LAB_PHANTOM=ct");
  auto input=studio::ct_reference::read_input();
  auto const& shape=input.shape;
  bool const generic=input.generic;
  int const nx=shape.nx,ny=shape.ny,nz=shape.nz;
  auto flat=[&](int x,int y,int z) -> std::size_t {
    return (static_cast<std::size_t>(x)*static_cast<std::size_t>(ny)
            +static_cast<std::size_t>(y))*static_cast<std::size_t>(nz)
           +static_cast<std::size_t>(z);
  };
  if (!generic) {
    for (int x=0;x<nx;++x)
      for (int y=0;y<ny;++y)
        for (int z=0;z<nz;++z)
          require(input.xyz[flat(x,y,z)]==tissue(x,y,z),"Expected the synthetic test pattern");
  }
  bool uniform=false;
  if (generic) {
    uniform=true;
    auto const first=input.xyz[0];
    for (auto code : input.xyz)
      if (code!=first) {uniform=false;break;}
  }
  WaterPhantom detector(true);
  auto* world=detector.Construct();
  auto* geometry=G4GeometryManager::GetInstance();
  geometry->CloseGeometry();
  G4Navigator nav;
  nav.SetWorldVolume(world);
  unsigned long long same=0,different=0,visits=0;
  for (int axis=0;axis<3;++axis) {
    int const dim=shape.dim(axis);
    for (int sign : {-1,1}) {
      for (int line : {0,dim/3,dim-1}) {
        std::array<int,3> index{};
        if (generic) {
          // Generic anisotropic fixture: a fixed mid-grid transverse line for
          // each axis. The material truth comes from the input file itself.
          for (int a=0;a<3;++a) index[a]=shape.dim(a)/2;
        } else {
          index={line,nx-1-line,(line+1)%nx};
        }
        index[axis]=sign>0 ? 0 : dim-1;
        G4ThreeVector direction;
        direction[axis]=sign;
        G4ThreeVector point;
        for (int a=0;a<3;++a)
          point[a]=shape.center(a,index[a])*mm;
        int previous=-1;
        for (int step=0;step<dim;++step) {
          auto* p=nav.LocateGlobalPointAndSetup(point,&direction,step!=0,false);
          require(p && p->GetName()=="CTVoxel" && p->GetRegularStructureId()==1,
                  "Expected a regular CT cell");
          int const x=index[0],y=index[1],z=index[2];
          require(p->GetCopyNo()==x+nx*(y+ny*z),
                  "Geant4 located the wrong physical copy");
          auto* scanner=p->GetParameterisation()->GetMaterialScanner();
          require(scanner && scanner->GetNumberOfMaterials()==static_cast<int>(studio::media_count()),
                  "Missing CT material scanner");
          int const m=input.xyz[flat(x,y,z)];
          auto* mat=p->GetLogicalVolume()->GetMaterial();
          require(mat==scanner->GetMaterial(m) && mat->GetName()==studio::medium_name(m),
                  "Wrong material after a CT boundary crossing");
          if (previous>=0) {
            if (previous==m) ++same;
            else ++different;
          }
          previous=m;
          ++visits;
          double safety=0;
          double const max_step=generic ? (2.*shape.half(axis)+50.)*mm : 400.*mm;
          double const length=nav.ComputeStep(point,direction,max_step,safety);
          double const spacing=shape.spacing(axis)*mm;
          double const expected=step ? spacing : .5*spacing;
          require(std::abs(length-expected)<1.e-8*mm,
                  "Skipped or displaced CT boundary");
          if (step+1==dim) break;
          nav.SetGeometricallyLimitedStep();
          point+=length*direction;
          index[axis]+=sign;
        }
      }
    }
  }
  unsigned long long const expected_visits=
    6ULL*static_cast<unsigned long long>(nx+ny+nz);
  unsigned long long const transitions=expected_visits-18ULL;
  require(visits==expected_visits && same+different==transitions,
          "Incomplete CT navigation coverage");
  if (generic) {
    require(uniform ? same==transitions : different>0,
            "Incomplete CT material-boundary coverage");
  } else {
    require(same && different && visits==18ULL*static_cast<unsigned long long>(nx)
            && same+different==18ULL*static_cast<unsigned long long>(nx-1),
            "Incomplete CT navigation coverage");
  }
  geometry->OpenGeometry();
  if (generic)
    std::cout<<"CT navigator nx="<<nx<<" ny="<<ny<<" nz="<<nz
             <<" visits="<<visits<<" same="<<same<<" different="<<different<<'\n';
  else
    std::cout<<"CT navigator n="<<input.n<<" visits="<<visits
             <<" same="<<same<<" different="<<different<<'\n';
  return 0;
} catch(std::exception const& ex) {
  std::cerr<<"CT navigator failed: "<<ex.what()<<'\n';
  return 1;
}
