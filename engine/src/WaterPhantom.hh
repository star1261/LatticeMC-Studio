#pragma once

#include "StudioMedia.hh"
#include "CtReference.hh"
#include "G4Box.hh"
#include "G4Material.hh"
#include "G4IonisParamMat.hh"
#include <algorithm>
#include <array>
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4VUserDetectorConstruction.hh"

class WaterPhantom : public G4VUserDetectorConstruction {
 public:
  explicit WaterPhantom(bool reference=false) : reference_(reference) {}

  // Match the elemental mass fractions and I of the NIST ICRP lung model.
  // Set the density of this separate air-filled tissue to a study value.
  static G4Material* aerated_lung(G4NistManager* nist) {
    auto* lung=new G4Material(studio::medium_name(2),.30*g/cm3,9);
    constexpr int z[]={1,6,7,8,11,15,16,17,19};
    constexpr double fraction[]={.105,.083,.023,.779,.002,.001,.002,.003,.002};
    for(unsigned i=0;i<9;++i) lung->AddElement(nist->FindOrBuildElement(z[i]),fraction[i]);
    lung->GetIonisation()->SetMeanExcitationEnergy(75.3*eV);
    return lung;
  }
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    auto* air = nist->FindOrBuildMaterial("G4_AIR");
    auto* water = nist->FindOrBuildMaterial("G4_WATER");
    // Native/legacy-1mm CT geometry is centred on the simulation origin and
    // carries its own box extents. The old 300 mm cube (water, layers and the
    // 3/6 mm CT compatibility path) keeps the historical constants.
    double world_half[3]={300.,300.,300.};
    double grid_half[3]={150.,150.,150.};
    if (studio::is_ct()) {
      auto const& geometry=studio::geometry();
      if (geometry.native) {
        for (int a=0;a<3;++a) {
          world_half[a]=geometry.world_half[a];
          grid_half[a]=geometry.grid.half(a);
        }
      }
    }
    auto* world = new G4LogicalVolume(
        new G4Box("World", world_half[0]*mm, world_half[1]*mm, world_half[2]*mm),
        air, "World");
    auto* root = new G4PVPlacement(nullptr, {}, world, "World", nullptr, false, 0);
    auto* phantom = new G4LogicalVolume(
        new G4Box("Water", grid_half[0]*mm, grid_half[1]*mm, grid_half[2]*mm),
        water, "Water");
    new G4PVPlacement(nullptr, {}, phantom, "Water", world, false, 0, true);
    if (studio::media_count()==2) return root;
    studio::ct_reference::Materials media{
       air,water,aerated_lung(nist),nist->FindOrBuildMaterial(studio::medium_name(3)),
       nist->FindOrBuildMaterial(studio::medium_name(4))};
    auto const& catalog=studio::ct_media();
    // Give each distinct density its own cuts couple and physics tables.
    // Copy the actual material's elemental fractions, state and excitation
    // energy. Do not silently reuse a separate base material's loss tables.
    for (unsigned i=studio::base_media;i<catalog.count;++i) {
      auto* base=media.at(catalog.tissue[i]);
      if (!base) throw std::runtime_error("Missing CT tissue");
      auto* item=new G4Material(studio::medium_name(i),catalog.density[i]*g/cm3,
                                1,base->GetState(),
                                base->GetTemperature(),base->GetPressure());
      item->AddMaterial(base,1.);
      item->GetIonisation()->SetMeanExcitationEnergy(base->GetIonisation()->GetMeanExcitationEnergy());
      media.push_back(item);
    }
    for (unsigned i=0;i<media.size();++i)
      if (!media[i] || media[i]->GetName()!=studio::medium_name(i) ||
          std::abs((media[i]->GetDensity()/(g/cm3))/catalog.density[i]-1.)>1.e-10)
        throw std::runtime_error("Cannot register studio physics material");
    if (reference_ && studio::is_ct()) {
      studio::install_ct_reference(phantom,media);
      return root;
    }
    auto place=[&](const char* name, unsigned material, double half, double z_min, double z_max) {
      auto* box=new G4Box(name,half*mm,half*mm,.5*(z_max-z_min)*mm);
      auto* lv=new G4LogicalVolume(box,media.at(material),name);
      new G4PVPlacement(nullptr,G4ThreeVector(0.,0.,.5*(z_min+z_max)*mm),
                        lv,name,phantom,false,0,true);
    };
    if (studio::is_ct()) {
      // For GPU CT these placements register material-cuts couples and canonical
      // volume ids only. ORANGE loads the complete CT lattice for tracking.
      if (catalog.count>studio::base_media) {
        // Placeholder solids fit even a small anisotropic CT. Universe IDs
        // still follow AirInsert, Water, LungInsert, SoftInsert, BoneInsert.
        double const dz=grid_half[2]/catalog.count;
        double const h=.3*std::min(grid_half[0],grid_half[1]);
        for (unsigned i=0;i<catalog.count;++i) {
          if (i==1) continue;
          double const z=(2.*i+1.-catalog.count)*dz;
          place(i?studio::volume_name(i):"AirInsert",i,h,z-dz*.5,z+dz*.5);
        }
        return root;
      }
      place("AirInsert",0,1., -10.,-8.);
      place("LungInsert",2,1., -6.,-4.);
      place("SoftInsert",3,1., -2.,0.);
      place("BoneInsert",4,1., 2.,4.);
    } else {
      place("LungInsert",2,110., -80.,-25.);
      place("SoftInsert",3,110., -20., 20.);
      place("BoneInsert",4,110.,  25., 65.);
    }
    return root;
  }
 private:
  bool reference_;
};
