// Isolated material regression. No source, scoring, Stepper or GPU needed.
// Prepared with OpenAI Codex (GPT-6) for the Celeritas 0.7.1 local experiment.
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include "G4Element.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4SystemOfUnits.hh"
#include "celeritas/Units.hh"
#include "celeritas/mat/ElementView.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/mat/MaterialView.hh"

namespace c=celeritas;
namespace u=celeritas::units;
namespace {
void expect(bool ok, std::string const& name) {
  if (!ok) throw std::runtime_error("Unexpected material result for "+name);
}

void evaluate(std::string const& name, bool control, std::ostream& out) {
  auto const* g4=G4NistManager::Instance()->FindOrBuildMaterial(name);
  expect(g4!=nullptr,name);
  c::MaterialParams::Input inp;
  c::MaterialParams::MaterialInput mat{};
  double cm_native=u::centimeter.value(), cm3_native=cm_native*cm_native*cm_native;
  mat.number_density=g4->GetTotNbOfAtomsPerVolume()*cm3/cm3_native;
  mat.temperature=g4->GetTemperature()/kelvin;
  mat.matter_state=g4->GetState()==kStateLiquid ? c::MatterState::liquid :
      (g4->GetState()==kStateGas ? c::MatterState::gas : c::MatterState::solid);
  mat.label=name;
  auto n=g4->GetNumberOfElements();
  for (std::size_t i=0;i<n;++i) {
    auto* el=g4->GetElement(i);
    c::MaterialParams::ElementInput entry{};
    entry.atomic_number=c::AtomicNumber{el->GetZasInt()};
    entry.atomic_mass=u::AmuMass(el->GetA()/(g/mole));
    entry.label=el->GetSymbol();
    inp.elements.push_back(entry);
    double f=g4->GetVecNbOfAtomsPerVolume()[i]/g4->GetTotNbOfAtomsPerVolume();
    mat.elements_fractions.emplace_back(c::id_cast<c::ElementId>(i),f);
  }
  inp.materials.push_back(mat);
  c::MaterialParams params(inp);
  auto m=params.get(c::PhysMatId{0});
  const double density=m.density()*cm3_native/u::gram.value();
  const double g4density=g4->GetDensity()/(g/cm3);
  double atom_sum=0.,mass_sum=0.;
  for (std::size_t i=0;i<n;++i) {
    auto [id,frac]=mat.elements_fractions[i];
    double coeff=params.get(id).mass_radiation_coeff();
    atom_sum+=frac*coeff;
    mass_sum+=g4->GetFractionVector()[i]*coeff;
  }
  const double factor=1./(m.density()*u::millimeter.value());
  const double atom=factor/atom_sum, mass=factor/mass_sum;
  const double reference=g4->GetRadlen()/mm;
  const double actual=m.radiation_length()/u::millimeter.value();
  out<<name<<','<<n<<','<<g4density<<','<<density<<','<<reference<<','<<actual
     <<','<<atom<<','<<mass<<','<<100*(actual/reference-1)<<'\n';
  expect(std::abs(density/g4density-1)<1e-6,name);
  expect(std::abs(actual/(control?atom:mass)-1)<1e-9,name);
  expect(std::abs(mass/reference-1)<1e-4,name);
  if (n==1) expect(std::abs(mass/atom-1)<1e-12,name);
  if (name=="G4_WATER") {
    expect(std::abs(reference-360.8)<0.2 && std::abs(atom-492.36)<0.1,name);
  }
}
}

int main(int argc,char** argv) {
  if (argc!=3 || !(std::string(argv[1])=="mass" || std::string(argv[1])=="stock")) {
    std::cerr<<"Usage: check_materials mass|stock material.csv\n";
    return 1;
  }
  try {
    std::ofstream out(argv[2]);
    out<<std::setprecision(16)
       <<"name,elements,g4_g_cm3,cel_g_cm3,g4_mm,cel_mm,by_atom_mm,by_mass_mm,bias_pct\n";
    for (auto name:{"G4_H","G4_C","G4_O","G4_Al","G4_AIR","G4_WATER",
                    "G4_POLYETHYLENE","G4_PLEXIGLASS","G4_TISSUE_SOFT_ICRP",
                    "G4_BONE_COMPACT_ICRU","G4_LUNG_ICRP","G4_ADIPOSE_TISSUE_ICRP"}) {
      evaluate(name,std::string(argv[1])=="stock",out);
    }
    out.close();
    if (!out) return 2;
  } catch (std::exception const& e) {
    std::cerr<<e.what()<<'\n';
    return 3;
  }
}
