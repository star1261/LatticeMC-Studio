// Construct the actual Celeritas models on the host and evaluate their tables.
// No run manager, particle source, interactions, GPU device or CT file.
#include "Epics2017.hh"
#include "../src/WaterPhantom.hh"
#include "G4EmStandardPhysics.hh"
#include "G4EmParameters.hh"
#include "G4Gamma.hh"
#include "G4LivermorePhotoElectricModel.hh"
#include "G4PhysicalConstants.hh"
#include "corecel/sys/Device.hh"
#include "celeritas/em/model/LivermorePEModel.hh"
#include "celeritas/em/xs/LivermorePEMicroXsCalculator.hh"
#include "celeritas/grid/NonuniformGridCalculator.hh"
#include "celeritas/io/LivermorePEReader.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/phys/ParticleParams.hh"
#include "celeritas/phys/PDGNumber.hh"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

namespace {
namespace cel = celeritas;
using Model = cel::LivermorePEModel;
using Mats = cel::MaterialParams;
using Materials = std::vector<G4Material*>;

void check(bool ok,char const* problem) {
    if (!ok) throw std::runtime_error(problem);
}

Mats::Input make_materials(Materials const& all) {
    Mats::Input input;
    std::map<int,G4Element const*> elements;
    for (auto* mat:all)
        for (std::size_t j=0;j<mat->GetNumberOfElements();++j) {
            auto* el=mat->GetElement(j);
            elements[el->GetZasInt()]=el;
        }
    // Reverse element order intentionally. An implementation that assumes
    // ElementId is the atomic number or a sorted-map offset must fail here.
    std::map<int,cel::ElementId> index;
    for (auto it=elements.rbegin();it!=elements.rend();++it) {
        auto* el=it->second;
        index[it->first]=cel::id_cast<cel::ElementId>(input.elements.size());
        Mats::ElementInput e{};
        e.atomic_number=cel::AtomicNumber{it->first};
        e.atomic_mass=cel::units::AmuMass{el->GetA()/(g/mole)};
        e.label=el->GetSymbol();
        input.elements.push_back(e);
    }
    for (auto* mat:all) {
        Mats::MaterialInput entry{};
        entry.number_density=mat->GetTotNbOfAtomsPerVolume()*cm3
            /std::pow(cel::units::centimeter.value(),3);
        entry.temperature=mat->GetTemperature()/kelvin;
        entry.matter_state=mat->GetState()==kStateLiquid ? cel::MatterState::liquid :
            mat->GetState()==kStateGas ? cel::MatterState::gas : cel::MatterState::solid;
        entry.label=mat->GetName();
        for (std::size_t j=0;j<mat->GetNumberOfElements();++j) {
            auto id=index.at(mat->GetElement(j)->GetZasInt());
            entry.elements_fractions.emplace_back(id,
                mat->GetVecNbOfAtomsPerVolume()[j]/mat->GetTotNbOfAtomsPerVolume());
        }
        input.materials.push_back(entry);
    }
    return input;
}

cel::ParticleParams::Input make_particles() {
    cel::inp::Particle gamma{}, electron{};
    gamma.name="gamma";
    gamma.pdg=cel::pdg::gamma();
    electron.name="e-";
    electron.pdg=cel::pdg::electron();
    electron.mass=cel::inp::Particle::MevMass{CLHEP::electron_mass_c2/MeV};
    electron.charge=cel::inp::Particle::Charge{-1.};
    return {gamma,electron};
}

void verify(Model const& previous, Model const& current, Mats const& materials,
            G4LivermorePhotoElectricModel& g4) {
    double max_error=0, max_tv=0, max_shell_remainder=0;
    auto const& data=current.host_ref();
    for (unsigned i=0;i<materials.num_elements();++i) {
        auto id=cel::ElementId{i};
        int z=materials.get(id).atomic_number().get();
        auto const& entry=data.xs.elements[id];
        auto const shells=data.xs.shells[entry.shells];
        auto const& old=previous.host_ref().xs;
        double before=old.shells[old.elements[id].shells].front().binding_energy.value();
        check(before!=shells.front().binding_energy.value(),"legacy K edge unexpectedly identical");
        std::cout<<"Z="<<z<<" old_K_eV="<<before*1.e6
                 <<" new_K_eV="<<shells.front().binding_energy.value()*1.e6<<'\n';
        for (int j=0;j<=800;++j) {
            double e=.0001*std::pow(1.e5,j/800.);
            double truth=g4.ComputeCrossSectionPerAtom(G4Gamma::GammaDefinition(),e*MeV,z)/barn;
            double got=cel::LivermorePEMicroXsCalculator(data,cel::units::MevEnergy{e})(id).value();
            check(truth>0. && got>0. && std::isfinite(got),"nonpositive cross section");
            max_error=std::max(max_error,std::abs(got/truth-1.));
        }
        // Estimate the low-energy probability that Celeritas exhausts the
        // shell list. Geant4 assigns an unfilled remainder to the last shell.
        for (int j=0;j<1000;++j) {
            double e=.0001*std::pow(entry.thresh_lo.value()/.0001,j/1000.);
            double total=cel::LivermorePEMicroXsCalculator(data,cel::units::MevEnergy{e})(id).value();
            double partial=0;
            for (auto const& shell:shells)
                if (e>=shell.binding_energy.value())
                    partial+=cel::NonuniformGridCalculator(shell.xs,data.xs.reals)(e)/(e*e*e);
            check(std::isfinite(partial) && partial>0 && total>0,"invalid shell sum");
            max_shell_remainder=std::max(max_shell_remainder,1.-partial/total);
        }
    }
    for (unsigned i=0;i<materials.num_materials();++i) {
        auto mat=materials.get(cel::PhysMatId{i});
        for (double kev:{.536,1.,4.028,5.,10.,20.,60.,100.,150.,511.,1000.,6000.}) {
            double weight[3][31]{}, sum[3]{};
            for (auto const& component:mat.elements()) {
                auto id=component.element;
                int z=materials.get(id).atomic_number().get();
                check(z>0 && z<=30,"unexpected diagnostic element");
                auto energy=cel::units::MevEnergy{kev/1000.};
                double f=component.fraction;
                sum[0]+=(weight[0][z]=f*g4.ComputeCrossSectionPerAtom(
                            G4Gamma::GammaDefinition(),kev*keV,z)/barn);
                sum[1]+=(weight[1][z]=f*cel::LivermorePEMicroXsCalculator(
                            previous.host_ref(),energy)(id).value());
                sum[2]+=(weight[2][z]=f*cel::LivermorePEMicroXsCalculator(data,energy)(id).value());
            }
            double tv=0.;
            for (int z=1;z<=30;++z) tv+=.5*std::abs(weight[0][z]/sum[0]-weight[2][z]/sum[2]);
            check(std::isfinite(tv),"invalid conditional atom probability");
            max_tv=std::max(max_tv,tv);
            if (weight[0][20]>0 && (kev==4.028 || kev==60 || kev==6000))
                std::cout<<"bone_keV="<<kev<<" P_Ca_given_photoelectric_G4="<<weight[0][20]/sum[0]
                         <<" native="<<weight[1][20]/sum[1]<<" candidate="<<weight[2][20]/sum[2]<<'\n';
        }
    }
    std::cout<<"max_xs_relative_log_grid="<<max_error<<" max_atom_tv="<<max_tv
             <<" max_sampled_shell_remainder="<<max_shell_remainder<<'\n';
    check(max_error<=1.e-10 && max_tv<=1.e-10,"inconsistent element selection");
}
} // namespace

int main() try {
    check(!cel::device(),"CPU check requires inactive device");
    G4EmStandardPhysics em(0);
    auto* nist=G4NistManager::Instance();
    Materials all;
    for (unsigned i=0;i<studio::media_count();++i) {
        auto* mat=i==2 ? WaterPhantom::aerated_lung(nist)
                       : nist->FindOrBuildMaterial(studio::medium_name(i));
        check(mat,"missing Geant4 material");
        all.push_back(mat);
    }
    G4LivermorePhotoElectricModel reference;
    reference.Initialise(G4Gamma::GammaDefinition(),G4DataVector{});
    Mats materials(make_materials(all));
    cel::ParticleParams particles(make_particles());
    cel::LivermorePEReader reader(cel::inp::Interpolation{});
    Model::Input input;
    for (unsigned i=0;i<materials.num_elements();++i) {
        auto z=materials.get(cel::ElementId{i}).atomic_number();
        input.atomic_xs.emplace(z,reader(z));
    }
    Model previous(cel::ActionId{7},particles,materials,input);
    studio::epics2017::Audit audit;
    auto candidate=studio::epics2017::assemble(previous,particles,materials,reference,audit);
    check(candidate && candidate->action_id()==previous.action_id()
          && audit.elements==(all.size()==5 ? 12u : 5u) && audit.hydrogen_singletons==1,
          "incomplete element, hydrogen or action coverage");
    std::cout<<std::setprecision(11)<<"elements="<<audit.elements<<" shells="<<audit.shells
             <<" jumps="<<audit.jumps<<" samples="<<audit.samples
             <<" max_relative_error="<<audit.max_relative_error
             <<" shell_samples="<<audit.shell_samples
             <<" max_shell_relative_error="<<audit.max_shell_relative_error<<'\n';
    verify(previous,*candidate,materials,reference);
    // A wrong source must fail even if the original model remains usable.
    G4EmParameters::Instance()->SetLivermoreDataDir("livermore");
    try {
        studio::epics2017::assemble(previous,particles,materials,reference,audit);
    } catch (std::runtime_error const& e) {
        check(std::string(e.what()).find("with EPICS2017")!=std::string::npos,
              "unexpected negative-control failure");
        std::cout<<"PASS EPICS2017 host model and incompatible-source rejection\n";
        return 0;
    }
    throw std::runtime_error("unexpected fallback to old data");
} catch(std::exception const& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
