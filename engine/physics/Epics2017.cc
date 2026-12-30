#include "Epics2017.hh"
#include "G4EmParameters.hh"
#include "G4Gamma.hh"
#include "G4LivermorePhotoElectricModel.hh"
#include "G4LossTableManager.hh"
#include "G4PhysicsFreeVector.hh"
#include "G4SystemOfUnits.hh"
#include "G4VEmProcess.hh"
#include "G4Version.hh"
#include "celeritas/em/model/LivermorePEModel.hh"
#include "celeritas/em/xs/LivermorePEMicroXsCalculator.hh"
#include "celeritas/global/CoreParams.hh"
#include "celeritas/grid/NonuniformGridCalculator.hh"
#include "celeritas/io/LivermorePEReader.hh"
#include "celeritas/mat/MaterialParams.hh"
#include "celeritas/phys/ParticleParams.hh"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace studio::epics2017 {
namespace {
namespace cel = celeritas;
namespace fs = std::filesystem;
using Ref = G4LivermorePhotoElectricModel;
using Model = cel::LivermorePEModel;
using Element = cel::ImportLivermorePE;
using Grid = cel::inp::Grid;
static_assert(std::is_same_v<cel::real_type,double>, "EPICS edge lookup needs binary64");

void require(bool ok, std::string const& reason) {
    if (!ok) throw std::runtime_error("EPICS2017: "+reason);
}

// G4EMLOW 8.8. FNV-1a over five files per element in the order below,
// separated and terminated by NUL. This identifies the tested input format,
// including the shell IDs ignored by LivermorePEReader. It is not a signature.
constexpr struct FileSet {int z; std::uint64_t fingerprint;} files[]={
    {1,0xdf20f81f47c68ea4ULL},  {6,0x81fdd686166dbbf8ULL},
    {7,0x4ecb1977c3fac4caULL},  {8,0x616b0d76d0caa7b1ULL},
    {11,0x149d127a0b760209ULL}, {12,0xcecd9c2ca2669414ULL},
    {15,0x8e2096894d321226ULL}, {16,0x08c366447cc22010ULL},
    {17,0x6f77b9f6409a227dULL}, {18,0x3641b5c00f474d7bULL},
    {19,0xf909cf453b2441a3ULL}, {20,0x1a54742734a13cd8ULL}
};

void check_files(fs::path const& root, int z) {
    auto item=std::find_if(std::begin(files),std::end(files),[z](FileSet f){return f.z==z;});
    require(item!=std::end(files),"untested element Z="+std::to_string(z));
    std::uint64_t hash=14695981039346656037ULL;
    for (auto key:{"low","high","cs","le-cs","ss-cs"}) {
        auto path=root/("pe-"+std::string(key)+"-"+std::to_string(z)+".dat");
        std::ifstream file(path,std::ios::binary);
        require(file.good(),"missing "+path.filename().string());
        char buffer[8192];
        do {
            file.read(buffer,sizeof(buffer));
            for (std::streamsize i=0;i<file.gcount();++i)
                hash=(hash^static_cast<unsigned char>(buffer[i]))*1099511628211ULL;
        } while (file);
        require(file.eof() && !file.bad(),"truncated read of "+path.filename().string());
        hash*=1099511628211ULL;
    }
    require(hash==item->fingerprint,"unexpected G4EMLOW 8.8 data for Z="+std::to_string(z));
}

double g4_xs(Ref& reference, int z, double energy) {
    return reference.ComputeCrossSectionPerAtom(G4Gamma::GammaDefinition(),energy*MeV,z)/barn;
}

void validate_grid(Grid const& grid, bool strict) {
    require(grid.x.size()>=2 && grid.x.size()==grid.y.size()
            && grid.interpolation.type==cel::InterpolationType::linear,"invalid linear table");
    for (std::size_t i=0;i<grid.x.size();++i) {
        require(grid.x[i]>0 && std::isfinite(grid.x[i]) && grid.y[i]>=0 && std::isfinite(grid.y[i]),
                "invalid grid entry");
        if (i) require(strict ? grid.x[i]>grid.x[i-1] : grid.x[i]>=grid.x[i-1],
                       "invalid energy order");
    }
}

// Geant4's free vectors have repeated abscissae at absorption edges. Its
// equality convention can differ from Celeritas' upper_bound. Keep each
// physical jump in one binary64 gap with no representable energy between
// the two knots. The unused low-table endpoint at the K edge is left-sided.
void separate_edges(Grid& grid, Element const& data, int z, Ref& reference,
                    bool below_k, Audit& audit) {
    validate_grid(grid,false);
    Grid clean;
    for (std::size_t i=0;i<grid.x.size();) {
        double x=grid.x[i];
        std::size_t j=i+1;
        while (j<grid.x.size() && grid.x[j]==x) ++j;
        double left=grid.y[i], right=grid.y[j-1];
        if (j>i+1) {
            require(std::any_of(data.shells.begin(),data.shells.end(),
                                [x](auto const& shell){return shell.binding_energy==x;}),
                    "unidentified discontinuity");
            ++audit.jumps;
        }
        if (left==right || (below_k && x==data.shells.front().binding_energy)) {
            clean.x.push_back(x);
            clean.y.push_back(left);
        } else {
            double at=g4_xs(reference,z,x)*x*x*x;
            bool on_left=std::abs(at-left)<=1.e-11*left;
            require(on_left || std::abs(at-right)<=1.e-11*right,"ambiguous edge equality");
            clean.x.push_back(on_left ? x : std::nextafter(x,0.));
            clean.x.push_back(on_left ? std::nextafter(x,std::numeric_limits<double>::infinity()) : x);
            clean.y.push_back(left);
            clean.y.push_back(right);
        }
        i=j;
    }
    validate_grid(clean,true);
    grid=std::move(clean);
}

void prepare(Element& data, int z, Ref& reference, Audit& audit) {
    require(!data.shells.empty() && data.thresh_lo<data.thresh_hi &&
            data.thresh_lo>data.shells.front().binding_energy,"invalid fit range");
    for (std::size_t j=0;j<data.shells.size();++j) {
        auto const& s=data.shells[j];
        require(s.binding_energy==reference.GetBindingEnergy(z,static_cast<int>(j))/MeV
                && s.param_lo.size()==6 && s.param_hi.size()==6,"shell mismatch");
        validate_grid(s.xs,true);
        require(s.xs.x.front()==s.binding_energy && s.xs.x.back()>=data.thresh_lo,
                "incomplete shell grid");
        ++audit.shells;
    }
    require(reference.GetBindingEnergy(z,static_cast<int>(data.shells.size()))<0,
            "missing Geant4 shell");
    double k=data.shells.front().binding_energy;
    require(data.xs_hi && data.xs_hi.x.front()==k && data.xs_hi.x.back()>=data.thresh_lo,
            "incomplete above-K grid");
    require(data.xs_lo && data.xs_lo.x.front()==data.shells.back().binding_energy
            && data.xs_lo.x.back()==k,"incomplete below-K grid");
    if (z==1) {
        // Hydrogen has one shell. Both engines clamp E to its binding
        // energy, so the one-point lower vector can never be queried.
        require(data.shells.size()==1 && data.xs_lo.x.size()==1
                && data.xs_lo.y.front()==data.xs_hi.y.front(),"unexpected hydrogen grid");
        data.xs_lo={};
        ++audit.hydrogen_singletons;
    } else {
        separate_edges(data.xs_lo,data,z,reference,true,audit);
    }
    separate_edges(data.xs_hi,data,z,reference,false,audit);
}

// Recreate the linear free-vector calculation used for EPICS subshells.
// Include an independent readback of all inserted shell grids, not only the
// total cross section used by the element selector.
void compare_shell(Grid const& raw, cel::NonuniformGridCalculator const& calc, Audit& audit) {
    G4PhysicsFreeVector oracle(raw.x.size(),raw.x.front()*MeV,raw.x.back()*MeV);
    for (std::size_t j=0;j<raw.x.size();++j)
        oracle.PutValues(j,raw.x[j]*MeV,raw.y[j]*barn);
    oracle.EnableLogBinSearch(G4EmParameters::Instance()->NumberForFreeVector());
    auto point=[&](double e) {
        double expected=oracle.Value(e*MeV)/barn;
        double got=calc(e);
        double error=expected==0. ? std::abs(got) : std::abs(got/expected-1.);
        require(got>=0. && error<=1.e-10,"subshell interpolation mismatch");
        audit.max_shell_relative_error=std::max(audit.max_shell_relative_error,error);
        ++audit.shell_samples;
    };
    for (std::size_t j=0;j<raw.x.size();++j) {
        point(raw.x[j]);
        if (j) point(.5*(raw.x[j]+raw.x[j-1]));
    }
}

// Exercise the actual host mirror of the model after the ElementId mapping
// and all grid insertions. Compare both one-sided limits, including fit
// transitions where there can be a small discontinuity in the input model.
void compare(Model const& model, cel::ElementId id, int z,
             Element const& data, Ref& reference, Audit& audit) {
    auto const& view=model.host_ref();
    auto const& el=view.xs.elements[id];
    auto const shells=view.xs.shells[el.shells];
    require(shells.size()==data.shells.size(),"wrong element index");
    auto point=[&](double energy) {
        double truth=g4_xs(reference,z,energy);
        double got=cel::LivermorePEMicroXsCalculator(
            view,cel::units::MevEnergy{energy})(id).value();
        double error=std::abs(got/truth-1.);
        if (!(truth>0. && got>0. && error<=1.e-10)) {
            throw std::runtime_error("EPICS2017: cross section mismatch at Z="+std::to_string(z)
                                     +" energy_eV="+std::to_string(energy*1.e6));
        }
        audit.max_relative_error=std::max(audit.max_relative_error,error);
        ++audit.samples;
    };
    auto sides=[&](double x) {
        point(std::nextafter(x,0.));
        point(x);
        point(std::nextafter(x,std::numeric_limits<double>::infinity()));
    };
    for (std::size_t j=0;j<shells.size();++j) {
        require(shells[j].binding_energy.value()==data.shells[j].binding_energy,
                "shell order changed on insertion");
        sides(data.shells[j].binding_energy);
        compare_shell(data.shells[j].xs,
                      cel::NonuniformGridCalculator(shells[j].xs,view.xs.reals),audit);
    }
    for (auto const* grid:{&data.xs_lo,&data.xs_hi}) {
        for (std::size_t j=0;j<grid->x.size();++j) {
            point(grid->x[j]);
            if (j) point(.5*(grid->x[j]+grid->x[j-1]));
        }
    }
    sides(data.thresh_lo);
    sides(data.thresh_hi);
    for (double e:{.0001,.004028,.01,.02,.06,.1,.15,.511,1.,6.,10.}) point(e);
    ++audit.elements;
}
} // namespace

std::shared_ptr<Model const> assemble(Model const& previous,
         cel::ParticleParams const& particles, cel::MaterialParams const& materials,
         Ref& reference, Audit& audit) {
    audit={};
    auto* params=G4EmParameters::Instance();
    require(G4VERSION_NUMBER==1143 && params->LivermoreDataDir()=="epics_2017",
            "expected Geant4 11.4.3 with EPICS2017");
    require(materials.num_elements()>0 && previous.label()=="photoel-livermore"
            && previous.host_ref().xs.elements.size()==materials.num_elements(),
            "invalid previous model or element catalogue");
    auto root=fs::path(std::string(params->GetDirLEDATA()))/"epics2017"/"phot";
    cel::LivermorePEReader read(root.c_str(),cel::inp::Interpolation{});
    Model::Input input;
    for (unsigned i=0;i<materials.num_elements();++i) {
        auto z=materials.get(cel::ElementId{i}).atomic_number();
        check_files(root,z.get());
        auto entry=input.atomic_xs.emplace(z,read(z));
        require(entry.second,"repeated atomic number in the Studio catalogue");
        prepare(entry.first->second,z.get(),reference,audit);
    }
    // The normal constructor packs the map by MaterialParams::get(ElementId)
    // and owns both host and device data. The step executor, particle IDs,
    // cutoff view, RNG and relaxation helper are unchanged.
    auto result=std::make_shared<Model>(previous.action_id(),particles,materials,input);
    auto const& old=previous.host_ref();
    auto const& now=result->host_ref();
    require(result->label()==previous.label() && result->order()==previous.order()
            && old.ids.electron==now.ids.electron && old.ids.gamma==now.ids.gamma
            && old.inv_electron_mass==now.inv_electron_mass
            && now.xs.elements.size()==materials.num_elements(),"model identity changed");
    for (unsigned i=0;i<materials.num_elements();++i) {
        auto id=cel::ElementId{i};
        auto z=materials.get(id).atomic_number();
        compare(*result,id,z.get(),input.atomic_xs.at(z),reference,audit);
    }
    return result;
}

cel::ActionRegistry::SPConstAction make_action(cel::CoreParams const& core) {
    auto const& actions=*core.action_reg();
    auto id=actions.find_action("photoel-livermore");
    require(bool(id),"missing Celeritas photoelectric action");
    auto old=dynamic_cast<Model const*>(actions.action(id).get());
    auto* general=G4LossTableManager::Instance()->GetGammaGeneralProcess();
    auto* photo=general ? general->GetEmProcess("phot") : nullptr;
    auto* reference=photo ? dynamic_cast<Ref*>(photo->GetModelByIndex(0)) : nullptr;
    require(old && reference,"unexpected active photoelectric model");
    Audit audit;
    auto model=assemble(*old,*core.particle(),*core.material(),*reference,audit);
    require(model->device_ref().xs.elements.size()==audit.elements,"missing device data");
    std::cout<<"pe_final_source=epics2017 pe_action="<<id.get()
             <<" pe_elements="<<audit.elements<<" pe_shells="<<audit.shells
             <<" pe_edge_groups="<<audit.jumps<<" pe_hydrogen_singletons="<<audit.hydrogen_singletons
             <<" pe_xs_samples="<<audit.samples<<" pe_xs_max_relative_error="<<audit.max_relative_error
             <<" pe_shell_samples="<<audit.shell_samples
             <<" pe_shell_max_relative_error="<<audit.max_shell_relative_error
             <<std::endl;
    return model;
}
} // namespace studio::epics2017
