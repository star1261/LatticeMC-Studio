#pragma once
#include "DoseGrid.hh"
#include <nlohmann/json.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace studio {
inline DoseGrid read_dose_grid(std::istream& input, GridShape const& ct) {
    nlohmann::json spec;
    input >> spec;
    auto require = [](bool ok) {
        if (!ok) throw std::runtime_error("Invalid independent CT dose grid");
    };
    require(spec.at("schema") == 1 && spec.at("coord") == "LPS"
            && spec.at("units") == "mm" && spec.at("order") == "xyz-z-fastest");
    for (auto field : {"shape", "spacing_mm", "center_rel_mm", "bounds_rel_mm"})
        require(spec.at(field).is_array() && spec.at(field).size() == 3);
    DoseGrid mesh;
    int n[3];
    double d[3];
    bool full = true;
    for (int i = 0; i < 3; ++i) {
        auto const& dim = spec.at("shape").at(i);
        require(dim.is_number_integer() && dim >= 1 && dim <= 1000000);
        n[i] = dim.get<int>();
        d[i] = spec.at("spacing_mm").at(i).get<double>();
        auto const& limits = spec.at("bounds_rel_mm").at(i);
        require(limits.is_array() && limits.size() == 2);
        mesh.lo[i] = limits.at(0).get<double>();
        mesh.hi[i] = limits.at(1).get<double>();
        mesh.center[i] = spec.at("center_rel_mm").at(i).get<double>();
        double width = mesh.hi[i] - mesh.lo[i];
        double span = d[i]*n[i];
        double half = ct.half(i);
        require(width > 0 && mesh.lo[i] >= -half && mesh.hi[i] <= half
                && d[i] > 0 && std::isfinite(span) && (n[i]-1)*d[i] < width
                && span >= width*(1.-4.e-15)
                && std::abs(mesh.lo[i] + .5*span - mesh.center[i]) < 1.e-9);
        full = full && mesh.lo[i] == -half && mesh.hi[i] == half;
    }
    mesh.shape = GridShape::make(n[0], n[1], n[2], d[0], d[1], d[2]);
    require(mesh.shape.count() <= 2000000000ULL && spec.at("full") == full
            && spec.at("native") == (full && mesh.shape.same(ct)));
    return mesh;
}

inline std::string write_block_grid(DoseGrid const& mesh, std::vector<double> const& data,
                                    double total, std::filesystem::path const& dest) {
    if (!mesh.blocks || data.size()!=mesh.entries())
        throw std::runtime_error("Incomplete primary dose blocks");
    long double inside=0., outside=0.;
    for (unsigned b=0;b<mesh.blocks;++b) {
        auto row=data.data()+b*mesh.stride();
        for (std::size_t i=0;i<mesh.stride();++i) {
            if (!std::isfinite(row[i]) || row[i]<0.)
                throw std::runtime_error("Invalid primary dose block energy");
            (i<mesh.shape.count()?inside:outside)+=row[i];
        }
    }
    if (std::abs(inside+outside-total)>1.e-8*total)
        throw std::runtime_error("Incomplete primary dose energy balance");
    std::ofstream stream;
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    stream.open(dest,std::ios::binary);
    stream.write(reinterpret_cast<char const*>(data.data()),data.size()*sizeof(double));
    stream.close();
    std::ostringstream line;
    line<<std::setprecision(17)<<"scored_cells="<<mesh.shape.count()
        <<" scored_blocks="<<mesh.blocks<<" other_grid_cells=0"
        <<" block_bytes="<<data.size()*sizeof(double)<<" scored_MeV="<<double(inside)
        <<" unscored_MeV="<<double(outside);
    return line.str();
}

inline void write_dose_energy(DoseGrid const& mesh, std::vector<double> const& data,
                              double total) {
    if (data.size() != mesh.shape.count()+1)
        throw std::runtime_error("Incomplete independent dose tally");
    long double sum = 0.;
    for (double e : data) {
        if (!(e >= 0 && std::isfinite(e)))
            throw std::runtime_error("Invalid independent energy");
        sum += e;
    }
    if (std::abs(sum-total) > total * 1.e-8)
        throw std::runtime_error("Independent CT energy balance mismatch");
    std::ofstream stream;
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    stream.open("dose-grid-energy.f64", std::ios::binary);
    stream.write(reinterpret_cast<char const*>(data.data()), mesh.shape.count()*sizeof(double));
    stream.close();
    std::ostringstream line;
    line << std::setprecision(17) << "dose_grid_cells=" << mesh.shape.count()
         << " deposited_MeV=" << double(sum - data.back()) << " unscored_MeV=" << data.back();
    std::cout << line.str() << '\n';
}
} // namespace studio
