#pragma once
// Independent, possibly overlapping 10 mm diameter samples. Region code 4
// exists in the sparse reading table only. Never replace a voxel's tally
// region, add these values to a regional sum, or change the photon source.
#include "Orbit.hh"
#include "PointSet.hh"
#include <limits>
#include <cstdlib>
#include <string>

namespace lattice_sites {
struct Midpoint {
    int a,b;
    bool mutual;
};

// Midpoint spheres are physical 5 mm balls around each nearest-neighbour
// midpoint, evaluated on whatever dose grid is active.  For the historical
// 300 mm, 1 mm grid the voxel list and order are identical to the old fixed
// 300^3 enumeration.
inline std::vector<Midpoint> append_midpoints(Layout& layout,
        lattice_points::Set const& points,studio::GridShape const& shape) {
    lattice_points::validate(points);
    if(points.size<2) throw std::runtime_error("A midpoint requires two or more points");
    // Ownership affects only the statistics graph, never the source, the
    // geometric support or the global minimum-distance check above.
    int owner[64]{};
    if(auto flag=std::getenv("LAB_POINT_TARGETS")) {
        if(std::string(flag)!="1") throw std::runtime_error("Invalid point target flag");
        std::ifstream in("point-targets.txt");
        for(int i=0;i<points.size;++i)
            if(!(in>>owner[i]) || owner[i]<0) throw std::runtime_error("Invalid point target");
        in>>std::ws;
        if(!in.eof()) throw std::runtime_error("Trailing point target");
    }
    auto distance=[&](int i,int j) { return std::sqrt(hcp::distance2(points.p[i],points.p[j])); };
    const int ny=shape.ny,nz=shape.nz;
    const int dim[3]={shape.nx,shape.ny,shape.nz};
    const double half[3]={shape.half(0),shape.half(1),shape.half(2)};
    const double step[3]={shape.dx,shape.dy,shape.dz};
    double nearest[64];
    for(int i=0;i<points.size;++i) {
        nearest[i]=std::numeric_limits<double>::infinity();
        for(int j=0;j<points.size;++j)
            if(j!=i && owner[i]==owner[j]) nearest[i]=std::min(nearest[i],distance(i,j));
    }
    std::vector<Midpoint> entries;
    for(int i=0;i<points.size;++i) for(int j=i+1;j<points.size;++j) {
        if(owner[i]!=owner[j]) continue;
        double d=distance(i,j);
        bool first=d<=nearest[i]+1.e-9,second=d<=nearest[j]+1.e-9;
        if(!first && !second) continue;
        auto a=points.p[i],b=points.p[j];
        hcp::Point p{(a.x+b.x)*.5,(a.y+b.y)*.5,(a.z+b.z)*.5};
        int begin=int(layout.indices.size());
        double const center[3]={p.x,p.y,p.z};
        int lo[3],hi[3];
        for(int ax=0;ax<3;++ax) {
            lo[ax]=lattice_points::grid_bound(
                std::floor((center[ax]-5.+half[ax])/step[ax])-1.,dim[ax]);
            hi[ax]=lattice_points::grid_bound(
                std::floor((center[ax]+5.+half[ax])/step[ax])+2.,dim[ax]);
        }
        for(int x=lo[0];x<hi[0];++x)
          for(int y=lo[1];y<hi[1];++y)
            for(int z=lo[2];z<hi[2];++z) {
                hcp::Point q{shape.center(0,x),shape.center(1,y),shape.center(2,z)};
                if(hcp::distance2(q,p)>25.) continue;
                if(x<0||x>=dim[0]||y<0||y>=dim[1]||z<0||z>=dim[2])
                    throw std::runtime_error("Midpoint outside water");
                layout.indices.push_back((x*ny+y)*nz+z);
            }
        if(int(layout.indices.size())<=begin) throw std::runtime_error("Empty midpoint mask");
        layout.ranges.push_back({begin,int(layout.indices.size()),4});
        entries.push_back({i+1,j+1,first && second});
    }
    if(entries.size()>64u*63u/2u)
        throw std::runtime_error("Invalid neighbor count");
    return entries;
}

inline void write_midpoints(std::vector<Midpoint> const& edges,
        std::vector<Range> const& ranges,Reading const* history,
        int done,int cap,int goal,bool gpu) {
    int count=int(ranges.size()),off=count-int(edges.size());
    if(off<=0 || !history || done<1 || done>cap || goal<0 || goal>1000)
        throw std::runtime_error("Invalid midpoint report");
    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.open("midpoint-blocks.csv");
    out<<"block,edge,point_a,point_b,mutual,voxels,cumulative_MeV,rse\n"<<std::setprecision(17);
    for(int b=0;b<cap;++b) for(int j=off;j<count;++j) {
        auto const& e=edges[j-off];
        auto const& r=ranges[j];
        auto const& v=history[b*count+j];
        if(b>=done) {
            if(v.cumulative || v.rse || v.mean || v.m2)
                throw std::runtime_error("Midpoint record after stopping");
            continue;
        }
        if(r.region!=4 || r.end<=r.begin || !(v.cumulative>=0 && std::isfinite(v.cumulative)
           && (v.rse==-1. || v.rse>=0.) && std::isfinite(v.rse)))
            throw std::runtime_error("Invalid midpoint sample");
        out<<b+1<<','<<j-off+1<<','<<e.a<<','<<e.b<<','<<int(e.mutual)<<','
           <<r.end-r.begin<<','<<v.cumulative<<','<<v.rse<<'\n';
    }
    out.close();
    out.open("midpoint-control.csv");
    auto indices=edges.empty() ? 0 : ranges.back().end-ranges[off].begin;
    out<<"edges,planned,completed,mid_bp,mask_bytes,report_bytes\n"
       <<edges.size()<<','<<cap<<','<<done<<','<<goal<<','
       <<(gpu ? sizeof(Range)*edges.size()+sizeof(int)*indices : 0)<<','
       <<(gpu ? sizeof(Reading)*edges.size()*cap : 0)<<'\n';
    out.close();
}
} // namespace lattice_sites
