#pragma once
#include "Score.hh"
#ifdef __CUDACC__
#define LC_HD __host__ __device__ __forceinline__
#else
#define LC_HD inline
#endif

namespace lattice_unit {
// Same 300 mm water cube and 1 mm grid as Chord(...,300). Only the
// unnecessary boundary divisions are omitted. Neither endpoint is rounded.
struct UnitChord {
    double from[3],delta[3],edge[3],stride[3];
    double start=0.;
    int remaining=904;

    LC_HD UnitChord(double const* a,double const* b,bool neutral) {
        for(int j=0;j<3;++j) {
            from[j]=neutral?b[j]:a[j];
            const double d=b[j]-from[j];
            delta[j]=d;
            const double u=from[j]+150.;
            const double distance=(d>0.?floor(u)+1.:ceil(u)-1.)-u;
            // A first crossing at or beyond the end has no effect. If the
            // span is at most 1 mm the next plane cannot be crossed again.
            const double span=fabs(d);
            edge[j]=span>fabs(distance)?distance/d:2.;
            stride[j]=span>1.?1./span:2.;
        }
    }

    LC_HD bool next(Voxel& v,double& fraction,unsigned char const* regions) {
        while(start<1.) {
            if(--remaining<0) { v={-1,0};fraction=0.;start=1.;return true; }
            double end=1.;
            for(int j=0;j<3;++j) if(edge[j]<end)end=edge[j];
            if(1.-end<1.e-13)end=1.;
            for(int j=0;j<3;++j) if(edge[j]<=end)edge[j]+=stride[j];
            if(end<=start)continue;
            int index=0;
            const double mid=.5*(end+start);
            for(int j=0;j<3;++j) {
                double q=from[j]+mid*delta[j];
                if(q>=150.-1.e-10 && q<=150.+1.e-8)q=150.-1.e-9;
                if(q< -150. && q>=-150.-1.e-8)q=-150.;
                const double x=q+150.;
                if(!(x>=0. && x<300.)) {
                    v={-1,0};fraction=end-start;start=end;return true;
                }
                index=index*300+static_cast<int>(x);
            }
            v={index,static_cast<int>(regions[index])};
            fraction=end-start;
            start=end;
            return true;
        }
        return false;
    }
};
} // namespace lattice_unit
#undef LC_HD
