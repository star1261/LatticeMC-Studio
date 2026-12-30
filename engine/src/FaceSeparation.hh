#pragma once
#ifdef __CUDACC__
#  define CT_FACE_INLINE __host__ __device__ __forceinline__
#else
#  define CT_FACE_INLINE inline
#endif
// Distances have the same units as StudioCtNav. Called only after selection
// has ruled out d1 <= 1e-10 and d2 - d1 <= 1e-10, including the sampled limit.
// A false result requests the original near-plane calculation. We never
// approximate a distance, touch the random stream or discard a boundary.
struct FaceSeparation {
    double world{};
    bool monotone{true};

    CT_FACE_INLINE void initial(double size,double previous,double x,double d) {
        world=world>size?world:size;
        if (d>0.?x<previous:d<0. && x>previous) monotone=false;
    }
    CT_FACE_INLINE void forward(double s) {
        if (!(s>0.)) monotone=false;
    }
    CT_FACE_INLINE bool separated(double first,double roundoff) const {
        return monotone && roundoff*(2*world+first)<=1.e-10;
    }
};
#undef CT_FACE_INLINE
