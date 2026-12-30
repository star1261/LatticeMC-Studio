// Standalone host regression of the indexing and traversal shared with CUDA.
#include "Score.hh"
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

using studio::GridShape;

void check_chord(GridShape const& s, int axis, int direction) {
    double from[3]{}, to[3]{};
    for (int a = 0; a != 3; ++a) {
        from[a] = to[a] = s.center(a, s.dim(a) / 2);
    }
    from[axis] = -direction * s.half(axis);
    to[axis] = -from[axis];
    Chord chord(from, to, false, s);
    Voxel voxel{};
    double fraction = 0, sum = 0;
    int count = 0;
    while (chord.next(voxel, fraction)) {
        int ijk[] = {s.nx / 2, s.ny / 2, s.nz / 2};
        ijk[axis] = direction == 1 ? count : s.dim(axis) - 1 - count;
        int expected = (ijk[0] * s.ny + ijk[1]) * s.nz + ijk[2];
        assert(voxel.index == expected);
        assert(std::abs(fraction - 1. / s.dim(axis)) < 1.e-12);
        sum += fraction;
        ++count;
    }
    assert(count == s.dim(axis) && std::abs(sum - 1.) < 1.e-12);
}

int main() {
    auto unit = GridShape::cubic(300);
    auto coarse = GridShape::cubic(120);
    auto native = GridShape::make(61,45,39,6.,8.,10.);
    auto fine = GridShape::make(11,13,17,.1,.1,.1);
    assert(studio::legacy_cube(coarse) && !studio::unit_score_grid(coarse));
    assert(studio::unit_score_grid(unit));
    assert(!studio::unit_score_grid(native) && !studio::unit_score_grid(fine));
    assert(!studio::unit_score_grid(GridShape::make(300,300,300,1.,1.,.99)));
    for (auto s : {unit, coarse, native, fine}) {
        for (int axis = 0; axis != 3; ++axis)
            for (int d : {-1, 1})
                check_chord(s, axis, d);
        assert(locate(-s.half(0),-s.half(1),-s.half(2),s).index == 0);
        assert(locate(s.half(0),0.,0.,s).index == -1);
        assert(locate(0.,s.half(1),0.,s).index == -1);
        assert(locate(0.,0.,s.half(2),s).index == -1);
        std::vector<unsigned char> labels(s.count(), 2);
        for (int z = 0; z < s.nz; ++z) {
            auto v = locate_cached(s.center(0,1),s.center(1,2),s.center(2,z),s,labels.data());
            assert(v.index == (s.ny+2)*s.nz+z && v.region == 2);
        }
    }
    std::cout << "PASS unit/coarse/native/0.1 mm scoring and bidirectional chords\n";
}
