#pragma once
#include <algorithm>

namespace lattice_symmetry {
// Equal weights for all 24 angles, all sites and either axis orientation.
// Orbit coordinates use positive half-indices. Combining signs and X/Z
// exchange leaves h * (h+1) * h / 2 distinct positions, h = bins/2.
inline int count(int bins) {
  int h=bins/2;
  return h*h*(h+1)/2;
}
inline int index(int x,int y,int z,int n) {
  int h=n/2;
  auto positive=[h](int v){return v<h ? h-1-v : v-h;};
  int a=positive(x),b=positive(z);
  if (a<b) std::swap(a,b);
  return positive(y)*(h*(h+1)/2)+a*(a+1)/2+b;
}
void project(double const* device_energy,int bins);
}
