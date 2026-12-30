#pragma once
#include <array>
#include <string>
#include <vector>
#include <cmath>

// Per-event storage: the owning MT worker writes a single independent vector.
// Inputs are exclusively primary electrons born in water. Post-step directions
// can include both the along-step deflection and a discrete interaction.
namespace trace {
struct Row {
  float step, pre_energy, post_energy, edep, true_step, chord, cosine;
  float z0, z1, r1_sq, start_z_cosine, end_z_cosine, action;
};
static_assert(sizeof(Row)==13*sizeof(float));
inline std::vector<std::vector<Row>> rows;
inline std::vector<std::string> labels;
inline int brems=3; // G4 code. The Celeritas code is looked up at setup.

inline void sample(int event, unsigned step, double preE, double postE, double deposited,
                   double path, double const* a, double const* b,
                   double const* u, double const* v, int action) {
  if (step>24) return;
  double chord2=0, cosine=0;
  for (int j=0;j<3;++j) {
    chord2+=(a[j]-b[j])*(a[j]-b[j]);
    cosine+=u[j]*v[j];
  }
  rows.at(event).push_back({float(step),float(preE),float(postE),float(deposited),
                 float(path),float(std::sqrt(chord2)),float(cosine),float(a[2]),float(b[2]),
                 float(b[0]*b[0]+b[1]*b[1]),float(u[2]),float(v[2]),float(action)});
}
void save(int primaries);
}
