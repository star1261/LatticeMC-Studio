#pragma once

// Only used on a dedicated monoenergetic photon pencil. Start safely inside
// water. A primary's first step ends at its first collision or at the exit.
// A disagreement with the emitted count is a fatal validation error.
struct Attenuation {
  static constexpr double start_mm=-149.999;
  unsigned long long entry, at10, at20, exit;
  unsigned long long processes[5]; // phot, compt, conv, Rayl, other
  void record(double z,unsigned process) {
    ++entry;
    at10+=z>=start_mm+100.;
    at20+=z>=start_mm+200.;
    exit+=z>=150.-1.e-8;
    if (z<150.-1.e-8) ++processes[process];
  }
};
