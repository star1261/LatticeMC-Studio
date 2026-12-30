#pragma once
#include <climits>

// One Geant4 event per packet, one device precision block per 50 packets.
// This is capacity only. A study or user request supplies its own ceiling.
namespace lattice_limits {
constexpr int max_packets = 8000;
constexpr int packets_per_block = 50;
constexpr int max_blocks = max_packets / packets_per_block;
static_assert(max_packets % (2 * packets_per_block) == 0, "Incomplete check interval");
// For n<=64 irregular spots, n*ceil(400/n)<=463 rays per direction.
static_assert(max_packets <= INT_MAX / (24*463), "Photon count must fit signed int");
static_assert(max_blocks <= INT_MAX / 131072, "Track offset out of range");
} // namespace lattice_limits
