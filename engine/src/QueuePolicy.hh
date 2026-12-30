#pragma once
// Launch geometry is chosen on the host during graph capture. A smaller
// grid never limits the number of entries: process() strides over the queue.
#include <cstdlib>
#include <stdexcept>
#include <string_view>

namespace lattice_queue {
enum class Policy { baseline, sparse, compact, photo, separate };
constexpr unsigned block_size = 128;
constexpr unsigned compton_group = 4;
constexpr unsigned photo_group = 3;

inline Policy parse_policy(char const* value) {
    if (!value || std::string_view(value)=="baseline") return Policy::baseline;
    if (std::string_view(value)=="sparse") return Policy::sparse;
    if (std::string_view(value)=="compact") return Policy::compact;
    if (std::string_view(value)=="photo") return Policy::photo;
    if (std::string_view(value)=="separate") return Policy::separate;
    throw std::runtime_error("Invalid CT queue policy");
}

inline Policy policy() {
    static const auto selected=parse_policy(std::getenv("LAB_CT_QUEUE"));
    return selected;
}

// For small, branch-heavy reactions, test placing independent tracks on
// different SMs instead of executing all the divergent paths in one warp.
constexpr unsigned launch_threads(Policy mode, unsigned group) {
    return ((mode==Policy::photo && group==photo_group) ||
            (mode==Policy::separate && group!=compton_group)) ? 1u : block_size;
}

// A block with one live lane lets independent rare reactions take different
// branches. The old 32-block grid left most warp schedulers empty. Widen it
// only for the resident grouped route. All other bundles keep their ABI.
inline bool wide_queues(Policy mode) {
    static const bool grouped=[] {
        auto p=std::getenv("LAB_CT_ACCEL");
        return p && std::string_view(p)=="fast-grouped";
    }();
    return grouped && mode==Policy::separate;
}

constexpr unsigned blocks_for(Policy mode, unsigned group, unsigned capacity, bool wide) {
    unsigned threads=launch_threads(mode,group);
    auto needed=capacity/threads + (capacity%threads != 0);
    unsigned limit=(group==0 || group==compton_group) ? 128u : 64u;
    if ((mode==Policy::sparse || mode==Policy::compact) && group!=compton_group) limit=2;
    if (mode==Policy::compact && group==compton_group) limit=8;
    if (threads==1) limit=wide && mode==Policy::separate ? 768u : 32u;
    return needed<limit ? needed : limit;
}
inline unsigned launch_blocks(Policy mode, unsigned group, unsigned capacity) {
    return blocks_for(mode,group,capacity,wide_queues(mode));
}
} // namespace lattice_queue
