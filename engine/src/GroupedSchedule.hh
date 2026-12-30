#pragma once
// One allocation per resident CT session. Queues contain original slot indices.
// The pre-step and photon phases never overlap in the captured step graph.
namespace lattice_gamma {
struct GroupCounts {
    // Pre-step uses [0:2]; photon phase uses low, CT-high, exterior-high.
    unsigned used[3];
    unsigned fault;
    unsigned steps;
    unsigned long long photons[2];
    unsigned long long charged;
};
struct GroupPlanes {
    static constexpr int limit=1024;
    double edge[3][limit+1];
    double half[3];
};
struct GroupPage {
    GroupCounts counts;
    GroupPlanes planes;
};
struct GroupView {
    GroupPage* page{};
    unsigned* slots{};
    unsigned capacity{};
    unsigned blocks[2]{};
    bool integral{};
};
struct GroupStorage {
    GroupView view{};
    unsigned sms{}, resident[2]{};
    GroupStorage()=default;
    GroupStorage(GroupStorage const&)=delete;
    GroupStorage& operator=(GroupStorage const&)=delete;
    ~GroupStorage();
};
} // namespace lattice_gamma
