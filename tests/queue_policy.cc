// Compiled with ordinary host C++17: no device, physics data or CT required.
#include "QueuePolicy.hh"
#include <array>
#include <iostream>
#include <vector>

namespace {
void require(bool v) {
    if (!v) throw std::runtime_error("Queue policy contract failed");
}
}

int main() {
    using namespace lattice_queue;
    require(parse_policy(nullptr)==Policy::baseline);
    for (auto bad:{"","auto","true","SPARSE","photo "}) {
        bool rejected=false;
        try { (void)parse_policy(bad); }
        catch(std::runtime_error const&) { rejected=true; }
        require(rejected);
    }
    unsigned tests=0;
    for(auto label:{"baseline","sparse","compact","photo","separate"}) {
        auto mode=parse_policy(label);
        for(unsigned group=0;group<8;++group) {
            for(bool wide:{false,true}) {
              for(unsigned capacity:{1u,31u,128u,129u,767u,768u,769u,65536u,98304u,131072u}) {
                unsigned blocks=blocks_for(mode,group,capacity,wide);
                if(wide==wide_queues(mode))
                    require(blocks==launch_blocks(mode,group,capacity));
                unsigned lanes=launch_threads(mode,group);
                unsigned stride=blocks*lanes;
                bool revised=wide && mode==Policy::separate && group!=4;
                if(revised) require(blocks==(capacity<768 ? capacity : 768u) && lanes==1);
                else require(blocks && blocks<=128 && (lanes==1 || lanes==128));
                if (!revised && lanes==1) require(blocks==(capacity<32 ? capacity : 32u));
                if(capacity==65536 && mode==Policy::baseline)
                    require(blocks==(group==0 || group==4 ? 128u : 64u) && lanes==128);
                if(capacity==65536 && mode==Policy::compact)
                    require(blocks==(group==4 ? 8u : 2u));
                if(mode==Policy::photo) require((lanes==1)==(group==3));
                if(mode==Policy::separate) require((lanes==1)==(group!=4));
                // Exercise empty, partial, multi-pass, and maximum-sized queues.
                for(unsigned count:{0u,1u,31u,32u,33u,86u,998u,stride-1,stride,stride+1,capacity}) {
                    if(count>capacity) continue;
                    std::vector<unsigned> seen(count);
                    for(unsigned t=0;t<stride;++t)
                        for(unsigned i=t;i<count;i+=stride) ++seen[i];
                    for(auto n:seen) require(n==1);
                    ++tests;
                }
              }
            }
        }
    }
    std::cout<<"Passed "<<tests<<" grid stride cases\n";
}
