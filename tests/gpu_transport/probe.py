"""Build a separate diagnostic source tree. No runtime switches in release builds.

Overwrite protection: supply a new directory outside Studio. This diagnostic
uses a single device and stream. It is specific to the grouped CT test case.
"""
from pathlib import Path
import shutil
import sys

HOME=Path(__file__).resolve().parents[2]


def change(path,*pairs):
    value=path.read_text(encoding="utf8")
    for before,after in pairs:
        if value.count(before)!=1:
            raise ValueError(f"Unexpected source for {path.name}: {before[:48]}")
        value=value.replace(before,after)
    path.write_bytes(value.encode("utf8"))


def build(dest):
    dest=dest.resolve()
    if dest.exists() or dest==HOME or HOME in dest.parents:
        raise ValueError("Specify a new external path")
    dest.mkdir(parents=True)
    shutil.copyfile(HOME/"CMakeLists.txt",dest/"CMakeLists.txt")
    src=dest/"src"
    shutil.copytree(HOME/"src",src)
    change(src/"GroupedSchedule.hh",("    GroupPlanes planes;", """    GroupPlanes planes;
    unsigned ticket[131072];
    unsigned guard[64];"""))
    change(src/"GroupedFlight.cuh",
        ("    unsigned active=__ballot_sync(0xffffffffu,take);", """    // Prior launch has finished at this graph edge. A nonzero
    // ticket denotes a missed visit, even if another slot was visited twice.
    if (q.page->ticket[i]!=0) atomicOr(&q.page->counts.fault,8u);
    unsigned active=__ballot_sync(0xffffffffu,take);"""),
        ("    q.slots[dest]=i;", """    if (dest>=2*q.capacity || (key!=0 && dest<q.capacity)) {
        atomicOr(&c.fault,16u);
        return;
    }
    q.page->ticket[i]=1u+dest;
    q.slots[dest]=i;"""),
        ("        unsigned slot=q.slots[pos];", """        if (pos>=2*q.capacity || (Band==2 && pos<q.capacity)) {
            atomicOr(&c.fault,32u);
            continue;
        }
        unsigned slot=q.slots[pos];"""),
        ("        CoreTrackView tr(*params,*state,ThreadId{slot});", """        if (atomicCAS(q.page->ticket+slot,1u+pos,0u)!=1u+pos) {
            atomicOr(&c.fault,64u);
            continue;
        }
        CoreTrackView tr(*params,*state,ThreadId{slot});"""),
        ("sizeof(GroupPage)+2*v.capacity*sizeof(unsigned)", "sizeof(GroupPage)+(2*v.capacity+64)*sizeof(unsigned)"),
        ("    check(cudaMemset(v.page,0,sizeof(GroupCounts)));\n    s.grouped=", """    check(cudaMemset(v.page,0,sizeof(GroupPage)));
    check(cudaMemset(v.page->guard,0x5a,64*sizeof(unsigned)));
    check(cudaMemset(v.slots+2*v.capacity,0xa5,64*sizeof(unsigned)));
    s.grouped="""),
        ("    GroupCounts h{};", """    auto probe=std::make_unique<GroupPage>();
    check(cudaMemcpy(probe.get(),v.page,sizeof(GroupPage),cudaMemcpyDeviceToHost));
    unsigned back[64];
    check(cudaMemcpy(back,v.slots+2*v.capacity,sizeof(back),cudaMemcpyDeviceToHost));
    for (unsigned i=0;i<64;++i)
        if (probe->guard[i]!=0x5a5a5a5au || back[i]!=0xa5a5a5a5u)
            throw std::runtime_error("Queue canary overwritten");
    for (auto x:probe->ticket)
        if (x) throw std::runtime_error("Unconsumed final ticket");
    std::cout<<"guard_tickets="<<expected<<" canaries=128\\n";
    GroupCounts h{};"""))
    change(src/"Woodcock.cuh",
        ("__device__ unsigned long long counts[shards][3];", """__device__ unsigned long long mask_result[3];
__device__ unsigned long long counts[shards][3];"""),
        ("  unsigned long long zero[shards][3]={};", """  unsigned long long zero[shards][3]={};
  if (cudaMemcpyToSymbol(mask_result,zero,sizeof(mask_result))!=cudaSuccess)
    throw std::runtime_error("Mask probe reset failed");"""),
        ("  unsigned long long rows[shards][3],total[3]={};", """  unsigned long long observed[3];
  if (cudaMemcpyFromSymbol(observed,mask_result,sizeof(observed))!=cudaSuccess || observed[2])
    throw std::runtime_error("Mask vote failed");
  std::cout<<"guard_lanes="<<observed[0]<<" nulls="<<observed[1]<<" faults="<<observed[2]<<'\\n';
  unsigned long long rows[shards][3],total[3]={};"""),
        ("        if constexpr (Gather) __syncwarp(flight_mask);", """        if constexpr (Gather) {
            __syncwarp(flight_mask);
            bool named=flight_mask & (1u<<(threadIdx.x&31u));
            auto mask=__ballot_sync(flight_mask,valid && named);
            if (mask!=flight_mask) atomicAdd(mask_result+2,1ULL);
            if (unsigned(__ffs(flight_mask)-1)==(threadIdx.x&31u))
                atomicAdd(mask_result,static_cast<unsigned long long>(__popc(mask)));
            if (nulls) atomicAdd(mask_result+1,static_cast<unsigned long long>(nulls));
        }"""))
    print("Generated synthetic-only guard checks at",dest)


if __name__=="__main__":
    if len(sys.argv)!=2:
        raise SystemExit("Specify an unused diagnostic folder")
    build(Path(sys.argv[1]))
