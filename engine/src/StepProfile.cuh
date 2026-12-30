#pragma once
// Included in device_loop.cu. One timestamp per graph iteration, no
// synchronization with the host until after the entire field has drained.
namespace step_profile {
constexpr unsigned limit=10000;
struct Row {
  unsigned long long time;
  unsigned active,alive,queued;
};
__device__ inline unsigned long long tick() {
  unsigned long long value;
  asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(value));
  return value;
}
__global__ void start(Row* rows,int const* event) {
  rows[(*event)*(limit+1)]={tick(),0,0,0};
}
__device__ inline void save(Row* rows,Summary const& s,CoreStateCounters const& c) {
  if (s.iterations<=limit)
    rows[s.event*(limit+1)+s.iterations]={tick(),unsigned(c.num_active),
                                         unsigned(c.num_alive),unsigned(c.num_initializers)};
}
class Log {
 public:
  Row* rows{};
  ~Log() { if (rows) cudaFree(rows); }
  void prepare(int planned) {
    if (!std::getenv("LAB_CT_TAIL")) return;
    need(std::string(std::getenv("LAB_CT_TAIL"))=="1" && planned<=lattice_limits::max_blocks,
         "Invalid step trace");
    ok(cudaMalloc(&rows,sizeof(Row)*(limit+1)*planned),"step profile");
  }
  void write(std::vector<BatchReport> const& reports,unsigned slots) {
    if (!rows) return;
    std::ofstream out("track-steps.csv");
    out<<"event,step,slots,active,alive,queued,ns\n";
    std::vector<Row> samples(limit+1);
    for (auto const& report:reports) {
      auto const& s=report.stats;
      need(s.iterations<=limit,"Trace limit");
      ok(cudaMemcpy(samples.data(),rows+s.event*(limit+1),sizeof(Row)*(s.iterations+1),
                    cudaMemcpyDeviceToHost),"step samples");
      unsigned long long sum=0;
      for(unsigned i=1;i<=s.iterations;++i) {
        auto const& r=samples[i];
        need(r.active && r.active<=slots && r.time>samples[i-1].time,"Broken step trace");
        sum+=r.active;
        out<<s.event<<','<<i<<','<<slots<<','<<r.active<<','<<r.alive<<','
           <<r.queued<<','<<r.time-samples[i-1].time<<'\n';
      }
      need(sum==s.active,"Trace active count");
    }
    out.close();
    need(bool(out),"Cannot write step profile");
  }
};
} // namespace step_profile
