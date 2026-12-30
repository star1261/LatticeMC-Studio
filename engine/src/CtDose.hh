#pragma once
#include "CtTarget.hh"
#include <cstddef>
struct CUstream_st;
struct Grid;

namespace studio_target {
class Device {
  public:
    Device()=default;
    Device(Device const&)=delete;
    Device& operator=(Device const&)=delete;
    ~Device() noexcept;
    void prepare(Grid&,CUstream_st*);
    void capture(CUstream_st*,int const* cursor);
    void finish(CUstream_st*,int const* done);
    void transfer(CUstream_st*);
    void write(int done);
  private:
    Grid* grid_{};
    std::size_t cells_{},voxels_{},mask_bytes_{};
    int pitch_{};
    unsigned medium_count_{};
    bool native_{};
    unsigned char *bits_{},*materials_{};
    double *partial_{},*totals_{},*totals_host_{};
    Moment *records_{},*host_{};
    float *dose_{},*dose_host_{};
};
} // namespace studio_target
