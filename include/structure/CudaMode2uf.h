#pragma once

#include <iosfwd>
#include <memory>

class Geometry;
class ModeData;
class State;

class CudaMode2uf {
public:
    CudaMode2uf(const ModeData& leftModes, const ModeData& rightModes);
    ~CudaMode2uf();

    void reconstruct(const Geometry& leftGeometry, State& leftState,
                     const Geometry& rightGeometry, State& rightState, int step);
    void compareWithCpu(const Geometry& leftGeometry, const ModeData& leftModes,
                        const State& leftState, const Geometry& rightGeometry,
                        const ModeData& rightModes, const State& rightState, int step);
    void printComparison(std::ostream& output) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl;
};
