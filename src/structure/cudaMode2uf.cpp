#include "CudaMode2uf.h"
#include "State.h"

#include <cublas_v2.h>
#include <cuda_runtime_api.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace {

void checkCuda(cudaError_t status, const char* operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string("CUDA mode2uf: ") + operation + ": " +
                                 cudaGetErrorName(status) + " (" + cudaGetErrorString(status) + ")");
    }
}

void checkBlas(cublasStatus_t status, const char* operation) {
    if (status != CUBLAS_STATUS_SUCCESS) {
        throw std::runtime_error(std::string("CUDA mode2uf: ") + operation + ": " +
                                 cublasGetStatusString(status));
    }
}

using DeviceBuffer = std::unique_ptr<double, decltype(&cudaFree)>;
using HostBuffer = std::unique_ptr<double, decltype(&cudaFreeHost)>;

DeviceBuffer allocateDevice(std::size_t count, const char* operation) {
    void* buffer = nullptr;
    checkCuda(cudaMalloc(&buffer, count * sizeof(double)), operation);
    return DeviceBuffer(static_cast<double*>(buffer), cudaFree);
}

HostBuffer allocateHost(std::size_t count, const char* operation) {
    void* buffer = nullptr;
    checkCuda(cudaMallocHost(&buffer, count * sizeof(double)), operation);
    return HostBuffer(static_cast<double*>(buffer), cudaFreeHost);
}

int matrixRows(const ModeData& modes) {
    if (modes.nPoints <= 0 || modes.nPoints > std::numeric_limits<int>::max() / 3 ||
        modes.nModes <= 0 || modes.modes.size() != static_cast<std::size_t>(modes.nModes)) {
        throw std::runtime_error("CUDA mode2uf: invalid modal matrix dimensions");
    }
    return 3 * modes.nPoints;
}

class FoldMatrix {
public:
    explicit FoldMatrix(const ModeData& modes)
        : rows(matrixRows(modes)), columns(modes.nModes),
          deviceModes(allocateDevice(static_cast<std::size_t>(rows) * columns, "cudaMalloc(modal matrix)")),
          deviceInput(allocateDevice(2ULL * columns, "cudaMalloc(modal coordinates)")),
          deviceOutput(allocateDevice(2ULL * rows, "cudaMalloc(nodal results)")),
          hostInput(allocateHost(2ULL * columns, "cudaMallocHost(modal coordinates)")),
          hostOutput(allocateHost(2ULL * rows, "cudaMallocHost(nodal results)")) {
        // One column per active mode, with x, y, z adjacent for each node.
        std::vector<double> packed(static_cast<std::size_t>(rows) * columns);
        for (int mode = 0; mode < columns; ++mode) {
            const auto& points = modes.modes[mode];
            if (points.size() != static_cast<std::size_t>(modes.nPoints)) {
                throw std::runtime_error("CUDA mode2uf: mode and geometry point counts differ");
            }
            double* column = packed.data() + static_cast<std::size_t>(mode) * rows;
            for (int node = 0; node < modes.nPoints; ++node) {
                column[3 * node] = points[node].ux;
                column[3 * node + 1] = points[node].uy;
                column[3 * node + 2] = points[node].uz;
            }
        }
        checkCuda(cudaMemcpy(deviceModes.get(), packed.data(), packed.size() * sizeof(double),
                             cudaMemcpyHostToDevice), "cudaMemcpy(modal matrix to GPU)");
    }

    void enqueue(cublasHandle_t handle, cudaStream_t stream, const State& state) {
        std::copy_n(state.qf.data(), columns, hostInput.get());
        std::copy_n(state.qfdot.data(), columns, hostInput.get() + columns);
        checkCuda(cudaMemcpyAsync(deviceInput.get(), hostInput.get(), 2ULL * columns * sizeof(double),
                                  cudaMemcpyHostToDevice, stream), "cudaMemcpyAsync(modal coordinates to GPU)");
        // The two result columns are displacement (mm) and velocity (mm/s).
        constexpr double scale = 1.0e3;
        constexpr double zero = 0.0;
        checkBlas(cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, 2, columns, &scale,
                              deviceModes.get(), rows, deviceInput.get(), columns, &zero,
                              deviceOutput.get(), rows), "cublasDgemm(displacement and velocity)");
        checkCuda(cudaMemcpyAsync(hostOutput.get(), deviceOutput.get(), 2ULL * rows * sizeof(double),
                                  cudaMemcpyDeviceToHost, stream), "cudaMemcpyAsync(nodal results to CPU)");
    }

    void apply(const Geometry& geometry, State& state) const {
        const double* displacement = hostOutput.get();
        const double* velocity = displacement + rows;
        #pragma omp parallel for schedule(static)
        for (int node = 0; node < state.nPoints; ++node) {
            const int row = 3 * node;
            auto& position = state.predictedDisp[node];
            auto& speed = state.vel[node];
            const auto& initial = geometry.points[node];
            position.ux = displacement[row] + initial.x;
            position.uy = displacement[row + 1] + initial.y;
            position.uz = displacement[row + 2] + initial.z;
            speed.ux = velocity[row];
            speed.uy = velocity[row + 1];
            speed.uz = velocity[row + 2];
        }
    }

private:
    int rows;
    int columns;
    DeviceBuffer deviceModes;
    DeviceBuffer deviceInput;
    DeviceBuffer deviceOutput;
    HostBuffer hostInput;
    HostBuffer hostOutput;
};

bool isActiveStep(const State& state, int step) {
    // Match the CPU endpoint guard, including the last proposed state.
    return step >= 0 && step < state.nSteps;
}

double componentError(const Displacement& cpu, const Displacement& gpu) {
    const double dx = std::abs(cpu.ux - gpu.ux);
    const double dy = std::abs(cpu.uy - gpu.uy);
    const double dz = std::abs(cpu.uz - gpu.uz);
    if (!std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz)) {
        throw std::runtime_error("CUDA mode2uf: non-finite value in CPU comparison");
    }
    return std::max({dx, dy, dz});
}

struct CpuComparison {
    State reference;
    int steps = 0;
    double maxPositionError = 0.0;
    double maxVelocityError = 0.0;

    void update(const Geometry& geometry, const ModeData& modes, const State& gpu, int step) {
        if (!isActiveStep(gpu, step)) return;
        reference.nPoints = gpu.nPoints;
        reference.nModes = gpu.nModes;
        reference.nSteps = gpu.nSteps;
        reference.predictedDisp.resize(gpu.nPoints);
        reference.vel.resize(gpu.nPoints);
        reference.qf = gpu.qf;
        reference.qfdot = gpu.qfdot;
        reference.mode2uf(geometry, modes, step);
        for (int node = 0; node < gpu.nPoints; ++node) {
            maxPositionError = std::max(maxPositionError, componentError(reference.predictedDisp[node],
                                                                         gpu.predictedDisp[node]));
            maxVelocityError = std::max(maxVelocityError, componentError(reference.vel[node], gpu.vel[node]));
        }
        ++steps;
    }

    void print(std::ostream& output, const char* side) const {
        output << "CUDA mode2uf check " << side << ": steps=" << steps
               << " predictedDisp_max_abs_mm=" << maxPositionError
               << " vel_max_abs_mm_s=" << maxVelocityError << '\n';
    }
};

}  // namespace

struct CudaMode2uf::Impl {
    std::unique_ptr<std::remove_pointer_t<cudaStream_t>, decltype(&cudaStreamDestroy)>
        stream{nullptr, cudaStreamDestroy};
    std::unique_ptr<std::remove_pointer_t<cublasHandle_t>, decltype(&cublasDestroy)>
        handle{nullptr, cublasDestroy};
    FoldMatrix left;
    FoldMatrix right;
    CpuComparison leftComparison;
    CpuComparison rightComparison;

    Impl(const ModeData& leftModes, const ModeData& rightModes) : left(leftModes), right(rightModes) {
        checkCuda(cudaStreamSynchronize(nullptr), "cudaStreamSynchronize(modal matrix upload)");
        cudaStream_t newStream = nullptr;
        checkCuda(cudaStreamCreateWithFlags(&newStream, cudaStreamNonBlocking), "cudaStreamCreateWithFlags");
        stream.reset(newStream);

        cublasHandle_t newHandle = nullptr;
        checkBlas(cublasCreate(&newHandle), "cublasCreate");
        handle.reset(newHandle);
        checkBlas(cublasSetStream(handle.get(), stream.get()), "cublasSetStream");
        checkBlas(cublasSetMathMode(handle.get(), CUBLAS_PEDANTIC_MATH), "cublasSetMathMode(FP64)");
    }

    ~Impl() {
        // Drain any queued copies before releasing their pinned buffers, also on error.
        cudaStreamSynchronize(stream.get());
    }
};

CudaMode2uf::CudaMode2uf(const ModeData& leftModes, const ModeData& rightModes)
    : impl(std::make_unique<Impl>(leftModes, rightModes)) {}

CudaMode2uf::~CudaMode2uf() = default;

void CudaMode2uf::reconstruct(const Geometry& leftGeometry, State& leftState,
                             const Geometry& rightGeometry, State& rightState, int step) {
    const bool doLeft = isActiveStep(leftState, step);
    const bool doRight = isActiveStep(rightState, step);
    if (!doLeft && !doRight) return;

    if (doLeft) impl->left.enqueue(impl->handle.get(), impl->stream.get(), leftState);
    if (doRight) impl->right.enqueue(impl->handle.get(), impl->stream.get(), rightState);
    checkCuda(cudaStreamSynchronize(impl->stream.get()), "cudaStreamSynchronize(nodal results)");
    if (doLeft) impl->left.apply(leftGeometry, leftState);
    if (doRight) impl->right.apply(rightGeometry, rightState);
}

void CudaMode2uf::compareWithCpu(const Geometry& leftGeometry, const ModeData& leftModes,
                                const State& leftState, const Geometry& rightGeometry,
                                const ModeData& rightModes, const State& rightState, int step) {
    impl->leftComparison.update(leftGeometry, leftModes, leftState, step);
    impl->rightComparison.update(rightGeometry, rightModes, rightState, step);
}

void CudaMode2uf::printComparison(std::ostream& output) const {
    impl->leftComparison.print(output, "left");
    impl->rightComparison.print(output, "right");
}
