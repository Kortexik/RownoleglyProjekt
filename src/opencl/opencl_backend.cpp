#define CL_TARGET_OPENCL_VERSION 120
#if __has_include(<OpenCL/opencl.h>)
#include <OpenCL/opencl.h>
#else
#include <CL/cl.h>
#endif

#include "mc/benchmark_samples.h"
#include "mc/opencl.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace mc::opencl {
namespace {
using Clock = std::chrono::steady_clock;
constexpr std::uint64_t max_device_batch = 1'048'576;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

void check(cl_int status, const char* operation) {
    if (status != CL_SUCCESS)
        throw std::runtime_error(std::string("OpenCL ") + operation + " failed: "
                                 + std::to_string(status));
}

bool supports_double(cl_device_id device) {
    cl_device_fp_config fp64 = 0;
    check(clGetDeviceInfo(device, CL_DEVICE_DOUBLE_FP_CONFIG, sizeof(fp64), &fp64, nullptr),
          "double-precision query");
    if (fp64 == 0) return false;
    std::size_t extensions_size = 0;
    check(clGetDeviceInfo(device, CL_DEVICE_EXTENSIONS, 0, nullptr, &extensions_size),
          "extension query");
    std::string extensions(extensions_size, '\0');
    check(clGetDeviceInfo(device, CL_DEVICE_EXTENSIONS, extensions.size(),
                          extensions.data(), nullptr), "extension listing");
    return extensions.find("cl_khr_fp64") != std::string::npos;
}

const char* kernel_source = R"CLC(
#pragma OPENCL EXTENSION cl_khr_fp64 : enable

uint4 philox(uint64_t index, uint coordinate, uint64_t seed) {
    uint4 counter = (uint4)((uint)index, (uint)(index >> 32), coordinate, 0);
    uint2 key = (uint2)((uint)seed, (uint)(seed >> 32));
    for (uint round = 0; round < 10; ++round) {
        uint hi0 = mul_hi((uint)0xD2511F53, counter.s0);
        uint lo0 = (uint)0xD2511F53 * counter.s0;
        uint hi1 = mul_hi((uint)0xCD9E8D57, counter.s2);
        uint lo1 = (uint)0xCD9E8D57 * counter.s2;
        counter = (uint4)(hi1 ^ counter.s1 ^ key.s0, lo1,
                          hi0 ^ counter.s3 ^ key.s1, lo0);
        key += (uint2)((uint)0x9E3779B9, (uint)0xBB67AE85);
    }
    return counter;
}

double uniform_sample(uint64_t seed, uint64_t index, uint coordinate) {
    uint4 words = philox(index, coordinate, seed);
    ulong bits = ((ulong)words.s0 << 21) | ((ulong)words.s1 >> 11);
    return convert_double(bits) * 0x1.0p-53;
}

double evaluate(uint function, double u[4]) {
    const double pi = 3.14159265358979323846;
    if (function == 0) return pi * sin(pi * u[0]);
    if (function == 1) return exp(-u[0] * u[0]);
    if (function == 2) return 1.0 / (1.0 + 25.0 * u[0] * u[0]);
    double radius = 0.0;
    for (uint d = 0; d < 4; ++d) radius += u[d] * u[d];
    return exp(-radius);
}

__kernel void sample_values(ulong seed, ulong begin, ulong count, uint function,
                           uint strata, uint mode, __global double* output) {
    ulong offset = get_global_id(0);
    if (offset >= count) return;
    ulong index = begin + offset;
    uint dim = function == 3 ? 4 : 1;
    double u[4] = {0.0, 0.0, 0.0, 0.0};
    double rng_sum = 0.0;
    if (mode == 2) {
        for (uint d = 0; d < dim; ++d) {
            double coordinate = ((double)(index % 1048576) + 0.5) / 1048576.0
                                + (double)d * 0.25;
            u[d] = coordinate - floor(coordinate);
        }
    } else {
        for (uint d = 0; d < dim; ++d) {
            u[d] = uniform_sample(seed, index, d);
            rng_sum += u[d];
        }
        if (strata != 0) u[0] = ((double)(index % strata) + u[0]) / strata;
    }
    if (mode == 1) output[offset] = rng_sum;
    else output[offset] = evaluate(function, u);
}
)CLC";

class Device {
public:
    Device() = default;
    Device(const Device&) = delete;
    Device& operator=(const Device&) = delete;

    ~Device() {
        if (output_) clReleaseMemObject(output_);
        if (kernel_) clReleaseKernel(kernel_);
        if (program_) clReleaseProgram(program_);
        if (queue_) clReleaseCommandQueue(queue_);
        if (context_) clReleaseContext(context_);
    }

    void initialize() {
        cl_uint platform_count = 0;
        const cl_int platform_status = clGetPlatformIDs(0, nullptr, &platform_count);
        if (platform_status != CL_SUCCESS) {
#ifdef CL_PLATFORM_NOT_FOUND_KHR
            if (platform_status != CL_PLATFORM_NOT_FOUND_KHR)
#endif
                check(platform_status, "platform discovery");
            throw std::runtime_error("OpenCL platform not found");
        }
        if (platform_count == 0) throw std::runtime_error("OpenCL platform not found");
        std::vector<cl_platform_id> platforms(platform_count);
        check(clGetPlatformIDs(platform_count, platforms.data(), nullptr), "platform listing");

        const cl_device_type device_types[] = {
            CL_DEVICE_TYPE_GPU, CL_DEVICE_TYPE_CPU, CL_DEVICE_TYPE_ALL};
        for (const auto type : device_types) {
            for (const auto platform : platforms) {
                cl_uint count = 0;
                const cl_int status = clGetDeviceIDs(platform, type, 0, nullptr, &count);
                if (status == CL_DEVICE_NOT_FOUND) continue;
                check(status, "device discovery");
                if (count == 0) continue;
                std::vector<cl_device_id> devices(count);
                check(clGetDeviceIDs(platform, type, count, devices.data(), nullptr),
                      "device listing");
                for (const auto candidate : devices) {
                    if (supports_double(candidate)) {
                        device_ = candidate;
                        break;
                    }
                }
                if (device_) break;
            }
            if (device_) break;
        }
        if (!device_)
            throw std::runtime_error("No OpenCL device supports double precision and cl_khr_fp64");

        cl_int status = CL_SUCCESS;
        context_ = clCreateContext(nullptr, 1, &device_, nullptr, nullptr, &status);
        check(status, "context creation");
        queue_ = clCreateCommandQueue(context_, device_, 0, &status);
        check(status, "command queue creation");
        program_ = clCreateProgramWithSource(context_, 1, &kernel_source, nullptr, &status);
        check(status, "program creation");
        status = clBuildProgram(program_, 1, &device_, "-cl-std=CL1.2", nullptr, nullptr);
        if (status != CL_SUCCESS) {
            std::size_t log_size = 0;
            clGetProgramBuildInfo(program_, device_, CL_PROGRAM_BUILD_LOG, 0, nullptr, &log_size);
            std::string log(log_size, '\0');
            if (log_size)
                clGetProgramBuildInfo(program_, device_, CL_PROGRAM_BUILD_LOG, log.size(),
                                      log.data(), nullptr);
            throw std::runtime_error("OpenCL kernel compilation failed: " + log);
        }
        kernel_ = clCreateKernel(program_, "sample_values", &status);
        check(status, "kernel creation");
        output_ = clCreateBuffer(context_, CL_MEM_WRITE_ONLY,
                                 static_cast<std::size_t>(max_device_batch) * sizeof(double),
                                 nullptr, &status);
        check(status, "buffer creation");
    }

    void sample(std::uint64_t seed, std::uint64_t begin, std::uint64_t count,
                Function function, unsigned strata, unsigned mode,
                std::vector<double>& values) {
        const cl_ulong seed_arg = seed;
        const cl_ulong begin_arg = begin;
        const cl_ulong count_arg = count;
        const cl_uint function_arg = static_cast<cl_uint>(function);
        const cl_uint strata_arg = strata;
        const cl_uint mode_arg = mode;
        check(clSetKernelArg(kernel_, 0, sizeof(seed_arg), &seed_arg), "kernel argument");
        check(clSetKernelArg(kernel_, 1, sizeof(begin_arg), &begin_arg), "kernel argument");
        check(clSetKernelArg(kernel_, 2, sizeof(count_arg), &count_arg), "kernel argument");
        check(clSetKernelArg(kernel_, 3, sizeof(function_arg), &function_arg), "kernel argument");
        check(clSetKernelArg(kernel_, 4, sizeof(strata_arg), &strata_arg), "kernel argument");
        check(clSetKernelArg(kernel_, 5, sizeof(mode_arg), &mode_arg), "kernel argument");
        check(clSetKernelArg(kernel_, 6, sizeof(output_), &output_), "kernel argument");
        const std::size_t global_size = static_cast<std::size_t>(count);
        check(clEnqueueNDRangeKernel(queue_, kernel_, 1, nullptr, &global_size, nullptr,
                                     0, nullptr, nullptr), "kernel execution");
        check(clEnqueueReadBuffer(queue_, output_, CL_TRUE, 0,
                                  values.size() * sizeof(double), values.data(),
                                  0, nullptr, nullptr), "result transfer");
    }

private:
    cl_device_id device_ = nullptr;
    cl_context context_ = nullptr;
    cl_command_queue queue_ = nullptr;
    cl_program program_ = nullptr;
    cl_kernel kernel_ = nullptr;
    cl_mem output_ = nullptr;
};

} // namespace

Result integrate(const Config& cfg) {
    validate(cfg);
    if (cfg.mode != Mode::Full)
        throw std::invalid_argument("integrate wymaga trybu Full");

    Device device;
    device.initialize();
    const unsigned strata = cfg.strata ? cfg.strata : 1;
    const auto budget = cfg.target_abs ? cfg.max_samples : cfg.samples;
    StrataStats totals{};
    Result result;
    result.workers = 1;
    std::uint64_t begin = 0;
    const auto start = Clock::now();

    while (begin < budget && !result.reached) {
        const auto batch_count = std::min(cfg.batch, budget - begin);
        std::uint64_t offset = 0;
        while (offset < batch_count) {
            const auto count = std::min(max_device_batch, batch_count - offset);
            std::vector<double> values(static_cast<std::size_t>(count));
            device.sample(cfg.seed, begin + offset, count, cfg.function, cfg.strata, 0, values);
            const auto reduce_start = Clock::now();
            StrataStats partial{};
            for (std::uint64_t i = 0; i < count; ++i)
                partial[(begin + offset + i) % strata].add(values[static_cast<std::size_t>(i)]);
            for (unsigned k = 0; k < strata; ++k) totals[k].merge(partial[k]);
            result.t_reduce += elapsed(reduce_start);
            offset += count;
        }
        begin += batch_count;
        const auto reduce_start = Clock::now();
        update_estimate(cfg, totals, result);
        result.t_reduce += elapsed(reduce_start);
    }
    result.t_total = elapsed(start);
    return result;
}

BenchmarkResult benchmark(const Config& cfg) {
    validate(cfg);
    if (cfg.mode == Mode::Full)
        throw std::invalid_argument("benchmark wymaga trybu RngOnly lub FuncOnly");

    Device device;
    device.initialize();
    BenchmarkResult result;
    result.samples = cfg.samples;
    result.workers = 1;
    const unsigned mode = cfg.mode == Mode::RngOnly ? 1 : 2;
    const auto start = Clock::now();
    for (std::uint64_t begin = 0; begin < cfg.samples;) {
        const auto count = std::min(max_device_batch, cfg.samples - begin);
        std::vector<double> values(static_cast<std::size_t>(count));
        device.sample(cfg.seed, begin, count, cfg.function, 0, mode, values);
        const auto reduce_start = Clock::now();
        double partial = 0;
        for (const double value : values) partial += value;
        result.checksum += partial;
        result.t_reduce += elapsed(reduce_start);
        begin += count;
    }
    result.t_total = elapsed(start);
    return result;
}
} // namespace mc::opencl
