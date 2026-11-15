#include "mc/opencl.h"
#include "mc/sequential.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
bool close(double left, double right) {
    return std::abs(left - right) <= 1e-11 * (1 + std::abs(right));
}
} // namespace

int main() {
    try {
        mc::Config config;
        config.function = mc::Function::Sin;
        config.samples = 10003;
        config.batch = 997;
        config.seed = 31;

        const auto sequential = mc::seq::integrate(config);
        const auto accelerated = mc::opencl::integrate(config);
        if (accelerated.samples != sequential.samples
            || !close(accelerated.estimate, sequential.estimate)
            || !close(accelerated.std_err, sequential.std_err))
            return 1;

        config.strata = 64;
        const auto sequential_stratified = mc::seq::integrate(config);
        const auto accelerated_stratified = mc::opencl::integrate(config);
        if (accelerated_stratified.samples != sequential_stratified.samples
            || !close(accelerated_stratified.estimate, sequential_stratified.estimate)
            || !close(accelerated_stratified.std_err, sequential_stratified.std_err))
            return 1;

        config.strata = 0;
        for (const auto mode : {mc::Mode::RngOnly, mc::Mode::FuncOnly}) {
            config.mode = mode;
            const auto reference = mc::seq::benchmark(config);
            const auto accelerated_benchmark = mc::opencl::benchmark(config);
            if (!close(accelerated_benchmark.checksum, reference.checksum)) return 1;
        }
    } catch (const std::runtime_error& error) {
        const std::string message = error.what();
        if (message == "OpenCL platform not found"
            || message == "No OpenCL device supports double precision and cl_khr_fp64") {
            std::cerr << "Skipping: " << message << '\n';
            return 77;
        }
        throw;
    }
    return 0;
}
