#include "mc/mpi.h"
#include "mc/sequential.h"

#include <mpi.h>

#include <cmath>
#include <cstdint>

namespace {
bool close(double left, double right) {
    return std::abs(left - right) <= 1e-12 * (1 + std::abs(right));
}
} // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0;
    int workers = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &workers);

    bool passed = workers == 3;
    mc::Config config;
    config.function = mc::Function::Sin;
    config.samples = 10003;
    config.batch = 997;
    config.seed = 31;

    for (unsigned strata : {0U, 64U}) {
        config.strata = strata;
        const auto distributed = mc::mpi::integrate(config);
        if (rank == 0) {
            const auto sequential = mc::seq::integrate(config);
            passed = passed && distributed.samples == config.samples
                && distributed.workers == workers
                && close(distributed.estimate, sequential.estimate)
                && close(distributed.std_err, sequential.std_err);
        }
    }

    config.strata = 0;
    for (mc::Mode mode : {mc::Mode::RngOnly, mc::Mode::FuncOnly}) {
        config.mode = mode;
        const auto distributed = mc::mpi::benchmark(config);
        if (rank == 0) {
            const auto sequential = mc::seq::benchmark(config);
            passed = passed && distributed.samples == config.samples
                && distributed.workers == workers
                && close(distributed.checksum, sequential.checksum);
        }
    }

    int result = passed ? 0 : 1;
    MPI_Bcast(&result, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Finalize();
    return result;
}
