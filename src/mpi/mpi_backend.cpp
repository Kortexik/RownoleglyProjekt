#include "mc/mpi.h"
#include "mc/benchmark_samples.h"

#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace mc::mpi {
namespace {
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

void partition(std::uint64_t begin, std::uint64_t count, int rank, int workers,
               std::uint64_t& local_begin, std::uint64_t& local_count) {
    const auto size = static_cast<std::uint64_t>(workers);
    const auto process = static_cast<std::uint64_t>(rank);
    const auto base = count / size;
    const auto remainder = count % size;
    local_count = base + (process < remainder ? 1 : 0);
    local_begin = begin + process * base + std::min(process, remainder);
}

void pack(const StrataStats& stats, std::uint64_t* counts, double* moments,
          unsigned strata) {
    for (unsigned k = 0; k < strata; ++k) {
        counts[k] = stats[k].n;
        moments[2 * k] = stats[k].mean;
        moments[2 * k + 1] = stats[k].m2;
    }
}
} // namespace

Result integrate(const Config& cfg) {
    validate(cfg);
    if (cfg.mode != Mode::Full)
        throw std::invalid_argument("integrate wymaga trybu Full");

    int rank = 0;
    int workers = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &workers);

    const unsigned strata = cfg.strata ? cfg.strata : 1;
    const int strata_count = static_cast<int>(strata);
    const auto budget = cfg.target_abs ? cfg.max_samples : cfg.samples;
    const auto workers_count = static_cast<std::size_t>(workers);
    std::vector<std::uint64_t> local_counts(strata);
    std::vector<std::uint64_t> gathered_counts(workers_count * strata);
    std::vector<double> local_moments(2 * strata);
    std::vector<double> gathered_moments(workers_count * 2 * strata);
    StrataStats totals{};
    Result result;
    result.workers = workers;
    std::uint64_t begin = 0;
    int running = 1;

    MPI_Barrier(MPI_COMM_WORLD);
    const auto start = Clock::now();
    while (running) {
        const auto count = std::min(cfg.batch, budget - begin);
        std::uint64_t local_begin = 0;
        std::uint64_t local_count = 0;
        partition(begin, count, rank, workers, local_begin, local_count);

        StrataStats local{};
        for (std::uint64_t offset = 0; offset < local_count; ++offset) {
            const auto index = local_begin + offset;
            local[index % strata].add(sample(cfg.function, cfg.seed, index, cfg.strata));
        }
        pack(local, local_counts.data(), local_moments.data(), strata);

        const auto reduce_start = Clock::now();
        MPI_Gather(local_counts.data(), strata_count, MPI_UINT64_T,
                   gathered_counts.data(), strata_count, MPI_UINT64_T,
                   0, MPI_COMM_WORLD);
        MPI_Gather(local_moments.data(), 2 * strata_count, MPI_DOUBLE,
                   gathered_moments.data(), 2 * strata_count, MPI_DOUBLE,
                   0, MPI_COMM_WORLD);

        if (rank == 0) {
            for (int process = 0; process < workers; ++process) {
                for (unsigned k = 0; k < strata; ++k) {
                    const auto index = static_cast<std::size_t>(process) * strata + k;
                    Stats partial;
                    partial.n = gathered_counts[index];
                    partial.mean = gathered_moments[2 * index];
                    partial.m2 = gathered_moments[2 * index + 1];
                    totals[k].merge(partial);
                }
            }
            update_estimate(cfg, totals, result);
            running = result.samples < budget && !result.reached ? 1 : 0;
        }

        MPI_Bcast(&running, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if (rank == 0) result.t_reduce += elapsed(reduce_start);
        begin += count;
    }
    if (rank == 0) result.t_total = elapsed(start);
    return result;
}

BenchmarkResult benchmark(const Config& cfg) {
    validate(cfg);
    if (cfg.mode == Mode::Full)
        throw std::invalid_argument("benchmark wymaga trybu RngOnly lub FuncOnly");

    int rank = 0;
    int workers = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &workers);
    const auto dim = dimensions(cfg.function);
    const auto size = static_cast<std::uint64_t>(workers);
    const auto process = static_cast<std::uint64_t>(rank);
    const auto base = cfg.samples / size;
    const auto remainder = cfg.samples % size;
    const auto local_count = base + (process < remainder ? 1 : 0);
    const auto local_begin = process * base + std::min(process, remainder);
    const auto start = Clock::now();

    double local_checksum = 0;
    if (cfg.mode == Mode::RngOnly) {
        const RngSamples sample_rng{cfg.seed, dim};
        for (std::uint64_t offset = 0; offset < local_count; ++offset)
            local_checksum += sample_rng(local_begin + offset);
    } else {
        const FunctionSamples sample_function{cfg.function, dim};
        for (std::uint64_t offset = 0; offset < local_count; ++offset)
            local_checksum += sample_function(local_begin + offset);
    }

    BenchmarkResult result;
    result.samples = cfg.samples;
    result.workers = workers;
    const auto reduce_start = Clock::now();
    MPI_Reduce(&local_checksum, &result.checksum, 1, MPI_DOUBLE, MPI_SUM,
               0, MPI_COMM_WORLD);
    if (rank == 0) {
        result.t_reduce = elapsed(reduce_start);
        result.t_total = elapsed(start);
    }
    return result;
}
} // namespace mc::mpi
