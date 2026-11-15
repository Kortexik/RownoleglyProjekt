#pragma once

#include "mc/monte_carlo.h"

namespace mc::mpi {
Result integrate(const Config& config);
BenchmarkResult benchmark(const Config& config);
} // namespace mc::mpi
