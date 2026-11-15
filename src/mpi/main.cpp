#include "mc/application.h"
#include "mc/mpi.h"

#include <mpi.h>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    const int result = mc::run_application(
        argc, "mpi", mc::mpi::integrate, mc::mpi::benchmark, rank == 0);
    MPI_Finalize();
    return result;
}
