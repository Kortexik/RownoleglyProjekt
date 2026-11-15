#include "mc/application.h"
#include "mc/opencl.h"

int main(int argc, char** argv) {
    return mc::run_application(argc, "opencl", mc::opencl::integrate, mc::opencl::benchmark);
}
