// Helper of the ctest test_log_env: run with LCA_VERBOSE=2 it must start at verbose level (no init() call).
#include "check.h"
#include "log.h"
int main() {
    CHECK(lca::logger::level() == lca::logger::verbose);
    return test_report();
}
