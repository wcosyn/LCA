/**
 * @file sprof.cpp
 * @brief Self-sampling profiler for environments where `perf` / `gprof` / `gdb -p` are not available.
 *
 * Linked into an executable it starts a SIGPROF timer (5 ms of CPU time) in a constructor; the signal handler stores the
 * stack (backtrace(), 40 frames) and at exit the raw addresses are written to `samples.raw` in the current directory.
 * Use with OMP_NUM_THREADS=1 (the timer signal is delivered to one thread). `report.py` symbolises the addresses with
 * addr2line. See tools/profile/README.md.
 */
#include <execinfo.h>
#include <signal.h>
#include <sys/time.h>
#include <cstdio>
#include <cstdlib>
static const int D = 40, MAXS = 200000;
static void* buf[MAXS][D]; static int dep[MAXS]; static volatile int ns = 0;
static void handler(int) { if (ns < MAXS) { dep[ns] = backtrace(buf[ns], D); ns++; } }
static void dump() {
    struct itimerval z = {{0,0},{0,0}}; setitimer(ITIMER_PROF, &z, 0);
    FILE* f = fopen("samples.raw", "w");
    for (int i = 0; i < ns; i++) { for (int j = 0; j < dep[i]; j++) fprintf(f, "%p ", buf[i][j]); fprintf(f, "\n"); }
    fclose(f);
}
// priority 101: runs before the static initialisers of the library, which are then sampled too
__attribute__((constructor(101))) static void start() {
    void* warm[4]; backtrace(warm, 4);
    signal(SIGPROF, handler); atexit(dump);
    struct itimerval t = {{0, 5000}, {0, 5000}}; setitimer(ITIMER_PROF, &t, 0);
}
