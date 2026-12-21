# Profiling the drivers

`perf` needs `kernel.perf_event_paranoid <= 2`, `gdb -p` needs `ptrace_scope 0` and `gprof` ignores shared libraries and
OpenMP regions; on a machine where none of them works use the self-sampling profiler in this directory:

```
cd <scratch dir>
SRC=<repo>
ls $SRC/src/*.cpp | grep -v /main > srcs.txt; echo $SRC/main/obmd.cpp >> srcs.txt; echo $SRC/build/nmd_gitversion.cpp >> srcs.txt
cat srcs.txt | xargs -P8 -I{} sh -c 'g++ -O2 -g -fopenmp -march=native -std=c++17 -I'$SRC'/include -c {} -o $(basename {} .cpp).o'
g++ -O2 -g -fopenmp -std=c++17 -c $SRC/tools/profile/sprof.cpp -o sprof.o
g++ -no-pie -rdynamic -fopenmp *.o -lgsl -lgslcblas -o obmd_sp
LCA_MOSH_DIR=$SRC/data/mosh LCA_CACHE_DIR=$PWD/cache OMP_NUM_THREADS=1 ./obmd_sp 12 6 C12 all iso hardcore $PWD/out
python3 $SRC/tools/profile/report.py
```

The report lists the self time by function and by source line and the inclusive time by function. It was used for the
performance PR (see ROADMAP.md, "Performance profile"): 97% of the original `obmd` time was in two `gsl_sf_bessel_jl` calls.

`TOP=n python3 report.py` prints n rows per table (default 16). `sprof` starts its timer before the static initialisers of the library (constructor priority 101), so start-up costs are sampled too (`./obmd_sp --version` profiles the start-up alone).
