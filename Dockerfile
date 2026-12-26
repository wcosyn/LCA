# Reproducible build of the LCA code. Build:   docker build -t lca .
# Skip the test run during the build:          docker build --build-arg RUN_TESTS=0 -t lca .
# Run (data cache and output on volumes):
#   docker run --rm -v lca-mosh:/opt/lca/data/mosh -v "$PWD/out:/out" lca obmd 4 2 He4 all iso hardcore /out
# base image pinned by digest (ubuntu 24.04; update the digest deliberately, `docker buildx imagetools inspect ubuntu:24.04`)
ARG BASE=ubuntu:24.04@sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09
FROM ${BASE}

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git libgsl-dev ca-certificates python3 python3-numpy python3-dev pybind11-dev \
    && rm -rf /var/lib/apt/lists/* \
    && (g++ --version | head -1; cmake --version | head -1; echo "GSL $(gsl-config --version)") | tee /opt/toolchain.txt

WORKDIR /opt/lca
COPY . /opt/lca
# git metadata is not part of the build context (.dockerignore): record the version via
#   docker build --build-arg GIT_DESCRIBE=$(git describe --always --dirty --match 'v[0-9]*') ...
ARG RUN_TESTS=1
ARG GIT_DESCRIBE=unknown
# NMD_NATIVE=OFF: no -march=native, so the image runs on other computers; x86-64-v3: with AVX2 (since about 2013), up to 5 times faster.
# For any x86-64 processor: --build-arg ARCH=
ARG ARCH=x86-64-v3
RUN mkdir -p build results && cd build \
    && cmake -DCMAKE_BUILD_TYPE=Release -DNMD_NATIVE=OFF -DNMD_ARCH="$ARCH" -DNMD_PYTHON=ON -DNMD_GIT_FALLBACK="$GIT_DESCRIBE" .. \
    && make -j"$(nproc)" && make install \
    && if [ "$RUN_TESTS" = "1" ]; then OMP_NUM_THREADS=4 ctest --output-on-failure --timeout 900; fi

# the drivers expect ../data/mosh relative to the working directory
WORKDIR /opt/lca/bin
ENV PATH="/opt/lca/bin:${PATH}" PYTHONPATH="/opt/lca/python" LCA_ROOT="/opt/lca" LCA_CACHE_DIR="/opt/lca/data/mosh"
# written into the header of every output file; with the digest of the image itself: docker run -e LCA_CONTAINER=<name@digest> ...
ARG BASE
ENV LCA_CONTAINER="docker image of LCA ${GIT_DESCRIBE}, base ${BASE}"
VOLUME ["/opt/lca/data/mosh", "/out"]
CMD ["bash"]
