# Replication Dockerfile for Lie++ (aau-cns/Lie-plusplus), RA-L 2025
# "Equivariant IMU Preintegration With Biases: A Galilean Group Approach".
#
# Builds the header-only library's gtest suite exactly as the upstream CI does
# (cmake -DLIEPLUSPLUS_TESTS=ON, Eigen 3.4.0 + googletest 1.12.1 via FetchContent) plus a
# replication demo (docker/demo/gal3_preintegration_demo.cpp) that preintegrates a synthetic
# biased IMU sequence on Gal(3) and checks it against analytic ground truth.
#
# Usage:
#   docker build --progress=plain -t osrr/aau-cns__lie-plusplus:demo .
#   docker run --rm --name osrr_lieplusplus osrr/aau-cns__lie-plusplus:demo
#   (options: -e DEMO_TEST_REPEATS=10)
# Note: upstream Release flags include -march=native, so the image targets the build host CPU.
FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/lie
COPY CMakeLists.txt LICENSE README.md ./
COPY include ./include
COPY tests ./tests
COPY docker ./docker

RUN cmake -B build -DCMAKE_BUILD_TYPE=Release -DLIEPLUSPLUS_TESTS=ON \
    && cmake --build build --target lieplusplus_tests -j"$(nproc)" \
    && g++ -std=c++17 -O2 -DNDEBUG -Iinclude -Ibuild/_deps/eigen-src \
         docker/demo/gal3_preintegration_demo.cpp -o build/gal3_preintegration_demo

CMD ["/opt/lie/docker/demo/run_demo.bash"]
