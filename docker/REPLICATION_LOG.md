---
venue: RAL
year: 2025
repo: aau-cns__Lie-plusplus
url: https://github.com/aau-cns/Lie-plusplus
commit: ec459c3
paper: "Equivariant IMU Preintegration With Biases: A Galilean Group Approach"
languages: C++
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/demo/run_demo.bash, docker/demo/gal3_preintegration_demo.cpp
base_image: ubuntu:22.04
gpu_required: "no"
data: synthetic
demo: builds the upstream gtest suite (as CI) and runs it 20x; then an own Gal(3) IMU preintegration demo on a synthetic biased IMU sequence checked against analytic ground truth / RK4 and compared with conventional preintegration
run_command: docker build --progress=plain -t osrr/aau-cns__lie-plusplus:demo . && docker run --rm --name osrr_lieplusplus osrr/aau-cns__lie-plusplus:demo
result: success
result_detail: "gtest 116 tests: double-precision and all Gal3 tests always pass, float SO3/SOT3 constructor (and rarely TG ExpLog) tests flaky at 1e-4 tol (13-14 failed instances in 20 runs); gated 112 tests 20/20 runs passed; Gal3 preintegration exact for piecewise-constant inputs (3e-12 m vs RK4), 2nd-order convergence on smooth GT (pos err 6.0e-4 m @200 Hz over 5 s vs 0.118 m conventional), first-order bias update cuts pos error 1.1 m -> 0.03 m"
fixes: none upstream; preintegration demo written for the replication (paper's preintegration code not in repo); flaky float tests excluded from the PASS gate but reported
image_size: 528 MB
build_minutes: 3
work_minutes: 30
date: "2026-12-05"
---

## Summary

Lie++ is a header-only Eigen C++17 Lie-group library (SO3, SE_n(3), Gal(3), SOT3, SDB, tangent
groups SEn3TG/Gal3TG, In). The RA-L 2025 paper's contribution (equivariant IMU preintegration
on Gal(3) and the Gal(3) tangent group for biases) is represented here only by the group classes;
there is no preintegration code, example or benchmark in the repo. The upstream CI recipe
(cmake `-DLIEPLUSPLUS_TESTS=ON`, Eigen 3.4.0 and googletest 1.12.1 via FetchContent) built
unchanged in a ubuntu:22.04 image. I wrote a headless demo that uses `group::Gal3d` to
preintegrate a synthetic biased IMU sequence along a fast-rotating analytic trajectory and checks
the prediction against ground truth. CPU only, ~2 s run time.

## Repository

- `include/groups/*.hpp` (header-only library), `include/utils/tools.hpp`
- `tests/tests.cpp`, `tests/test_groups.hpp`, `tests/test_common.hpp`: gtest typed tests, 20
  suites x float/double, each with 1000 random trials, seeded by `srand(time)`
- `CMakeLists.txt` (FetchContent for Eigen from gitlab and googletest), GitHub Actions CI
  (Release build + run tests). No Docker, no ROS, no data.

## Steps

1. Read README, CMakeLists, CI workflow, `Gal3.hpp` (exp/log/product, vector layout
   (w, v, p, s)), `TG.hpp`, tests. Confirmed no preintegration code in the repo (`grep preint`
   finds only citations).
2. Wrote `Dockerfile` (ubuntu:22.04, build-essential/cmake/git; CI-equivalent configure + build of
   `lieplusplus_tests`; compiles the demo with g++ against the fetched Eigen). Build ~3 min, most
   of it compiling the single test TU with `-O3 -flto -march=native`. No errors.
3. Wrote `docker/demo/gal3_preintegration_demo.cpp`:
   - analytic trajectory: ZYX Euler attitude with ~3 rad/s yaw + roll/pitch oscillation, sinusoidal
     position; body rate and specific force computed in closed form; IMU biases
     bw=(0.01,-0.02,0.015) rad/s, ba=(0.1,-0.05,0.08) m/s^2; mid-interval sampling;
   - Gal(3) preintegration `DX = prod exp(dt (w-bw, a-ba, 0, 1))` and prediction
     `X_j = exp(dT (0, g, 0, -1)) X_i DX` (left/right decomposition of dX/dt = G X + X U);
   - conventional Forster-style discrete preintegration for comparison;
   - checks: (1) exactness for piecewise-constant inputs vs a 200-substep RK4 integration of the
     true ODE; (2) error vs analytic GT at 50..1000 Hz and convergence order; (3) first-order bias
     update `DX(b) ~ DX(b0) exp(J db)` with a finite-difference Lie-algebra Jacobian vs
     re-integration; (4) concatenation `DX_ij = DX_ik DX_kj`.
4. First run: preintegration demo PASS, but the gtest run failed: in 3 repeats, 2 runs had one
   failing float test (`SO3GroupsTest/0.SO3Constructors`, `SOT3GroupsTest/0.SOT3Constructors`,
   `test_common.hpp:39: A.isApprox(B, tol) || (A - B).norm() < tol` false). 300 repeats: 110 and 98
   failures of those two, 4 x `Gal3TGGroupsTest/0.TestExpLog`, 1 x `SE23TGGroupsTest/0.TestExpLog`,
   all float; with all float (`/0.`) instantiations excluded, 0 failures in 300 repeats. Random
   inputs + 1e-4 tolerance in single precision -> flaky upstream tests, not a build problem.
5. `run_demo.bash` now (a) runs the full suite x20 and reports failures, (b) gates on the suite
   minus those 4 float tests x20, (c) runs the preintegration demo. Rebuilt; ran twice: PASS both.

## Result

```
[demo] (a) full Lie++ gtest suite, 20 repeats (informational)
[demo]     [==========] 116 tests from 20 test suites ran. x 20 runs; failed test instances: 14
[demo]           8 [  FAILED  ] SO3GroupsTest/0.SO3Constructors, where TypeParam = group::SO3<float>
[demo]           6 [  FAILED  ] SOT3GroupsTest/0.SOT3Constructors, where TypeParam = group::SOT3<float>
[demo] (b) gated gtest suite without known-flaky float tests, 20 repeats
[demo]     [==========] 112 tests from 20 test suites ran. x 20; 20/20 runs all passed; exit=0
[demo] (c) Gal3 equivariant IMU preintegration demo
[preint] window 5.0 s, yaw rate ~3 rad/s, biases bw=(0.010,-0.020,0.015) ba=(0.10,-0.05,0.08)
[preint] (1) piecewise-constant inputs @100 Hz vs RK4 reference (200 substeps):
[preint]     Gal3 : rot 1.35e-12 deg  vel 8.00e-13 m/s  pos 3.16e-12 m
[preint]     conv : rot 5.81e-13 deg  vel 5.28e-02 m/s  pos 2.37e-01 m
[preint]     Gal3 exact to 1e-6 -> OK
[preint] (2) smooth trajectory, prediction X_j = exp(dT G) X_i DX_ij vs analytic GT:
[preint]     rate[Hz]  Gal3 rot[deg] vel[m/s]  pos[m]   |  conv rot[deg] vel[m/s]  pos[m]
[preint]          50   5.89e-03  3.57e-03  9.69e-03  |  5.89e-03  1.06e-01  4.72e-01
[preint]         100   1.47e-03  8.93e-04  2.42e-03  |  1.47e-03  5.29e-02  2.37e-01
[preint]         200   3.68e-04  2.23e-04  6.05e-04  |  3.68e-04  2.64e-02  1.18e-01
[preint]         400   9.21e-05  5.58e-05  1.51e-04  |  9.21e-05  1.32e-02  5.93e-02
[preint]        1000   1.47e-05  8.93e-06  2.42e-05  |  1.47e-05  5.28e-03  2.37e-02
[preint]     Gal3 pos error @200 Hz 6.05e-04 m (< 1 cm), observed convergence order 2.00 (> 1.5) -> OK
[preint] (3) bias handling @200 Hz (estimate b0 = 0, true b as above):
[preint]     no bias correction   : rot 4.026 deg  vel 0.484 m/s  pos 1.106 m
[preint]     first-order update   : rot 0.024 deg  vel 0.013 m/s  pos 0.030 m
[preint]     re-integration (true): rot 0.000 deg  vel 0.000 m/s  pos 0.001 m
[preint]     first-order bias update removes >90% of the bias error -> OK
[preint] (4) concatenation DX_ij vs DX_ik*DX_kj: |diff| = 8.44e-13 -> OK
[preint] RESULT: PASS
[demo] preintegration demo exit=0
[demo] RESULT: PASS
```

Second run: identical preintegration numbers (deterministic); full suite 13 float failures in 20
runs (incl. 1 x `SE23TGGroupsTest/0.TestExpLog`), gated suite 20/20.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/aau-cns__Lie-plusplus.git
cd aau-cns__Lie-plusplus
docker build --progress=plain -t osrr/aau-cns__lie-plusplus:demo .
docker run --rm --name osrr_lieplusplus osrr/aau-cns__lie-plusplus:demo
# option: -e DEMO_TEST_REPEATS=50
# raw upstream test binary: docker run --rm osrr/aau-cns__lie-plusplus:demo /opt/lie/build/lieplusplus_tests
```

## Limitations / notes

- The paper's preintegration implementation, its bias Jacobians (via Gal3TG) and its experimental
  comparisons are not in this repo; the demo is my own implementation on top of `group::Gal3`,
  using a finite-difference bias Jacobian rather than the paper's analytic one, and synthetic data.
  The paper's tables were not reproduced numerically.
- The conventional baseline is the standard Forster et al. discretisation; it is first order here
  because it ignores rotation within each IMU interval (dominant at 3 rad/s yaw), which is exactly
  the effect the Gal(3) exponential captures. Rotation errors are identical for both (same SO(3)
  integration); the remaining Gal(3) error is input-sampling error (2nd order).
- Upstream float tests are flaky (random inputs, srand(time), 1e-4 tolerance): roughly one in three
  full-suite runs has one float failure. They are excluded from the PASS gate but reported.
- Release flags use `-march=native`; the image's binaries target the build host CPU.
- Eigen (gitlab) and googletest (GitHub) are fetched at build time; they resolved on 2026-12-05.
