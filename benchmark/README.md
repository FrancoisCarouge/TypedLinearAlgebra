# Benchmarks

## Embedded Footprint

The [embedded footprint](https://francoiscarouge.github.io/TypedLinearAlgebra/footprint.xhtml) measures the flash, RAM, and worst-case stack sizes of each operation of the freestanding backend, for the [configurations](https://github.com/FrancoisCarouge/TypedLinearAlgebra/tree/master/benchmark/footprint) of single precision floating point matrices, per optimization level, on a bare-metal Arm Cortex-M4 target. Each operation is measured on the typed matrix and on its untyped storage, against the same criteria where the typing costs zero bytes.

Measure on Linux with the Arm GNU Toolchain:

```shell
git clone --depth 1 "https://github.com/FrancoisCarouge/TypedLinearAlgebra" "linalg"
cmake -S "linalg" -B "build" --toolchain "cmake/toolchain_arm_cortex_m4.cmake"
cmake --build "build" --parallel
ctest --test-dir "build" --output-on-failure --parallel
```

The tests write the measurements to `build/footprint/index.html`, and fail on any size change, larger or smaller, from its `footprint()` line in [footprint/CMakeLists.txt](https://github.com/FrancoisCarouge/TypedLinearAlgebra/blob/master/benchmark/footprint/CMakeLists.txt). The criteria hold for the toolchain of the continuous integration runner, `gcc-arm-none-eabi` 14.2 on Ubuntu 26.04. To accept a change, update the line, with its reason in the commit message.

## Speed

Build and run the benchmarks on Windows platform:

```shell
git clone --depth 1 "https://github.com/FrancoisCarouge/TypedLinearAlgebra" "linalg"
Remove-Item -Path build -Force -Recurse
cmake -S "linalg" -B "build" -G "Visual Studio 18 2026" -DBUILD_BENCHMARKING=ON
cmake --build "build" --config "Release" --parallel 1
ctest --test-dir "build" --build-config "Release" --tests-regex "bench" --parallel 1
```

The `compound_assignment` benchmarks measure each compound assignment, `lhs op= rhs`, against the assignment of its operation, `lhs = lhs op rhs`, on the Eigen, Armadillo, and SparseLinearAlgebra backends, and append to `build/benchmark/compound_assignment.txt`.

# Results

Disclaimer: naive benchmark results for illustration purposes only.

MSVC 19.50.35728.0

<img src="plot.png">

| Title | Size | Median Elapsed Time (ns) | Median Absolute Percentage Error (%) |
| --- | --- | --- | --- |
| Eigen::Matrix | 1x1 | 0.39 | 0.54 |
| Eigen::Matrix | 2x2 | 2.14 | 0.11 |
| Eigen::Matrix | 4x4 | 5.81 | 0.21 |
| Eigen::Matrix | 8x8 | 88.22 | 0.64 |
| Eigen::Matrix | 16x16 | 481.61 | 0.55 |
| Eigen::Matrix | 32x32 | 3206.42 | 0.31 |
| Eigen::Matrix | 64x64 | 24504.08 | 0.12 |
| Eigen::Matrix | 128x128 | 186740.00 | 0.53 |
| typed matrix from Eigen::Matrix | 1x1 | 0.58 | 0.23 |
| typed matrix from Eigen::Matrix | 2x2 | 1.96 | 0.76 |
| typed matrix from Eigen::Matrix | 4x4 | 5.82 | 0.35 |
| typed matrix from Eigen::Matrix | 8x8 | 87.91 | 0.38 |
| typed matrix from Eigen::Matrix | 16x16 | 481.80 | 0.68 |
| typed matrix from Eigen::Matrix | 32x32 | 3184.02 | 0.46 |
| std::mdspan | 1x1 | 0.39 | 1.46 |
| std::mdspan | 2x2 | 2.17 | 0.85 |
| std::mdspan | 4x4 | 11.72 | 0.63 |
| std::mdspan | 8x8 | 74.62 | 0.25 |
| std::mdspan | 16x16 | 603.75 | 0.38 |
| std::mdspan | 32x32 | 5432.71 | 0.25 |
| std::mdspan | 64x64 | 54589.47 | 0.25 |
| std::mdspan | 128x128 | 706700.00 | 0.69 |
| typed matrix from std::mdspan | 1x1 | 0.40 | 4.15 |
| typed matrix from std::mdspan | 2x2 | 2.18 | 0.85 |
| typed matrix from std::mdspan | 4x4 | 11.96 | 0.58 |
| typed matrix from std::mdspan | 8x8 | 74.93 | 0.28 |
| typed matrix from std::mdspan | 16x16 | 603.71 | 0.26 |
| typed matrix from std::mdspan | 32x32 | 5466.13 | 0.49 |
| std::mdspan from std::tuple | 1x1 | 2.33 | 0.46 |
| std::mdspan from std::tuple | 2x2 | 22.23 | 0.13 |
| std::mdspan from std::tuple | 4x4 | 201.26 | 0.11 |
| std::mdspan from std::tuple | 8x8 | 2941.67 | 0.75 |
| std::mdspan from std::tuple | 16x16 | 49240.91 | 0.25 |
| typed matrix from std::mdspan from std::tuple | 1x1 | 2.34 | 0.74 |
| typed matrix from std::mdspan from std::tuple | 2x2 | 22.27 | 0.29 |
| typed matrix from std::mdspan from std::tuple | 4x4 | 201.59 | 0.38 |
| typed matrix from std::mdspan from std::tuple | 8x8 | 3235.77 | 0.52 |
| typed matrix from std::mdspan from std::tuple | 16x16 | 48885.71 | 0.25 |

## Compound Assignments

The speedup is the time of the assignment, `lhs = lhs op rhs`, over that of the compound assignment, `lhs op= rhs`: higher is better. The typed times are those of the backend, within 4%: `p -= k * h` is the most consistent gain, and Armadillo often loses on the others. SparseLinearAlgebra gains only from a version with compound assignments.

| Backend | Operation | Compiler | 2x2 Speedup | 4x4 Speedup | 8x8 Speedup | 16x16 Speedup | 32x32 Speedup |
| --- | --- | --- | --: | --: | --: | --: | --: |
| Eigen | `a += b` | Clang | 1.02 | 1.04 | 1.01 | 1.00 | 3.74 |
| Eigen | `a += b` | GCC | 1.01 | 1.03 | 1.00 | 1.00 | 1.00 |
| Eigen | `a -= b` | Clang | 1.01 | 0.99 | 1.00 | 1.00 | 3.61 |
| Eigen | `a -= b` | GCC | 1.00 | 1.01 | 1.00 | 1.00 | 1.00 |
| Eigen | `a *= scalar` | Clang | 0.99 | 1.01 | 0.99 | 1.00 | 1.00 |
| Eigen | `a *= scalar` | GCC | 1.01 | 1.00 | 1.00 | 1.09 | 1.00 |
| Eigen | `a *= b` | Clang | 1.00 | 1.00 | 1.00 | 1.01 | 1.00 |
| Eigen | `a *= b` | GCC | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| Eigen | `p -= k * h` | Clang | 1.00 | 0.99 | 3.79 | 1.49 | 1.43 |
| Eigen | `p -= k * h` | GCC | 1.00 | 1.01 | 1.30 | 1.54 | 1.47 |
| Armadillo | `a += b` | Clang | 1.00 | 1.46 | 0.81 | 0.80 | 0.98 |
| Armadillo | `a += b` | GCC | 1.02 | 1.19 | 0.92 | 0.89 | 0.88 |
| Armadillo | `a -= b` | Clang | 1.01 | 1.42 | 0.81 | 0.78 | 0.98 |
| Armadillo | `a -= b` | GCC | 0.99 | 1.22 | 1.28 | 0.89 | 0.87 |
| Armadillo | `a *= scalar` | Clang | 1.00 | 0.99 | 0.67 | 0.61 | 0.97 |
| Armadillo | `a *= scalar` | GCC | 1.00 | 1.20 | 0.92 | 0.90 | 0.85 |
| Armadillo | `a *= b` | Clang | 0.95 | 0.90 | 0.79 | 0.86 | 0.90 |
| Armadillo | `a *= b` | GCC | 0.99 | 1.00 | 0.60 | 0.88 | 1.16 |
| Armadillo | `p -= k * h` | Clang | 1.81 | 1.61 | 1.57 | 1.63 | 1.16 |
| Armadillo | `p -= k * h` | GCC | 2.29 | 1.65 | 1.57 | 1.69 | 1.36 |
| SparseLinearAlgebra | `a += b` | Clang | 1.03 | 0.64 | 1.33 | 1.76 | 1.80 |
| SparseLinearAlgebra | `a += b` | GCC | 1.02 | 0.80 | 3.65 | 1.92 | 1.85 |
| SparseLinearAlgebra | `a -= b` | Clang | 1.01 | 0.63 | 1.30 | 1.74 | 1.80 |
| SparseLinearAlgebra | `a -= b` | GCC | 1.01 | 0.73 | 3.59 | 1.89 | 1.82 |
| SparseLinearAlgebra | `a *= scalar` | Clang | 1.00 | 1.01 | 1.62 | 2.49 | 2.23 |
| SparseLinearAlgebra | `a *= scalar` | GCC | 1.01 | 1.00 | 3.74 | 1.79 | 1.79 |
| SparseLinearAlgebra | `a *= b` | Clang | 0.99 | 1.00 | 1.06 | 1.16 | 0.90 |
| SparseLinearAlgebra | `a *= b` | GCC | 0.98 | 0.71 | 1.14 | 5.14 | 1.12 |
| SparseLinearAlgebra | `p -= k * h` | Clang | 1.00 | 1.04 | 1.07 | 1.24 | 1.26 |
| SparseLinearAlgebra | `p -= k * h` | GCC | 0.99 | 0.99 | 2.14 | 1.55 | 1.34 |

Intel Core Ultra 9 275HX, x86-64, WSL2, pinned to one processor, Release, the fastest of ten runs. Clang 21 with libc++, GCC 15 with libstdc++.

The stack of the correction of a 24x24 `float` covariance, in bytes, Cortex-M7, Arm GCC 14.2 `-O2`:

| Backend | Assignment, `p = p - k * h` | Compound Assignment, `p -= k * h` |
| --- | --: | --: |
| Eigen | 2360 | 2408 |
| freestanding | 5824 | 2320 |

The product is still evaluated into a temporary of the size of `p`. With Eigen, `p.data().noalias() -= k.data() * h.data()` avoids it, without the type safety.
