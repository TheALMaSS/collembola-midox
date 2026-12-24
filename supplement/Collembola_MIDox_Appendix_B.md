# Appendix B: software dependencies {#appendix_b}

**Implementation documentation of the ALMaSS *Folsomia candida* (Collembola) model and its soil-water balance**

| Item | Requirement | Notes |
|:---|:---|:---|
| Language | C++17 | `set(CMAKE_CXX_STANDARD 17)` in `CMakeLists.txt` |
| Compiler | any C++17 compiler with OpenMP | tested: GCC 15.2.0 (conda-forge) on Linux |
| Build system | CMake ≥ 3.10 | tested: CMake 4.3.2 |
| Parallelism | OpenMP | optional at build time; without it the model runs on one thread |
| Compression | zlib | optional; reads gzip-compressed landscape rasters (`.lsb.gz`) |
| Bundled libraries | Eigen 3 (`lib/Eigen`), nlohmann/json (`lib/nlohmann`) | shipped with ALMaSS; no installation needed |
| Graphical interface | Dear ImGui with SDL2 and OpenGL (`lib/imgui`, `lib/implot`) | optional; skipped when OpenGL is not found (as on the cluster used here); not needed for the command-line runs |
| Documentation | Doxygen ≥ 1.9, Graphviz | tested: Doxygen 1.18.0, Graphviz 14.1.2 (conda-forge) |
| Operating system | Linux | the runs of the companion paper used the GenomeDK cluster (Aarhus University) |

The optional sewage-sludge exposure module (`-D__SEWAGE_SLUDGE`) is not part of the documented build.
