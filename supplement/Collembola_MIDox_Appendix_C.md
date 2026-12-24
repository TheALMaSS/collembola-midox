# Appendix C: compilation {#appendix_c}

**Implementation documentation of the ALMaSS *Folsomia candida* (Collembola) model and its soil-water balance**

## C.1 Source

The documented source is commit `01d367652` of the public ALMaSS 1.0 source, https://github.com/TheALMaSS/ALMaSS_pub
(file `src/SOURCE_COMMIT.txt` of this release). The model code
is in `Collembola/`, the sub-population framework in `SubPopulation/`, and the soil-water balance in
`Landscape/SoilWaterBalance.h`, `Landscape/SoilWaterRouting.h`, `Landscape/SoilWaterPotential.h` and
`Landscape/Landscape.cpp`.

## C.2 Build (Linux)

```
git clone https://github.com/TheALMaSS/ALMaSS_pub.git ALMaSS
cd ALMaSS && git checkout 01d367652
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target almass_cmd -j 8
```

CMake reports whether OpenMP and zlib were found. The command-line program is `build/almass_cmd`. The documented build
is compiled without `__SEWAGE_SLUDGE`.

## C.3 Running

`almass_cmd` reads the run configuration `TIALMaSSConfig.cfg` and the files it names from the run folder. The species
is selected with `SIMULATION_SPECIES (int) = 17` (Collembola); the number of years with `SIMULATION_YEARS_TO_RUN` and
the seed with `G_FIXEDRANDOMSEED`. The number of threads follows `OMP_NUM_THREADS`. A key set in the configuration
overrides its default in the source, and the last occurrence of a key wins.

## C.4 Documentation

```
./run_doxygen.sh
```

generates `doxygen_output/html/` from `Doxyfile` and checks the local links (`tools/check_doxygen_source_links.py`).

## C.5 Other platforms

The code base also builds with Microsoft Visual C++ and with Clang on macOS (libc++); these builds were not used for
the documented runs. ⟨CHECK: state only if verified for this commit⟩
