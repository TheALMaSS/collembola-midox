# ALMaSS *Folsomia candida* (Collembola) model and soil-water balance: MIDox

This repository documents the C++ implementation of the cohort-based ALMaSS population model of the springtail
*Folsomia candida* and of the daily soil-water balance that drives it, in the version calibrated and tested in the
companion paper. It is an implementation record, not a stand-alone ALMaSS program.

- **Online documentation:** https://thealmass.github.io/collembola-midox/
- **Documented source:** public ALMaSS 1.0, https://github.com/TheALMaSS/ALMaSS_pub, commit `01d367652`
  (`src/SOURCE_COMMIT.txt`)
- **Paper:** the MIDox paper in `manuscript/` is a draft in preparation for *Agricultural and Environmental Modelling*
- **Archive:** a Zenodo DOI is added with the first release

Contents:

- `src/`: the Collembola source, the sub-population framework it derives from, the soil-water headers and verbatim
  excerpts of the landscape's soil-water code (`src/Landscape/SoilWater_excerpts.cpp`, documentation only); the
  ALMaSS commit is in `src/SOURCE_COMMIT.txt`;
- `manuscript/`: the MIDox paper (Markdown source, Word version, bibliography, figure);
- `supplement/`: Appendix A (parameter table generated from the source), B (dependencies), C (compilation),
  D (inputs), E (outputs) and F (departures from the Formal Model);
- `docs/` (Doxygen front page and stylesheet), `figures/` (diagram source), `tools/` (generators and checks),
  `evidence/` (checks of the documented build).

The Formal Model is Xie et al. (2026), <https://doi.org/10.3897/aem.8.184962>.

## Building the documentation

Doxygen and Graphviz are needed (tested with Doxygen 1.18.0 and Graphviz 14.1.2). Run `./run_doxygen.sh`; it checks
the hand-written references, generates `doxygen_output/html/` and checks all local links. Open
`doxygen_output/html/index.html`.

## Regenerating Appendix A

```
python3 tools/make_parameter_appendix.py <ALMaSS source root> <collembola_parameters.csv>
```

## Rendering the paper

```
cd manuscript
pandoc Collembola_MIDox_Manuscript.md --citeproc --bibliography refs.bib -o Collembola_MIDox_Manuscript.docx
```

## Publishing

On every push to `main`, the workflow `.github/workflows/deploy-docs.yml` builds the documentation with Doxygen
1.18.0, runs the checks in `run_doxygen.sh` and publishes the HTML to GitHub Pages. Release steps: `DEPLOY.md`.

## Licence

BSD 3-Clause, as the ALMaSS source. See `LICENSE`.
