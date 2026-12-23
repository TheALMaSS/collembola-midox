# Publishing and release

## GitHub Pages (set up 2026-12-23)

- Repository: https://github.com/TheALMaSS/collembola-midox, branch `main`.
- Settings -> Pages -> Source = "GitHub Actions". The workflow `.github/workflows/deploy-docs.yml` installs Doxygen
  1.18.0 and Graphviz, runs `run_doxygen.sh` (source-reference check, generation, index-link repair, local-link check;
  it fails on any broken link) and deploys `doxygen_output/html` to https://thealmass.github.io/collembola-midox/.
  The generated HTML is not kept in git.

## Before the Zenodo release

1. Resolve the remaining ⟨CHECK⟩ markers of the paper (affiliation, citation of the MIDox editorial,
   acknowledgements and funding).
2. If the documented ALMaSS commit changes from `01d367652`, re-copy `src/` (and rebuild
   `src/Landscape/SoilWater_excerpts.cpp`), regenerate Appendix A with `tools/make_parameter_appendix.py`, and update
   `src/SOURCE_COMMIT.txt`, Appendix C and the paper.

## Zenodo release

1. Log in to Zenodo with GitHub and switch on the repository under GitHub settings in Zenodo.
2. Create the GitHub release `v1.0.0`. Zenodo archives it with the metadata in `.zenodo.json` and issues the DOI.
3. Add the DOI and release date to `CITATION.cff` (`doi:`, `date-released:`), README.md and the paper's Data
   availability section; render the Word version; cite the DOI in the companion paper.
