# Appendix E: output files {#appendix_e}

**Implementation documentation of the ALMaSS *Folsomia candida* (Collembola) model and its soil-water balance**

| File (configuration key) | Written | Content |
|:---|:---|:---|
| Population probe (`SUBPOPU_BASE_OUTPUT_FILENAME`; `CollembolaPopu.txt` in the companion paper) | one line per day | `Day` (days since the population started, from 1), `TotalEgg`, `TotalJuvenile`, `TotalAdult` (landscape totals), `FieldEgg`, `FieldJuvenile`, `FieldAdult` (totals on arable field cells), `Daylength`, `Temperature` |
| Dispersal log (`COLLEMBOLA_DISPERSAL_LOG_FILE`, default `CollembolaDispersal.txt`; empty = off) | one line per day | `Day` (the landscape's global day), `CellsCrowding`, `CellsFood`, `CellsBoth` (cells triggered by crowding, by food shortage, by both), `AdultsMoved`, and the density of juveniles and adults (m⁻²) in field cells at 1, 2, 3–5, 6–10 and more than 10 cells from the nearest non-field soil habitat |
| Soil-water fluxes (`SOIL_WATER_DAILY_OUTPUT_FILE`; off by default) | one line per day | landscape means of the surface and root stores and of rain, evaporation, transpiration, drainage, runoff and transfer between the stores |
| Soil water by element type (`SOIL_WATER_TYPE_OUTPUT_FILE`; off) | one line per day and element type | number of cells, mean surface potential (MPa) and the shares of cells above 0.56 and 1.5 MPa, read at the cell centre as the animals read it |
| Mean soil-water maps (`SOIL_WATER_MEAN_MAP_FILE`, `SOIL_WATER_HIDDEN_MEAN_MAP_FILE`; off) | at the end of the run | mean surface water content of each 10 m cell from day 90 on, in the population years or in the hidden year |
| Normal-density table (`COLLEMBOLA_NREF_OUTPUT_FILE`; off) | once a year | daily density of juveniles and adults by element type, for the predator food link of the sewage-sludge study |
| Test-rectangle log (`COLLEMBOLA_TEST_RECT_LOG_FILE`; off) | one line per day | density in the field and other soil-habitat cells of a test rectangle (companion-paper test runs) |

Densities per m² are counts divided by the area of the cells they refer to; the probe file holds counts, so the field
density is `(FieldJuvenile + FieldAdult)` divided by the field area of the landscape.
