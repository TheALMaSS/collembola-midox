# Appendix D: input files {#appendix_d}

**Implementation documentation of the ALMaSS *Folsomia candida* (Collembola) model and its soil-water balance**

All input files are named in the run configuration. The Danish inputs of the companion paper (landscape version
2026.02) are kept with the ALMaSS input data, not with the model source.

| Configuration key | Example (companion paper) | Content |
|:---|:---|:---|
| (run configuration) | `TIALMaSSConfig.cfg` | species, years, seed, input files and any parameter overrides; the last occurrence of a key wins |
| `MAP_MAP_FILE` | `DK_ID300.lsb.gz` | 1 m raster of polygon numbers (gzip-compressed binary) |
| `MAP_POLY_FILE` | `DK_ID300_polyref.txt` | one line per polygon: element type, polygon number, area, farm, unsprayed-margin reference, soil type (15 classes), openness, centroid, elevation, slope, aspect, flower curve; the first line gives latitude and longitude |
| `MAP_FARMREF_FILE` | `DK_ID300_farmref.txt` | farm number and farm type |
| `MAP_ELEVATION_FILE`, `MAP_SLOPE_FILE`, `MAP_ASPECT_FILE` | `.lse`, `.lss`, `.lsa` | 10 m rasters of elevation (m), slope (degrees) and aspect; slope sets the runoff fraction, elevation the downhill routing |
| `MAP_WEATHER_FILE` | `DK_ID300_era5.pre` | hourly weather: year, month, day, hour, mean air temperature (°C), wind speed and direction, precipitation (mm), soil temperature of the 0–7 cm layer (°C), snow depth, relative humidity, global radiation, soil water of the 0–7 cm layer, and the second soil layer; ERA5-Land for the grid cell over the landscape |
| `MAP_CROPCURVES_FILE` | `DK/growth/…pre` | leaf area index and green biomass curves of the crops and other vegetation |
| `ROT_FILES_DIR` and the crop management plans | `DK/rotations`, `DK/json` | crop rotations of the farm types and crop management plans (sowing, cultivation, fertilisation, spraying, harvest) |
| `SWRC_PARAMS` (in the source; may be overridden) | 15 × 4 values | van Genuchten parameters of each soil class |

The Collembola model reads no input file of its own; every Collembola parameter is a configuration key (Appendix A).
The soil-water balance needs the hourly weather file with global radiation (Makkink reference evapotranspiration) and
the elevation and slope rasters.
