#!/usr/bin/env python3
"""Source-verified parameter appendix (Appendix A) of the Collembola MIDox.

Reads every configuration declaration (Cfg*) in the model source of the documented version, joins it with the
parameter inventory (ALMaSS_all/Collembola/calibration/collembola_parameters.csv) and the Formal Model comparator,
and writes supplement/Collembola_MIDox_Appendix_A.md and evidence/parameter_ledger.csv.

    python3 tools/make_parameter_appendix.py SOURCE_ROOT INVENTORY_CSV

SOURCE_ROOT is the ALMaSS checkout of the documented commit (see src/SOURCE_COMMIT.txt).

Parameter classes follow the companion paper (Duan, in preparation): M = laboratory value (fits of the Formal
Model, laboratory refits, or derived from them); B = no laboratory fit (calibrated, set from the literature, or
fixed at its default); plus fixed habitat contrasts, structural switches, numerical settings, test-only and output
keys. The inventory supplies class, prior and literature source; the code supplies the default.
"""
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / "ALMaSS_all_v1"
INV = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT.parent / "ALMaSS_all/Collembola/calibration/collembola_parameters.csv"

FILES = ["Collembola/Collembola_Population_Manager.cpp", "SubPopulation/SubPopulation.cpp",
         "SubPopulation/SubPopulation_Population_Manager.cpp", "Landscape/Landscape.cpp", "Landscape/Elements.cpp"]
LANDSCAPE_KEYS = re.compile(r"^(SOIL_WATER_|SWRC_PARAMS$|ET0?_|ET_)")
DECL = re.compile(r'(?:static\s+)?Cfg(Float|Int|Bool|Str|Array_Double)\s+(\w+)\s*[({]\s*"([A-Z0-9_]+)"\s*,'
                  r'\s*CFG_CUSTOM\s*,\s*(.*?)[)}]\s*;', re.S)

# Formal Model (Xie et al. 2026) values where the implementation differs; "=" otherwise for formal-model keys.
FORMAL = {
    "COLLEMBOLA_EGG_SOIL_WATER_MORTALITY_FIRST_PARA": "0.044",
    "COLLEMBOLA_EGG_SOIL_WATER_MORTALITY_SECOND_PARA": "-51.3",
    "COLLEMBOLA_EGG_SOIL_WATER_MORTALITY_THIRD_PARA": "1.34",
    "COLLEMBOLA_ADULT_MAX_SOIL_WATER_POTENTIAL": "0.096",
    "COLLEMBOLA_EGG_MAX_LAID_NUMBER_DAILY_SOIL_WATER": "5.59 (Eq. 15 plateau)",
    "COLLEMBOLA_EGG_LAID_FLOOD_EC50": "— (Eq. 15 three-phase form)",
    "COLLEMBOLA_EGG_LAID_FLOOD_LOG_SLOPE": "— (Eq. 15 three-phase form)",
    "COLLEMBOLA_EGG_LAID_DROUGHT_EC50": "— (Eq. 15 three-phase form)",
    "COLLEMBOLA_EGG_LAID_DROUGHT_LOG_SLOPE": "— (Eq. 15 three-phase form)",
    "COLLEMBOLA_DISPERSAL_CAPACITY_FRACTION": "fixed 10⁵ m⁻²",
    "COLLEMBOLA_EGG_PREDATION_RATE": "to be calibrated",
    "COLLEMBOLA_JUVENILE_PREDATION_RATE": "to be calibrated",
    "COLLEMBOLA_ADULT_PREDATION_RATE": "to be calibrated",
    "COLLEMBOLA_JUVENILE_SOIL_WATER_CURVE": "egg curve (0)",
    "COLLEMBOLA_ADULT_DISPERSAL_FRACTION": "not specified",
    "COLLEMBOLA_DISPERSAL_MERGE_TOLERANCE": "— (no cohort merge)",
    "SOIL_WATER_MODE": "ERA5-Land redistributed (mode 1)",
    "COLLEMBOLA_SOIL_TEMPERATURE": "= (soil temperature)",
}
# Class-B keys: the 10 history-matched ones of the companion paper, the one set from the literature; the rest are
# fixed at their defaults.
CALIBRATED = {"COLLEMBOLA_FOOD_CEREAL_FACTOR", "COLLEMBOLA_DROUGHT_REFUGE_FRACTION",
              "COLLEMBOLA_COMPETITION_CAPACITY", "COLLEMBOLA_JUVENILE_PREDATION_RATE", "COLLEMBOLA_COMPETITION_STRENGTH",
              "COLLEMBOLA_ADULT_PREDATION_RATE", "COLLEMBOLA_EGG_PREDATION_RATE",
              "COLLEMBOLA_FOOD_CULTIVATION_MIN_FRACTION", "COLLEMBOLA_FOOD_CULTIVATION_RECOVERY_DAYS",
              "COLLEMBOLA_FOOD_ROOT_BONUS"}
LITERATURE_SET = {"COLLEMBOLA_ADULT_DISPERSAL_FRACTION"}
# Keys not in the inventory: their class here.
EXTRA_CLASS = {"COLLEMBOLA_SOIL_TEMPERATURE": "Structural switch",
               "COLLEMBOLA_INSECTICIDE_MORTALITY": "Sensitivity setting (off)",
               "COLLEMBOLA_DISPERSAL_LOG_FILE": "Output", "COLLEMBOLA_NREF_OUTPUT_FILE": "Output",
               "COLLEMBOLA_NREF_FIRSTYEAR": "Output"}
TEST_ONLY = r"COLLEMBOLA_(TEST_|FOOD_CEREAL_CEILING)"
# Literature sources and roles written out here where the inventory points to internal working files.
SOURCE_OVERRIDE = {
    "COLLEMBOLA_SOIL_TEMPERATURE": "Formal Model: soil temperature of the 0-7 cm layer (Xie et al. 2026)",
    "COLLEMBOLA_DISPERSAL_CAPACITY_FRACTION": "model design (carrying capacity of the cell; Formal Model uses a fixed 10⁵ m⁻²)",
    "COLLEMBOLA_DISPERSAL_MERGE_TOLERANCE": "model design (numerical)",
    "COLLEMBOLA_ADULT_DISPERSAL_FRACTION": "Bengtsson et al. 1994, 2002; Nilsson & Bengtsson 2004; Johnson & Wellington 1983",
    "COLLEMBOLA_FOOD_AVAILABILITY_WOODLAND": "fixed contrast, anchored at 1 (litter and fungal biomass under woodland)",
    "COLLEMBOLA_FOOD_AVAILABILITY_GRASSLAND": "fixed contrast; Mittmannsgruber et al. 2025; Joimel et al. 2021",
    "COLLEMBOLA_FOOD_AVAILABILITY_FIELD": "fixed contrast",
    "COLLEMBOLA_FOOD_AVAILABILITY_VERGE": "fixed contrast",
    "COLLEMBOLA_COMPETITION_CAPACITY": "calibrated; compare Noel et al. 2006; Potapov et al. 2023",
    "COLLEMBOLA_COMPETITION_STRENGTH": "calibrated",
    "COLLEMBOLA_SLUDGE_SLOPE": "placeholder; sewage-sludge build only",
    "COLLEMBOLA_EGG_MAX_LAID_NUMBER_DAILY_SOIL_WATER": "Wang et al. 2022 (refit)",
    "COLLEMBOLA_EGG_LAID_FLOOD_EC50": "Wang et al. 2022 (refit; places the peak at the wettest treatment)",
    "COLLEMBOLA_EGG_LAID_DROUGHT_EC50": "Wang et al. 2022 (refit)",
    "COLLEMBOLA_EGG_LAID_DROUGHT_LOG_SLOPE": "Wang et al. 2022 (refit)",
    "COLLEMBOLA_INSECTICIDE_MORTALITY": "Frampton & van den Brink 2007 (organophosphate worst case 0.5)",
}
ROLE_OVERRIDE = {
    "COLLEMBOLA_SOIL_TEMPERATURE": "temperature driver of development, reproduction, mortality and the food score: true = soil (0-7 cm), false = air",
    "COLLEMBOLA_EGG_MAX_LAID_NUMBER_DAILY_SOIL_WATER": "scale of the two-shoulder laying curve (peak 5.47 eggs adult⁻¹ day⁻¹ at 1.6 kPa)",
    "COLLEMBOLA_INSECTICIDE_MORTALITY": "fraction of juveniles and adults killed on an insecticide spray day",
    "COLLEMBOLA_DISPERSAL_LOG_FILE": "daily dispersal log",
}
NEW = {"COLLEMBOLA_FOOD_AVAILABILITY_", "COLLEMBOLA_FOOD_CULTIVATION_", "COLLEMBOLA_FOOD_SHALLOW_",
       "COLLEMBOLA_FOOD_RESIDUE_", "COLLEMBOLA_FOOD_ROOT_", "COLLEMBOLA_FOOD_FIELD_MAX", "COLLEMBOLA_COMPETITION_",
       "COLLEMBOLA_SLUDGE_", "COLLEMBOLA_GRID_", "SUBPOPU_", "SOIL_WATER_", "SWRC_", "ET",
       "COLLEMBOLA_FOOD_CEREAL_", "COLLEMBOLA_DROUGHT_REFUGE_", "COLLEMBOLA_INSECTICIDE_", "COLLEMBOLA_TEST_",
       "COLLEMBOLA_NREF_", "COLLEMBOLA_DISPERSAL_"}

# Implementation status. Active unless listed. Filled from the code paths (see the MIDox narrative, Section 4).
DISPERSAL_STATUS = "Active"
STATUS = {
    "COLLEMBOLA_JUVENILE_SOIL_WATER_MORTALITY_FIRST_PARA": ("No effect", "Declared but not read: juvenile drought mortality is zero up to the dry edge (SECOND_PARA)."),
    "COLLEMBOLA_DISPERSAL_CAPACITY_FRACTION": (DISPERSAL_STATUS, "Crowding trigger for emigration (Section 4.6)."),
    "COLLEMBOLA_FOOD_SCORE_DISPERSAL_THRESHOLD": (DISPERSAL_STATUS, "Food-shortage trigger for emigration (Section 4.6)."),
    "COLLEMBOLA_ADULT_DISPERSAL_FRACTION": (DISPERSAL_STATUS, "Daily fraction of a triggered cell's adults that leave; matched to measured spread on the 10 m grid (Section 4.6)."),
    "COLLEMBOLA_DISPERSAL_MERGE_TOLERANCE": ("Active", "Adult cohorts closer than this in development progress are merged after arrivals (Section 4.6)."),
    "COLLEMBOLA_DISPERSAL_LOG_FILE": ("Output", "Daily dispersal log; empty string switches it off (Section 4.6)."),
    "COLLEMBOLA_NREF_OUTPUT_FILE": ("Output", "Normal-density table for the predator food link of the sewage-sludge study; empty = off."),
    "COLLEMBOLA_NREF_FIRSTYEAR": ("Output", "First year written to the normal-density table."),
    "COLLEMBOLA_INSECTICIDE_MORTALITY": ("Conditional", "0 = off (default); kill fraction of juveniles and adults on an insecticide spray day, for sensitivity runs."),
    "COLLEMBOLA_DROUGHT_REFUGE_CAP": ("Active", "Used because the refuge fraction is above 0."),
    "SUBPOPU_NUM_WIND_DIRECTIONS": ("No effect", "Wind-borne movement (aphids); Collembola have no flying stage."),
    "SUBPOPU_LOCAL_MOVE_KERNEL_SIZE": ("No effect", "Base-class local movement; Collembola override doMovement()."),
    "SUBPOPU_DENSITY_THRESHOLD": ("No effect", "Not used by the Collembola classes."),
    "SUBPOPU_MIN_POPULATION_THRESHOLD": ("No effect", "Not used by the Collembola classes."),
    "SUBPOPU_BASE_OUTPUT_USED": ("Output", "Writes the sub-population base probe file."),
    "SUBPOPU_BASE_OUTPUT_FILENAME": ("Output", ""),
    "SOIL_WATER_DAILY_OUTPUT_FILE": ("Output", "Optional daily soil-water flux diagnostics."),
    "SOIL_WATER_MEAN_MAP_FILE": ("Output", ""),
    "SOIL_WATER_HIDDEN_MEAN_MAP_FILE": ("Output", ""),
    "SOIL_WATER_PERFORMANCE_FILE": ("Output", ""),
    "SOIL_WATER_STATE_CHECK_FILE": ("Output", ""),
    "SOIL_WATER_POTENTIAL_ALGEBRAIC": ("Conditional", "false = exact van Genuchten inversion (default)."),
    "SOIL_WATER_BUCKET_THETA_MIN": ("Conditional", "Used only when SOIL_WATER_SOIL_SPECIFIC is false."),
    "SOIL_WATER_BUCKET_THETA_FC": ("Conditional", "Used only when SOIL_WATER_SOIL_SPECIFIC is false."),
    "SOIL_WATER_BUCKET_THETA_SAT": ("Conditional", "Used only when SOIL_WATER_SOIL_SPECIFIC is false."),
    "ET0_LOW": ("Conditional", "ET0_METHOD 0 only (default 1, Makkink)."),
    "ET0_MID": ("Conditional", "ET0_METHOD 0 only."),
    "ET0_HIGH": ("Conditional", "ET0_METHOD 0 only."),
    "ET_TEMP_LOW": ("Conditional", "ET0_METHOD 0 only."),
    "ET_TEMP_HIGH": ("Conditional", "ET0_METHOD 0 only."),
}
FOOD_SCORE = "COLLEMBOLA_FOOD_TEMPERATURE_RESPONSE_|COLLEMBOLA_FOOD_SOIL_MOISTURE_RESPONSE_"

GROUPS = [
    ("A1. Grid, life stages and temperature driver", r"COLLEMBOLA_(GRID_|LIFE_STAGE|SOIL_TEMPERATURE)"),
    ("A2. Development against temperature (Formal Model Table 1)", r"COLLEMBOLA_\w+_(MAX_DEVELOPMENT_RATE|\w*DEVELOPMENT_TEMPERATURE)$"),
    ("A3. Development against soil water (Formal Model Eqs. 8-9; adult drought quiescence)", r"COLLEMBOLA_\w+(SOIL_WATER_POTENTIAL|DEVELOPMENT_\w+_SOIL_WATER|OPTIMUM_DEVELOPMENT_RATE_SOIL_WATER)$"),
    ("A4. Reproduction (Formal Model Table 2, Eq. 14; Eq. 15 replaced)", r"COLLEMBOLA_EGG_(MAX_LAID|MIN_LAID|OPTIMUM_LAID|LAID_)"),
    ("A5. Mortality against temperature (Formal Model Table 3)", r"COLLEMBOLA_\w+_TEMPERATURE_MORTALITY_"),
    ("A6. Mortality against soil water and the drought refuge (Formal Model Table 4, refit egg curve)", r"COLLEMBOLA_(\w+_SOIL_WATER_(MORTALITY_|CURVE)|DROUGHT_REFUGE_)"),
    ("A7. Predation, competition and insecticide", r"COLLEMBOLA_(\w+_PREDATION_RATE|COMPETITION_|INSECTICIDE_)"),
    ("A8. Food availability (habitat, farm management, cereal factor)", r"COLLEMBOLA_FOOD_(AVAILABILITY|CULTIVATION|SHALLOW|RESIDUE|ROOT|FIELD|CEREAL_FACTOR)"),
    ("A9. Food score and dispersal", r"COLLEMBOLA_(FOOD_(TEMPERATURE|SOIL_MOISTURE)_RESPONSE|FOOD_SCORE_DISPERSAL|ADULT_DISPERSAL|DISPERSAL_(CAPACITY|MERGE|LOG))"),
    ("A10. Sub-population framework (shared with the aphid models)", r"SUBPOPU_"),
    ("A11. Soil water and evapotranspiration (landscape)", r"^(SOIL_WATER_|SWRC_|ET0?_|ET_)"),
    ("A12. Sewage sludge exposure (compiled only with __SEWAGE_SLUDGE; not part of the documented build)", r"COLLEMBOLA_SLUDGE_"),
    ("A13. Output for the predator food link", r"COLLEMBOLA_NREF_"),
    ("A14. Test-only settings of the companion paper (off by default)", r"COLLEMBOLA_(TEST_|FOOD_CEREAL_CEILING)"),
]


def declarations():
    out = []
    for f in FILES:
        text = (SRC / f).read_text(encoding="utf-8", errors="replace")
        for m in DECL.finditer(text):
            key = m.group(3)
            if f.startswith("Landscape") and not LANDSCAPE_KEYS.match(key):
                continue
            line = text[:m.start()].count("\n") + 1
            default = re.sub(r"\s+", " ", m.group(4)).strip()
            if m.group(1) == "Array_Double":
                default = "array (" + default.split(",")[0] + " values)"
            if m.group(1) in ("Int", "Float") and default.count(",") == 2:      # declared with min/max
                default = default.split(",")[0].strip()
            default = default.rstrip("f") if re.fullmatch(r"-?[\d.e+-]+f", default) else default
            out.append(dict(type=m.group(1), symbol=m.group(2), key=key, default=default,
                            loc=f"{f.split('/')[-1]}:{line}", file=f))
    return out


def main():
    inv = {r["ini_key"]: r for r in csv.DictReader(open(INV, newline="", encoding="utf-8"))}
    decl = declarations()
    keys = [d["key"] for d in decl]
    assert len(keys) == len(set(keys)), "duplicate keys"
    rows = []
    for d in decl:
        r = inv.get(d["key"], {})
        k = d["key"]
        status, note = STATUS.get(k, ("Active", ""))
        if re.match(FOOD_SCORE, k):
            status, note = (DISPERSAL_STATUS, "Food score feeds only the food-shortage dispersal trigger.")
        if re.match(TEST_ONLY, k):
            status, note = ("Test only", "Off by default; changes nothing when off (companion-paper test runs).")
        if k.startswith("COLLEMBOLA_SLUDGE_"):
            status, note = ("Conditional", "Sewage-sludge build only.")
        if k in FORMAL:
            fm = FORMAL[k]
        elif r.get("source", "").lower().startswith("formal model"):
            fm = "="
        elif re.match(r"^(SUBPOPU_|ET0?_|ET_|SWRC_|SOIL_WATER_)", k):
            fm = "— (framework)"
        elif any(k.startswith(p) for p in NEW):
            fm = "— (new)"
        else:
            fm = "—"
        prior = f"{r['prior_min']}–{r['prior_max']}" if r.get("prior_min") not in (None, "", "NA") else "—"
        ic = r.get("class", "")
        src = r.get("source", "").lower()
        sludge = k.startswith("COLLEMBOLA_SLUDGE_")
        if sludge:
            cls = "Sludge build"
        elif k == "COLLEMBOLA_DROUGHT_REFUGE_CAP":
            cls = "Fixed"
        elif ic == "A":
            cls = ("M: Formal Model" if src.startswith("formal model") else
                   "M: derived" if src.startswith("derived") else "M: laboratory refit")
        elif ic == "B":
            cls = ("B: calibrated" if k in CALIBRATED else "B: set from literature" if k in LITERATURE_SET
                   else "B: fixed at default")
        elif re.match(TEST_ONLY, k):
            cls = "Test only"
        else:
            cls = {"A2": "Fixed", "C": "Structural switch", "S": "Setting", "UNREAD": "Not read",
                   "X": "Out of scope"}.get(ic, EXTRA_CLASS.get(k, "Framework"))
        # The inventory's default column holds pre-calibration values; the code default is the authority.
        rows.append(dict(d, inventory_class=cls, formal=fm, prior=prior,
                         source=SOURCE_OVERRIDE.get(k, r.get("source", "")),
                         role=ROLE_OVERRIDE.get(k, r.get("role", "") or ""), status=status, status_note=note))
    # ledger
    (ROOT / "evidence").mkdir(exist_ok=True)
    with open(ROOT / "evidence/parameter_ledger.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    # markdown
    from collections import Counter
    st = Counter(r["status"] for r in rows)
    diff = [r for r in rows if r["formal"] not in ("=", "—", "— (new)", "— (framework)")]
    new = [r for r in rows if r["formal"] == "— (new)"]
    col = [r for r in rows if r["key"].startswith("COLLEMBOLA_") and r["status"] == "Active"]
    cc = Counter(r["inventory_class"] for r in col)
    md = [ "# Appendix A: source-verified parameter table", "",
           "**MIDox implementation of the ALMaSS *Folsomia candida* (Collembola) model**", "",
           "## A.0 Scope and authority", "",
           "This appendix lists every configuration declaration that the documented build reads for the Collembola "
           "model: the Collembola keys, the sub-population framework keys, and the landscape keys of the soil-water "
           "balance and evapotranspiration. The compiled declaration defaults are the documented baseline; a key set "
           "in a run configuration overrides its default, and the last occurrence of a key wins. The defaults are the "
           "final values of the calibration reported in the companion paper. Generated by "
           "`tools/make_parameter_appendix.py` from the source; `evidence/parameter_ledger.csv` holds the same rows.", "",
           "## A.0.1 Reconciliation summary", "",
           "| Check | Result |", "|:---|---:|",
           f"| Configuration declarations | {len(rows)} |",
           f"| Active | {st.get('Active', 0)} |",
           f"| Conditional (another setting or build decides) | {st.get('Conditional', 0)} |",
           f"| No effect on current behaviour | {st.get('No effect', 0)} |",
           f"| Output only | {st.get('Output', 0)} |",
           f"| Differ from the Formal Model | {len(diff)} |",
           f"| New relative to the Formal Model | {len(new)} |",
           f"| Framework (sub-population, soil water, evapotranspiration) | {sum(r['formal'] == '— (framework)' for r in rows)} |",
           f"| Test-only keys (off by default) | {st.get('Test only', 0)} |", "",
           "Active Collembola keys by class: " + "; ".join(f"{k} {v}" for k, v in sorted(cc.items())) + ".", "",
           "*Class*: **M** = laboratory value (a fit of the Formal Model, a refit to other laboratory data, or derived "
           "from them); **B** = no laboratory fit (calibrated, set from the literature, or fixed at its default). "
           "Prior ranges and literature sources are those of the companion paper's parameter inventory.", "",
           "*Implementation status*: **Active** = changes behaviour in the documented build; **Conditional** = only with "
           "another setting or build option; **No effect** = cannot change behaviour through the active code; "
           "**Output** = output files only; **Test only** = an off switch used only for the test runs of the companion paper.", ""]
    used = set()
    for title, rx in GROUPS:
        grp = [r for r in rows if re.search(rx, r["key"]) and r["key"] not in used]
        if not grp:
            continue
        used.update(r["key"] for r in grp)
        md += [f"## {title}", "",
               "| Config-file key | Default | Formal Model | Prior range | Class | Status | Role and notes | Literature / basis | Source location |",
               "|:---|:---|:---|:---|:---|:---|:---|:---|:---|"]
        for r in grp:
            notes = "; ".join(x for x in (r["role"], r["status_note"]) if x).replace("|", "/")
            lit = (r["source"] or "—").replace("|", "/")
            md.append(f"| `{r['key']}` | **{r['default']}** | {r['formal']} | {r['prior']} | "
                      f"{r['inventory_class']} | {r['status']} | {notes or '—'} | {lit} | `{r['loc']}` |")
        md.append("")
    left = [r for r in rows if r["key"] not in used]
    assert not left, [r["key"] for r in left]
    (ROOT / "supplement").mkdir(exist_ok=True)
    (ROOT / "supplement/Collembola_MIDox_Appendix_A.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(len(rows), dict(st), "formal differs", len(diff), "new", len(new), "active Collembola classes", dict(cc))


if __name__ == "__main__":
    main()
