/** \file SoilWater_excerpts.cpp
 * \brief Verbatim excerpts of the soil-water and evapotranspiration code from Landscape/Landscape.cpp,
 * Landscape/Elements.cpp and Landscape/Landscape.h of ALMaSS_pub commit 01d367652c34dd04350f0ffbbdc752130cb0912b,
 * the public ALMaSS 1.0 source (https://github.com/TheALMaSS/ALMaSS_pub).
 *
 * These functions sit inside very large files that also hold unrelated landscape code. To keep the
 * documentation focused they are reproduced here unchanged, each block headed by its source file and
 * line range. This file is for documentation only and is not compiled; the full files are in the
 * ALMaSS repository at the commit above.
 */


// ===== Landscape/Landscape.cpp, lines 526-659 (ALMaSS_pub 01d367652) =====
/** \brief The flag to turn soil water potential calculations on. */
CfgBool cfg_soil_water_potential_on{"SOIL_WATER_POTENTIAL_ON", CFG_CUSTOM, true};
// 0: existing ERA5 value minus local ET; 1: ERA5 value without a second ET loss;
// 2: single-layer carried balance; 3: surface and root-zone carried balance.
static CfgInt cfg_soil_water_mode{"SOIL_WATER_MODE", CFG_CUSTOM, 3};
// Permit a sub-10 m non-water polygon coded as water only when no soil-water
// raster sample lands in it. The checks remain strict even though the accepted
// DK_ID300 resolution exception is enabled by default.
static CfgBool cfg_soil_allow_unsampled_zero{"SOIL_WATER_ALLOW_UNSAMPLED_ZERO_SOIL", CFG_CUSTOM, true};
static CfgStr cfg_soil_water_daily_output_file{"SOIL_WATER_DAILY_OUTPUT_FILE", CFG_CUSTOM, ""};
/** \brief Diagnostic: daily surface soil water by element type, read at the cell centre as the animals read it; empty = off. */
static CfgStr cfg_soil_water_type_output_file{"SOIL_WATER_TYPE_OUTPUT_FILE", CFG_CUSTOM, ""};
static CfgFloat cfg_soil_bucket_depth_m{"SOIL_WATER_BUCKET_DEPTH_M", CFG_CUSTOM, 0.07};
static CfgFloat cfg_soil_bucket_theta_min{"SOIL_WATER_BUCKET_THETA_MIN", CFG_CUSTOM, 0.06};
static CfgFloat cfg_soil_bucket_theta_fc{"SOIL_WATER_BUCKET_THETA_FC", CFG_CUSTOM, 0.28};
static CfgFloat cfg_soil_bucket_theta_sat{"SOIL_WATER_BUCKET_THETA_SAT", CFG_CUSTOM, 0.40};
static CfgFloat cfg_soil_bucket_initial_fraction{"SOIL_WATER_BUCKET_INITIAL_FRACTION", CFG_CUSTOM, 0.5};
static CfgFloat cfg_soil_bucket_drain_fraction{"SOIL_WATER_BUCKET_DRAIN_FRACTION", CFG_CUSTOM, 0.5};
static CfgFloat cfg_soil_bucket_runoff_per_slope{"SOIL_WATER_BUCKET_RUNOFF_PER_SLOPE_DEG", CFG_CUSTOM, 0.02};
static CfgFloat cfg_soil_bucket_reference_lai{"SOIL_WATER_BUCKET_REFERENCE_LAI", CFG_CUSTOM, 1.0};
// Depth of the root store below the 7 cm surface layer; an effective storage depth, not a measured
// rooting depth. Default 0.40 m. Once the root store is empty,
// crop transpiration pins the surface at the wilting point, so the depth sets when fields run dry.
// - 0.07 m emptied the profile every May-June (field surface 0.2-0.4 MPa against 0.019 MPa in ERA5-Land,
//   DK_ID300 2017-2026) and Makkink ET0 cut field LAI by about 15 %.
// - 0.28 m still ran dry 3-4 weeks early: June median 0.19 MPa against 0.019 in ERA5-Land, and a drought
//   roof on winter wheat (Meyer et al. 2021, DOK 2017, 65 % of rain excluded) collapsed by 17 May
//   (-97 % against -61 % observed).
// - 0.40 m: Meyer -78 % at 17 May (0.45 m: -24 %, a sharp switch in between), June 0.058 MPa, July as
//   ERA5-Land; spring slightly wetter than ERA5-Land at any depth >= 0.35 m.
static CfgFloat cfg_soil_bucket_root_depth_m{"SOIL_WATER_BUCKET_ROOT_DEPTH_M", CFG_CUSTOM, 0.40};
static CfgFloat cfg_soil_bucket_root_drain_fraction{"SOIL_WATER_BUCKET_ROOT_DRAIN_FRACTION", CFG_CUSTOM, 0.05};
static CfgFloat cfg_soil_bucket_surface_et_lai_extinction{"SOIL_WATER_BUCKET_SURFACE_ET_LAI_EXTINCTION", CFG_CUSTOM, 0.7};
// Fraction of locally generated runoff offered to the downhill network once.
// Water reaching a sink, raster edge or mapped water cell exits the grid.
static CfgFloat cfg_soil_runoff_route_fraction{"SOIL_WATER_RUNOFF_ROUTE_FRACTION", CFG_CUSTOM, 0.5};
// Derive the bucket's minimum, field capacity and saturation for each soil type from its own retention
// curve (SWRC_PARAMS), instead of one set for every soil; modes 2 and 3. With one set, the potential
// read through each soil's curve disagrees with the bucket: at the shared field capacity of 0.28 a
// loamy sand reads 0.0037 MPa, where its own field capacity (pF 2) is 0.209. The vegetation water
// thresholds follow the same per-soil limits.
// Default on; switched off with a notice in modes 0 and 1 and for pre-2026 landscapes.
static CfgBool cfg_soil_specific_bucket{"SOIL_WATER_SOIL_SPECIFIC", CFG_CUSTOM, true};
// pF (log10 of suction in cm) defining field capacity and the minimum water content of the bucket.
static CfgFloat cfg_soil_fc_pf{"SOIL_WATER_FC_PF", CFG_CUSTOM, 2.0};
static CfgFloat cfg_soil_min_pf{"SOIL_WATER_MIN_PF", CFG_CUSTOM, 4.2};
// pF of the lowest water content the mode-3 surface layer reaches by evaporation. Topsoil dries well
// past the wilting point (pF 4.2) that limits root uptake; with the floor at pF 4.2 the surface could
// not pass about 1.6 MPa. pF 5 is about 10 MPa. Must not be below SOIL_WATER_MIN_PF.
static CfgFloat cfg_soil_surface_min_pf{"SOIL_WATER_SURFACE_MIN_PF", CFG_CUSTOM, 5.0};
// Two-stage soil evaporation from the mode-3 surface layer (FAO-56 dual crop coefficient, Eqs. 73-74):
// full rate until the layer has lost SOIL_WATER_REW_MM below field capacity, then falling linearly to zero
// at the surface floor (SOIL_WATER_SURFACE_MIN_PF). Without it the surface evaporates at the full rate
// until it hits the floor. Requires SOIL_WATER_SOIL_SPECIFIC.
// Default on; switched off with a notice when its requirements are not met.
static CfgBool cfg_soil_stage2_evaporation{"SOIL_WATER_STAGE2_EVAPORATION", CFG_CUSTOM, true};
// Readily evaporable water (mm) per soil type, FAO-56 Table 19 midpoints. Classes not in the table take
// the nearest one: sandy clay loam = loam, clay loam = silty clay loam, sandy clay and heavy clay = clay,
// organic = loam (assumed).
static CfgArray_Double cfg_soil_rew_mm("SOIL_WATER_REW_MM", CFG_CUSTOM, 15, vector<double> {
    0.0,   //  0 Water (unused)
    4.5,   //  1 Sand (2-7)
    6.0,   //  2 Loamy sand (4-8)
    8.0,   //  3 Sandy loam (6-10)
    9.0,   //  4 Sandy clay loam (as loam)
    9.5,   //  5 Silt loam (8-11)
    9.5,   //  6 Silty clay loam (8-11)
    9.5,   //  7 Clay loam (as silty clay loam)
    9.0,   //  8 Loam (8-10)
    9.5,   //  9 Silt (8-11)
    10.0,  // 10 Sandy clay (as clay)
    10.0,  // 11 Silty clay (8-12)
    10.0,  // 12 Clay (8-12)
    10.0,  // 13 Heavy clay (as clay)
    9.0    // 14 Organic & peat (as loam, assumed)
});
static CfgStr cfg_soil_water_mean_map_file{"SOIL_WATER_MEAN_MAP_FILE", CFG_CUSTOM, ""};
static CfgStr cfg_soil_water_hidden_mean_map_file{"SOIL_WATER_HIDDEN_MEAN_MAP_FILE", CFG_CUSTOM, ""};
// Optional precomputed whole-boundary structural labels; empty keeps legacy grass.
static CfgStr cfg_boundary_class_file{"BOUNDARY_VEGETATION_CLASS_FILE", CFG_CUSTOM, ""};
static CfgStr cfg_boundary_structure_daily_file{"BOUNDARY_VEGETATION_DAILY_FILE", CFG_CUSTOM, ""};
// The empirical BBCH model is queryable at runtime but does not yet alter crop management,
// vegetation development or pollen/nectar timing. Daily output is a separate opt-in diagnostic.
static CfgBool cfg_bbch_model_on{"BBCH_MODEL_ON", CFG_CUSTOM, true};
static CfgBool cfg_bbch_diagnostic_on{"BBCH_DIAGNOSTIC_ON", CFG_CUSTOM, false};
// The BBCH stage curves and the vegetation-type mapping are model inputs kept with the other Danish
// inputs (DK/growth/), and are found relative to the run folder. Input folders with a flat DK layout must
// set BBCH_CURVE_FILE and BBCH_MAPPING_FILE in the cfg.
static CfgStr cfg_bbch_curve_file{"BBCH_CURVE_FILE", CFG_CUSTOM, "DK/growth/empirical_stage_curves.csv"};
static CfgStr cfg_bbch_mapping_file{"BBCH_MAPPING_FILE", CFG_CUSTOM, "DK/growth/dk_tov_parameter_coverage.csv"};
static CfgStr cfg_bbch_diagnostic_file{"BBCH_DIAGNOSTIC_FILE", CFG_CUSTOM, "BBCH_Diagnostic.csv"};

static std::string ResolveBBCHDataPath(const std::string& configured)
{
	const std::filesystem::path path(configured);
	if (std::filesystem::exists(path) || path.is_absolute()) return path.string();
	const std::filesystem::path source_root = std::filesystem::path(__FILE__).parent_path().parent_path();
	const std::filesystem::path source_relative = source_root / path;
	return std::filesystem::exists(source_relative) ? source_relative.string() : path.string();
}

static SoilWaterBalance::Parameters SoilBucketParameters() {
    SoilWaterBalance::Parameters p;
    p.depth_m = cfg_soil_bucket_depth_m.value();
    p.theta_min = cfg_soil_bucket_theta_min.value();
    p.theta_field_capacity = cfg_soil_bucket_theta_fc.value();
    p.theta_saturation = cfg_soil_bucket_theta_sat.value();
    p.initial_available_fraction = cfg_soil_bucket_initial_fraction.value();
    p.drainage_fraction = cfg_soil_bucket_drain_fraction.value();
    p.runoff_per_slope_degree = cfg_soil_bucket_runoff_per_slope.value();
    p.root_depth_m = cfg_soil_bucket_root_depth_m.value();
    p.root_drainage_fraction = cfg_soil_bucket_root_drain_fraction.value();
    p.surface_et_lai_extinction = cfg_soil_bucket_surface_et_lai_extinction.value();
    return p;
}

static double ReferenceSoilETmm(double temp) {
    return std::max(0.0, CropCoefficient(cfg_soil_bucket_reference_lai.value()) * ReferenceET0mm(temp));
}

/** Volumetric water content (%) of a soil's retention curve at the given pF; the same curve that
 * SoilWaterPotential inverts. */
static double SwrcThetaPercent(const double* p, double pf) {
    return p[0] + (p[1] - p[0]) / std::pow(1.0 + p[2] * std::pow(10.0, pf * p[3]), 1.0 - 1.0 / p[3]);
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// Globals ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/** \brief
* A generally useful array of fast divide calculators by multiplication
*/
double g_speedy_Divides[2001];

// ===== Landscape/Landscape.cpp, lines 2087-2137 (ALMaSS_pub 01d367652) =====
Landscape::Landscape( bool dump_exit ) {
/**
* The landscape constructor sets up all the mapping, environment and management for the landscape simulation.
*/
	if (cfg_soil_water_mode.value() < 0 || cfg_soil_water_mode.value() > 3)
		throw std::invalid_argument("SOIL_WATER_MODE must be 0, 1, 2 or 3");
	if (cfg_soil_water_mode.value() >= 2) {
		SoilWaterBalance::Validate(SoilBucketParameters());
		if (!std::isfinite(cfg_et_soil_depth.value()) || cfg_et_soil_depth.value() <= 0)
			throw std::invalid_argument("ET_SOIL_DEPTH must be positive and finite in local soil-water mode");
		if (!std::isfinite(cfg_soil_bucket_reference_lai.value())
			|| cfg_soil_bucket_reference_lai.value() < 0)
			throw std::invalid_argument("SOIL_WATER_BUCKET_REFERENCE_LAI must be non-negative and finite");
	}
	if (!std::isfinite(cfg_soil_runoff_route_fraction.value())
		|| cfg_soil_runoff_route_fraction.value() < 0
		|| cfg_soil_runoff_route_fraction.value() > 1
		|| (cfg_soil_runoff_route_fraction.value() > 0 && cfg_soil_water_mode.value() != 3))
		throw std::invalid_argument("SOIL_WATER_RUNOFF_ROUTE_FRACTION must be 0..1 and requires mode 3");
	// The soil-water physics switches are on by default; where their requirements are missing they are
	// switched off with a notice rather than stopping the run.
	if (cfg_et0_method.value() == 1 && !g_weather->IsHourly()) {
		std::cout << "ET0_METHOD 1 (Makkink) needs an hourly weather file with radiation; using ET0_METHOD 0" << std::endl;
		cfg_et0_method.set(0);
	}
	if (cfg_et_kc_bare_soil.value() > 0 && cfg_et0_method.value() != 1) {
		std::cout << "ET_KC_BARE_SOIL is meant for ET0_METHOD 1 (the step method's winter ET0 is about ten times too high); set to 0" << std::endl;
		cfg_et_kc_bare_soil.set(0.0);
	}
	if (cfg_soil_specific_bucket.value()
		&& (cfg_soil_water_mode.value() < 2 || cfg_landscape_version_year.value() < 2026)) {
		std::cout << "SOIL_WATER_SOIL_SPECIFIC needs SOIL_WATER_MODE 2 or 3 and the 2026 landscape inputs; switched off" << std::endl;
		cfg_soil_specific_bucket.set(false);
	}
	if (cfg_soil_stage2_evaporation.value()
		&& (!cfg_soil_specific_bucket.value() || cfg_soil_water_mode.value() != 3)) {
		std::cout << "SOIL_WATER_STAGE2_EVAPORATION needs SOIL_WATER_MODE 3 and SOIL_WATER_SOIL_SPECIFIC; switched off" << std::endl;
		cfg_soil_stage2_evaporation.set(false);
	}
	if (cfg_soil_specific_bucket.value()) {
		if (!std::isfinite(cfg_soil_fc_pf.value()) || !std::isfinite(cfg_soil_min_pf.value())
			|| cfg_soil_fc_pf.value() <= 0 || cfg_soil_min_pf.value() <= cfg_soil_fc_pf.value()
			|| cfg_soil_min_pf.value() > 7 || !std::isfinite(cfg_soil_surface_min_pf.value())
			|| cfg_soil_surface_min_pf.value() < cfg_soil_min_pf.value() || cfg_soil_surface_min_pf.value() > 7)
			throw std::invalid_argument("SOIL_WATER_FC_PF, _MIN_PF and _SURFACE_MIN_PF require 0 < FC pF < MIN pF <= SURFACE MIN pF <= 7");
	}
	if (cfg_soil_stage2_evaporation.value()) {
		for (double rew : cfg_soil_rew_mm.value())
			if (!std::isfinite(rew) || rew < 0)
				throw std::invalid_argument("SOIL_WATER_REW_MM values must be finite and >= 0");
	}

// ===== Landscape/Landscape.cpp, lines 2329-2417 (ALMaSS_pub 01d367652) =====

	if (cfg_landscape_version_year.value() >= 2026) {
		cout << "Reading elevation map from " << cfg_elevation_map_file.value() << endl;
		ReadLSFile(cfg_elevation_map_file.value(), m_elevation_map);
		cout << "Reading slope map from " << cfg_slope_map_file.value() << endl;
		ReadLSFile(cfg_slope_map_file.value(),     m_slope_map);
		cout << "Reading aspect map from " << cfg_aspect_map_file.value() << endl;
		ReadLSFile(cfg_aspect_map_file.value(),    m_aspect_map);
		if (cfg_soil_water_potential_on.value() && cfg_soil_allow_unsampled_zero.value()) {
			std::vector<unsigned char> zero_soil(m_elems.size(), 0);
			int accepted = 0;
			for (size_t poly = 0; poly < m_elems.size(); ++poly) {
				LE* element = m_elems[poly];
				const auto type = element->GetElementType();
				if (!IsWaterElementType(type) && element->GetSoilType() == 0) {
					// The raster still holds polyref numbers here (ChangeMapMapping comes later): index by polyref.
					const int ref = element->GetPoly();
					if (ref >= static_cast<int>(zero_soil.size())) zero_soil.resize(ref + 1, 0);
					zero_soil[ref] = 1;
					++accepted;
				}
			}
			for (int y = 0; y < m_raster10_height; ++y)
				for (int x = 0; x < m_raster10_width; ++x) {
					const int poly = SoilCellPolygon(x, y);
					if (poly >= 0 && poly < static_cast<int>(zero_soil.size()) && zero_soil[poly]) {
						std::cerr << "Non-water polygon " << poly
							<< " with soil type 0 is sampled by the 10 m soil-water map" << std::endl;
						std::exit(1);
					}
				}
			if (accepted)
				std::cerr << "Accepting " << accepted
					<< " sub-10 m non-water polygon(s) with soil type 0 and no 10 m soil-water sample" << std::endl;
		}
		if (cfg_soil_water_mode.value() < 2)
			m_soil_water_potential_map = new float[m_raster10_width * m_raster10_height]();
		m_soil_theta_map = new float[m_raster10_width * m_raster10_height]();
		if (cfg_soil_water_mode.value() >= 2) {
			const float initial_theta = static_cast<float>(SoilWaterBalance::InitialTheta(SoilBucketParameters()));
			std::fill(m_soil_theta_map, m_soil_theta_map + m_raster10_width * m_raster10_height, initial_theta);
			if (cfg_soil_water_mode.value() == 3) {
				const auto p = SoilBucketParameters();
				m_soil_surface_root_weight = static_cast<float>(p.depth_m / (p.depth_m + p.root_depth_m));
				m_soil_root_theta_map = new float[m_raster10_width * m_raster10_height];
				std::fill(m_soil_root_theta_map, m_soil_root_theta_map + m_raster10_width * m_raster10_height, initial_theta);
				if (cfg_soil_runoff_route_fraction.value() > 0) {
					const int count = m_raster10_width * m_raster10_height;
					auto network = SoilWaterRouting::Build(m_elevation_map, m_raster10_width, m_raster10_height);
					m_soil_route_downstream = std::move(network.downstream);
					m_soil_route_high_to_low = std::move(network.high_to_low);
					m_soil_route_land_cell.resize(count);
					m_soil_generated_runoff.resize(count);
					m_soil_runon.resize(count);
				}
			}
		}
		{
			// Pre-compute per-cell static weight (Eq. 2, formal model paper):
			//   R    = H_max - H_min  (elevation range)
			//   H'_i = H_max - H_i + R  (inverted; lower cells get higher values, always > 0)
			//   w_i  = (1 - S_i/S_total) * (H'_i / mean(H'))
			// Mean weight = 1 so mean(theta) = ERA5 value. Handles negative elevations.
			// Flat landscape (R = 0): all weights = 1 (no redistribution).
			int n = m_raster10_width * m_raster10_height;
			float h_max = *std::max_element(m_elevation_map, m_elevation_map + n);
			float h_min = *std::min_element(m_elevation_map, m_elevation_map + n);
			double R = static_cast<double>(h_max - h_min);
			double s_total = 0.0, h_inv_total = 0.0;
			for (int i = 0; i < n; ++i) {
				s_total     += m_slope_map[i];
				h_inv_total += (h_max - m_elevation_map[i]) + R;
			}
			if (s_total == 0.0) s_total = 1.0;
			double h_inv_mean = h_inv_total / n;
			m_swp_elevation_weight = new float[n];
			if (h_inv_mean == 0.0) {
				for (int i = 0; i < n; ++i)
					m_swp_elevation_weight[i] = 1.0f;
			} else {
				for (int i = 0; i < n; ++i) {
					double h_inv = (h_max - m_elevation_map[i]) + R;
					m_swp_elevation_weight[i] = static_cast<float>(
						(1.0 - m_slope_map[i] / s_total) * (h_inv / h_inv_mean));
				}
			}
		}
	}
	m_area = m_width * m_height;

// ===== Landscape/Landscape.cpp, lines 3138-3192 (ALMaSS_pub 01d367652) =====

	if (cfg_landscape_version_year.value() >= 2026) {
		const vector<double>& p = cfg_swrc_params.value();
		int npolys = static_cast<int>(m_elems.size());
		m_swrc_params = new float[npolys * 4];
		for (int i = 0; i < npolys; ++i) {
			int st = m_elems[i]->GetSoilType();
			if (st < 0 || st > 14) st = 0;
			m_swrc_params[i*4+0] = static_cast<float>(p[st*4+0]);
			m_swrc_params[i*4+1] = static_cast<float>(p[st*4+1]);
			m_swrc_params[i*4+2] = static_cast<float>(p[st*4+2]);
			m_swrc_params[i*4+3] = static_cast<float>(p[st*4+3]);
		}
		if (cfg_soil_specific_bucket.value()) {
			m_poly_soil_class.resize(npolys);
			for (int i = 0; i < npolys; ++i) {
				const int st = m_elems[i]->GetSoilType();
				m_poly_soil_class[i] = static_cast<unsigned char>(st < 0 || st > 14 ? 0 : st);
			}
			// Water (type 0, no retention curve) keeps the shared set; it is never a land cell.
			m_soil_bucket_by_soil.assign(15, SoilBucketParameters());
			for (int st = 1; st < 15; ++st) {
				if (p[st * 4 + 1] == 0.0) continue;
				SoilWaterBalance::Parameters& b = m_soil_bucket_by_soil[st];
				b.theta_saturation = SwrcThetaPercent(&p[st * 4], 0.0) / 100.0;
				b.theta_field_capacity = SwrcThetaPercent(&p[st * 4], cfg_soil_fc_pf.value()) / 100.0;
				b.theta_min = SwrcThetaPercent(&p[st * 4], cfg_soil_min_pf.value()) / 100.0;
				b.surface_theta_min = std::max(0.0, SwrcThetaPercent(&p[st * 4], cfg_soil_surface_min_pf.value()) / 100.0);
				if (cfg_soil_stage2_evaporation.value()) b.readily_evaporable_mm = cfg_soil_rew_mm.value()[st];
				try { SoilWaterBalance::Validate(b); }
				catch (const std::invalid_argument&) {
					throw std::invalid_argument("SWRC_PARAMS for soil type " + std::to_string(st)
						+ " do not give 0 <= minimum < field capacity < saturation <= 1");
				}
				// std::cout << "Soil-specific bucket, soil type " << st << ": min " << b.theta_min
				// 	<< ", field capacity " << b.theta_field_capacity << ", saturation " << b.theta_saturation
				// 	<< ", surface minimum " << b.surface_theta_min;
				// if (b.readily_evaporable_mm >= 0) std::cout << ", readily evaporable " << b.readily_evaporable_mm << " mm";
				// std::cout << std::endl;
			}
		}
		if (!m_soil_route_land_cell.empty())
			for (int y = 0; y < m_raster10_height; ++y)
				for (int x = 0; x < m_raster10_width; ++x) {
					const int i = y * m_raster10_width + x;
					const int poly = SoilCellPolygon(x, y);
					// Water bodies export run-on whatever soil type the polyref gives them (rivers and streams
					// with a mineral soil type would otherwise absorb it).
					const auto type = m_elems[poly]->GetElementType();
					const bool water = IsWaterElementType(type);
					m_soil_route_land_cell[i] = !water && m_swrc_params[poly * 4 + 1] != 0.0f;
				}
	}

	// Environmental modifiers require final polygon geometry and element types.

// ===== Landscape/Landscape.cpp, lines 3677-4012 (ALMaSS_pub 01d367652) =====
// Optional performance and spatial-equivalence diagnostics; disabled in normal runs.
static CfgStr cfg_soil_performance_file("SOIL_WATER_PERFORMANCE_FILE", CFG_CUSTOM, "");
static CfgStr cfg_soil_state_check_file("SOIL_WATER_STATE_CHECK_FILE", CFG_CUSTOM, "");

static CfgBool cfg_soil_algebraic_potential("SOIL_WATER_POTENTIAL_ALGEBRAIC", CFG_CUSTOM, false);

/**
The polygon a 10 m soil-water cell (x, y) belongs to: the one under the cell's centre pixel. Animals that read soil water
(SupplySoilWaterPotential() takes (a_x / 10, a_y / 10)) and look up element type, farm events and vegetation at the cell
centre therefore get the soil type, evapotranspiration and retention curve of the polygon under that centre. (The
top-left pixel would put 14 % of DK_ID300 cells on a neighbouring polygon.)
*/
int Landscape::SoilCellPolygon(int a_x10, int a_y10) const
{
	const int x = std::min(a_x10 * 10 + 5, m_width - 1);
	const int y = std::min(a_y10 * 10 + 5, m_height - 1);
	return m_land->Get(x, y);
}

float Landscape::SupplySoilWaterPotential(int a_x, int a_y) const {
	if (cfg_soil_water_mode.value() < 2) {
		if (!m_soil_water_potential_map) return 0.0f;
		return m_soil_water_potential_map[(a_y / 10) * m_raster10_width + (a_x / 10)];
	}
	if (!m_soil_theta_valid) return 0.0f;
	const int i = (a_y / 10) * m_raster10_width + (a_x / 10);
	const float* parameters = m_swrc_params + m_soil_cell_polygon[i] * 4;
	const float theta_percent = m_soil_theta_map[i] * 100.0f;
	// A pure query has no shared cache writes, including in parallel animal runs.
	return cfg_soil_algebraic_potential.value()
		? SoilWaterPotential::Algebraic(theta_percent, parameters)
		: SoilWaterPotential::Exact(theta_percent, parameters);
}

void Landscape::UpdateSoilWaterPotentialMap() {
	using SoilClock = std::chrono::steady_clock;
	const bool time_soil = cfg_soil_performance_file.value()[0] != '\0';
	auto soil_clock = time_soil ? SoilClock::now() : SoilClock::time_point{};
	const auto soil_elapsed = [&]() {
		if (!time_soil) return 0.0;
		const auto now = SoilClock::now();
		const double ms = std::chrono::duration<double, std::milli>(now - soil_clock).count();
		soil_clock = now;
		return ms;
	};
	const int mode = cfg_soil_water_mode.value();
	const float mean_swv = static_cast<float>(g_weather->GetVolumetricSoilWater());
	const double temp = g_weather->GetTemp();
	const double rain_mm = mode >= 2 ? g_weather->GetRain() : 0.0;
	if (mode >= 2 && (!std::isfinite(rain_mm) || rain_mm < 0 || !std::isfinite(temp)))
		throw std::runtime_error("Local soil-water balance requires finite non-negative rain and finite temperature");
	const SoilWaterBalance::Parameters bucket = mode >= 2 ? SoilBucketParameters() : SoilWaterBalance::Parameters{};
	const bool route_runoff = mode == 3 && cfg_soil_runoff_route_fraction.value() > 0;
	const double reference_et_mm = mode >= 2 && m_firstyear ? ReferenceSoilETmm(temp) : 0.0;
	auto& poly_et = m_soil_poly_et;
	auto& poly_lai = m_soil_poly_lai;
	const double reference_et_fraction = mode == 3 && m_firstyear
		? std::exp(-bucket.surface_et_lai_extinction * cfg_soil_bucket_reference_lai.value()) : 0.0;
	if (mode >= 2 && (m_soil_cell_geometry_dirty || m_soil_cell_polygon.empty())) {
		const int cells = m_raster10_width * m_raster10_height;
		m_soil_cell_polygon.resize(cells);
		m_soil_cell_slope.resize(cells);
		m_soil_cell_runoff_fraction.resize(cells);
		for (int y = 0; y < m_raster10_height; ++y) for (int x = 0; x < m_raster10_width; ++x) {
			const int i = y * m_raster10_width + x;
			m_soil_cell_polygon[i] = SoilCellPolygon(x, y);
			const float slope = m_slope_map[i];
			m_soil_cell_slope[i] = std::isfinite(slope) ? std::max(0.0f, slope) : 0.0f;
			m_soil_cell_runoff_fraction[i] = std::clamp(
				bucket.runoff_per_slope_degree * std::max(0.0, double(m_soil_cell_slope[i])), 0.0, 1.0);
		}
		if (!m_soil_bucket_by_soil.empty()) {
			m_soil_cell_bucket.resize(cells);
			for (int i = 0; i < cells; ++i) {
				const SoilWaterBalance::Parameters& b = m_soil_bucket_by_soil[m_poly_soil_class[m_soil_cell_polygon[i]]];
				m_soil_cell_bucket[i] = &b;
				// Start each store from its own soil's limits; on a later geometry change, keep the
				// water but hold it inside the new soil's range.
				const float lo = static_cast<float>(b.theta_min), hi = static_cast<float>(b.theta_saturation);
				const float surface_lo = static_cast<float>(SoilWaterBalance::SurfaceThetaMin(b));
				if (!m_soil_cell_bucket_initialised) {
					m_soil_theta_map[i] = static_cast<float>(SoilWaterBalance::InitialTheta(b));
					if (m_soil_root_theta_map) m_soil_root_theta_map[i] = m_soil_theta_map[i];
				} else {
					m_soil_theta_map[i] = std::clamp(m_soil_theta_map[i], surface_lo, hi);
					if (m_soil_root_theta_map) m_soil_root_theta_map[i] = std::clamp(m_soil_root_theta_map[i], lo, hi);
				}
			}
			m_soil_cell_bucket_initialised = true;
		}
		m_soil_cell_geometry_dirty = false;
	}
	const bool flux_diagnostics = mode == 3 && cfg_soil_water_daily_output_file.value()[0] != '\0';
	std::vector<double> row_evap(flux_diagnostics ? m_raster10_height : 0, 0.0);
	std::vector<double> row_transp(flux_diagnostics ? m_raster10_height : 0, 0.0);
	std::vector<double> row_drain(flux_diagnostics ? m_raster10_height : 0, 0.0);
	std::vector<double> row_runoff(flux_diagnostics ? m_raster10_height : 0, 0.0);
	std::vector<double> row_transfer(flux_diagnostics ? m_raster10_height : 0, 0.0);
	if (mode == 0 || (mode >= 2 && !m_firstyear)) {
		poly_et.resize(m_elems.size());
		if (mode == 3) {
			poly_lai.resize(m_elems.size());
			m_soil_poly_surface_et_fraction.resize(m_elems.size());
		}
		for (size_t poly = 0; poly < m_elems.size(); ++poly) {
			poly_et[poly] = static_cast<float>(m_elems[poly]->GetEvapotranspiration(temp));
			if (mode >= 2 && !std::isfinite(poly_et[poly]))
				throw std::runtime_error("Non-finite evapotranspiration in local soil-water balance");
			if (mode == 3) {
				poly_lai[poly] = static_cast<float>(m_elems[poly]->GetEtLAI()); // same leaf area as the ET total
				if (!std::isfinite(poly_lai[poly]))
					throw std::runtime_error("Non-finite LAI in two-layer soil-water balance");
				m_soil_poly_surface_et_fraction[poly] = std::exp(
					-bucket.surface_et_lai_extinction * double(std::max(0.0f, poly_lai[poly])));
			}
		}
	}
	const double soil_prepare_ms = soil_elapsed();
	int any_generated_runoff = 0;
#pragma omp parallel for schedule(static) reduction(|:any_generated_runoff)
	for (int y = 0; y < m_raster10_height; ++y) {
		double evap_sum = 0, transp_sum = 0, drain_sum = 0, runoff_sum = 0, transfer_sum = 0;
		for (int x = 0; x < m_raster10_width; ++x) {
			int i = y * m_raster10_width + x;
			int poly = mode >= 2 ? m_soil_cell_polygon[i] : SoilCellPolygon(x, y);
			float theta;
			float theta_percent = 0.0f;
			const SoilWaterBalance::Parameters& cell_bucket = m_soil_cell_bucket.empty() ? bucket : *m_soil_cell_bucket[i];
			if (mode == 3) {
				const double et_mm = m_firstyear ? reference_et_mm
					: static_cast<double>(poly_et[poly]) * 1000.0 * cfg_et_soil_depth.value();
				const double et_fraction = m_firstyear ? reference_et_fraction
					: m_soil_poly_surface_et_fraction[poly];
				const auto result = SoilWaterBalance::StepTwoLayerPrepared(
					m_soil_theta_map[i], m_soil_root_theta_map[i], rain_mm,
					std::max(0.0, et_mm), m_soil_cell_runoff_fraction[i], et_fraction, cell_bucket);
				theta = static_cast<float>(result.surface_theta);
				m_soil_root_theta_map[i] = static_cast<float>(result.root_theta);
				if (flux_diagnostics) {
					evap_sum += result.surface_evaporation_mm;
					transp_sum += result.root_transpiration_mm;
					drain_sum += result.deep_drainage_mm;
					runoff_sum += result.runoff_mm;
					transfer_sum += result.surface_to_root_mm;
				}
				if (route_runoff) {
					m_soil_generated_runoff[i] = static_cast<float>(result.runoff_mm);
					any_generated_runoff |= m_soil_generated_runoff[i] > 0.0f;
				}
			} else if (mode == 2) {
				const double et_mm = m_firstyear ? reference_et_mm
					: static_cast<double>(poly_et[poly]) * 1000.0 * cfg_et_soil_depth.value();
				const float slope = m_soil_cell_slope[i];
				theta = static_cast<float>(SoilWaterBalance::Step(
					m_soil_theta_map[i], rain_mm, std::max(0.0, et_mm),
					std::isfinite(slope) ? std::max(0.0f, slope) : 0.0f, cell_bucket).theta);
			} else {
				const float et = mode == 0 ? poly_et[poly] * 100.0f : 0.0f;
				theta_percent = mean_swv * 100.0f * m_swp_elevation_weight[i] - et;
				if (theta_percent < 0.0f) theta_percent = 0.0f;
				theta = theta_percent * 0.01f;
			}
			m_soil_theta_map[i] = theta;
			if (mode < 2)
				m_soil_water_potential_map[i] = SoilWaterPotential::Exact(
					theta_percent, m_swrc_params + poly * 4);
		}
		if (flux_diagnostics) {
			row_evap[y] = evap_sum;
			row_transp[y] = transp_sum;
			row_drain[y] = drain_sum;
			row_runoff[y] = runoff_sum;
			row_transfer[y] = transfer_sum;
		}
	}
	const double soil_balance_ms = soil_elapsed();
	double soil_route_ms = 0;
	SoilWaterRouting::DailyTotals routed_flux;
	if (route_runoff && any_generated_runoff) {
		routed_flux = SoilWaterRouting::Redistribute(
			m_soil_route_downstream, m_soil_route_high_to_low,
			m_soil_route_land_cell, m_soil_generated_runoff, m_soil_runon,
			m_soil_theta_map, m_soil_root_theta_map,
			cfg_soil_runoff_route_fraction.value(), bucket,
			m_soil_cell_bucket.empty() ? nullptr : m_soil_cell_bucket.data());
		soil_route_ms = soil_elapsed();
	}
	const double soil_potential_ms = soil_elapsed();
	// The map now holds real values, so consumers such as the vegetation water modifier may
	// use it. Before this point it is all zeros, which would read as total drought.
	m_soil_theta_valid = true;
	if (cfg_soil_water_mean_map_file.value()[0] != '\0'
		&& !m_firstyear && g_date->DayInYear() >= 90) {
		const int cells = m_raster10_width * m_raster10_height;
		if (m_soil_surface_theta_sum.empty()) m_soil_surface_theta_sum.resize(cells, 0.0);
		for (int i = 0; i < cells; ++i) m_soil_surface_theta_sum[i] += m_soil_theta_map[i];
		++m_soil_surface_theta_days;
	}
	if (cfg_soil_water_hidden_mean_map_file.value()[0] != '\0'
		&& m_firstyear && g_date->DayInYear() >= 90) {
		const int cells = m_raster10_width * m_raster10_height;
		if (m_soil_hidden_theta_sum.empty()) m_soil_hidden_theta_sum.resize(cells, 0.0);
		for (int i = 0; i < cells; ++i) m_soil_hidden_theta_sum[i] += m_soil_theta_map[i];
		++m_soil_hidden_theta_days;
	}
	// Diagnostic (off by default): daily surface soil water by element type, read at the 10 m cell as the animals
	// read it (SupplySoilWaterPotential()). Columns: year, day, element type, cells, mean potential (MPa), share of
	// cells above 0.56 MPa and above 1.5 MPa.
	if (cfg_soil_water_type_output_file.value()[0] != '\0' && mode >= 2 && m_soil_theta_valid) {
		if (!m_soil_water_type_output.is_open()) {
			m_soil_water_type_output.open(cfg_soil_water_type_output_file.value());
			if (!m_soil_water_type_output) throw std::runtime_error("Cannot open SOIL_WATER_TYPE_OUTPUT_FILE");
			m_soil_water_type_output << "year,day_in_year,tole,cells,mean_psi_mpa,frac_above_0_56,frac_above_1_5\n";
		}
		std::map<int, std::array<double, 4>> acc;   // cells, sum psi, n > 0.56, n > 1.5
		for (int y = 0; y < m_raster10_height; ++y) for (int x = 0; x < m_raster10_width; ++x) {
			const int i = y * m_raster10_width + x;
			const int tole = static_cast<int>(m_elems[m_soil_cell_polygon[i]]->GetElementType());
			const double psi = SupplySoilWaterPotential(x * 10 + 5, y * 10 + 5);
			auto& a = acc[tole];
			a[0] += 1; a[1] += psi; a[2] += psi > 0.56 ? 1 : 0; a[3] += psi > 1.5 ? 1 : 0;
		}
		for (const auto& kv : acc)
			m_soil_water_type_output << g_date->GetYear() << ',' << g_date->DayInYear() << ',' << kv.first << ','
				<< kv.second[0] << ',' << kv.second[1] / kv.second[0] << ',' << kv.second[2] / kv.second[0] << ','
				<< kv.second[3] / kv.second[0] << '\n';
	}
	if (cfg_soil_water_daily_output_file.value()[0] != '\0') {
		if (!m_soil_water_daily_output.is_open()) {
			m_soil_water_daily_output.open(cfg_soil_water_daily_output_file.value());
			if (!m_soil_water_daily_output)
				throw std::runtime_error("Cannot open SOIL_WATER_DAILY_OUTPUT_FILE");
			m_soil_water_daily_output << "year,day_in_year,hidden_year,mode,rain_mm,temperature_c,weather_soil_theta,mean_local_theta,min_local_theta,max_local_theta,spatial_sd_theta,theta_p05,theta_p50,theta_p95,fraction_below_0_15,fraction_above_0_28";
			if (mode == 3) m_soil_water_daily_output << ",mean_root_theta,min_root_theta,max_root_theta,mean_surface_evap_mm,mean_plant_transp_mm,mean_deep_drain_mm,mean_runoff_mm,mean_surface_to_root_mm,mean_generated_runoff_mm,mean_absorbed_runon_mm";
			m_soil_water_daily_output << '\n';
		}
		double theta_sum = 0;
		double theta_squared_sum = 0;
		double root_sum = 0;
		float root_min = std::numeric_limits<float>::max();
		float root_max = std::numeric_limits<float>::lowest();
		float theta_min = std::numeric_limits<float>::max();
		float theta_max = std::numeric_limits<float>::lowest();
		std::array<int, 1001> theta_histogram{};
		int dry_cells = 0;
		int wet_cells = 0;
		const int cells = m_raster10_width * m_raster10_height;
		for (int i = 0; i < cells; ++i) {
			const float theta = m_soil_theta_map[i];
			theta_sum += theta;
			theta_squared_sum += static_cast<double>(theta) * theta;
			theta_min = std::min(theta_min, theta);
			theta_max = std::max(theta_max, theta);
			++theta_histogram[std::clamp(static_cast<int>(theta * 1000.0f), 0, 1000)];
			if (theta < 0.15f) ++dry_cells;
			if (theta > 0.28f) ++wet_cells;
			if (mode == 3) {
				const float root = m_soil_root_theta_map[i];
				root_sum += root;
				root_min = std::min(root_min, root);
				root_max = std::max(root_max, root);
			}
		}
		const double theta_mean = theta_sum / cells;
		const double theta_sd = std::sqrt(std::max(0.0,
			theta_squared_sum / cells - theta_mean * theta_mean));
		const auto percentile = [&](double fraction) {
			const int target = static_cast<int>(fraction * (cells - 1));
			int cumulative = 0;
			for (int bin = 0; bin <= 1000; ++bin) {
				cumulative += theta_histogram[bin];
				if (cumulative > target) return bin * 0.001;
			}
			return 1.0;
		};
		m_soil_water_daily_output << g_date->GetYear() << ',' << g_date->DayInYear()
			<< ',' << (m_firstyear ? 1 : 0) << ',' << mode << ',' << g_weather->GetRain()
			<< ',' << temp << ',' << mean_swv << ',' << theta_mean
			<< ',' << theta_min << ',' << theta_max << ',' << theta_sd
			<< ',' << percentile(0.05) << ',' << percentile(0.50) << ',' << percentile(0.95)
			<< ',' << static_cast<double>(dry_cells) / cells
			<< ',' << static_cast<double>(wet_cells) / cells;
		if (mode == 3) {
			const auto mean_rows = [cells](const std::vector<double>& rows) {
				double sum = 0.0;
				for (double value : rows) sum += value;
				return sum / cells;
			};
			m_soil_water_daily_output << ',' << root_sum / cells << ',' << root_min << ',' << root_max
				<< ',' << mean_rows(row_evap) << ',' << mean_rows(row_transp)
				<< ',' << mean_rows(row_drain) << ',' << (route_runoff ? routed_flux.exported_mm / cells : mean_rows(row_runoff))
				<< ',' << mean_rows(row_transfer)
				<< ',' << mean_rows(row_runoff) << ',' << routed_flux.absorbed_mm / cells;
		}
		m_soil_water_daily_output << '\n';
	}
	if (time_soil) {
		const double diagnostic_ms = soil_elapsed();
		if (!m_soil_water_performance_output.is_open()) {
			m_soil_water_performance_output.open(cfg_soil_performance_file.value());
			if (!m_soil_water_performance_output) throw std::runtime_error("Cannot open SOIL_WATER_PERFORMANCE_FILE");
			m_soil_water_performance_output << "year,day,hidden,prepare_ms,balance_ms,routing_ms,potential_ms,diagnostics_ms\n";
		}
		m_soil_water_performance_output << g_date->GetYear() << ',' << g_date->DayInYear()
			<< ',' << m_firstyear << ',' << soil_prepare_ms << ',' << soil_balance_ms
			<< ',' << soil_route_ms << ',' << soil_potential_ms << ',' << diagnostic_ms << '\n';
	}
	if (cfg_soil_state_check_file.value()[0] != '\0') {
		if (!m_soil_water_state_check_output.is_open()) {
			m_soil_water_state_check_output.open(cfg_soil_state_check_file.value());
			if (!m_soil_water_state_check_output) throw std::runtime_error("Cannot open SOIL_WATER_STATE_CHECK_FILE");
			m_soil_water_state_check_output << "year,day,hidden,surface_hash,root_hash,runoff_hash,potential_probe_hash\n";
		}
		const size_t cells = static_cast<size_t>(m_raster10_width) * m_raster10_height;
		const auto hash = [](const float* data, size_t count) {
			unsigned long long value = 14695981039346656037ULL;
			const auto* bytes = reinterpret_cast<const unsigned char*>(data);
			for (size_t i = 0; i < count * sizeof(float); ++i) {
				value ^= bytes[i]; value *= 1099511628211ULL;
			}
			return value;
		};
		std::array<float, 1024> potential_probes;
		for (size_t j = 0; j < potential_probes.size(); ++j) {
			const size_t i = j * (cells - 1) / (potential_probes.size() - 1);
			potential_probes[j] = SupplySoilWaterPotential(static_cast<int>(i % m_raster10_width) * 10,
				static_cast<int>(i / m_raster10_width) * 10);
		}
		m_soil_water_state_check_output << g_date->GetYear() << ',' << g_date->DayInYear()
			<< ',' << m_firstyear << ',' << hash(m_soil_theta_map, cells)
			<< ',' << hash(m_soil_root_theta_map, m_soil_root_theta_map ? cells : 0)
			<< ',' << hash(m_soil_generated_runoff.data(), m_soil_generated_runoff.size())
			<< ',' << hash(potential_probes.data(), potential_probes.size()) << '\n';
	}

}

// ===== Landscape/Landscape.cpp, lines 4129-4138 (ALMaSS_pub 01d367652) =====
	g_date->Tick();
	g_weather->Tick();

	//update the soil water potential map if needed
	if (cfg_landscape_version_year.value() >= 2026 && cfg_soil_water_potential_on.value()
		&& (!m_firstyear || cfg_soil_water_mode.value() >= 2)) {
		UpdateSoilWaterPotentialMap();
	}
	_tick_ms("soilwater");



// ===== Landscape/Elements.cpp, lines 215-311 (ALMaSS_pub 01d367652) =====
/** \brief Kc-LAI curve parameter a (Eq. 3 formal model): Kc = a + b*exp(c*LAI) */
CfgFloat cfg_et_kc_a("ET_KC_A", CFG_CUSTOM, 1.1f);
/** \brief Kc-LAI curve parameter b (Eq. 3 formal model) */
CfgFloat cfg_et_kc_b("ET_KC_B", CFG_CUSTOM, -1.1f);
/** \brief Kc-LAI curve parameter c (Eq. 3 formal model) */
CfgFloat cfg_et_kc_c("ET_KC_C", CFG_CUSTOM, -1.5f);
/** \brief ET0 (mm/day) when temperature < cfg_et_temp_low (Eq. 4 formal model) */
CfgFloat cfg_et0_low("ET0_LOW", CFG_CUSTOM, 1.5f);
/** \brief ET0 (mm/day) when cfg_et_temp_low <= temperature <= cfg_et_temp_high */
CfgFloat cfg_et0_mid("ET0_MID", CFG_CUSTOM, 3.0f);
/** \brief ET0 (mm/day) when temperature > cfg_et_temp_high */
CfgFloat cfg_et0_high("ET0_HIGH", CFG_CUSTOM, 5.5f);
/** \brief Lower temperature threshold (°C) for ET0 lookup (Eq. 4 formal model) */
CfgFloat cfg_et_temp_low("ET_TEMP_LOW", CFG_CUSTOM, 10.0f);
/** \brief Upper temperature threshold (°C) for ET0 lookup (Eq. 4 formal model) */
CfgFloat cfg_et_temp_high("ET_TEMP_HIGH", CFG_CUSTOM, 30.0f);
/** \brief Soil layer depth (m) for volumetric ET conversion (Eq. 5 formal model, ERA5 swvl1 = 0-7 cm) */
CfgFloat cfg_et_soil_depth("ET_SOIL_DEPTH", CFG_CUSTOM, 0.07f);
/** \brief Reference evapotranspiration method. 0: the temperature step of Eq. 4 of the formal model
    (ET0_LOW/MID/HIGH). 1: Makkink, from the day's mean temperature and global radiation; needs an
    hourly weather file, the only kind that carries measured radiation (default; with a daily weather
    file the landscape falls back to 0 with a notice). The step gives 1.5 mm/day all winter, where
    Makkink on DK_ID300 weather gives 0.1-0.2 mm/day, and 3 mm/day in June-July against about
    4 mm/day. */
CfgInt cfg_et0_method("ET0_METHOD", CFG_CUSTOM, 1);
/** \brief Makkink coefficient c in ET0 = c * Delta/(Delta+gamma) * Rs/lambda. 0.7 is the value used
    for Danish reference evapotranspiration. */
CfgFloat cfg_et0_makkink_coef("ET0_MAKKINK_COEF", CFG_CUSTOM, 0.7f);
/** \brief Lower bound on the crop coefficient, so that bare soil (LAI 0) still evaporates. The
    Kc-LAI curve with the default parameters is exactly 0 at LAI 0, so after cultivation a bare field
    loses no water at all; 0 restores that. Default 0.3: with stage-2 evaporation it barely
    changes the dry side and slightly improves day-to-day agreement with ERA5-Land. Applies only with
    ET0_METHOD 1 (the landscape sets it to 0 otherwise): the step method's winter ET0 is about ten times
    too high. */
CfgFloat cfg_et_kc_bare_soil("ET_KC_BARE_SOIL", CFG_CUSTOM, 0.3);

double CropCoefficient(double a_lai) {
	const double kc = cfg_et_kc_a.value() + cfg_et_kc_b.value() * exp(cfg_et_kc_c.value() * a_lai);
	const double bare = cfg_et_kc_bare_soil.value();
	return bare > 0.0 && kc < bare ? bare : kc;
}

/** \brief Leaf area index used for the evapotranspiration of grass-covered non-crop elements and of garden, urban
    park and riverside plants (no growth curve). Default 1.3: crop coefficient 0.94 (CropCoefficient()), within the FAO-56
    range for cool-season turf grass (Allen et al. 1998, Table 12, 0.90-0.95). */
CfgFloat cfg_et_nonveg_grass_lai("ET_NONVEG_GRASS_LAI", CFG_CUSTOM, 1.3);

static bool NonVegGrassType(TTypesOfLandscapeElement a_type)
{
	return a_type == tole_AmenityGrass || a_type == tole_Parkland || a_type == tole_Churchyard || a_type == tole_UrbanVeg;
}

static bool NonVegBareType(TTypesOfLandscapeElement a_type)
{
	switch (a_type) {
		case tole_Track: case tole_SandDune: case tole_PitDisused: case tole_ActivePit: case tole_HeritageSite:
		case tole_RefuseSite: case tole_Fence: case tole_StoneWall: case tole_Pylon: case tole_WindTurbine:
		case tole_Pipeline: case tole_BuiltUpWithParkland:
			return true;
		default:
			return false;
	}
}

double NonVegElement::GetEtLAI() const
{
	return NonVegGrassType(m_type) ? cfg_et_nonveg_grass_lai.value() : 0.0;
}

double NonVegElement::GetEvapotranspiration(double a_temp) const
{
	double kc;
	if (NonVegGrassType(m_type)) kc = CropCoefficient(GetEtLAI());
	else if (NonVegBareType(m_type)) kc = CropCoefficient(0.0);   // the bare-soil floor (ET_KC_BARE_SOIL)
	else return 0.0;                                               // sealed surfaces and water
	return kc * ReferenceET0mm(a_temp) / (1000.0 * cfg_et_soil_depth.value());
}

double VegElement::GetEtLAI() const
{
	if (m_LAtotal <= 0.0 && (m_type == tole_Garden || m_type == tole_UrbanPark || m_type == tole_RiversidePlants))
		return cfg_et_nonveg_grass_lai.value();
	return m_LAtotal;
}

double ReferenceET0mm(double a_temp) {
	if (cfg_et0_method.value() == 1) {
		if (!g_weather->IsHourly())
			throw std::runtime_error("ET0_METHOD 1 (Makkink) needs an hourly weather file with radiation");
		// Makkink (1957): saturation vapour pressure slope at the daily mean temperature (kPa/degC),
		// psychrometric constant 0.066 kPa/degC, latent heat 2.45 MJ/kg; radiation in MJ/m2/day.
		const double es = 0.6108 * exp(17.27 * a_temp / (a_temp + 237.3));
		const double delta = 4098.0 * es / ((a_temp + 237.3) * (a_temp + 237.3));
		const double radiation = std::max(0.0, g_weather->GetGlobalRadiation());
		return cfg_et0_makkink_coef.value() * delta / (delta + 0.066) * radiation / 2.45;
	}
	if (cfg_et0_method.value() != 0) throw std::invalid_argument("ET0_METHOD must be 0 or 1");

// ===== Landscape/Landscape.h, lines 2314-2322 (ALMaSS_pub 01d367652) =====
inline double Landscape::SupplySoilTemp(void)
{
    return g_weather->GetSoilTemp();
}

inline double Landscape::SupplySoilTempHour(int hour)
{
	return g_weather->GetSoilTempHour(hour);
}
