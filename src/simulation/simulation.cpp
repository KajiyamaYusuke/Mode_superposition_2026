
#define _USE_MATH_DEFINES
#include "Simulation.h"
#include "LipRadiation.h"
#include "RigidOpening.h"
#ifdef ENABLE_KANAYA_DIAGNOSTICS
#include "KanayaDiagnostics.h"
#endif
#include "wavwrite.h"
#include <iostream>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <vector>
#include <string>
#include <limits>
#include <filesystem>
#include <utility>
#include <cstdlib>
#include <optional>

namespace {
void writeContactSummaryHeader(std::ostream& out) {
    out << "projected_area_mm2,area_mm2,area_L_mm2,area_R_mm2,FxL_N,FyL_N,FzL_N,FxR_N,FyR_N,FzR_N,"
           "moment_x_Nm,moment_y_Nm,moment_z_Nm,max_penetration_m,min_ny,min_ny_L,min_ny_R,normal_dot_min,"
           "max_area_factor,max_damping_pressure_Pa,spring_work_W,damping_work_W,end_low_area_mm2,"
           "end_high_area_mm2,end_low_FyR_N,end_high_FyR_N,candidates,points,missing,zero_width,"
           "interpolation_ms,search_ms,integration_ms,scatter_ms,total_ms";
}
void writeContactSummary(std::ostream& out, const ContactSummary& q) {
    out << q.projectedArea << ',' << q.area << ',' << q.areaL << ',' << q.areaR << ','
        << q.forceL.x << ',' << q.forceL.y << ',' << q.forceL.z << ','
        << q.forceR.x << ',' << q.forceR.y << ',' << q.forceR.z << ','
        << q.moment.x << ',' << q.moment.y << ',' << q.moment.z << ','
        << q.maxPenetration << ',' << q.minNy << ',' << q.minNyL << ',' << q.minNyR << ','
        << q.normalDotMin << ',' << q.maxAreaFactor << ',' << q.maxDampingPressure << ','
        << q.springWorkRate << ',' << q.dampingWorkRate << ',' << q.endArea[0] << ',' << q.endArea[1] << ','
        << q.endForceR[0].y << ',' << q.endForceR[1].y << ',' << q.candidates << ',' << q.points << ','
        << q.missing << ',' << q.zeroWidth << ',' << q.interpolationMs << ',' << q.searchMs << ','
        << q.integrationMs << ',' << q.scatterMs << ',' << q.totalMs;
}
template <typename Position>
void writeSurfaceRows(std::ostream& out, const Geometry& geometry, char side, Position position) {
    for (int i = 0; i < geometry.nxsup; ++i) {
        for (int j = 0; j < geometry.nsurfz; ++j) {
            const int id = geometry.surfp[i][j];
            if (id < 0) continue;
            const Point p = position(id);
            out << side << ',' << i << ',' << j << ',' << id << ',' << p.x << ',' << p.y << ',' << p.z << '\n';
        }
    }
}
void writeSurface(std::ostream& out, const Geometry& geometry, const State& state, char side) {
    writeSurfaceRows(out, geometry, side, [&](int id) {
        const auto& p = state.predictedDisp[id];
        return Point{p.ux,p.uy,p.uz};
    });
}
void writeReferenceSurface(std::ostream& out, const Geometry& geometry, char side) {
    writeSurfaceRows(out, geometry, side, [&](int id) { return geometry.points[id]; });
}
double minimumPairedEndGap(const Geometry& left, const Geometry& right, bool atZMin) {
    const int jl = atZMin ? 0 : left.nsurfz-1;
    const int jr = atZMin ? 0 : right.nsurfz-1;
    double gap = std::numeric_limits<double>::infinity();
    for (int i=1; i<std::min(left.nxsup,right.nxsup); ++i) {
        int l=left.surfp[i][jl],r=right.surfp[i][jr];
        if (l>=0 && r>=0) gap=std::min(gap,right.points[r].y-left.points[l].y);
    }
    return gap;
}
}

Simulation::Simulation() : fCalc(geomL, geomR, mdataL, mdataR, stateL, stateR, params) {
}

void Simulation::initialize(const fs::path &parameterFile) {
    std::cout << "[Simulation] Initializing..." << std::endl;
    std::string err = "error";

    if (!params.loadFromFile(parameterFile, err)) {
        throw std::runtime_error("Failed to load parameter file '" + parameterFile.string() +
                                 "': " + err);
    }
    if (!params.validate(err)) {
        throw std::runtime_error("Invalid parameter file '" + parameterFile.string() + "': " + err);
    }
    std::cout << "[Simulation] Parameter file: " << parameterFile << "\n";
    params.print();

    // Keep the normal output path stable: the analysis scripts in tools/
    // intentionally consume output/*.dat without selecting a run directory.
    // This is a latest-result workspace and is overwritten at each executionh;
    // archival copies are an explicit user action rather than an unbounded
    // accumulation of heavy simulation output.
    const fs::path absoluteParameterFile = fs::absolute(parameterFile).lexically_normal();
    const fs::path projectRoot = absoluteParameterFile.parent_path().parent_path();
    const auto resolveInputPath = [&](const fs::path &configuredPath) {
        if (configuredPath.is_absolute())
            return configuredPath.lexically_normal();
        return (absoluteParameterFile.parent_path() / configuredPath).lexically_normal();
    };
    const fs::path leftModeFile = resolveInputPath(params.leftModeFile);
    const fs::path rightModeFile = resolveInputPath(params.rightModeFile);
    const fs::path leftFrequencyFile = resolveInputPath(params.leftFrequencyFile);
    const fs::path rightFrequencyFile = resolveInputPath(params.rightFrequencyFile);
    const fs::path leftSurfaceNasFile = resolveInputPath(params.leftSurfaceNasFile);
    const fs::path rightSurfaceNasFile = resolveInputPath(params.rightSurfaceNasFile);
    const auto requireInputFile = [](const fs::path &path, const char *label) {
        if (!fs::is_regular_file(path)) {
            throw std::runtime_error(std::string(label) + " does not exist: " + path.string());
        }
    };
    requireInputFile(leftModeFile, "Left mode file");
    requireInputFile(rightModeFile, "Right mode file");
    requireInputFile(leftFrequencyFile, "Left frequency file");
    requireInputFile(rightFrequencyFile, "Right frequency file");
    requireInputFile(leftSurfaceNasFile, "Left surface NAS file");
    requireInputFile(rightSurfaceNasFile, "Right surface NAS file");
    const double targetInitialGapMm = params.initialGapMm;
    const char *configuredRunDir = std::getenv("SIMULATION_RUN_DIR");
    runDir = configuredRunDir && *configuredRunDir
                     ? fs::absolute(configuredRunDir).lexically_normal()
                     : projectRoot / "output";
    vtuResultDir =
            configuredRunDir && *configuredRunDir ? runDir / "result" : projectRoot / "result";
    fs::create_directories(runDir);
    for (const char *subdir : {"csv", "dat", "json", "png", "txt", "wav"}) {
        fs::create_directories(runDir / subdir);
    }
    fs::copy_file(absoluteParameterFile, runDir / "txt" / "params_used.txt",
                  fs::copy_options::overwrite_existing);
    std::ofstream manifest(runDir / "txt" / "manifest.txt");
    manifest << "mode2uf_full_backend = cpu\n"
             << "contact_method = " << params.contactMethod << '\n'
             << "contact_ap_sections = " << params.contactAPSections << '\n'
             << "contact_gauss_points = " << params.contactGaussPoints << '\n'
             << "contact_diagnostic_interval = " << params.contactDiagnosticInterval << '\n'
             << "contact_summary_time_reference = step_n, nominal_prediction_time_(n+1)*dt; see docs/plans/CONTACT_DIAGNOSTIC_OPERATION.md\n"
             << "initial_opening_paired_gap_definition = minimum yRight-yLeft over matched material i at the chosen AP end on each fold; physical z may differ\n"
             << "contact_common_z_gap_definition = interpolated yRight-yLeft at the same physical (x,z); normal gap multiplies by common normal_y\n"
             << "contact_min_normal_y = " << ProjectedZContact::minNormalY << '\n'
             << "initial_geometry_only = " << params.initialGeometryOnly << '\n'
             << "initial_opening_left_deg = " << params.initialOpeningAngleLeftDeg << '\n'
             << "initial_opening_right_deg = " << params.initialOpeningAngleRightDeg << '\n'
             << "initial_opening_total_deg = " << params.initialOpeningAngleLeftDeg+params.initialOpeningAngleRightDeg << '\n'
             << "initial_opening_anterior_end = " << params.initialOpeningAnteriorEnd << '\n';
    manifest << "parameter_file = " << absoluteParameterFile << "\n"
             << "nstep = " << params.nstep << "\n"
             << "dt_s = " << params.dt << "\n"
             << "nmode = " << params.nmode << "\n"
             << "mode_selection = ";
    if (params.modeSelection.empty()) {
        manifest << "all (1..nmode)";
    } else {
        for (std::size_t i = 0; i < params.modeSelection.size(); ++i) {
            if (i)
                manifest << ",";
            manifest << params.modeSelection[i];
        }
    }
    manifest << "\n"
             << "zetaL = " << params.zetaL << "\n"
             << "zetaR = " << params.zetaR << "\n"
             << "kc1 = " << params.kc1 << "\n"
             << "kc2 = " << params.kc2 << "\n"
             << "kc3 = " << params.kc3 << "\n"
             << "force_frequency_hz = " << params.forcef << "\n"
             << "force_amplitude = " << params.famp << "\n"
             << "force_direction = " << params.forceDirection << "\n"
             << "ncont = " << params.ncont << "\n"
             << "iforce = " << params.iforce << "\n"
             << "contact_reference_frequency_hz = " << params.contactReferenceFrequencyHz << "\n"
             << "flow_blend_length_mm = " << params.flowBlendLengthMm << "\n"
             << "flow_separation_method = downstream_area_ratio\n"
             << "flow_separation_area_ratio = " << params.flowSeparationAreaRatio << "\n"
             << "target_initial_minimum_gap_mm = " << targetInitialGapMm << "\n"
             << "initial_gap_note = "
             << (targetInitialGapMm < 0.0
                         ? "diagnostic geometric precompression; not a physical adduction force"
                         : "geometric minimum-gap target")
             << "\n"
             << "pressure_ramp_time_sec = "
             << (params.pressureRampTimeSecExplicit ? params.pressureRampTimeSec : 0.05) << "\n"
             << "pressure_ramp_option_explicit = " << params.pressureRampTimeSecExplicit << "\n"
             << "ap_contact_diagnostic_enabled = " << params.apContactDiagnosticEnabled << "\n"
             << "ap_grid_axis = j indexes ascending clustered physical z levels\n"
             << "ap_contact_excluded_rows_per_end = " << params.apContactExcludedRowsPerEnd << "\n"
             << "ap_contact_excluded_distance_mm = " << params.apContactExcludedDistanceMm << "\n"
             << "left_mode_vtu = " << leftModeFile.string() << "\n"
             << "right_mode_vtu = " << rightModeFile.string() << "\n"
             << "left_frequency = " << leftFrequencyFile.string() << "\n"
             << "right_frequency = " << rightFrequencyFile.string() << "\n"
             << "left_surface_nas = " << leftSurfaceNasFile.string() << "\n"
             << "right_surface_nas = " << rightSurfaceNasFile.string() << "\n"
             << "flow_sections = 50\n"
             << "area_close_m2 = 1e-8\n";
    const auto &gm = params.glottalMethods;
    manifest << "glottal_method_profile = " << gm.profile << "\n"
             << "legacy_area = " << gm.area << "\n"
             << "legacy_flow_coefficients = " << gm.flowCoefficients << "\n"
             << "legacy_wall_viscosity = " << gm.wallViscosity << "\n"
             << "legacy_separation = " << gm.separation << "\n"
             << "legacy_post_separation = " << gm.postSeparation << "\n"
             << "legacy_surface_pressure_load = " << gm.surfacePressureLoad << "\n"
             << "legacy_contact = 0\nlegacy_integrator = 0\n"
             << "legacy_reference = https://github.com/KajiyamaYusuke/Mode_superposition/tree/main "
                "; archived source SHA256 in case manifest\n"
             << "write_deformation_vtu = " << params.writeDeformationVtu << "\n";
    manifest << "rho_kg_m3 = " << params.rho << "\nmu_Pa_s = " << params.mu
             << "\nmass_kg = " << params.mass << "\nc_sound_m_s = " << params.c_sound
             << "\ninlet_radius_m = " << params.r_inlet << "\ninlet_length_m = " << params.L_inlet
             << "\nsubglottal_radius_m = " << params.r_sub
             << "\nsubglottal_length_m = " << params.L_sub
             << "\nsubglottal_sections = " << params.N_sub
             << "\nvocal_tract_radius_m = " << params.r_vt
             << "\nvocal_tract_length_m = " << params.L_vt
             << "\nvocal_tract_sections = " << params.N_vt << "\n";
    if (params.pressureProfile != "legacy_cosine") {
        manifest << "pressure_profile = " << params.pressureProfile << "\n"
                 << "pressure_initial_pa = " << params.pressureInitialPa << "\n"
                 << "pressure_target_pa = " << params.pressureTargetPa << "\n"
                 << "pressure_final_pa = " << params.pressureFinalPa << "\n"
                 << "pressure_start_sec = " << params.pressureStartSec << "\n"
                 << "pressure_rise_time_sec = " << params.pressureRiseTimeSec << "\n"
                 << "pressure_hold_time_sec = " << params.pressureHoldTimeSec << "\n"
                 << "pressure_fall_time_sec = " << params.pressureFallTimeSec << "\n"
                 << "pressure_empirical_coefficients = updated_per_step_from_commanded_pressure\n"
                 << "acoustic_coefficients_csv = initial_snapshot_only\n";
    }
    std::cout << "[Simulation] Latest-result directory: " << runDir << "\n";

    geomL.loadFromVTK(leftModeFile.string());
    geomL.surfExtractFromNAS(leftSurfaceNasFile.string(), 64, 69);
    geomL.surfArea();
    geomL.print();
    geomL.jtypes[5] = 3; // 三角形
    geomL.jtypes[9] = 4; // 四角形
    geomL.jtypes[10] = 4;
    geomL.jtypes[13] = 6; // 六面体

    mdataL.initialize(params.nmode, geomL, params.modeSelection);

    mdataL.loadFromVTU(leftModeFile.string(), geomL);
    mdataL.loadFreqDamping(leftFrequencyFile.string());

    mdataL.normalizeModes(params.mass, geomL);

    geomR.loadFromVTK(rightModeFile.string());
    geomR.surfExtractFromNAS(rightSurfaceNasFile.string(), 64, 69);
    geomR.surfArea();

    geomR.jtypes[5] = 3; // 三角形
    geomR.jtypes[9] = 4; // 四角形
    geomR.jtypes[10] = 4;
    geomR.jtypes[13] = 6; // 六面体

    mdataR.initialize(params.nmode, geomR, params.modeSelection);

    mdataR.loadFromVTU(rightModeFile.string(), geomR);
    mdataR.loadFreqDamping(rightFrequencyFile.string());

    mdataR.normalizeModes(params.mass, geomR);

    double ymid = geomR.ymid[0];

// ① ジオメトリのYを反転
#pragma omp parallel for schedule(static)
    for (int i = 0; i < geomR.nPoints; ++i) {
        geomR.points[i].y = 2.0 * ymid - geomR.points[i].y;
    }

#pragma omp parallel for collapse(2) schedule(static)
    for (int m = 0; m < mdataR.nModes; ++m) {
        for (int i = 0; i < geomR.nPoints; ++i) {
            mdataR.modes[m][i].uy = -mdataR.modes[m][i].uy;
        }
    }

    // Set the minimum initial medial gap by translating both complete folds
    // symmetrically. Modal vectors are unchanged by this rigid translation.
    double meanGap = 0.0;
    int gapCount = 0;
    const int commonI = std::min(geomL.nxsup, geomR.nxsup);
    const int commonJ = std::min(geomL.nsurfz, geomR.nsurfz);
    for (int i = 0; i < commonI; ++i) {
        for (int j = 0; j < commonJ; ++j) {
            const int leftId = geomL.surfp[i][j];
            const int rightId = geomR.surfp[i][j];
            if (leftId < 0 || rightId < 0)
                continue;
            meanGap += geomR.points[rightId].y - geomL.points[leftId].y;
            ++gapCount;
        }
    }
    if (gapCount == 0) {
        throw std::runtime_error("Cannot set initial gap: no paired surface points");
    }
    const double gapSign = meanGap < 0.0 ? -1.0 : 1.0;
    double minimumGapMm = std::numeric_limits<double>::infinity();
    for (int i = 0; i < commonI; ++i) {
        for (int j = 0; j < commonJ; ++j) {
            const int leftId = geomL.surfp[i][j];
            const int rightId = geomR.surfp[i][j];
            if (leftId < 0 || rightId < 0)
                continue;
            minimumGapMm = std::min(minimumGapMm,
                                    gapSign * (geomR.points[rightId].y - geomL.points[leftId].y));
        }
    }
    const double gapCorrectionMm = targetInitialGapMm - minimumGapMm;
    for (auto &point : geomL.points) {
        point.y -= 0.5 * gapSign * gapCorrectionMm;
    }
    for (auto &point : geomR.points) {
        point.y += 0.5 * gapSign * gapCorrectionMm;
    }
    std::cout << "[Simulation] Initial minimum gap: " << minimumGapMm << " mm -> "
              << targetInitialGapMm << " mm\n";

    if (params.hasInitialOpening()) {
        if (gapSign != 1.0)
            throw std::runtime_error("Rigid opening requires yRight >= yLeft initial orientation");
        const bool anteriorAtZMin = params.initialOpeningAnteriorEnd == "z_min";
        const double sign = anteriorAtZMin ? 1.0 : -1.0;
        const double signedLeft = sign * params.initialOpeningAngleLeftDeg;
        const double signedRight = -sign * params.initialOpeningAngleRightDeg;
        std::optional<OpeningAxis> explicitAxis;
        if (params.initialOpeningPivotYMm)
            explicitAxis=OpeningAxis{*params.initialOpeningPivotYMm,*params.initialOpeningPivotZMm};
        std::ofstream candidates(runDir / "csv" / "initial_opening_axis_candidates.csv");
        candidates << std::setprecision(17);
        const OpeningAxis axis = findOpeningAxis(geomL,geomR,anteriorAtZMin,candidates,explicitAxis);
        const double beforeAnterior=minimumPairedEndGap(geomL,geomR,anteriorAtZMin);
        const double beforePosterior=minimumPairedEndGap(geomL,geomR,!anteriorAtZMin);
        if (params.initialGeometryOnly) {
            std::ofstream before(runDir / "csv" / "initial_surface_before_rotation.csv");
            before << std::setprecision(17) << "side,i,j,node_id,x_mm,y_mm,z_mm\n";
            writeReferenceSurface(before,geomL,'L');
            writeReferenceSurface(before,geomR,'R');
        }
        const OpeningInvariants left = rotateFold(geomL,mdataL,axis,signedLeft);
        const OpeningInvariants right = rotateFold(geomR,mdataR,axis,signedRight);
        manifest << std::setprecision(17)
                 << "initial_opening_pivot_source = " << (explicitAxis ? "explicit" : "paired_anterior_nearest") << '\n'
                 << "initial_opening_pivot_y_mm = " << axis.y << '\n'
                 << "initial_opening_pivot_z_mm = " << axis.z << '\n'
                 << "initial_opening_signed_left_deg = " << signedLeft << '\n'
                 << "initial_opening_signed_right_deg = " << signedRight << '\n'
                 << "initial_opening_anterior_gap_before_mm = " << beforeAnterior << '\n'
                 << "initial_opening_posterior_gap_before_mm = " << beforePosterior << '\n'
                 << "initial_opening_anterior_paired_gap_after_mm = " << minimumPairedEndGap(geomL,geomR,anteriorAtZMin) << '\n'
                 << "initial_opening_posterior_paired_gap_after_mm = " << minimumPairedEndGap(geomL,geomR,!anteriorAtZMin) << '\n'
                 << "initial_opening_max_distance_error_mm = " << std::max(left.maxDistanceErrorMm,right.maxDistanceErrorMm) << '\n'
                 << "initial_opening_max_area_error_mm2 = " << std::max(left.maxAreaErrorMm2,right.maxAreaErrorMm2) << '\n'
                 << "initial_opening_max_mode_norm_squared_relative_error = "
                 << std::max(left.maxModeNormRelativeError,right.maxModeNormRelativeError) << '\n';
        std::cout << "[Simulation] Opening axis (y,z) = (" << axis.y << ',' << axis.z
                  << ") mm, signed angles L/R = " << signedLeft << '/' << signedRight << " deg\n";
    }

    stateL.initialize(geomL.nPoints, mdataL.nModes, params.nstep, geomL);
    stateR.initialize(geomR.nPoints, mdataR.nModes, params.nstep, geomR);

    omegaL.resize(mdataL.nModes);
    omegaR.resize(mdataR.nModes);
    for (int i = 0; i < mdataL.nModes; ++i)
        omegaL[i] = 2.0 * M_PI * mdataL.frequencies[i];
    for (int i = 0; i < mdataR.nModes; ++i)
        omegaR[i] = 2.0 * M_PI * mdataR.frequencies[i];

    fCalc.initialize();
    manifest << "effective_flow_sections = " << fCalc.harea.size() << "\n";
    manifest << std::setprecision(17)
             << "upstream_acoustic_profile = " << params.upstreamAcousticProfile << "\n"
             << "upstream_source_commit = 58cd92281aa6a36c732baa680d7817acbc98ddb2\n"
             << "subglottal_Lu_definition = "
             << (params.upstreamAcousticProfile == "legacy_main" ? "rho*dx/A" : "rho*dx/(2*A)")
             << "\n";
    std::ofstream acousticCoefficients(runDir / "csv" / "acoustic_coefficients.csv");
    acousticCoefficients << "coefficient,value,unit\n" << std::setprecision(17);
    const std::array<const char *, 9> coefficientNames{"Lui", "Cui", "Lu", "Cu", "R2",
                                                       "La",  "Ca",  "Lr", "Rr"};
    const std::array<const char *, 9> coefficientUnits{"Pa_s2_m-3", "m3_Pa-1",   "Pa_s2_m-3",
                                                       "m3_Pa-1",   "Pa_s_m-3",  "Pa_s2_m-3",
                                                       "m3_Pa-1",   "Pa_s2_m-3", "Pa_s_m-3"};
    const auto values = fCalc.diagnosticFlow().acousticCoefficients();
    for (std::size_t i = 0; i < values.size(); ++i) {
        manifest << "acoustic_" << coefficientNames[i] << " = " << values[i] << "\n";
        acousticCoefficients << coefficientNames[i] << ',' << values[i] << ','
                             << coefficientUnits[i] << '\n';
    }
    const auto& flow = fCalc.diagnosticFlow();
    const bool radiationActive = params.radiationOutputEnabled && flow.hasLipFlow();
    manifest << "radiation_output_enabled = " << params.radiationOutputEnabled << '\n'
             << "radiation_output_active = " << radiationActive << '\n'
             << "radiation_model = compact_free_space_monopole\n"
             << "radiation_distance_m = " << params.radiationDistanceM << '\n'
             << "radiation_density_kg_m3 = " << params.rho << '\n'
             << "radiation_dt_s = " << params.dt << '\n'
             << "radiation_sample_rate_hz = " << std::round(1.0 / params.dt) << '\n'
             << "radiation_difference = backward\n"
             << "radiation_propagation_delay = omitted\n"
             << "radiation_time_reference = t_n_fluid_update\n";
    if (radiationActive) {
        manifest << "radiation_initial_lip_flow_m3_s = " << flow.downstreamFlow().back() << '\n';
    }

    std::cout << "[Simulation] Initialization complete." << std::endl;
}

void Simulation::run() {
    if (params.initialGeometryOnly) {
        stateL.predictedDisp = stateL.disp;
        stateR.predictedDisp = stateR.disp;
        std::ofstream surface(runDir / "csv" / "initial_surface.csv");
        surface << std::setprecision(17) << "side,i,j,node_id,x_mm,y_mm,z_mm\n";
        writeSurface(surface, geomL, stateL, 'L');
        writeSurface(surface, geomR, stateR, 'R');
        surface.close();
        fCalc.updateChannelSections();
        fCalc.applyContactLoads(0, 1, true);
        std::ofstream sections(runDir / "csv" / "initial_channel_sections.csv");
        sections << std::setprecision(17) << "section_id,x_mm,area_mm2,gap_cubed_mm4,valid,common_span_mm\n";
        const auto& channel = fCalc.channelSections();
        for (std::size_t i = 0; i < channel.x.size(); ++i)
            sections << i << ',' << channel.x[i] << ',' << channel.area[i] << ','
                     << channel.gapCubed[i] << ',' << channel.valid[i] << ',' << channel.commonSpan[i] << '\n';
        std::ofstream stats(runDir / "csv" / "initial_contact.csv");
        const auto& grid = fCalc.contactGrid(true);
        stats << std::setprecision(17) << "M,grid_low_mm,grid_high_mm,dz_mm,";
        writeContactSummaryHeader(stats);
        stats << '\n' << params.contactAPSections << ',' << grid.low << ',' << grid.high << ',' << grid.dz << ',';
        writeContactSummary(stats, fCalc.contactSummary(true)); stats << '\n';
        std::ofstream patches(runDir / "csv" / "initial_contact_patches.csv");
        patches << std::setprecision(17) << "z_mm,x0_mm,x1_mm\n";
        for (const auto& patch : fCalc.contactPatches())
            patches << patch.z << ',' << patch.x0 << ',' << patch.x1 << '\n';
        if (params.hasInitialOpening() || params.writeDeformationVtu)
            writeVTKCombined(0,geomL,stateL,geomR,stateR,vtuResultDir.string(),1);
        return;
    }
#ifdef ENABLE_KANAYA_DIAGNOSTICS
    KanayaDiagnostics kanaya(*this);
#endif
    std::cout << "[Simulation] Running..." << std::endl;

    double time_calcArea = 0.0;
    double time_calcForce = 0.0;
    double time_f2mode = 0.0;
    double time_mode2uf_full = 0.0;
    double time_mode2uf_surface = 0.0;
    double time_calcDis = 0.0;
    double time_contactDiagnostic = 0.0;
    double time_contactValidation = 0.0;
    double time_output = 0.0;

    //DEBUG
    long long total_contact_iterations = 0;
    long long steps_no_contact_break = 0;
    long long steps_converged_break = 0;
    long long steps_reached_ncont = 0;

    long long total_mode2uf_calls = 0;
    long long total_f2mode_calls = 0;
    long long total_calcDis_calls = 0;

    int max_icont_used = 0;

    auto now = []() { return std::chrono::high_resolution_clock::now(); };

    auto elapsed_ms = [](auto t0, auto t1) {
        return std::chrono::duration<double, std::milli>(t1 - t0).count();
    };

    // nSteps+1 に対応
    stateL.qf.resize(mdataL.nModes, 0.0);
    stateL.qfdot.resize(mdataL.nModes, 0.0);
    stateL.qfddot.resize(mdataL.nModes, 0.0);

    stateR.qf.resize(mdataR.nModes, 0.0);
    stateR.qfdot.resize(mdataR.nModes, 0.0);
    stateR.qfddot.resize(mdataR.nModes, 0.0);

    int num = 0;

    const fs::path datDir = runDir / "dat";
    std::ofstream fa(datDir / "area.dat");
    std::ofstream fu(datDir / "displace.dat");
    std::ofstream fp(datDir / "pressure.dat");
    std::ofstream fpv(datDir / "pressure_vt.dat");
    std::ofstream fuv(datDir / "airflow_vt.dat");
    std::ofstream fsectionx(datDir / "section_x.dat");
    std::ofstream fgapcubed(datDir / "gap_cubed.dat");
    std::ofstream fseparation(datDir / "separation.dat");
    std::ofstream fdispXY(datDir / "displace_xy.dat");
    const fs::path contactTracePath = runDir / "csv" / "contact_summary.csv";
    std::ofstream contactTrace;
    if (params.contactDiagnosticInterval > 0) {
        contactTrace.open(contactTracePath);
        if (!contactTrace) throw std::runtime_error("Cannot open contact_summary.csv");
        contactTrace << std::setprecision(17)
                     << "step,time_s,iterations,stop_reason,force_residual,penetration_residual_m,"
                        "grid_low_mm,grid_high_mm,dz_mm,observed_max_penetration_m,";
        writeContactSummaryHeader(contactTrace); contactTrace << '\n';
    } else {
        // A normal run replaces its previous output; remove a stale summary
        // when detailed contact diagnostics are disabled.
        fs::remove(contactTracePath);
    }
    std::ofstream methodTrace;
    std::ofstream acousticTrace;
    std::ofstream pressureSchedule;
    if (params.pressureProfile != "legacy_cosine") {
        pressureSchedule.open(runDir / "csv" / "pressure_schedule.csv");
        if (!pressureSchedule)
            throw std::runtime_error("Cannot open pressure_schedule.csv");
        pressureSchedule << "step,time_s,pressure_command_pa,alpha1,alpha2,beta,R2,Rr\n"
                         << std::setprecision(17);
    }
    const char *acousticTraceFlag = std::getenv("SIMULATION_ACOUSTIC_TRACE");
    if (acousticTraceFlag && std::string(acousticTraceFlag) == "1") {
        acousticTrace.open(runDir / "csv" / "acoustic_trace.csv");
        acousticTrace << "step,time_s,Ug_m3_s,previous_Ug_m3_s,Pg_Pa,Pd0_after_Pa,Pout_Pa,lung_Pa,"
                         "NR_active,NR_converged,NR_iterations,NR_residual_Pa,NR_quadratic_Pa,NR_"
                         "viscous_Pa,NR_inertia_Pa,NR_downstream_Pa,NR_upstream_Pa";
        for (int j = 0; j <= params.N_sub; ++j)
            acousticTrace << ",Uu_" << j << "_m3_s";
        for (int j = 0; j <= params.N_sub + 1; ++j)
            acousticTrace << ",Pu_accum_" << j;
        for (int j = 0; j <= params.N_sub; ++j)
            acousticTrace << ",Pu_physical_" << j << "_Pa";
        acousticTrace << '\n' << std::setprecision(17);
    }
    if (params.glottalMethods.any()) {
        methodTrace.open(runDir / "csv" / "glottal_methods.csv");
        methodTrace << "step,time_s,area_min_index,flow_terminal_index,wall_break_index,wall_end_"
                       "index,legacy_load_end_exclusive,x_area_min_mm,x_wall_end_mm\n";
        methodTrace << std::setprecision(17);
    }
    fa << "# step  area[mm^2]\n";
    fu << "# time_s  uyL_mm  uyR_mm\n";
    fp << "# step  pressure[Pa]\n";
    fpv << "# step  outlet_pressure[Pa]\n";
    fuv << "# step  airflow[m^3/s]\n";
    fsectionx << "# step  section_x[mm]\n";
    fgapcubed << "# step  integral_g_positive_cubed[mm^4]\n";
    fseparation << "# step sep_index x_sep[mm] x_blend_end[mm] p_sep[Pa] "
                << "min_area_mm2 target_area_mm2 sep_area_mm2 used_fallback\n";
    fdispXY << "# time[s] uxL[mm] uyL[mm] uxR[mm] uyR[mm]\n";
    const double monitorTargetX = 9.2;
    const double monitorTargetZ = 8.5;
    double minDist2 = 1e100;
    int nearestIdxL = -1;
    int nearestIdxR = -1;
    int monitorI = -1;
    int monitorJ = -1;
    const int monitorNi = std::min(geomL.nxsup, geomR.nxsup);
    const int monitorNj = std::min(geomL.nsurfz, geomR.nsurfz);
    for (int i = 0; i < monitorNi; ++i) {
        for (int j = 0; j < monitorNj; ++j) {
            int idx = geomL.surfp[i][j];
            if (idx < 0 || geomR.surfp[i][j] < 0)
                continue;
            double dx = geomL.points[idx].x - monitorTargetX;
            double dz = geomL.points[idx].z - monitorTargetZ;
            double dist2 = dx * dx + dz * dz;

            if (dist2 < minDist2) {
                minDist2 = dist2;
                nearestIdxL = idx;
                nearestIdxR = geomR.surfp[i][j];
                monitorI = i;
                monitorJ = j;
            }
        }
    }
    std::cout << "Monitor surface point (i,j)=(" << monitorI << ", " << monitorJ << ")\n";
    std::cout << "Monitor Node L idx=" << geomL.points[nearestIdxL].x << ", "
              << geomL.points[nearestIdxL].y << ", " << geomL.points[nearestIdxL].z << "\n";
    std::cout << "Monitor Node R idx=" << geomR.points[nearestIdxR].x << ", "
              << geomR.points[nearestIdxR].y << ", " << geomR.points[nearestIdxR].z << "\n";

    stateL.mode2uf(geomL, mdataL, 0);
    stateL.uf2u();
    stateR.mode2uf(geomR, mdataR, 0);
    stateR.uf2u();

    std::vector<double> soundSignal;
    soundSignal.reserve(params.nstep);

    const auto& acousticFlow = fCalc.diagnosticFlow();
    std::optional<LipRadiation> radiation;
    std::ofstream radiationCsv;
    std::vector<double> lipFlowSignal, radiatedSoundSignal;
    if (params.radiationOutputEnabled) {
        if (acousticFlow.hasLipFlow()) {
            radiation.emplace(params.rho, params.radiationDistanceM, params.dt,
                              acousticFlow.downstreamFlow().back());
            radiationCsv.open(runDir / "csv" / "radiation_acoustics.csv");
            if (!radiationCsv) throw std::runtime_error("Cannot open radiation_acoustics.csv");
            radiationCsv << "step,time_s,glottal_flow_m3_s,lip_flow_m3_s,lip_flow_derivative_m3_s2,"
                            "outlet_pressure_Pa,radiated_pressure_Pa\n" << std::setprecision(17);
            lipFlowSignal.reserve(params.nstep);
            radiatedSoundSignal.reserve(params.nstep);
        } else {
            std::cerr << "[Radiation] WARNING: no active vocal-tract lip flow; radiation output disabled.\n";
        }
    }

    //writeVTKCombined(num, geomL, stateL, geomR, stateR, "../result", 1);
    //num++;
    std::cout << "[Simulation] Output step 0 (Initial State)." << std::endl;

    auto withContactFailureSnapshot = [&](auto operation) {
        try {
            operation();
        } catch (const std::exception&) {
            std::ofstream surface(runDir / "csv" / "failed_contact_surface.csv");
            surface << std::setprecision(17) << "side,i,j,node_id,x_mm,y_mm,z_mm\n";
            writeSurface(surface, geomL, stateL, 'L');
            writeSurface(surface, geomR, stateR, 'R');
            throw;
        }
    };
    for (int n = 0; n < params.nstep; n++) {
        double t = n * params.dt;

        // 面積・角度の更新 (左右の相対距離で計算)
        {
            auto t0 = now();
            try {
                fCalc.updateChannelSections();
            } catch (const std::exception &error) {
                // Add time context without changing geometry or solver state.
                std::cerr << "[ChannelSections] time_s=" << t << " step=" << n << ": "
                          << error.what() << std::endl;
                throw;
            }
            auto t1 = now();
            time_calcArea += elapsed_ms(t0, t1);
        }

        // 圧力の計算と、左右への力の分配
#ifdef ENABLE_KANAYA_DIAGNOSTICS
        kanaya.beginStep(n, t);
#endif
        {
            auto t0 = now();
            fCalc.applyFluidLoads(t, n);
            auto t1 = now();
            time_calcForce += elapsed_ms(t0, t1);
        }
#ifdef ENABLE_KANAYA_DIAGNOSTICS
        kanaya.afterFluid();
#endif
        if (pressureSchedule.is_open() && (n % params.nwrite == 0 || n == params.nstep - 1)) {
            const auto &flow = fCalc.diagnosticFlow();
            const auto coeff = flow.pressureDependentCoefficients();
            pressureSchedule << n << ',' << t << ',' << flow.lungPressure();
            for (double value : coeff)
                pressureSchedule << ',' << value;
            pressureSchedule << '\n';
        }
        if (params.glottalMethods.any())
            methodTrace << n << ',' << t << ',' << fCalc.minimumSectionIndex() << ','
                        << fCalc.flowTerminalIndex() << ',' << fCalc.pressureRecoveryIndex() << ','
                        << fCalc.separationIndex() << ',' << fCalc.legacyLoadEndExclusive() << ','
                        << fCalc.sectionX(fCalc.minimumSectionIndex()) << ',' << fCalc.separationX()
                        << '\n';
        if (acousticTrace.is_open()) {
            const auto &flow = fCalc.diagnosticFlow();
            const auto &nr = flow.newtonTrace();
            const auto c = flow.acousticCoefficients();
            acousticTrace << n << ',' << t << ',' << flow.flowRate() << ',' << nr.previousFlow
                          << ',' << flow.glottalPressure() << ','
                          << flow.downstreamPressure().front() << ',' << flow.outletPressure()
                          << ',' << flow.lungPressure() << ',' << nr.active << ',' << nr.converged
                          << ',' << nr.iterations << ',' << nr.residual;
            for (double value : nr.terms)
                acousticTrace << ',' << value;
            for (double value : flow.upstreamFlow())
                acousticTrace << ',' << value;
            for (double value : flow.upstreamPressure())
                acousticTrace << ',' << value;
            for (int j = 0; j <= params.N_sub; ++j)
                acousticTrace << ','
                              << params.dt / (j == 0 ? c[1] : c[3]) * flow.upstreamPressure()[j];
            acousticTrace << '\n';
        }

        if (n % 5 == 0) {
            fa << std::setw(4) << n;
            fp << std::setw(4) << n;
            fsectionx << std::setw(4) << n;
            fgapcubed << std::setw(4) << n;
            for (int i = 0; i < static_cast<int>(fCalc.harea.size()); ++i) {
                fa << " " << std::setw(8) << fCalc.harea[i] << " ";
                fp << " " << std::setw(8) << fCalc.psurf[i] << " ";
                fsectionx << " " << std::setw(8) << fCalc.sectionX(i) << " ";
                fgapcubed << " " << std::setw(8) << fCalc.sectionGapCubed(i) << " ";
            }
            fa << "\n";
            fp << "\n";
            fsectionx << "\n";
            fgapcubed << "\n";
            fseparation << n << " " << fCalc.separationIndex() << " " << fCalc.separationX() << " "
                        << fCalc.separationBlendEndX() << " " << fCalc.separationPressure() << " "
                        << fCalc.separationMinArea() << " " << fCalc.separationTargetArea() << " "
                        << fCalc.separationArea() << " "
                        << static_cast<int>(fCalc.separationUsedFallback()) << "\n";
            fu << t << " " << stateL.disp[nearestIdxL].uy - geomL.points[nearestIdxL].y << " "
               << stateR.disp[nearestIdxR].uy - geomR.points[nearestIdxR].y << "\n";
            fdispXY << t << " " << stateL.disp[nearestIdxL].ux - geomL.points[nearestIdxL].x << " "
                    << stateL.disp[nearestIdxL].uy - geomL.points[nearestIdxL].y << " "
                    << stateR.disp[nearestIdxR].ux - geomR.points[nearestIdxR].x << " "
                    << stateR.disp[nearestIdxR].uy - geomR.points[nearestIdxR].y << "\n";
            fpv << n << " " << fCalc.outletPressure() << "\n";
            fuv << n << " " << fCalc.currentUg << "\n";
        }

        int icont_used_this_step = 0;
        bool broke_by_convergence = false;
        bool broke_by_no_contact = false;

        fCalc.resetPreviousContactForce();

        // --- 接触反復計算 ---
        for (int icont = 1; icont <= params.ncont; ++icont) {

            icont_used_this_step = icont;
            total_contact_iterations++;

            // 1. モード力への変換 (L / R)
            {
                auto t0 = now();
                fCalc.projectLoadsToModes();
                auto t1 = now();
                time_f2mode += elapsed_ms(t0, t1);
            }
            total_f2mode_calls++;

            // Newmark parameters
            const double newmark_beta = 0.275625;
            const double newmark_gamma = 0.55;

// 2. 時間積分 (左声帯 L)
#pragma omp parallel for schedule(static)
            for (int i = 0; i < mdataL.nModes; ++i) {
                double f = fCalc.fiL[i];
                double q = stateL.q[i];
                double qdot = stateL.qdot[i];
                double qdd = stateL.qddot[i];
                double omega = omegaL[i];

                double qf, qfdot, qfddot;
                integrator.newmarkStep(f, q, qdot, qdd, params.dt, omega, params.zetaL,
                                       newmark_beta, newmark_gamma, qf, qfdot, qfddot);

                stateL.qf[i] = qf;
                stateL.qfdot[i] = qfdot;
                stateL.qfddot[i] = qfddot;
            }

// 3. 時間積分 (右声帯 R)
#pragma omp parallel for schedule(static)
            for (int i = 0; i < mdataR.nModes; ++i) {
                double f = fCalc.fiR[i];
                double q = stateR.q[i];
                double qdot = stateR.qdot[i];
                double qdd = stateR.qddot[i];
                double omega = omegaR[i];

                double qf, qfdot, qfddot;
                integrator.newmarkStep(f, q, qdot, qdd, params.dt, omega, params.zetaR,
                                       newmark_beta, newmark_gamma, qf, qfdot, qfddot);

                stateR.qf[i] = qf;
                stateR.qfdot[i] = qfdot;
                stateR.qfddot[i] = qfddot;
            }

            // 4. モード変位 → 節点変位 (L / R)
            {
                auto t0 = now();
                stateL.mode2ufSurface(geomL, mdataL, n + 1);
                stateR.mode2ufSurface(geomR, mdataR, n + 1);
                auto t1 = now();
                time_mode2uf_surface += elapsed_ms(t0, t1);
            }
            total_mode2uf_calls += 2;

            // 5. 接触判定とめり込み力計算 (L / R 相対計算)
            {
                auto t0 = now();
                withContactFailureSnapshot([&] { fCalc.applyContactLoads(n, icont); });
                auto t1 = now();
                time_calcDis += elapsed_ms(t0, t1);
            }
            total_calcDis_calls++;

            // 収束判定
            if (fCalc.contactFlag && fCalc.contact_force_residual < 1.0e-4 &&
                fCalc.contact_penetration_residual < 1.0e-7) {
                broke_by_convergence = true;
                break;
            }
            if (!fCalc.contactFlag) {
                broke_by_no_contact = true;
                break;
            }
        }

        // applyContactLoads() has just replaced the contact iterate in the
        // surface load.  Solve once more from the committed t_n state so the
        // displacement that is finally committed is produced by that exact
        // final load (also covers contact disappearance and ncont == 0).
        {
            auto t0 = now();
            fCalc.projectLoadsToModes();
            auto t1 = now();
            time_f2mode += elapsed_ms(t0, t1);
        }
        ++total_f2mode_calls;
#ifdef ENABLE_KANAYA_DIAGNOSTICS
        kanaya.adoptedContact();
#endif

        constexpr double newmark_beta_final = 0.275625;
        constexpr double newmark_gamma_final = 0.55;
#pragma omp parallel for schedule(static)
        for (int i = 0; i < mdataL.nModes; ++i) {
            integrator.newmarkStep(fCalc.fiL[i], stateL.q[i], stateL.qdot[i], stateL.qddot[i],
                                   params.dt, omegaL[i], params.zetaL, newmark_beta_final,
                                   newmark_gamma_final, stateL.qf[i], stateL.qfdot[i],
                                   stateL.qfddot[i]);
        }
#pragma omp parallel for schedule(static)
        for (int i = 0; i < mdataR.nModes; ++i) {
            integrator.newmarkStep(fCalc.fiR[i], stateR.q[i], stateR.qdot[i], stateR.qddot[i],
                                   params.dt, omegaR[i], params.zetaR, newmark_beta_final,
                                   newmark_gamma_final, stateR.qf[i], stateR.qfdot[i],
                                   stateR.qfddot[i]);
        }
        {
            auto t0 = now();
            stateL.mode2uf(geomL, mdataL, n + 1);
            stateR.mode2uf(geomR, mdataR, n + 1);
            auto t1 = now();
            time_mode2uf_full += elapsed_ms(t0, t1);
        }
        total_mode2uf_calls += 2;

        const bool sampleContact = params.contactDiagnosticInterval > 0
            && n % params.contactDiagnosticInterval == 0;
        if (sampleContact) {
            auto t0 = now();
            withContactFailureSnapshot([&] {
                fCalc.applyContactLoads(n, icont_used_this_step + 1, true);
            });
            const auto& grid = fCalc.contactGrid(true);
            contactTrace << n << ',' << (n+1)*params.dt << ',' << icont_used_this_step << ','
                         << (broke_by_convergence ? "converged" : broke_by_no_contact ? "no_contact" : "limit") << ','
                         << fCalc.contact_force_residual << ',' << fCalc.contact_penetration_residual << ','
                         << grid.low << ',' << grid.high << ',' << grid.dz << ','
                         << fCalc.contactSummary(true).maxPenetration << ',';
            writeContactSummary(contactTrace, fCalc.contactSummary());
            contactTrace << '\n';
            time_contactDiagnostic += elapsed_ms(t0, now());
        } else if (params.contactMethod == "projected_z_3d") {
            // Check the exact final prediction on every step, independently
            // of whether detailed contact observations are requested.
            auto t0 = now();
            withContactFailureSnapshot([&] {
                fCalc.validateContactPrediction(n, icont_used_this_step + 1);
            });
            time_contactValidation += elapsed_ms(t0, now());
        }

        max_icont_used = std::max(max_icont_used, icont_used_this_step);

        if (broke_by_convergence) {
            steps_converged_break++;
        } else if (broke_by_no_contact) {
            steps_no_contact_break++;
        } else {
            steps_reached_ncont++;
        }

        // 状態の確定
#ifdef ENABLE_KANAYA_DIAGNOSTICS
        kanaya.endStep(icont_used_this_step, broke_by_convergence  ? 1
                                             : broke_by_no_contact ? 2
                                                                   : 3);
#endif
        stateL.uf2u();
        stateR.uf2u();
        auto t0 = now();

        // 3Dモデル出力
        if (params.writeDeformationVtu && n % 20 == 0 && params.nstep - n <= 5000) {
            writeVTKCombined(num, geomL, stateL, geomR, stateR, vtuResultDir.string(), 20);
            num++;
        }

        // The acoustic sample belongs to the same t_n fluid update as the
        // other scalar outputs above.
        soundSignal.push_back(fCalc.outletPressure());
        if (radiation) {
            // The acoustic state is updated once by applyFluidLoads and is
            // unchanged throughout the subsequent contact iterations.
            const double lipFlow = acousticFlow.downstreamFlow().back();
            const auto sample = radiation->update(lipFlow);
            if (!std::isfinite(sample.flowDerivative) || !std::isfinite(sample.pressure)) {
                throw std::runtime_error("Nonfinite radiation sample at step " + std::to_string(n));
            }
            lipFlowSignal.push_back(lipFlow);
            radiatedSoundSignal.push_back(sample.pressure);
            radiationCsv << n << ',' << t << ',' << acousticFlow.flowRate() << ',' << lipFlow << ','
                         << sample.flowDerivative << ',' << soundSignal.back() << ',' << sample.pressure << '\n';
        }
        auto t1 = now();
        time_output += elapsed_ms(t0, t1);
    }
    WavWriter::save(soundSignal, params.dt, (runDir / "wav" / "test_sound.wav").string());
    if (radiation) {
        radiationCsv.close();
        if (!radiationCsv) throw std::runtime_error("Failed to write radiation_acoustics.csv");
        WavWriter::save(lipFlowSignal, params.dt, (runDir / "wav" / "lip_flow.wav").string());
        WavWriter::save(radiatedSoundSignal, params.dt, (runDir / "wav" / "radiated_sound.wav").string());
    }
#ifdef ENABLE_KANAYA_DIAGNOSTICS
    kanaya.finish();
#endif

    std::cout << "\n=== Timing Summary ===\n";
    std::cout << "calcArea  : " << time_calcArea << " ms\n";
    std::cout << "calcForce : " << time_calcForce << " ms\n";
    std::cout << "f2mode    : " << time_f2mode << " ms\n";
    std::cout << "mode2uf_full    : " << time_mode2uf_full << " ms\n";
    std::cout << "mode2uf_surface : " << time_mode2uf_surface << " ms\n";
    std::cout << "calcDis   : " << time_calcDis << " ms\n";
    std::cout << "contactDiagnostic : " << time_contactDiagnostic << " ms\n";
    std::cout << "contactValidation : " << time_contactValidation << " ms\n";
    std::cout << "output    : " << time_output << " ms\n";
    std::cout << "for all   : "
              << (time_calcArea + time_calcDis + time_calcForce + time_f2mode + time_mode2uf_full +
                  time_mode2uf_surface + time_output + time_contactDiagnostic + time_contactValidation) /
                         60000
              << " min\n";

    std::cout << "\n=== Contact Iteration Summary ===\n";
    std::cout << "total contact iterations : " << total_contact_iterations << "\n";
    std::cout << "avg icont per step       : "
              << static_cast<double>(total_contact_iterations) / params.nstep << "\n";
    std::cout << "max icont used           : " << max_icont_used << "\n";
    std::cout << "steps no contact break   : " << steps_no_contact_break << "\n";
    std::cout << "steps converged break    : " << steps_converged_break << "\n";
    std::cout << "steps reached ncont      : " << steps_reached_ncont << "\n";
    std::cout << "f2mode calls             : " << total_f2mode_calls << "\n";
    std::cout << "mode2uf calls            : " << total_mode2uf_calls << "\n";
    std::cout << "calcDis calls            : " << total_calcDis_calls << "\n";

    std::cout << "[Simulation] Run complete." << std::endl;
}

void Simulation::writeVTKCombined(int step, const Geometry &geomL, const State &stateL,
                                  const Geometry &geomR, const State &stateR,
                                  const std::string &rdir, int nwrite) {
    // ファイル名 (例: deform_combined0000.vtu)
    std::ostringstream num;
    num << std::setw(4) << std::setfill('0') << step;
    std::string filename = rdir + "/deform_combined" + num.str() + ".vtu";

    std::filesystem::create_directories(rdir);
    std::ofstream fout(filename);
    if (!fout) {
        std::cerr << "Error: cannot open " << filename << std::endl;
        return;
    }

    std::cout << "step: " << step * nwrite << std::endl;
    std::cout << "output: " << filename << std::endl;

    int totalPoints = geomL.nPoints + geomR.nPoints;
    int totalCells = geomL.nCells + geomR.nCells;

    fout << "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" "
            "header_type=\"UInt64\">\n";
    fout << "  <UnstructuredGrid>\n";
    fout << "    <Piece NumberOfPoints=\"" << totalPoints << "\" NumberOfCells=\"" << totalCells
         << "\">\n";

    // ==========================================
    // 1. Points (頂点座標)
    // ==========================================
    fout << "      <Points>\n";
    fout << "        <DataArray type=\"Float64\" Name=\"Points\" NumberOfComponents=\"3\" "
            "format=\"ascii\">\n";

    // 左声帯の座標
    for (int i = 0; i < geomL.nPoints; i++) {
        fout << std::scientific << std::setprecision(15) << stateL.disp[i].ux << " "
             << stateL.disp[i].uy << " " << stateL.disp[i].uz << "\n";
    }
    // 右声帯の座標
    for (int i = 0; i < geomR.nPoints; i++) {
        fout << std::scientific << std::setprecision(15) << stateR.disp[i].ux << " "
             << stateR.disp[i].uy << " " << stateR.disp[i].uz << "\n";
    }
    fout << "        </DataArray>\n";
    fout << "      </Points>\n";

    // ==========================================
    // 2. Cells (セル情報)
    // ==========================================
    fout << "      <Cells>\n";

    // --- Connectivity (どの頂点が繋がっているか) ---
    fout << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    // 左声帯
    for (int i = 0; i < geomL.nCells; i++) {
        int nverts = geomL.jtypes[geomL.types[i]];
        for (int j = 0; j < nverts; j++) {
            fout << geomL.connect[i][j] << " ";
        }
        fout << "\n";
    }
    // 右声帯（※左声帯の頂点数 geomL.nPoints 分だけインデックスをズラす）
    for (int i = 0; i < geomR.nCells; i++) {
        int nverts = geomR.jtypes[geomR.types[i]];
        for (int j = 0; j < nverts; j++) {
            fout << geomR.connect[i][j] + geomL.nPoints << " ";
        }
        fout << "\n";
    }
    fout << "        </DataArray>\n";

    // --- Offsets (累計頂点数) ---
    fout << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    long long lastOffsetL = 0;
    // 左声帯
    for (int i = 0; i < geomL.nCells; i++) {
        fout << geomL.offsets[i] << "\n";
        if (i == geomL.nCells - 1) {
            lastOffsetL = geomL.offsets[i]; // 左声帯の最後のオフセット値を記憶
        }
    }
    // 右声帯（※左声帯の最後のオフセット値を足し合わせる）
    for (int i = 0; i < geomR.nCells; i++) {
        fout << lastOffsetL + geomR.offsets[i] << "\n";
    }
    fout << "        </DataArray>\n";

    // --- Types (セルの種類) ---
    fout << "        <DataArray type=\"Int64\" Name=\"types\" format=\"ascii\">\n";
    for (int i = 0; i < geomL.nCells; i++) {
        fout << geomL.types[i] << "\n";
    }
    for (int i = 0; i < geomR.nCells; i++) {
        fout << geomR.types[i] << "\n";
    }
    fout << "        </DataArray>\n";
    fout << "      </Cells>\n";

    fout << "    </Piece>\n";
    fout << "  </UnstructuredGrid>\n";
    fout << "</VTKFile>\n";

    fout.close();
}
