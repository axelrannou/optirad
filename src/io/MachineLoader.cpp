#include "MachineLoader.hpp"
#include "utils/Logger.hpp"

#include <nlohmann/json.hpp>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <filesystem>
#include <algorithm>

#ifndef OPTIRAD_DATA_DIR
#define OPTIRAD_DATA_DIR "."
#endif

namespace optirad {

using json = nlohmann::json;
namespace fs = std::filesystem;

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

Machine MachineLoader::load(const std::string& radiationMode,
                            const std::string& machineName,
                            const std::string& dataDir) {
    // Try folder-based path first: {dataDir}/machines/{machineName}/{machineName}.json
    std::string folderPath = dataDir + "/machines/" + machineName + "/" + machineName + ".json";
    if (fs::exists(folderPath)) {
        Logger::info("MachineLoader: found folder-based machine at " + folderPath);
        return loadFromFile(folderPath);
    }

    // Fallback to flat file: {dataDir}/machines/machine_{radiationMode}_{machineName}.json
    std::string flatPath = dataDir + "/machines/machine_" + radiationMode + "_" + machineName + ".json";
    return loadFromFile(flatPath);
}

Machine MachineLoader::load(const std::string& radiationMode,
                            const std::string& machineName) {
    return load(radiationMode, machineName, OPTIRAD_DATA_DIR);
}

Machine MachineLoader::loadFromFile(const std::string& filePath) {
    Logger::info("Loading machine from: " + filePath);

    std::ifstream file(filePath);
    if (!file.is_open()) {
        throw std::runtime_error("MachineLoader: cannot open file: " + filePath);
    }

    json j;
    try {
        j = json::parse(file);
    } catch (const json::exception& e) {
        // json::exception, not just parse_error: a numeric literal that overflows the double range
        // (1e400) fails in the lexer as out_of_range.406, and the raw message names no file.
        throw std::runtime_error("MachineLoader: JSON parse error in " + filePath + ": " + e.what());
    }

    Machine machine;

    // A derived beam model ("inherits": base name) starts from the base machine file in the same folder, then
    // overrides only the keys it defines.
    if (j.contains("inherits")) {
        static thread_local int depth = 0;
        if (depth >= 4) throw std::runtime_error("MachineLoader: 'inherits' chain too deep in " + filePath);
        std::string mode = "photons";
        if (j.contains("meta") && j["meta"].contains("radiationMode"))
            mode = j["meta"]["radiationMode"].get<std::string>();
        const std::string basePath = (fs::path(filePath).parent_path() /
            ("machine_" + mode + "_" + j["inherits"].get<std::string>() + ".json")).string();
        ++depth;
        try {
            machine = loadFromFile(basePath);
        } catch (...) {
            --depth;
            throw;
        }
        --depth;
    }

    // Auto-detect schema: "machine" key = phase-space, "meta" key = generic
    if (j.contains("machine")) {
        // Get the directory containing the JSON file for IAEA file discovery
        std::string jsonDir = fs::path(filePath).parent_path().string();
        loadPhaseSpaceMachine(j, jsonDir, machine, filePath);
    } else {
        loadGenericMachine(j, machine, filePath);
    }

    // Primary gate for MLC.leaf_transmission. Strict json::parse already rejects NaN/Infinity literals with
    // parse_error.101, so a bad literal never reaches this check from a file; the finiteness test is here
    // because MachineGeometry can also be populated programmatically (GUI, in-code defaults, non-strict
    // parsing), where a NaN's range comparisons are all false and would silently disable the transmission
    // model downstream. Reject here, where the file name is known, so a bad machine file fails at load.
    const double leafTransmission = machine.getGeometry().leafTransmission;
    if (std::isnan(leafTransmission) || std::isinf(leafTransmission) ||
        leafTransmission < 0.0 || leafTransmission >= 1.0) {
        throw std::runtime_error("MachineLoader: invalid MLC.leaf_transmission value in " + filePath +
            " (must be finite and in [0, 1), e.g. 0.018 for 1.8 % primary transmission at 6 MV)");
    }

    // Primary gate for the absolute MU calibration, same style as leaf_transmission. Strict json::parse
    // rejects NaN/Infinity literals with parse_error.101, so a bad literal never reaches this check from a
    // file; the finiteness test is here because MachineData can also be populated programmatically (GUI,
    // in-code defaults, non-strict parsing), where a NaN's comparisons are all false. The range is the real
    // protection: a stray decimal-place error (0.0876 instead of 0.876) would silently scale every dose by
    // an order of magnitude. Absent key = 1.0, so every shipped machine file passes.
    const double outputCGyPerMU = machine.getData().outputCGyPerMU;
    if (std::isnan(outputCGyPerMU) || std::isinf(outputCGyPerMU) ||
        outputCGyPerMU < 0.5 || outputCGyPerMU > 2.0) {
        throw std::runtime_error("MachineLoader: invalid output_cGy_per_MU value in " + filePath +
            " (must be finite and in [0.5, 2.0] cGy/MU; omit the key for a beam commissioned to 1 cGy/MU)");
    }

    // Which curve this machine will dose on, stated at load. No range gate is needed here: a
    // HuToRedCurve only exists if fromKnots accepted it, so an out-of-range curve cannot reach this
    // line from a file or from code. Status of a file-supplied curve: docs/core.md.
    const HuToRedCurve& huToRed = machine.getData().huToRed;
    Logger::info(huToRed == HuToRedCurve::defaultCurve()
        ? "MachineLoader: '" + machine.getName() + "' doses on the shipped HU->RED curve (generic, uncalibrated)"
        : "MachineLoader: '" + machine.getName() + "' supplies hu_to_red with " +
          std::to_string(huToRed.knots().size()) + " knots (generic, uncalibrated - see docs/core.md)");

    Logger::info("Machine '" + machine.getName() + "' loaded successfully (" +
                 machine.getRadiationMode() + ", SAD=" + std::to_string(machine.getSAD()) +
                 "mm, type=" + (machine.isPhaseSpace() ? "PhaseSpace" : "Generic") + ")");
    return machine;
}

// ---------------------------------------------------------------------------
// HU -> relative electron density curve
// ---------------------------------------------------------------------------

namespace {

// The one place the hu_to_red spelling is read, shared by both schemas. Knots are read as JSON
// numbers rather than through get<int>; see the range check below for why.
HuToRedCurve parseHuToRedCurve(const json& jknots, const std::string& key, const std::string& filePath) {
    if (!jknots.is_array()) {
        throw std::runtime_error("MachineLoader: '" + key + "' in " + filePath + " must be an array of "
            "{\"hu\": -1000, \"red\": 0.001} knots ascending in hu, at least 2 of them");
    }

    std::vector<HuToRedCurve::Knot> knots;
    knots.reserve(jknots.size());
    for (const auto& entry : jknots) {
        if (!entry.is_object() || !entry.contains("hu") || !entry.contains("red")) {
            throw std::runtime_error("MachineLoader: '" + key + "' in " + filePath + " has an entry that is "
                "not an {\"hu\": int, \"red\": double} object");
        }
        const json& jhu = entry["hu"];
        if (!jhu.is_number_integer()) {
            throw std::runtime_error("MachineLoader: '" + key + "' in " + filePath + " has a non-integer hu; "
                "hu is a CT Hounsfield value and must be written as an integer, e.g. -700");
        }
        // Range-checked here rather than left to fromKnots, and read as a double rather than an
        // integer: nlohmann's get<int> wraps silently, and a wrapped value can land back inside the
        // accepted band - 2^32-4000 becomes -4000, and 2^64-1 read as int64 becomes -1. A knot that
        // quietly became a different HU re-shapes the whole mapping instead of failing, and no later
        // check can tell. This gate is also what makes the narrowing below defined.
        const double huValue = jhu.get<double>();
        if (huValue < std::numeric_limits<std::int16_t>::min() ||
            huValue > std::numeric_limits<std::int16_t>::max()) {
            throw std::runtime_error("MachineLoader: '" + key + "' in " + filePath + " has an hu of " +
                jhu.dump() + ", outside the int16 range a CT stores HU in");
        }
        const json& jred = entry["red"];
        if (!jred.is_number()) {
            throw std::runtime_error("MachineLoader: '" + key + "' in " + filePath + " has a red that is not a "
                "number; red is a relative electron density, e.g. 0.300");
        }
        knots.push_back({static_cast<int>(huValue), jred.get<double>()});
    }

    try {
        return HuToRedCurve::fromKnots(std::move(knots));
    } catch (const std::invalid_argument& e) {
        throw std::runtime_error("MachineLoader: '" + key + "' in " + filePath + " is not a usable HU->RED "
            "curve (" + e.what() + "). Example: [{\"hu\": -1000, \"red\": 0.001}, {\"hu\": 0, \"red\": 1.0}, "
            "{\"hu\": 1000, \"red\": 1.4}]");
    }
}

} // namespace

// ---------------------------------------------------------------------------
// Generic machine loader (traditional "meta"/"data"/"constraints" schema)
// ---------------------------------------------------------------------------

void MachineLoader::loadGenericMachine(const json& j, Machine& machine, const std::string& filePath) {
    // ── Meta ──────────────────────────────────────────────────────────────
    if (j.contains("meta")) {
        const auto& jm = j["meta"];
        MachineMeta meta = machine.getMeta();
        meta.machineType = MachineType::Generic;
        if (jm.contains("radiationMode")) meta.radiationMode = jm["radiationMode"].get<std::string>();
        if (jm.contains("dataType"))      meta.dataType      = jm["dataType"].get<std::string>();
        if (jm.contains("created_on"))    meta.createdOn      = jm["created_on"].get<std::string>();
        if (jm.contains("created_by"))    meta.createdBy      = jm["created_by"].get<std::string>();
        if (jm.contains("description"))   meta.description    = jm["description"].get<std::string>();
        if (jm.contains("name"))          meta.name           = jm["name"].get<std::string>();
        if (jm.contains("SAD"))           meta.SAD            = jm["SAD"].get<double>();
        if (jm.contains("SCD"))           meta.SCD            = jm["SCD"].get<double>();
        if (jm.contains("fluenceMode"))   meta.fluenceMode    = jm["fluenceMode"].get<std::string>();
        machine.setMeta(meta);
    }

    // ── Data ─────────────────────────────────────────────────────────────
    if (j.contains("data")) {
        const auto& jd = j["data"];
        MachineData data = machine.getData();

        if (jd.contains("energy"))           data.energy           = jd["energy"].get<double>();
        if (jd.contains("m"))                data.m                = jd["m"].get<double>();
        if (jd.contains("penumbraFWHMatIso")) data.penumbraFWHMatIso = jd["penumbraFWHMatIso"].get<double>();
        if (jd.contains("useCustomPrimaryFluence"))
            data.useCustomPrimaryFluence = jd["useCustomPrimaryFluence"].get<bool>();
        if (jd.contains("extraAttenuation")) data.extraAttenuation = jd["extraAttenuation"].get<double>();
        if (jd.contains("extraAttenuationRefDepth"))
            data.extraAttenuationRefDepth = jd["extraAttenuationRefDepth"].get<double>();
        if (jd.contains("output_cGy_per_MU")) {
            try {
                data.outputCGyPerMU = jd["output_cGy_per_MU"].get<double>();
            } catch (const json::type_error& e) {
                throw std::runtime_error("MachineLoader: 'data.output_cGy_per_MU' in " + filePath +
                    " must be a number (cGy per MU at reference, e.g. 0.876): " + e.what());
            }
        }

        // Absent key leaves the shipped curve in place, which is what every shipped machine file does.
        if (jd.contains("hu_to_red")) {
            data.huToRed = parseHuToRedCurve(jd["hu_to_red"], "data.hu_to_red", filePath);
        }

        if (jd.contains("betas") && jd["betas"].is_array()) {
            const auto& jb = jd["betas"];
            for (size_t i = 0; i < std::min(jb.size(), size_t(3)); ++i) {
                data.betas[i] = jb[i].get<double>();
            }
        }

        if (jd.contains("primaryFluence") && jd["primaryFluence"].is_array()) {
            data.primaryFluence.clear();
            data.primaryFluence.reserve(jd["primaryFluence"].size());
            for (const auto& entry : jd["primaryFluence"]) {
                if (entry.is_array() && entry.size() >= 2) {
                    data.primaryFluence.push_back({entry[0].get<double>(), entry[1].get<double>()});
                }
            }
        }

        if (jd.contains("kernelPos") && jd["kernelPos"].is_array()) {
            data.kernelPos.clear();
            data.kernelPos.reserve(jd["kernelPos"].size());
            for (const auto& v : jd["kernelPos"]) {
                data.kernelPos.push_back(v.get<double>());
            }
        }

        if (jd.contains("kernel") && jd["kernel"].is_array()) {
            data.kernel.clear();
            data.kernel.reserve(jd["kernel"].size());
            for (const auto& jk : jd["kernel"]) {
                KernelEntry entry;
                if (jk.contains("SSD")) entry.SSD = jk["SSD"].get<double>();

                if (jk.contains("kernel1") && jk["kernel1"].is_array()) {
                    entry.kernel1.reserve(jk["kernel1"].size());
                    for (const auto& v : jk["kernel1"]) entry.kernel1.push_back(v.get<double>());
                }
                if (jk.contains("kernel2") && jk["kernel2"].is_array()) {
                    entry.kernel2.reserve(jk["kernel2"].size());
                    for (const auto& v : jk["kernel2"]) entry.kernel2.push_back(v.get<double>());
                }
                if (jk.contains("kernel3") && jk["kernel3"].is_array()) {
                    entry.kernel3.reserve(jk["kernel3"].size());
                    for (const auto& v : jk["kernel3"]) entry.kernel3.push_back(v.get<double>());
                }

                data.kernel.push_back(std::move(entry));
            }
        }

        machine.setData(data);

        Logger::info("Machine data loaded: " + std::to_string(data.primaryFluence.size()) +
                     " fluence entries, " + std::to_string(data.kernel.size()) +
                     " kernel entries, " + std::to_string(data.kernelPos.size()) +
                     " kernel positions");
    }

    // ── Constraints ──────────────────────────────────────────────────────
    if (j.contains("constraints")) {
        const auto& jc = j["constraints"];
        MachineConstraints constraints = machine.getConstraints();

        if (jc.contains("gantryRotationSpeed") && jc["gantryRotationSpeed"].is_array()) {
            const auto& v = jc["gantryRotationSpeed"];
            if (v.size() >= 2) constraints.gantryRotationSpeed = {v[0].get<double>(), v[1].get<double>()};
        }
        if (jc.contains("leafSpeed") && jc["leafSpeed"].is_array()) {
            const auto& v = jc["leafSpeed"];
            if (v.size() >= 2) constraints.leafSpeed = {v[0].get<double>(), v[1].get<double>()};
        }
        if (jc.contains("monitorUnitRate") && jc["monitorUnitRate"].is_array()) {
            const auto& v = jc["monitorUnitRate"];
            if (v.size() >= 2) constraints.monitorUnitRate = {v[0].get<double>(), v[1].get<double>()};
        }

        machine.setConstraints(constraints);

        // Pencil-beam machines state their maximum dose rate only as a constraint.
        MachineGeometry geom = machine.getGeometry();
        geom.doseRateMUPerMin = constraints.monitorUnitRate[1] * 60.0;
        machine.setGeometry(geom);
    }

    // ── MLC (optional for generic machines) ───────────────────────────────────
    if (j.contains("MLC")) {
        const auto& jmlc = j["MLC"];
        MachineGeometry geom = machine.getGeometry();

        if (jmlc.contains("type")) geom.mlcType = jmlc["type"].get<std::string>();
        if (jmlc.contains("num_leaves")) geom.numLeaves = jmlc["num_leaves"].get<int>();
        if (jmlc.contains("max_travel_mm")) geom.maxLeafTravel = jmlc["max_travel_mm"].get<double>();
        if (jmlc.contains("interdigitation")) geom.interdigitation = jmlc["interdigitation"].get<bool>();
        if (jmlc.contains("num_inner_pairs")) geom.numInnerPairs = jmlc["num_inner_pairs"].get<int>();
        if (jmlc.contains("leaf_width_mm") && jmlc["leaf_width_mm"].is_array()) {
            geom.leafWidths.clear();
            for (const auto& w : jmlc["leaf_width_mm"]) {
                geom.leafWidths.push_back(w.get<double>());
            }
        }
        if (jmlc.contains("leaf_position_resolution_mm"))
            geom.leafPositionResolution = jmlc["leaf_position_resolution_mm"].get<double>();
        if (jmlc.contains("tongue_and_groove_width_mm"))
            geom.tongueAndGrooveWidth = jmlc["tongue_and_groove_width_mm"].get<double>();
        if (jmlc.contains("leaf_tip_radius_mm"))
            geom.leafTipRadius = jmlc["leaf_tip_radius_mm"].get<double>();
        if (jmlc.contains("leaf_transmission"))
            geom.leafTransmission = jmlc["leaf_transmission"].get<double>();
        if (jmlc.contains("apply_leaf_transmission")) {
            // get<bool>() throws a nlohmann type_error that names neither the file nor the key; report it
            // the way the leaf_transmission range gate below does, so a malformed machine file is diagnosable.
            try {
                geom.applyLeafTransmission = jmlc["apply_leaf_transmission"].get<bool>();
            } catch (const json::type_error&) {
                throw std::runtime_error("MachineLoader: MLC.apply_leaf_transmission in " + filePath +
                    " must be a JSON boolean (true to model MLC.leaf_transmission, false to ignore it)");
            }
        }

        machine.setGeometry(geom);

        Logger::info("MLC loaded: " + geom.mlcType + ", " +
                     std::to_string(geom.numLeaves) + " leaves");
    }
}

// ---------------------------------------------------------------------------
// Phase-space machine loader (folder-based "machine" schema)
// ---------------------------------------------------------------------------

void MachineLoader::loadPhaseSpaceMachine(const json& j,
                                           const std::string& jsonDir,
                                           Machine& machine,
                                           const std::string& filePath) {
    const auto& jm = j["machine"];

    // ── Meta ──
    MachineMeta meta;
    meta.machineType = MachineType::PhaseSpace;
    meta.radiationMode = "photons";

    if (jm.contains("name")) meta.name = jm["name"].get<std::string>();
    if (jm.contains("type")) {
        std::string type = jm["type"].get<std::string>();
        meta.radiationMode = (type == "photon" || type == "photons") ? "photons" : type;
    }
    if (jm.contains("source_to_isocenter_distance_cm")) {
        meta.SAD = jm["source_to_isocenter_distance_cm"].get<double>() * 10.0; // cm → mm
    }

    machine.setMeta(meta);

    // ── Geometry ──
    MachineGeometry geom;

    // Jaws (cm → mm)
    if (jm.contains("jaws")) {
        const auto& jj = jm["jaws"];
        if (jj.contains("X1_min_cm")) geom.jawX1Min = jj["X1_min_cm"].get<double>() * 10.0;
        if (jj.contains("X1_max_cm")) geom.jawX1Max = jj["X1_max_cm"].get<double>() * 10.0;
        if (jj.contains("X2_min_cm")) geom.jawX2Min = jj["X2_min_cm"].get<double>() * 10.0;
        if (jj.contains("X2_max_cm")) geom.jawX2Max = jj["X2_max_cm"].get<double>() * 10.0;
        if (jj.contains("Y1_min_cm")) geom.jawY1Min = jj["Y1_min_cm"].get<double>() * 10.0;
        if (jj.contains("Y1_max_cm")) geom.jawY1Max = jj["Y1_max_cm"].get<double>() * 10.0;
        if (jj.contains("Y2_min_cm")) geom.jawY2Min = jj["Y2_min_cm"].get<double>() * 10.0;
        if (jj.contains("Y2_max_cm")) geom.jawY2Max = jj["Y2_max_cm"].get<double>() * 10.0;
        if (jj.contains("default_field_size_cm") && jj["default_field_size_cm"].is_array()) {
            const auto& fs = jj["default_field_size_cm"];
            if (fs.size() >= 2) {
                geom.defaultFieldSize = {fs[0].get<double>() * 10.0, fs[1].get<double>() * 10.0};
            }
        }
    }

    // Collimator
    if (jm.contains("collimator")) {
        const auto& jc = jm["collimator"];
        if (jc.contains("min_deg") && jc.contains("max_deg")) {
            geom.collimatorRange = {jc["min_deg"].get<double>(), jc["max_deg"].get<double>()};
        }
        if (jc.contains("default_deg")) {
            geom.defaultCollimatorAngle = jc["default_deg"].get<double>();
        }
    }

    // Couch
    if (jm.contains("couch")) {
        const auto& jc = jm["couch"];
        if (jc.contains("min_deg") && jc.contains("max_deg")) {
            geom.couchRange = {jc["min_deg"].get<double>(), jc["max_deg"].get<double>()};
        }
        if (jc.contains("default_deg")) {
            geom.defaultCouchAngle = jc["default_deg"].get<double>();
        }
    }

    // MLC
    if (jm.contains("MLC")) {
        const auto& jmlc = jm["MLC"];
        if (jmlc.contains("type")) geom.mlcType = jmlc["type"].get<std::string>();
        if (jmlc.contains("num_leaves")) geom.numLeaves = jmlc["num_leaves"].get<int>();
        if (jmlc.contains("max_travel_mm")) geom.maxLeafTravel = jmlc["max_travel_mm"].get<double>();
        if (jmlc.contains("interdigitation")) geom.interdigitation = jmlc["interdigitation"].get<bool>();
        if (jmlc.contains("num_inner_pairs")) geom.numInnerPairs = jmlc["num_inner_pairs"].get<int>();
        if (jmlc.contains("leaf_width_mm") && jmlc["leaf_width_mm"].is_array()) {
            for (const auto& w : jmlc["leaf_width_mm"]) {
                geom.leafWidths.push_back(w.get<double>());
            }
        }
    }

    // Absolute MU calibration lives with the other beam properties of this schema; MachineData keeps its
    // defaults otherwise. The range gate in loadFromFile covers both schemas.
    if (jm.contains("output_cGy_per_MU")) {
        MachineData data = machine.getData();
        try {
            data.outputCGyPerMU = jm["output_cGy_per_MU"].get<double>();
        } catch (const json::type_error& e) {
            throw std::runtime_error("MachineLoader: 'machine.output_cGy_per_MU' in " + filePath +
                " must be a number (cGy per MU at reference, e.g. 0.876): " + e.what());
        }
        machine.setData(data);
    }

    // Same key, this schema's spelling, beside the other beam properties. Both spellings go through
    // the same parseHuToRedCurve, so both are held to the same bounds.
    if (jm.contains("hu_to_red")) {
        MachineData data = machine.getData();
        data.huToRed = parseHuToRedCurve(jm["hu_to_red"], "machine.hu_to_red", filePath);
        machine.setData(data);
    }

    // Beam energy / dose rate
    if (jm.contains("beam_energy_MV")) geom.beamEnergyMV = jm["beam_energy_MV"].get<double>();
    if (jm.contains("dose_rate_MU_per_min")) geom.doseRateMUPerMin = jm["dose_rate_MU_per_min"].get<double>();
    if (jm.contains("aperture_sampling_resolution_mm")) {
        geom.apertureSamplingResolutionMm = jm["aperture_sampling_resolution_mm"].get<double>();
    }
    if (jm.contains("max_field_size_cm") && jm["max_field_size_cm"].is_array()) {
        const auto& mfs = jm["max_field_size_cm"];
        if (mfs.size() >= 2) {
            geom.defaultFieldSize = {mfs[0].get<double>() * 10.0, mfs[1].get<double>() * 10.0};
        }
    }

    // Discover IAEA phase-space files in the same directory
    geom.phaseSpaceDir = jsonDir;
    geom.phaseSpaceFileNames = discoverPhaseSpaceFiles(jsonDir);
    geom.numPhaseSpaceFiles = static_cast<int>(geom.phaseSpaceFileNames.size());

    machine.setGeometry(geom);

    Logger::info("Phase-space machine: " + meta.name +
                 ", SAD=" + std::to_string(meta.SAD) + "mm" +
                 ", MLC=" + geom.mlcType +
                 ", " + std::to_string(geom.numPhaseSpaceFiles) + " PSF file(s) found");
}

// ---------------------------------------------------------------------------
// IAEA file discovery
// ---------------------------------------------------------------------------

std::vector<std::string> MachineLoader::discoverPhaseSpaceFiles(const std::string& dir) {
    std::vector<std::string> baseNames;

    if (!fs::exists(dir) || !fs::is_directory(dir)) {
        Logger::warn("MachineLoader: Phase-space directory does not exist: " + dir);
        return baseNames;
    }

    for (const auto& entry : fs::directory_iterator(dir)) {
        if (!entry.is_regular_file()) continue;
        std::string filename = entry.path().filename().string();
        // Look for .IAEAheader files
        if (filename.size() > 11 && filename.substr(filename.size() - 11) == ".IAEAheader") {
            std::string baseName = filename.substr(0, filename.size() - 11);
            // Verify the companion .IAEAphsp file exists
            std::string phspPath = dir + "/" + baseName + ".IAEAphsp";
            if (fs::exists(phspPath)) {
                baseNames.push_back(baseName);
            } else {
                Logger::warn("MachineLoader: header without companion phsp: " + filename);
            }
        }
    }

    // Sort for deterministic ordering
    std::sort(baseNames.begin(), baseNames.end());

    return baseNames;
}

} // namespace optirad
