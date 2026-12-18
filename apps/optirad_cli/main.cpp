#include "io/DicomImporter.hpp"
#include "io/DicomExporter.hpp"
#include "core/PatientData.hpp"
#include "core/Plan.hpp"
#include "core/Stf.hpp"
#include "core/workflow/WorkflowState.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include "core/workflow/ImportedPlanConverter.hpp"
#include "core/workflow/DoseCalculationPipeline.hpp"
#include "core/workflow/PhaseSpaceBuilder.hpp"
#include "core/workflow/OptimizationPipeline.hpp"
#include "core/workflow/LeafSequencingPipeline.hpp"
#include "core/workflow/ArcPipeline.hpp"
#include "dose/CudaDeviceScheduling.hpp"
#include "validation/PhaseSpaceReferenceEngine.hpp"
#include "optimization/ObjectiveProtocol.hpp"
#include "core/workflow/PlanAnalysis.hpp"
#include "utils/Logger.hpp"

#include <iostream>
#include <string>
#include <memory>
#include <sstream>
#include <vector>
#include <cstdlib>
#include <chrono>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <iomanip>

using namespace optirad;

// Forward declarations
int loadPhaseSpace(const std::vector<std::string>& args, WorkflowState& state);
int phspDose(const std::vector<std::string>& args, WorkflowState& state);
int doseCalc(const std::vector<std::string>& args, WorkflowState& state);
int optimize(const std::vector<std::string>& args, WorkflowState& state);
int leafSeq(const std::vector<std::string>& args, WorkflowState& state);
int exportRTPlan(const std::vector<std::string>& args, WorkflowState& state);
int arcSeq(const std::vector<std::string>& args, WorkflowState& state);

void printUsage(const char* progName) {
    const PlanConfig planDefaults;
    const OptimizationConfig optDefaults;
    const ArcOptimizationConfig arcDefaults;
    std::cout << "Usage: " << progName << " <command> [options]\n\n"
              << "Commands:\n"
              << "  load <dicom_dir>                Load and inspect DICOM directory\n"
              << "  plan [options]                   Generate a treatment plan and STF (requires DICOM data first)\n"
              << "  doseCalc [options]               Build dose operator (requires plan)\n"
              << "  optimize [options]               Run optimization (requires dose operator)\n"
              << "  leafSeq [options]                Run leaf sequencing (SMLC plans; requires optimization)\n"
              << "  arcSeq [options]                 VMAT direct aperture optimization (DAO; needs only a plan)\n"
              << "  exportRTPlan [options]           Export RT Plan DICOM (requires leaf sequencing)\n"
              << "  loadPhaseSpace [options]          Load phase-space beam source (phase-space machines only)\n"
              << "  phspDose [options]               Score the phase space with the reference engine (validation only)\n"
              << "  interactive                      Enter interactive mode\n"
              << "  help                             Show this help message\n\n"
              << "Plan options:\n"
              << "  --mode <photons|protons>         Radiation mode (default: photons)\n"
              << "  --machine <name>                 Machine name (default: " << planDefaults.machineName << ")\n"
              << "  --fractions <n>                  Number of fractions (default: " << planDefaults.numFractions << ")\n"
              << "  --gantry-start <deg>             Gantry start angle (default: 0)\n"
              << "  --gantry-step <deg>              Gantry angle step (default: 4)\n"
              << "  --gantry-stop <deg>              Gantry stop angle exclusive (default: 360)\n"
              << "  --gantry-angles <a1 a2 ...>      Explicit gantry angle list (space-separated)\n"
              << "  --couch-start <deg>              Couch start angle (default: 0)\n"
              << "  --couch-step <deg>               Couch angle step (default: 0 = single angle)\n"
              << "  --couch-stop <deg>               Couch stop angle exclusive (default: 0)\n"
              << "  --couch-angles <a1 a2 ...>       Explicit couch angle list (space-separated)\n"
              << "  --bixel-width <mm>               Bixel width (default: " << planDefaults.bixelWidth << ")\n"
              << "  --delivery <smlc|vmat>           Delivery technique (default: "
              << (planDefaults.deliveryMode == DeliveryMode::VMAT ? "vmat" : "smlc") << ")\n"
              << "  --arc <start> <stop> <cw|ccw> [couch]  Add a VMAT arc (repeatable; default 0 360 cw). Gantry options above are ignored for VMAT\n"
              << "  --opt-spacing <deg>              VMAT: arc sector width (one ray-traced beam per sector) (default: "
              << planDefaults.vmat.optimizationSpacingDeg << ")\n"
              << "  --cp-spacing <deg>               VMAT: angular width of one delivered control point (default: "
              << planDefaults.vmat.controlPointSpacingDeg << ")\n"
              << "  --from-rtplan                    Take fractions, arcs/beams, isocenter and prescription from the imported\n"
              << "                                   RTPLAN (later options override them)\n\n"
              << "Dose calc options:\n"
              << "  --backend <auto|cuda>            Matrix-free compute backend (default: auto; CUDA is required)\n"
              << "  --gpu-memory-mb <MiB>            GPU memory budget (0 = automatic)\n"
              << "  --fluence-pixel <mm>             Matrix-free fluence pixel size (default: " << DoseCalcPipelineOptions{}.fluencePixelMm << ")\n"
              << "  --dose-resolution <mm>           Dose grid resolution (default: " << DoseCalcPipelineOptions{}.resolution[0] << ")\n"
              << "  --full-body                      Keep external/body voxels in the dose model (default: skipped to save memory)\n\n"
              << "Optimize options:\n"
              << "  --max-iter <n>                   Max iterations (default: " << optDefaults.maxIterations << ")\n"
              << "  --tolerance <val>                Convergence tolerance (default: " << optDefaults.tolerance << ")\n"
              << "  --target-dose <Gy>               Prescribed dose for targets (required unless the plan has a prescription)\n"
              << "  --smooth <w> | --l2-reg <w> | --l1-reg <w>  Spatial smoothing / L2 / L1 (total MU) regularization (default: off)\n"
              << "\nNormal tissue objective (optimize and arcSeq; Eclipse-style dose fall-off from the target border):\n"
              << "  --nto-priority <w>               Priority (default: " << optDefaults.nto.priority << ")\n"
              << "  --nto-distance <mm>              Distance from target border where the fall-off starts (default: "
              << optDefaults.nto.distanceFromTargetMm << ")\n"
              << "  --nto-start <%> | --nto-end <%>  Start / end dose in % of Rx (default: " << optDefaults.nto.startDosePct
              << " / " << optDefaults.nto.endDosePct << ")\n"
              << "  --nto-falloff <1/mm>             Fall-off rate (default: " << optDefaults.nto.fallOffPerMm << ")\n"
              << "  --no-nto                         Disable the NTO\n\n"
              << "Leaf sequencing options:\n"
              << "  --num-levels <n>                 Intensity quantization levels (default: 15)\n"
              << "  --min-segment-mu <MU>            Min MU per segment (default: 0)\n\n"
              << "arcSeq (VMAT DAO) options:\n"
              << "  --dose-resolution <mm> | --threads <n> | --full-body | --backend <auto|cuda> | --gpu-memory-mb <n>  dose grid and engine\n"
              << "  --dao-iter <n>                   Iterations per resolution, x2 at the last (default: " << arcDefaults.iterationsPerResolution << ")\n"
              << "  --dao-coarsest <deg>             Control point spacing of the first resolution (default: " << arcDefaults.coarsestSpacingDeg << ")\n"
              << "  --mu-penalty <f>                 Total-MU penalty as a fraction of the objective; 0 = off (default: " << arcDefaults.muPenalty << ")\n"
              << "  --mu-smooth <f>                  Relative penalty on MU differences between neighbouring control points (default: " << arcDefaults.muSmoothing << ")\n"
              << "  --no-icm                         Dose of a control point from its static aperture (no leaf motion)\n"
              << "  --fluence-pixel <mm>             Matrix-free fluence pixel size (default: " << arcDefaults.fluencePixelMm << ")\n"
              << "  --target-dose <Gy>               Prescribed dose (required unless the plan has a prescription)\n"
              << "  --from-rtplan                    No DAO: dose of the imported RTPLAN's leaves and MU (plan made with\n"
              << "                                   'plan --from-rtplan'; dose grid defaults to the RTDOSE spacing)\n\n"
              << "Export RT Plan options:\n"
              << "  --output <dir>                   Output directory for RT Plan file (default: ./rtplan_export)\n"
              << "  --layout <pair-boundary|centre-angle>  VMAT control point layout (default: pair-boundary;\n"
              << "                                   centre-angle is Eclipse-style and relies on our Voronoi sampler)\n\n"
              << "Phase-space options:\n"
              << "  --collimator <deg>               Collimator angle (default: 0)\n"
              << "  --max-particles <n>              Max particles per beam (default: 1000000)\n"
              << "  --viz-sample <n>                 Visualization sample per beam (default: 100000)\n"
              << "  (Couch angles come from plan's --couch-start/step/stop or --couch-angles)\n\n"
              << "phspDose options (reference scoring, validation only):\n"
              << "  --resolution <mm>                Dose grid resolution (default: " << DoseCalcPipelineOptions{}.resolution[0] << ")\n"
              << "  --attenuation <1/mm>             Water-equivalent attenuation along each track.\n"
              << "                                   0 = no path factor; omit it to use the engine's\n"
              << "                                   labelled generic 6 MV approximation (not this machine's)\n"
              << "  --conversion <f>                 Multiplier applied to the scored MeV/mm^2 (default: 1.0 = energy fluence, not dose)\n"
              << "  --threads <n>                    Scoring threads (default: all)\n";
}

int loadDicom(const std::string& path, WorkflowState& state) {
    std::cout << "=== OptiRad DICOM Loader ===\n\n";
    std::cout << "Loading DICOM from: " << path << "\n\n";

    DicomImporter importer;

    if (!importer.canImport(path)) {
        std::cerr << "Error: Cannot import from path: " << path << "\n";
        return 1;
    }

    auto patientData = importer.importAll(path);

    if (!patientData) {
        std::cerr << "Error: Failed to import patient data\n";
        return 1;
    }

    // Store in shared state - move unique_ptr into shared_ptr
    state.patientData = std::move(patientData);

    // Invalidate derived state to avoid stale reuse across patients
    state.resetPlan();

    // Display patient info
    if (auto* patient = state.patientData->getPatient()) {
        std::cout << "\nPatient Information:\n";
        std::cout << "  Name: " << patient->getName() << "\n";
        std::cout << "  ID:   " << patient->getID() << "\n";
    }

    // Display CT volume info
    if (auto* ct = state.patientData->getCTVolume()) {
        const auto& grid = ct->getGrid();
        auto dims = grid.getDimensions();
        auto spacing = grid.getSpacing();
        auto origin = grid.getOrigin();
        auto orientation = grid.getImageOrientation();

        std::cout << "\nCT Volume:\n";
        std::cout << "  Dimensions: " << dims[0] << " x " << dims[1] << " x " << dims[2] << "\n";
        std::cout << "  Spacing:    " << spacing[0] << " x " << spacing[1] << " x " << spacing[2] << " mm\n";
        std::cout << "  Origin:     " << origin[0] << " x " << origin[1] << " x " << origin[2] << " mm\n";
        std::cout << "  Voxels:     " << ct->size() << "\n";

        // Get coordinate arrays
        auto x_coords = ct->getXCoordinates();
        auto y_coords = ct->getYCoordinates();
        auto z_coords = ct->getZCoordinates();
        
        // Print first 5 and last element
        std::cout << "              x: [";
        for (size_t i = 0; i < std::min(size_t(5), x_coords.size()); ++i) {
            std::cout << x_coords[i];
            if (i < 4 && i < x_coords.size() - 1) std::cout << " ";
        }
        if (x_coords.size() > 5) {
            std::cout << " ... " << x_coords.back();
        }
        std::cout << "] (1×" << x_coords.size() << " double)\n";
        
        std::cout << "              y: [";
        for (size_t i = 0; i < std::min(size_t(5), y_coords.size()); ++i) {
            std::cout << y_coords[i];
            if (i < 4 && i < y_coords.size() - 1) std::cout << " ";
        }
        if (y_coords.size() > 5) {
            std::cout << " ... " << y_coords.back();
        }
        std::cout << "] (1×" << y_coords.size() << " double)\n";
        
        std::cout << "              z: [";
        for (size_t i = 0; i < std::min(size_t(5), z_coords.size()); ++i) {
            std::cout << z_coords[i];
            if (i < 4 && i < z_coords.size() - 1) std::cout << " ";
        }
        if (z_coords.size() > 5) {
            std::cout << " ... " << z_coords.back();
        }
        std::cout << "] (1×" << z_coords.size() << " double)\n";

        int16_t minHU = 32767, maxHU = -32768;
        for (size_t i = 0; i < ct->size(); ++i) {
            minHU = std::min(minHU, ct->data()[i]);
            maxHU = std::max(maxHU, ct->data()[i]);
        }
        std::cout << "  HU Range:   [" << minHU << ", " << maxHU << "]\n";
    }

    // Display structures
    if (auto* structures = state.patientData->getStructureSet()) {
        std::cout << "\nStructures: " << structures->getCount() << "\n";
        for (size_t i = 0; i < structures->getCount(); ++i) {
            const auto* s = structures->getStructure(i);
            if (s) {
                auto color = s->getColor();
                std::cout << "  - " << s->getName()
                         << " (" << s->getType() << ")"
                         << " [" << s->getContourCount() << " contours]"
                         << " RGB(" << (int)color[0] << "," << (int)color[1] << "," << (int)color[2] << ")\n";
            }
        }
    }

    if (const ImportedPlan* rtPlan = state.patientData->getImportedPlan()) {
        std::cout << "\nRT Plan: '" << rtPlan->label << "', " << rtPlan->numFractions << " fraction(s)";
        if (rtPlan->prescribedDose > 0.0) std::cout << ", " << rtPlan->prescribedDose << " Gy";
        std::cout << "\n";
        for (const auto& b : rtPlan->beams) {
            std::cout << "  - " << b.name << ": " << (b.isArc ? (b.clockwise ? "arc CW " : "arc CC ") : "static ")
                      << b.controlPoints.front().gantryAngle << " -> " << b.controlPoints.back().gantryAngle
                      << " deg, " << b.controlPoints.size() << " CPs, " << b.metersetMU << " MU/fx, collimator "
                      << b.collimatorAngle << ", couch " << b.couchAngle << "\n";
        }
        const auto iso = *rtPlan->isocenter();
        std::cout << "  Isocenter: (" << iso[0] << ", " << iso[1] << ", " << iso[2] << ") mm\n";
    }
    if (const auto& res = state.patientData->getImportedDoseGridResolution()) {
        std::cout << "RT Dose grid spacing: " << (*res)[0] << " x " << (*res)[1] << " x " << (*res)[2] << " mm\n";
    }

    // Store DICOM context for later export
    state.dicomContext = importer.getContext();
    if (state.dicomContext.isValid()) {
        std::cout << "DICOM context captured (StudyUID: " << state.dicomContext.studyInstanceUID << ")\n";
    }

    std::cout << "\n=== DICOM import complete ===\n";
    return 0;
}

int createPlan(const std::vector<std::string>& args, WorkflowState& state) {
    if (!state.patientData) {
        std::cerr << "Error: No patient data loaded. Use 'load <dicom_dir>' first.\n";
        return 1;
    }

    // Parse into PlanConfig
    PlanConfig config;
    bool arcsGiven = false;

    const ImportedPlan* imported = state.patientData->getImportedPlan();
    const bool fromRtPlan = std::find(args.begin(), args.end(), "--from-rtplan") != args.end();
    if (fromRtPlan) {
        if (!state.patientData->hasImportedPlan()) {
            std::cerr << "Error: --from-rtplan needs a patient loaded with an RTPLAN\n";
            return 1;
        }
        ImportedPlanConverter::applyToPlanConfig(*imported, config);
    }

    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "--from-rtplan") {
            continue;
        } else if (args[i] == "--mode" && i + 1 < args.size()) {
            config.radiationMode = args[++i];
        } else if (args[i] == "--machine" && i + 1 < args.size()) {
            config.machineName = args[++i];
        } else if (args[i] == "--fractions" && i + 1 < args.size()) {
            config.numFractions = std::stoi(args[++i]);
        } else if (args[i] == "--gantry-start" && i + 1 < args.size()) {
            config.gantryStart = std::stod(args[++i]);
        } else if (args[i] == "--gantry-step" && i + 1 < args.size()) {
            config.gantryStep = std::stod(args[++i]);
        } else if (args[i] == "--gantry-stop" && i + 1 < args.size()) {
            config.gantryStop = std::stod(args[++i]);
        } else if (args[i] == "--couch-start" && i + 1 < args.size()) {
            config.couchStart = std::stod(args[++i]);
        } else if (args[i] == "--couch-step" && i + 1 < args.size()) {
            config.couchStep = std::stod(args[++i]);
        } else if (args[i] == "--couch-stop" && i + 1 < args.size()) {
            config.couchStop = std::stod(args[++i]);
        } else if (args[i] == "--gantry-angles") {
            while (i + 1 < args.size() && args[i + 1][0] != '-') {
                config.gantryAngles.push_back(std::stod(args[++i]));
            }
        } else if (args[i] == "--couch-angles") {
            while (i + 1 < args.size() && args[i + 1][0] != '-') {
                config.couchAngles.push_back(std::stod(args[++i]));
            }
        } else if (args[i] == "--bixel-width" && i + 1 < args.size()) {
            config.bixelWidth = std::stod(args[++i]);
        } else if (args[i] == "--delivery" && i + 1 < args.size()) {
            const std::string mode = args[++i];
            if (mode == "vmat") config.deliveryMode = DeliveryMode::VMAT;
            else if (mode == "smlc") config.deliveryMode = DeliveryMode::SMLC;
            else { std::cerr << "Error: --delivery must be smlc or vmat\n"; return 1; }
        } else if (args[i] == "--arc" && i + 3 < args.size()) {
            if (!arcsGiven) { config.vmat.arcs.clear(); arcsGiven = true; }
            ArcSpec arc;
            arc.startAngle = std::stod(args[++i]);
            arc.stopAngle = std::stod(args[++i]);
            arc.clockwise = (args[++i] != "ccw");
            if (i + 1 < args.size() && args[i + 1][0] != '-') arc.couchAngle = std::stod(args[++i]);
            config.vmat.arcs.push_back(arc);
        } else if (args[i] == "--opt-spacing" && i + 1 < args.size()) {
            config.vmat.optimizationSpacingDeg = std::stod(args[++i]);
        } else if (args[i] == "--cp-spacing" && i + 1 < args.size()) {
            config.vmat.controlPointSpacingDeg = std::stod(args[++i]);
        }
    }

    try {
        auto result = PlanBuilder::build(config, state.patientData);
        state.plan = result.plan;
        state.stfProps = result.stfProps;
        state.stf = result.stf;
        state.resetDoseOperator();

        state.plan->printSummary();
        if (fromRtPlan) {
            for (const auto& w : ImportedPlanConverter::validate(*imported, state.plan->getMachine()))
                std::cout << "  RTPLAN warning: " << w << "\n";
        }
        if (state.stf) {
            state.stf->printSummary();
        } else {
            std::cout << "\nPhase-space machine: use 'loadPhaseSpace' to build beam sources.\n";
        }
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}

int runInteractive(WorkflowState& state) {
    std::cout << "=== OptiRad Interactive Mode ===\n";
    std::cout << "Type 'help' for commands, 'quit' to exit.\n\n";

    std::string line;
    while (true) {
        std::cout << "optirad> ";
        if (!std::getline(std::cin, line)) break;

        // Tokenize
        std::istringstream iss(line);
        std::vector<std::string> tokens;
        std::string token;
        while (iss >> token) tokens.push_back(token);

        if (tokens.empty()) continue;

        const auto& cmd = tokens[0];

        if (cmd == "quit" || cmd == "exit") {
            break;
        } else if (cmd == "help") {
            std::cout << "Commands:\n"
                      << "  load <dicom_dir>              Load DICOM data\n"
                      << "  plan [options]                Create treatment plan and generate STF (requires DICOM data)\n"
                      << "  plan-help                     Show plan options and examples\n"
                      << "  doseCalc [options]            Build dose operator (default: matrix-free)\n"
                      << "  optimize [options]            Run optimization (requires dose operator)\n"
                      << "  leafSeq [options]             Run leaf sequencing (SMLC, requires optimization)\n"
                      << "  arcSeq [options]              Arc sequencing + aperture optimization (VMAT, requires optimization)\n"
                      << "  exportRTPlan [options]        Export RT Plan DICOM (requires leaf sequencing)\n"
                      << "  loadPhaseSpace [options]       Load phase-space beam source (PSF machines only)\n"
                      << "  phspDose [options]            Score the phase space with the reference engine (validation only)\n"
                      << "  phsp-info                     Show phase-space source metrics\n"
                      << "  info                          Show current state and available STF properties\n"
                      << "  quit                          Exit\n";
        } else if (cmd == "load") {
            if (tokens.size() < 2) {
                std::cerr << "Error: Missing DICOM directory path\n";
            } else {
                loadDicom(tokens[1], state);
            }
        } else if (cmd == "plan") {
            std::vector<std::string> planArgs(tokens.begin() + 1, tokens.end());
            createPlan(planArgs, state);
        } else if (cmd == "plan-help") {
            std::cout << "\n=== Plan Command Options ===\n"
                      << "Usage: plan [options]\n\n"
                      << "Options:\n"
                      << "  --mode <photons|protons>      Radiation mode (default: photons)\n"
                      << "  --machine <name>              Machine name (default: " << PlanConfig{}.machineName << ")\n"
                      << "  --fractions <n>               Number of fractions (default: 30)\n"
                      << "  --gantry-start <deg>          Gantry start angle (default: 0)\n"
                      << "  --gantry-step <deg>           Gantry angle step (default: 4)\n"
                      << "  --gantry-stop <deg>           Gantry stop angle exclusive (default: 360)\n"
                      << "  --gantry-angles <a1 a2 ...>   Explicit gantry angle list (space-separated)\n"
                      << "  --couch-start <deg>           Couch start angle (default: 0)\n"
                      << "  --couch-step <deg>            Couch angle step (default: 0 = single angle)\n"
                      << "  --couch-stop <deg>            Couch stop angle exclusive (default: 0)\n"
                      << "  --couch-angles <a1 a2 ...>    Explicit couch angle list (space-separated)\n"
                      << "  --bixel-width <mm>            Bixel width in mm (default: 7)\n\n"
                      << "Angle semantics:\n"
                      << "  Explicit lists (--gantry-angles + --couch-angles): paired 1:1\n"
                      << "    beam[i] = (gantryAngles[i], couchAngles[i])\n"
                      << "  Start/step/stop with couch-step > 0: Cartesian product (multi-arc)\n"
                      << "    totalBeams = numGantry x numCouch\n"
                      << "    Each couch angle sweeps through ALL gantry angles.\n\n"
                      << "Examples:\n"
                      << "  plan --mode photons --gantry-step 60 --bixel-width 7\n"
                      << "  plan --gantry-start 0 --gantry-stop 360 --gantry-step 90 --couch-start 10\n"
                      << "  plan --gantry-angles 0 90 180 270 --couch-angles 0 10 20 30\n"
                      << "  plan --gantry-step 4 --couch-start -5 --couch-step 5 --couch-stop 10\n"
                      << "    -> 90 gantry x 3 couch = 270 beams\n"
                      << "=============================\n";
        } else if (cmd == "loadPhaseSpace") {
            std::vector<std::string> phspArgs(tokens.begin() + 1, tokens.end());
            loadPhaseSpace(phspArgs, state);
        } else if (cmd == "phspDose") {
            std::vector<std::string> pdArgs(tokens.begin() + 1, tokens.end());
            phspDose(pdArgs, state);
        } else if (cmd == "doseCalc") {
            std::vector<std::string> dcArgs(tokens.begin() + 1, tokens.end());
            doseCalc(dcArgs, state);
        } else if (cmd == "optimize") {
            std::vector<std::string> optArgs(tokens.begin() + 1, tokens.end());
            optimize(optArgs, state);
        } else if (cmd == "leafSeq") {
            std::vector<std::string> lsArgs(tokens.begin() + 1, tokens.end());
            leafSeq(lsArgs, state);
        } else if (cmd == "arcSeq") {
            std::vector<std::string> asArgs(tokens.begin() + 1, tokens.end());
            arcSeq(asArgs, state);
        } else if (cmd == "exportRTPlan") {
            std::vector<std::string> epArgs(tokens.begin() + 1, tokens.end());
            exportRTPlan(epArgs, state);
        } else if (cmd == "phsp-info") {
            if (state.phaseSpaceSources.empty()) {
                std::cout << "No phase-space sources loaded.\n";
            } else {
                std::cout << "\n=== Phase-Space Sources (" << state.phaseSpaceSources.size() << " beams) ===\n";
                for (size_t i = 0; i < state.phaseSpaceSources.size(); ++i) {
                    const auto& m = state.phaseSpaceSources[i]->getMetrics();
                    std::cout << "Beam " << i << " (gantry=" << state.phaseSpaceSources[i]->getGantryAngle()
                              << " couch=" << state.phaseSpaceSources[i]->getCouchAngle() << " deg):\n";
                    std::cout << "  Particles: " << m.totalCount
                              << " (photons=" << m.photonCount
                              << " electrons=" << m.electronCount
                              << " positrons=" << m.positronCount << ")\n";
                    std::cout << "  Energy: mean=" << m.meanEnergy << " MeV"
                              << " [" << m.minEnergy << ", " << m.maxEnergy << "]\n";
                    std::cout << "  Angular: sigma_u=" << m.angularSpreadU
                              << " sigma_v=" << m.angularSpreadV << "\n";
                }
                std::cout << "=========================\n";
            }
        } else if (cmd == "info") {
            std::cout << "\n=== Current State ===\n";
            std::cout << "Patient data:   " << (state.patientData ? "loaded" : "not loaded") << "\n";
            std::cout << "Plan:           " << (state.plan ? state.plan->getName() : "not created") << "\n";
            if (state.plan) {
                std::cout << "Machine:        " << state.plan->getMachine().getName()
                          << (state.plan->getMachine().isPhaseSpace() ? " [phase-space]" : " [generic]")
                          << "\n";
            }
            std::cout << "STF:            " << (state.stf ? "generated" : "not generated") << "\n";
            std::cout << "Dose operator:  " << (state.doseOp ? "matrix-free" : "not computed") << "\n";
            std::cout << "Optimization:   " << (!state.optimizedWeights.empty() ? "done" : "not done") << "\n";
            std::cout << "Leaf Sequencing: " << (state.leafSequenceDone() ?
                std::to_string(state.leafSequences.size()) + " beams sequenced" : "not done") << "\n";
            std::cout << "Phase-space:    " << (!state.phaseSpaceSources.empty() ?
                std::to_string(state.phaseSpaceSources.size()) + " beams loaded" : "not loaded") << "\n";
            // Course-level plan-quality indices for the best statistics the state holds: the
            // deliverable (sequenced) dose if there is one, otherwise the arc/VMAT result.
            {
                const std::vector<StructureDoseStats>* qs = nullptr;
                const char* qsLabel = nullptr;
                if (!state.deliverableStats.empty()) {
                    qs = &state.deliverableStats;
                    qsLabel = "deliverable";
                } else if (state.arcResult && !state.arcResult->stats.empty()) {
                    qs = &state.arcResult->stats;
                    qsLabel = "arc";
                }
                if (qs) {
                    const bool rxAssumed =
                        !(state.plan && state.plan->getPrescribedDose() > 0.0);
                    const double rx = rxAssumed
                                          ? PlanQualityIndices::kDefaultPrescriptionGy
                                          : state.plan->getPrescribedDose();
                    std::cout << "\n--- Plan Quality Indices (" << qsLabel << " dose) ---\n";
                    PlanAnalysis::printPlanQualityIndices(
                        PlanAnalysis::computePlanQualityIndices(*qs, rx, rxAssumed));
                }
            }
            if (state.stf) {
                state.stf->printSummary();
                std::cout << "\nTo proceed: STF is ready for dose calculation\n";
            } else if (state.plan) {
                std::cout << "\nPlan Details:\n";
                state.plan->printSummary();
                std::cout << "\nTo proceed: use 'loadPhaseSpace' for phase-space machines,\n";
                std::cout << "             or check why STF was not generated\n";
            } else if (state.patientData) {
                std::cout << "\nTo proceed: use 'plan [options]' to generate a treatment plan\n";
                std::cout << "             or 'plan-help' to see available options\n";
            } else {
                std::cout << "\nTo proceed: use 'load <dicom_dir>' to load patient data first\n";
            }
            std::cout << "=====================\n";
        } else {
            std::cerr << "Unknown command: " << cmd << "\n";
        }
    }
    return 0;
}

// ── loadPhaseSpace: builds beam sources from IAEA PSF files ──
int loadPhaseSpace(const std::vector<std::string>& args, WorkflowState& state) {
    if (!state.plan) {
        std::cerr << "Error: No plan generated. Use 'plan [options]' first.\n";
        return 1;
    }

    if (!state.plan->getMachine().isPhaseSpace()) {
        std::cerr << "Error: Current machine is not a phase-space machine.\n";
        std::cerr << "Use 'plan --machine Varian_TrueBeam6MV' to select a PSF machine.\n";
        return 1;
    }

    // Default parameters (collimator shared across beams, couch from plan)
    double collimatorAngle = 0.0;
    int64_t maxParticles = 1000000;
    int64_t vizSample = 100000;

    // Parse options
    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "--collimator" && i + 1 < args.size()) {
            collimatorAngle = std::stod(args[++i]);
        } else if (args[i] == "--max-particles" && i + 1 < args.size()) {
            maxParticles = std::stoll(args[++i]);
        } else if (args[i] == "--viz-sample" && i + 1 < args.size()) {
            vizSample = std::stoll(args[++i]);
        }
    }

    PhaseSpaceBuildOptions options;
    options.collimatorAngle = collimatorAngle;
    options.maxParticles = maxParticles;
    options.vizSampleSize = vizSample;

    std::cout << "\n=== Loading Phase-Space Beam Sources ===\n";

    try {
        state.phaseSpaceSources = PhaseSpaceBuilder::build(*state.plan, options);

        for (size_t i = 0; i < state.phaseSpaceSources.size(); ++i) {
            const auto& metrics = state.phaseSpaceSources[i]->getMetrics();
            std::cout << "Beam " << i << " (gantry=" << state.phaseSpaceSources[i]->getGantryAngle()
                      << " couch=" << state.phaseSpaceSources[i]->getCouchAngle() << " deg): "
                      << metrics.totalCount << " particles, "
                      << "mean E=" << metrics.meanEnergy << " MeV\n";
        }

        std::cout << "\n=== Loaded " << state.phaseSpaceSources.size() << " beam sources ===\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}

// ── phspDose command: score the phase space with the reference engine ──
//
// Reference/validation path only. It does NOT build a dose operator, does NOT feed the optimizer
// and does NOT write into the plan's dose store: the quantity it produces is the track-length
// energy-fluence integral in MeV/mm^2 unless the caller supplies a conversion factor. What it does
// not model is stated once, in docs/dose.md; the engine logs a pointer to it on every run.
int phspDose(const std::vector<std::string>& args, WorkflowState& state) {
    if (!state.plan) {
        std::cerr << "Error: No plan generated. Use 'plan --machine <phase-space machine>' first.\n";
        return 1;
    }
    if (!state.plan->getMachine().isPhaseSpace()) {
        std::cerr << "Error: Current machine is not a phase-space machine.\n";
        std::cerr << "Use 'plan --machine Varian_TrueBeam6MV' to select a PSF machine.\n";
        return 1;
    }
    if (!state.patientData) {
        std::cerr << "Error: No patient data. Use 'load <dicom_dir>' first.\n";
        return 1;
    }
    if (!state.phaseSpaceLoaded()) {
        std::cerr << "Error: No phase-space sources built. Use 'loadPhaseSpace' first.\n";
        return 1;
    }

    const DoseCalcPipelineOptions doseDefaults;
    double resolution = doseDefaults.resolution[0];
    // Unset means "let the engine use its labelled generic approximation", which it spells as a
    // negative number; a supplied value must be positive (see the check below).
    bool attenuationSupplied = false;
    double attenuationPerMm = -1.0;
    double conversion = 1.0;
    int numThreads = 0;

    try {
        for (size_t i = 0; i < args.size(); ++i) {
            if (args[i] == "--resolution" && i + 1 < args.size()) {
                resolution = std::stod(args[++i]);
            } else if (args[i] == "--attenuation" && i + 1 < args.size()) {
                attenuationPerMm = std::stod(args[++i]);
                attenuationSupplied = true;
            } else if (args[i] == "--conversion" && i + 1 < args.size()) {
                conversion = std::stod(args[++i]);
            } else if (args[i] == "--threads" && i + 1 < args.size()) {
                numThreads = std::stoi(args[++i]);
            } else {
                std::cerr << "Error: Unknown option '" << args[i] << "'.\n";
                return 1;
            }
        }
    } catch (const std::exception&) {
        std::cerr << "Error: Malformed phspDose option; expected a number after the flag.\n";
        return 1;
    }

    if (!(resolution > 0.0) || !std::isfinite(resolution)) {
        std::cerr << "Error: --resolution must be a positive number of mm\n";
        return 1;
    }
    if (!std::isfinite(conversion) || !(conversion > 0.0)) {
        std::cerr << "Error: --conversion must be a positive multiplier\n";
        return 1;
    }
    // Zero is legitimate and is the mode a conservation check wants: no path factor at all.
    // Negative is refused because the engine spells "unset" that way, so a negative here would
    // silently re-enable the generic approximation (and would turn the path factor into
    // exponential growth with depth).
    if (attenuationSupplied && (!std::isfinite(attenuationPerMm) || attenuationPerMm < 0.0)) {
        std::cerr << "Error: --attenuation must be a finite, non-negative coefficient in 1/mm"
                  << " (0 = no path factor)\n";
        return 1;
    }

    std::cout << "\n=== Phase-Space Reference Scoring ===\n";
    std::cout << "Machine:      " << state.plan->getMachine().getName() << "\n";
    std::cout << "Beams:        " << state.phaseSpaceSources.size() << "\n";
    std::cout << "Resolution:   " << resolution << " mm\n";

    PhaseSpaceReferenceOptions refOpts;
    refOpts.attenuationPerMm = attenuationPerMm;
    refOpts.conversionToMatrixUnits = conversion;

    try {
        PhaseSpaceReferenceEngine engine;
        engine.setBeamSources(state.phaseSpaceSources);
        engine.setReferenceOptions(refOpts);
        DoseCalcOptions opts;
        opts.numThreads = numThreads;
        engine.setOptions(opts);

        const Grid doseGrid = Grid::createDoseGrid(
            state.patientData->getGrid(), {resolution, resolution, resolution});
        const auto dims = doseGrid.getDimensions();
        std::cout << "Dose grid:    " << dims[0] << "x" << dims[1] << "x" << dims[2] << "\n";

        // Pre-flight before anything is allocated. The engine itself degrades gracefully past this
        // point (one oversized private buffer instead of several), but a grid this size is a memory
        // decision rather than a scoring one, and std::bad_alloc from deep inside the scorer names
        // neither the resolution nor the fix.
        const size_t numVoxels = doseGrid.getNumVoxels();
        if (numVoxels > kMaxBudgetedScoringVoxels) {
            const auto ctDims = state.patientData->getGrid().getDimensions();
            const auto ctSpacing = state.patientData->getGrid().getSpacing();
            const double extentMm = std::max({
                static_cast<double>(ctDims[0] - 1) * ctSpacing[0],
                static_cast<double>(ctDims[1] - 1) * ctSpacing[1],
                static_cast<double>(ctDims[2] - 1) * ctSpacing[2]});
            // Voxels per axis if the grid were cubic at the budget: the cube root of the cap.
            const double perAxis = std::cbrt(static_cast<double>(kMaxBudgetedScoringVoxels));
            const double minResolutionMm = extentMm / (perAxis - 1.0);
            std::cerr << "Error: a " << resolution << " mm dose grid is " << numVoxels
                      << " voxels, over the " << kMaxBudgetedScoringVoxels
                      << " voxel scoring budget. Use --resolution " << minResolutionMm
                      << " mm or coarser.\n";
            return 1;
        }

        // Unit beam weights: this is a source-term yardstick, so no optimization result is applied.
        const DoseMatrix scored = engine.calculateDoseDirect(
            *state.plan, Stf{}, *state.patientData, doseGrid, {});

        const char* units = conversion == 1.0 ? "MeV/mm^2 (energy fluence, NOT dose)"
                                             : "matrix units (scored value x conversion factor)";
        std::cout << "\nScored quantity: " << units << "\n";
        std::cout << "  max  = " << scored.getMax() << "\n";
        std::cout << "  mean = " << scored.getMean() << " over " << scored.size() << " voxels\n";

        std::cout << "\nNOT a clinical dose. It is not stored and cannot be exported as an RTDOSE,\n"
                  << "because its units are not Gy. What it does not model: docs/dose.md.\n";
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    std::cout << "=== Done ===\n";
    return 0;
}

// ── leafSeq command: leaf sequencing from optimized weights ──
int leafSeq(const std::vector<std::string>& args, WorkflowState& state) {
    if (state.plan && state.plan->isVmat()) {
        std::cerr << "Error: this is a VMAT plan. Use 'arcSeq' instead of 'leafSeq'.\n";
        return 1;
    }
    if (state.optimizedWeights.empty() || !state.doseOp) {
        std::cerr << "Error: No optimized weights. Use 'optimize' first.\n";
        return 1;
    }

    int numLevels = 15;
    double minSegmentMU = 0.0;

    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "--num-levels" && i + 1 < args.size()) {
            numLevels = std::stoi(args[++i]);
        } else if (args[i] == "--min-segment-mu" && i + 1 < args.size()) {
            minSegmentMU = std::stod(args[++i]);
        }
    }

    std::cout << "\n=== Leaf Sequencing ===\n";
    std::cout << "Levels: " << numLevels << " | Min segment MU: " << minSegmentMU << "\n";

    LeafSequencerOptions opts;
    opts.numLevels = numLevels;
    opts.minSegmentMU = minSegmentMU;

    // Use leaf position resolution from machine geometry if available
    if (state.plan) {
        double res = state.plan->getMachine().getGeometry().leafPositionResolution;
        if (res > 0.0) opts.leafPositionResolution = res;
    }

    auto progressCb = [](int current, int total) {
        std::cout << "\r  Beam " << current << "/" << total << std::flush;
    };

    try {
        FinalDoseOptions finalDose;
        finalDose.pixelMm = state.fluencePixelMm;
        finalDose.backend = state.computeBackend;
        finalDose.gpuMemoryBudgetMiB = state.gpuMemoryBudgetMiB;
        auto result = LeafSequencingPipeline::run(
            state.optimizedWeights, *state.stf, *state.doseOp,
            *state.plan, *state.patientData, *state.displayGrid,
            opts, progressCb, finalDose);

        state.leafSequences = std::move(result.beamSequences);
        state.deliverableWeights = std::move(result.deliverableWeights);
        state.deliverableStats = std::move(result.deliverableStats);

        std::cout << "\n\nPer-beam summary:\n";
        std::cout << std::setw(6) << "Beam" << std::setw(10) << "Segments"
                  << std::setw(12) << "MU" << std::setw(12) << "Fidelity" << "\n";
        for (size_t i = 0; i < state.leafSequences.size(); ++i) {
            const auto& seq = state.leafSequences[i];
            std::cout << std::setw(6) << i
                      << std::setw(10) << seq.segments.size()
                      << std::setw(12) << std::fixed << std::setprecision(1) << seq.totalMU
                      << std::setw(12) << std::setprecision(4) << seq.fluenceFidelity << "\n";
        }
        std::cout << "\nTotal: " << result.totalSegments << " segments, "
                  << std::fixed << std::setprecision(1) << result.totalMU << " MU, "
                  << "mean fidelity " << std::setprecision(4) << result.meanFidelity << "\n";

        std::cout << "\n--- Deliverable Dose Statistics ---\n";
        PlanAnalysis::print(state.deliverableStats);
        // Course-level aggregate (geometric descriptors on estimated dose; not clinical).
        {
            const bool rxAssumed =
                !(state.plan && state.plan->getPrescribedDose() > 0.0);
            const double rx = rxAssumed
                                  ? PlanQualityIndices::kDefaultPrescriptionGy
                                  : state.plan->getPrescribedDose();
            PlanAnalysis::printPlanQualityIndices(
                PlanAnalysis::computePlanQualityIndices(state.deliverableStats, rx, rxAssumed));
        }

    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << "\n";
        return 1;
    }

    std::cout << "=== Done ===\n";
    return 0;
}

/// Parses one NTO option at args[i] (advancing i past its value); returns false if args[i] is not an NTO option.
static bool parseNtoArg(const std::vector<std::string>& args, size_t& i, NtoSettings& nto) {
    const bool hasValue = i + 1 < args.size();
    if (args[i] == "--no-nto") nto.enabled = false;
    else if (args[i] == "--nto-priority" && hasValue) nto.priority = std::stod(args[++i]);
    else if (args[i] == "--nto-distance" && hasValue) nto.distanceFromTargetMm = std::stod(args[++i]);
    else if (args[i] == "--nto-start" && hasValue) nto.startDosePct = std::stod(args[++i]);
    else if (args[i] == "--nto-end" && hasValue) nto.endDosePct = std::stod(args[++i]);
    else if (args[i] == "--nto-falloff" && hasValue) nto.fallOffPerMm = std::stod(args[++i]);
    else return false;
    return true;
}

// ── arcSeq command: VMAT direct aperture optimization ──
int arcSeq(const std::vector<std::string>& args, WorkflowState& state) {
    if (!state.plan || !state.plan->isVmat()) {
        std::cerr << "Error: not a VMAT plan. Create one with 'plan --delivery vmat' (or use 'leafSeq' for SMLC).\n";
        return 1;
    }
    if (!state.stf) {
        std::cerr << "Error: no STF. Create a plan first.\n";
        return 1;
    }

    ArcOptimizationConfig cfg;
    cfg.base = state.optimizationConfig;
    cfg.computeBackend = state.computeBackend;
    cfg.gpuMemoryBudgetMiB = state.gpuMemoryBudgetMiB;
    cfg.fluencePixelMm = state.fluencePixelMm;
    if (state.doseOp) cfg.engineOptions = state.doseOp->engineOptions();
    cfg.base.targetDose = state.plan->getPrescribedDose();
    std::string rxSource = "plan prescription";
    double doseResolution = DoseCalcPipelineOptions{}.resolution[0];
    bool resolutionGiven = false;
    bool fromRtPlan = false;
    int numThreads = 0;
    bool excludeExternal = DoseCalcPipelineOptions{}.excludeExternal;
    for (size_t i = 0; i < args.size(); ++i) {
        if (parseNtoArg(args, i, cfg.base.nto)) continue;
        if (args[i] == "--from-rtplan") fromRtPlan = true;
        else if (args[i] == "--target-dose" && i + 1 < args.size()) {
            cfg.base.targetDose = std::stod(args[++i]);
            rxSource = "--target-dose";
        }
        else if (args[i] == "--dao-iter" && i + 1 < args.size()) cfg.iterationsPerResolution = std::stoi(args[++i]);
        else if (args[i] == "--dao-coarsest" && i + 1 < args.size()) cfg.coarsestSpacingDeg = std::stod(args[++i]);
        else if (args[i] == "--mu-penalty" && i + 1 < args.size()) cfg.muPenalty = std::stod(args[++i]);
        else if (args[i] == "--mu-smooth" && i + 1 < args.size()) cfg.muSmoothing = std::stod(args[++i]);
        else if (args[i] == "--no-icm") cfg.integrateLeafMotion = false;
        else if (args[i] == "--fluence-pixel" && i + 1 < args.size()) cfg.fluencePixelMm = std::stod(args[++i]);
        else if (args[i] == "--dose-resolution" && i + 1 < args.size()) {
            doseResolution = std::stod(args[++i]);
            resolutionGiven = true;
        }
        else if (args[i] == "--threads" && i + 1 < args.size()) numThreads = std::stoi(args[++i]);
        else if (args[i] == "--full-body") excludeExternal = false;
        else if (args[i] == "--backend" && i + 1 < args.size()) {
            const std::string backend = args[++i];
            if (backend == "cpu") { std::cerr << "Error: --backend cpu was removed; OptiRad requires CUDA for dose calculation (use auto or cuda)\n"; return 1; }
            else if (backend == "cuda") cfg.computeBackend = DoseComputeBackend::CUDA;
            else if (backend == "auto") cfg.computeBackend = DoseComputeBackend::Auto;
            else { std::cerr << "Error: --backend must be auto or cuda\n"; return 1; }
        }
        else if (args[i] == "--gpu-memory-mb" && i + 1 < args.size()) cfg.gpuMemoryBudgetMiB = std::stoull(args[++i]);
    }
    if (fromRtPlan) {
        const ImportedPlan* imported = state.patientData ? state.patientData->getImportedPlan() : nullptr;
        if (!imported || !imported->hasArcs()) {
            std::cerr << "Error: --from-rtplan needs a patient loaded with an arc (VMAT) RTPLAN\n";
            return 1;
        }
        const auto mismatches = ImportedPlanConverter::arcPlanMismatches(*imported, *state.plan);
        if (!mismatches.empty()) {
            std::cerr << "Error: the plan does not match the RTPLAN (create it with 'plan --from-rtplan'):\n";
            for (const auto& m : mismatches) std::cerr << "  - " << m << "\n";
            return 1;
        }
        // The plan's dose grid resolution is the RTDOSE spacing when the patient has one.
        const auto resolution = resolutionGiven ?
            std::array<double, 3>{doseResolution, doseResolution, doseResolution} :
            state.plan->getDoseGridResolution();
        if (!state.displayGrid || resolutionGiven) {
            state.displayGrid = std::make_shared<Grid>(Grid::createDoseGrid(state.patientData->getGrid(), resolution));
            state.computeGrid = state.displayGrid;
        }
        if (!state.doseOp) {
            cfg.engineOptions.numThreads = numThreads;
            cfg.engineOptions.excludeExternal = excludeExternal;
        }
        std::cout << "\n=== VMAT Dose From RTPLAN Leaves ===\n";
        try {
            auto result = std::make_shared<ArcPipelineResult>(ArcPipeline::computeSequenceDose(
                ImportedPlanConverter::toArcSequence(*imported, *state.plan), *state.plan, *state.patientData,
                *state.displayGrid, cfg, [](const std::string& stage) { std::cout << "  " << stage << "...\n"; }));
            const auto& seq = result->sequence;
            std::cout << "\nControl points: " << seq.controlPoints.size()
                      << " | MU: " << std::fixed << std::setprecision(1) << seq.totalMU << " ("
                      << seq.totalMU * state.plan->machineMuPerWeight() << " machine MU/fraction)"
                      << " | delivery time: " << seq.totalTimeSec << " s\n";
            std::cout << "\n--- Arc Dose Statistics ---\n";
            PlanAnalysis::print(result->stats);
            // Course-level aggregate (geometric descriptors on estimated dose; not clinical).
            PlanAnalysis::printPlanQualityIndices(
                PlanAnalysis::computePlanQualityIndices(result->stats, cfg.base.targetDose, false));
            state.doseResult = result->dose;
            state.arcResult = result;
        } catch (const std::exception& e) {
            std::cerr << "\nError: " << e.what() << "\n";
            return 1;
        }
        std::cout << "=== Done ===\n";
        return 0;
    }
    if (!(cfg.base.targetDose > 0.0) || !std::isfinite(cfg.base.targetDose)) {
        std::cerr << "Error: no prescription. Pass --target-dose <Gy> (the plan has none).\n";
        return 1;
    }
    // DAO needs no fluence model up front: only a dose grid and the engine settings.
    if (!state.displayGrid) {
        state.displayGrid = std::make_shared<Grid>(Grid::createDoseGrid(
            state.patientData->getGrid(), {doseResolution, doseResolution, doseResolution}));
        state.computeGrid = state.displayGrid;
    }
    if (!state.doseOp) {
        cfg.engineOptions.numThreads = numThreads;
        cfg.engineOptions.excludeExternal = excludeExternal;
    }
    const double res = state.plan->getMachine().getGeometry().leafPositionResolution;
    if (res > 0.0) cfg.seed.leafPositionResolution = res;

    std::cout << "\n=== VMAT Direct Aperture Optimization ===\n";
    std::cout << "Prescription: " << cfg.base.targetDose << " Gy (" << rxSource << ")\n";
    try {
        auto protocol = ObjectiveProtocol::lungIMRT(cfg.base.targetDose);
        auto objectives = ObjectiveBuilder::build(protocol, *state.patientData, state.patientData->getGrid(),
                                                  *state.displayGrid, cfg.base.targetDose);

        auto result = std::make_shared<ArcPipelineResult>(ArcPipeline::run(
            *state.stf, *state.plan, *state.patientData, *state.displayGrid, std::move(objectives), cfg,
            [](const std::string& stage) { std::cout << "  " << stage << "...\n"; }));

        const auto& seq = result->sequence;
        std::cout << "\nControl points: " << seq.controlPoints.size()
                  << " | MU: " << std::fixed << std::setprecision(1) << seq.totalMU
                  << " | delivery time: " << seq.totalTimeSec << " s\n"
                  << "Slowest gantry speed: " << std::setprecision(2) << seq.minGantrySpeed << " deg/s"
                  << " | max leaf speed: " << seq.maxLeafSpeed << " mm/s"
                  << " | mean leaf travel: " << seq.meanLeafTravel << " mm/cp"
                  << " | slowed control points: " << seq.slowedControlPoints << "\n";
        std::cout << "DAO: " << result->leafIterations << " accepted steps, objective " << std::scientific
                  << result->initialLeafObjective << " -> " << result->finalLeafObjective << std::fixed << "\n";
        std::cout << "\n--- Arc Dose Statistics ---\n";
        PlanAnalysis::print(result->stats);
        // Course-level aggregate (geometric descriptors on estimated dose; not clinical).
        PlanAnalysis::printPlanQualityIndices(
            PlanAnalysis::computePlanQualityIndices(result->stats, cfg.base.targetDose, false));

        state.doseResult = result->dose;
        state.arcResult = result;
    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << "\n";
        return 1;
    }
    std::cout << "=== Done ===\n";
    return 0;
}

// ── doseCalc command: build the matrix-free dose model ──
int doseCalc(const std::vector<std::string>& args, WorkflowState& state) {
    if (!state.stf || state.stf->isEmpty()) {
        std::cerr << "Error: No STF generated. Use 'plan' first.\n";
        return 1;
    }

    const DoseCalcPipelineOptions defaults;
    double doseResolution = defaults.resolution[0];
    bool excludeExternal = defaults.excludeExternal;
    double fluencePixelMm = defaults.fluencePixelMm;
    DoseComputeBackend computeBackend = DoseComputeBackend::Auto;
    size_t gpuMemoryBudgetMiB = 0;
    int numThreads = 0;

    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "--dose-resolution" && i + 1 < args.size()) {
            doseResolution = std::stod(args[++i]);
        } else if (args[i] == "--engine" && i + 1 < args.size()) {
            const std::string engine = args[++i];
            if (engine != "matrix-free") {
                std::cerr << "Error: --engine must be matrix-free (the stored dose-matrix engine was removed)\n";
                return 1;
            }
        } else if (args[i] == "--fluence-pixel" && i + 1 < args.size()) {
            fluencePixelMm = std::stod(args[++i]);
            if (!std::isfinite(fluencePixelMm) || fluencePixelMm < 0.5) {
                std::cerr << "Error: --fluence-pixel must be finite and at least 0.5 mm\n";
                return 1;
            }
        } else if (args[i] == "--backend" && i + 1 < args.size()) {
            const std::string backend = args[++i];
            if (backend == "cpu") { std::cerr << "Error: --backend cpu was removed; OptiRad requires CUDA for dose calculation (use auto or cuda)\n"; return 1; }
            else if (backend == "cuda") computeBackend = DoseComputeBackend::CUDA;
            else if (backend == "auto") computeBackend = DoseComputeBackend::Auto;
            else { std::cerr << "Error: --backend must be auto or cuda\n"; return 1; }
        } else if (args[i] == "--gpu-memory-mb" && i + 1 < args.size()) {
            const long long budget = std::stoll(args[++i]);
            if (budget < 0 || budget > 1048576) {
                std::cerr << "Error: GPU memory budget must be between 0 and 1048576 MiB\n";
                return 1;
            }
            gpuMemoryBudgetMiB = static_cast<size_t>(budget);
        } else if (args[i] == "--full-body") {
            excludeExternal = false;
        } else if (args[i] == "--threads" && i + 1 < args.size()) {
            numThreads = std::stoi(args[++i]);
        }
    }

    std::cout << "\n=== Dose Calculation ===\n";
    std::cout << "Resolution: " << doseResolution << " mm | Engine: matrix-free\n";

    DoseCalcPipelineOptions opts;
    opts.resolution = {doseResolution, doseResolution, doseResolution};
    opts.excludeExternal = excludeExternal;
    opts.numThreads = numThreads;
    opts.fluencePixelMm = fluencePixelMm;
    opts.computeBackend = computeBackend;
    opts.gpuMemoryBudgetMiB = gpuMemoryBudgetMiB;

    auto progressCb = [](int current, int total) {
        std::cout << "\r  Beam " << current << "/" << total << std::flush;
    };

    try {
        auto result = DoseCalculationPipeline::run(
            *state.plan, *state.stf, *state.patientData, opts, progressCb);
        state.resetDoseOperator();
        state.resetLeafSequence();
        state.doseOp = result.doseOp;
        state.computeBackend = computeBackend;
        state.gpuMemoryBudgetMiB = gpuMemoryBudgetMiB;
        state.fluencePixelMm = fluencePixelMm;
        state.displayGrid = result.doseGrid;
        state.computeGrid = result.doseGrid;

        std::cout << "\nMatrix-free: " << state.doseOp->getNumVoxels()
              << " x " << state.doseOp->getNumBixels() << "\n";
        std::cout << "\n";
    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << "\n";
        return 1;
    }

    std::cout << "=== Done ===\n";
    return 0;
}

// ── optimize command: run L-BFGS-B fluence optimization ──
int optimize(const std::vector<std::string>& args, WorkflowState& state) {
    if (!state.doseOperatorReady()) {
        std::cerr << "Error: No dose operator computed. Use 'doseCalc' first.\n";
        return 1;
    }

    OptimizationConfig config;
    int maxIter = config.maxIterations;
    double tolerance = config.tolerance;
    double targetDose = state.plan ? state.plan->getPrescribedDose() : 0.0;
    std::string rxSource = "plan prescription";
    double smooth = config.spatialSmoothingWeight;
    double l2Reg = config.l2RegWeight;
    double l1Reg = config.l1RegWeight;

    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "--max-iter" && i + 1 < args.size()) {
            maxIter = std::stoi(args[++i]);
        } else if (args[i] == "--tolerance" && i + 1 < args.size()) {
            tolerance = std::stod(args[++i]);
        } else if (args[i] == "--target-dose" && i + 1 < args.size()) {
            targetDose = std::stod(args[++i]);
            rxSource = "--target-dose";
        } else if (args[i] == "--smooth" && i + 1 < args.size()) {
            smooth = std::stod(args[++i]);
        } else if (args[i] == "--l2-reg" && i + 1 < args.size()) {
            l2Reg = std::stod(args[++i]);
        } else if (args[i] == "--l1-reg" && i + 1 < args.size()) {
            l1Reg = std::stod(args[++i]);
        } else {
            parseNtoArg(args, i, config.nto);
        }
    }

    if (!(targetDose > 0.0) || !std::isfinite(targetDose)) {
        std::cerr << "Error: no prescription. Pass --target-dose <Gy> (the plan has none).\n";
        return 1;
    }

    std::cout << "\n=== Optimization ===\n";
    std::cout << "Max iter: " << maxIter << " | Tolerance: " << tolerance
              << " | Prescription: " << targetDose << " Gy (" << rxSource << ")\n";
    if (smooth > 0.0) std::cout << "Spatial smoothing: " << smooth << "\n";
    if (l2Reg > 0.0) std::cout << "L2 regularization: " << l2Reg << "\n";
    if (l1Reg > 0.0) std::cout << "L1 regularization (MU penalty): " << l1Reg << "\n";

    config.maxIterations = maxIter;
    config.tolerance = tolerance;
    config.targetDose = targetDose;
    config.spatialSmoothingWeight = smooth;
    config.l2RegWeight = l2Reg;
    config.l1RegWeight = l1Reg;
    config.finalDose.pixelMm = state.fluencePixelMm;
    config.finalDose.backend = state.computeBackend;
    config.finalDose.gpuMemoryBudgetMiB = state.gpuMemoryBudgetMiB;

    // Store prescribed dose in plan (single source of truth)
    if (state.plan) {
        state.plan->setPrescribedDose(targetDose);
    }

    auto protocol = ObjectiveProtocol::lungIMRT(targetDose);

    try {
        auto result = OptimizationPipeline::run(
            *state.doseOp, config, protocol, *state.patientData, *state.displayGrid,
            state.stf ? state.stf.get() : nullptr, state.plan.get());

        state.optimizedWeights = std::move(result.weights);
        state.optimizationConfig = config;
        state.doseResult = result.doseResult;

        std::cout << "\nOptimization " << (result.converged ? "converged" : "reached max iterations")
                  << " in " << result.iterations << " iterations\n"
                  << "Final objective: ";
        // OPTIRAD_FULL_PRECISION=1 (exactly) prints the objective to full precision, which is how
        // run-to-run bit-reproducibility is verified. Formatting goes through a local stream so
        // std::scientific/setprecision never leak into the default output or PlanAnalysis::print.
        {
            std::ostringstream objOut;
            if (const char* fp = std::getenv("OPTIRAD_FULL_PRECISION"); fp && fp[0] == '1' && fp[1] == '\0')
                objOut << std::scientific << std::setprecision(17);
            objOut << result.finalObjective;
            std::cout << objOut.str() << "\n";
        }

        PlanAnalysis::print(result.stats);
        // Course-level aggregate (geometric descriptors on estimated dose; not clinical).
        PlanAnalysis::printPlanQualityIndices(
            PlanAnalysis::computePlanQualityIndices(result.stats, targetDose, false));
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    std::cout << "=== Done ===\n";
    return 0;
}

// ── exportRTPlan command: write RT Plan DICOM after leaf sequencing ──
int exportRTPlan(const std::vector<std::string>& args, WorkflowState& state) {
    const bool vmatExport = state.plan && state.plan->isVmat() && state.arcResult &&
                            !state.arcResult->sequence.controlPoints.empty();
    if (!vmatExport && !state.leafSequenceDone()) {
        std::cerr << "Error: Leaf sequencing not done. Use 'leafSeq' first"
                  << " (or 'arcSeq' for a VMAT plan).\n";
        return 1;
    }
    if (!state.plan) {
        std::cerr << "Error: Plan not available.\n";
        return 1;
    }
    if (!vmatExport && !state.stf) {
        std::cerr << "Error: STF not available.\n";
        return 1;
    }

    std::string outputDir = "./rtplan_export";
    bool centreAngle = false;
    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i] == "--output" && i + 1 < args.size()) {
            outputDir = args[++i];
        } else if (args[i] == "--layout") {
            // A trailing --layout with no value must not be silently ignored:
            // the user would get the default layout while believing they asked
            // for another one.
            if (i + 1 >= args.size()) {
                std::cerr << "Error: --layout requires a value "
                          << "(expected pair-boundary or centre-angle)\n";
                return 1;
            }
            const std::string layout = args[++i];
            if (layout == "centre-angle") centreAngle = true;
            else if (layout != "pair-boundary") {
                std::cerr << "Error: unknown --layout '" << layout
                          << "' (expected pair-boundary or centre-angle)\n";
                return 1;
            }
        }
    }
    if (centreAngle && !vmatExport) {
        std::cerr << "Error: --layout applies to VMAT arc exports only.\n";
        return 1;
    }

    std::cout << "\n=== Export RT Plan DICOM ===\n";
    std::cout << "Output directory: " << outputDir << "\n";
    if (vmatExport)
        std::cout << "Control point layout: " << (centreAngle ? "centre-angle" : "pair-boundary") << "\n";
    if (state.dicomContext.isValid()) {
        std::cout << "Study UID: " << state.dicomContext.studyInstanceUID << "\n";
    } else {
        std::cout << "Note: no DICOM context — standalone UIDs will be generated\n";
    }

    DicomExporter exporter;
    DicomContext ctx = state.dicomContext;
    ctx.vmatCentreAngleLayout = centreAngle;
    bool ok = vmatExport
                  ? exporter.exportVmatPlan(*state.plan, state.arcResult->sequence,
                                            ctx, outputDir)
                  : exporter.exportRTPlan(*state.plan, *state.stf,
                                          state.leafSequences,
                                          state.dicomContext,
                                          outputDir);
    if (!ok) {
        std::cerr << "Error: RT Plan export failed (check log for details)\n";
        return 1;
    }
    if (vmatExport)
        std::cout << "VMAT plan: " << state.arcResult->sequence.controlPoints.size()
                  << " delivered control points exported as dynamic arcs\n";

    std::cout << "=== Done ===\n";
    return 0;
}

int main(int argc, char* argv[]) {
    Logger::init();
    // Before any CUDA work: park sync waits on a futex instead of spinning (see dose/CudaDeviceScheduling.hpp).
    configureCudaDeviceScheduling();

    WorkflowState state;

    if (argc < 2) {
        printUsage(argv[0]);
        return 1;
    }

    std::string command = argv[1];

    if (command == "help" || command == "-h" || command == "--help") {
        printUsage(argv[0]);
        return 0;
    }

    if (command == "load") {
        if (argc < 3) {
            std::cerr << "Error: Missing DICOM directory path\n";
            return 1;
        }
        return loadDicom(argv[2], state);
    }


    if (command == "plan") {
        std::cerr << "Error: Use 'interactive' mode to load data then create a plan.\n";
        std::cerr << "  " << argv[0] << " interactive\n";
        return 1;
    }

    if (command == "generateStf") {
        std::cerr << "Error: 'generateStf' has been merged into 'plan'. STF is now generated automatically.\n";
        return 1;
    }

    if (command == "interactive") {
        return runInteractive(state);
    }

    if (command == "optimize") {
        std::vector<std::string> optArgs;
        for (int i = 2; i < argc; ++i) optArgs.emplace_back(argv[i]);
        return optimize(optArgs, state);
    }

    if (command == "leafSeq") {
        std::vector<std::string> lsArgs;
        for (int i = 2; i < argc; ++i) lsArgs.emplace_back(argv[i]);
        return leafSeq(lsArgs, state);
    }

    if (command == "arcSeq") {
        std::vector<std::string> asArgs;
        for (int i = 2; i < argc; ++i) asArgs.emplace_back(argv[i]);
        return arcSeq(asArgs, state);
    }

    if (command == "doseCalc") {
        std::vector<std::string> dcArgs;
        for (int i = 2; i < argc; ++i) dcArgs.emplace_back(argv[i]);
        return doseCalc(dcArgs, state);
    }

    if (command == "exportRTPlan") {
        std::vector<std::string> epArgs;
        for (int i = 2; i < argc; ++i) epArgs.emplace_back(argv[i]);
        return exportRTPlan(epArgs, state);
    }

    std::cerr << "Unknown command: " << command << "\n";
    printUsage(argv[0]);
    return 1;
}
