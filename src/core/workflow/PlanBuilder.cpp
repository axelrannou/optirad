#include "PlanBuilder.hpp"
#include "io/MachineLoader.hpp"
#include "steering/PhotonIMRTStfGenerator.hpp"
#include "utils/Logger.hpp"
#include <stdexcept>

namespace optirad {

std::array<double, 3> PlanBuilder::resolveIsocenter(const PlanConfig& config, const Plan& plan,
                                                    const PatientData* patientData) {
    auto describe = [](const std::array<double, 3>& p) {
        return "(" + std::to_string(p[0]) + ", " + std::to_string(p[1]) + ", " + std::to_string(p[2]) + ")";
    };
    if (config.isocenter) {
        Logger::info("Isocenter from plan configuration: " + describe(*config.isocenter));
        return *config.isocenter;
    }
    if (patientData && patientData->hasImportedPlan()) {
        const ImportedPlan& imported = *patientData->getImportedPlan();
        if (imported.hasMultipleIsocenters())
            Logger::warn("Imported RTPLAN has several isocenters; using the first beam's");
        const auto iso = *imported.isocenter();
        Logger::info("Isocenter from imported RTPLAN: " + describe(iso));
        return iso;
    }
    const auto iso = plan.computeIsoCenter();
    Logger::info("Isocenter computed from target structures: " + describe(iso));
    return iso;
}

PlanBuilder::Result PlanBuilder::build(const PlanConfig& config,
                                       std::shared_ptr<PatientData> patientData) {
    Result result;

    auto plan = std::make_shared<Plan>();
    plan->setName("TreatmentPlan");
    plan->setRadiationMode(config.radiationMode);
    plan->setNumOfFractions(config.numFractions);
    plan->setPatientData(patientData);

    // Load machine
    plan->setMachine(MachineLoader::load(config.radiationMode, config.machineName));

    plan->setDeliveryMode(config.deliveryMode);
    plan->setVmatSettings(config.vmat);

    // Configure STF properties
    StfProperties stfProps;
    if (config.deliveryMode == DeliveryMode::VMAT) {
        if (config.vmat.arcs.empty()) throw std::runtime_error("VMAT plan needs at least one arc");
        std::vector<double> gantry, couch, collimator;
        for (const auto& s : ArcGeometry::sectors(config.vmat)) {
            gantry.push_back(s.centerAngle);
            couch.push_back(s.couchAngle);
            collimator.push_back(s.collimatorAngle);
        }
        stfProps.setGantryAngles(gantry);
        stfProps.setCouchAngles(couch);
        stfProps.setCollimatorAngles(collimator);
    } else if (!config.gantryAngles.empty()) {
        stfProps.setGantryAngles(config.gantryAngles);
    } else {
        stfProps.setGantryAngles(config.gantryStart, config.gantryStep, config.gantryStop);
    }

    if (config.deliveryMode == DeliveryMode::VMAT) {
        // Couch angles were set per arc above.
    } else if (!config.couchAngles.empty()) {
        stfProps.setCouchAngles(config.couchAngles);
    } else if (config.couchStep > 0.0) {
        stfProps.setCouchAngles(config.couchStart, config.couchStep, config.couchStop);
    } else {
        stfProps.setUniformCouchAngle(config.couchStart);
    }
    if (config.deliveryMode != DeliveryMode::VMAT)
        stfProps.setCollimatorAngles(config.collimatorAngles);

    stfProps.ensureConsistentAngles();
    stfProps.bixelWidth = config.bixelWidth;

    stfProps.setUniformIsoCenter(resolveIsocenter(config, *plan, patientData.get()));

    if (config.doseGridResolution) {
        plan->setDoseGridResolution(*config.doseGridResolution);
    } else if (patientData && patientData->getImportedDoseGridResolution()) {
        plan->setDoseGridResolution(*patientData->getImportedDoseGridResolution());
    }
    if (config.prescribedDose && *config.prescribedDose > 0.0) plan->setPrescribedDose(*config.prescribedDose);

    plan->setStfProperties(stfProps);
    result.plan = plan;

    // Auto-generate STF for generic (non-phase-space) machines
    if (!plan->getMachine().isPhaseSpace()) {
        const auto& stfP = plan->getStfProperties();
        std::array<double, 3> isoRef = {0.0, 0.0, 0.0};
        if (!stfP.isoCenters.empty()) {
            isoRef = stfP.isoCenters[0];
        }

        PhotonIMRTStfGenerator generator(0.0, 360.0, 360.0, stfP.bixelWidth, isoRef);
        generator.setMachine(plan->getMachine());
        generator.setRadiationMode(plan->getRadiationMode());
        generator.setGantryAngles(stfP.gantryAngles);
        generator.setCouchAngles(stfP.couchAngles);
        generator.setCollimatorAngles(stfP.collimatorAngles);

        if (patientData && patientData->hasValidCT() && patientData->hasStructures()) {
            const auto* ct = patientData->getCTVolume();
            const auto* structureSet = patientData->getStructureSet();
            const auto& grid = ct->getGrid();

            // Dilate once for the whole run and hand the result to the generator as pre-computed
            // coordinates with the explicit precomputed-margin signal. The margin depends only on
            // the structures, the grid and the bixel width, all fixed for the lifetime of this
            // plan, but the workflows below rebuild a fresh generator per STF: the DAO resolution
            // stages and the control-point beams each re-dilated the identical margin. Carrying it
            // on the plan lets them reuse it. setCTResolution still has to be set: it pads the
            // bixel grid when the bixel is narrower than the voxel, independently of the margin.
            std::vector<Vec3> marginCoords =
                PhotonIMRTStfGenerator::dilateTargetCoords(grid, *structureSet, stfP.bixelWidth);
            generator.setTargetVoxelCoords(marginCoords);
            generator.setPrecomputedMargin(true);
            generator.setCTResolution(grid.getSpacing());

            // Empty when no target-typed structure has voxels. Still carried, so a later generator
            // reproduces that "no target" decision instead of re-dilating and finding the same
            // nothing; the generator's own empty-target fallback gives the identical outcome.
            // The fingerprint (read here, after the dilation — the dilation does not mutate the
            // patient data, so either order gives the same value) lets reuse sites verify the
            // inputs are unchanged before trusting the margin.
            plan->setTargetMarginCoords(std::move(marginCoords),
                                        Plan::targetMarginFingerprintOf(*patientData));
        }

        result.stfProps = generator.generate();
        result.stf = std::make_shared<Stf>(generator.generateStf());
    }

    return result;
}

} // namespace optirad
