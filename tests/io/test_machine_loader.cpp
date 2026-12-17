#include <gtest/gtest.h>
#include "io/MachineLoader.hpp"
#include "core/Machine.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#ifndef OPTIRAD_DATA_DIR
#define OPTIRAD_DATA_DIR "."
#endif

namespace optirad::tests {

class MachineLoaderTest : public ::testing::Test {};

// ============================================================================
// Successful loading
// ============================================================================

TEST_F(MachineLoaderTest, LoadGenericPhotonFromDataDir) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    EXPECT_EQ(machine.getName(), "Generic");
    EXPECT_EQ(machine.getRadiationMode(), "photons");
}

TEST_F(MachineLoaderTest, MetaFieldsCorrect) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    const auto& meta = machine.getMeta();
    EXPECT_EQ(meta.name, "Generic");
    EXPECT_EQ(meta.radiationMode, "photons");
    EXPECT_EQ(meta.dataType, "-");
    EXPECT_EQ(meta.createdOn, "27-Oct-2015");
    EXPECT_EQ(meta.createdBy, "wieserh");
    EXPECT_DOUBLE_EQ(meta.SAD, 1000.0);
    EXPECT_DOUBLE_EQ(meta.SCD, 500.0);
}

TEST_F(MachineLoaderTest, DataScalarFieldsCorrect) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    const auto& data = machine.getData();
    EXPECT_DOUBLE_EQ(data.energy, 6.0);
    EXPECT_DOUBLE_EQ(data.m, 0.005066);
    EXPECT_DOUBLE_EQ(data.penumbraFWHMatIso, 5.0);
}

TEST_F(MachineLoaderTest, BetasCorrect) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    const auto& betas = machine.getData().betas;
    EXPECT_DOUBLE_EQ(betas[0], 0.3252);
    EXPECT_DOUBLE_EQ(betas[1], 0.016);
    EXPECT_DOUBLE_EQ(betas[2], 0.0051);
}

TEST_F(MachineLoaderTest, PrimaryFluenceLoaded) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    const auto& fluence = machine.getData().primaryFluence;
    EXPECT_EQ(fluence.size(), 38u);

    // First entry: [0, 1]
    EXPECT_DOUBLE_EQ(fluence[0][0], 0.0);
    EXPECT_DOUBLE_EQ(fluence[0][1], 1.0);

    // Last entry: [325.27, 0.018089]
    EXPECT_NEAR(fluence.back()[0], 325.27, 1e-6);
    EXPECT_NEAR(fluence.back()[1], 0.018089, 1e-6);
}

TEST_F(MachineLoaderTest, KernelPositionsLoaded) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    const auto& kp = machine.getData().kernelPos;
    EXPECT_EQ(kp.size(), 360u);
    EXPECT_DOUBLE_EQ(kp[0], 0.0);
    EXPECT_DOUBLE_EQ(kp[1], 0.5);
    EXPECT_DOUBLE_EQ(kp.back(), 179.5);
}

TEST_F(MachineLoaderTest, KernelEntriesLoaded) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    const auto& kernel = machine.getData().kernel;

    // Should have 501 entries (SSD 500..1000)
    EXPECT_EQ(kernel.size(), 501u);

    // First entry: SSD = 500
    EXPECT_DOUBLE_EQ(kernel[0].SSD, 500.0);
    EXPECT_EQ(kernel[0].kernel1.size(), 360u);
    EXPECT_EQ(kernel[0].kernel2.size(), 360u);
    EXPECT_EQ(kernel[0].kernel3.size(), 360u);

    // Last entry: SSD = 1000
    EXPECT_DOUBLE_EQ(kernel.back().SSD, 1000.0);
}

TEST_F(MachineLoaderTest, ConstraintsCorrect) {
    Machine machine = MachineLoader::load("photons", "Generic", OPTIRAD_DATA_DIR);
    const auto& c = machine.getConstraints();
    EXPECT_DOUBLE_EQ(c.gantryRotationSpeed[0], 0.0);
    EXPECT_DOUBLE_EQ(c.gantryRotationSpeed[1], 6.0);
    EXPECT_DOUBLE_EQ(c.leafSpeed[0], 0.0);
    EXPECT_DOUBLE_EQ(c.leafSpeed[1], 60.0);
    EXPECT_DOUBLE_EQ(c.monitorUnitRate[0], 1.25);
    EXPECT_DOUBLE_EQ(c.monitorUnitRate[1], 10.0);
}

TEST_F(MachineLoaderTest, TrueBeamSTx6XLeafSpeedIs25MillimetersPerSecond) {
    const Machine machine = MachineLoader::load("photons", "TrueBeamSTx_6X", OPTIRAD_DATA_DIR);
    EXPECT_EQ(machine.getName(), "TrueBeamSTx_6X");
    EXPECT_FALSE(machine.getMeta().isFFF());
    EXPECT_EQ(machine.getGeometry().numLeaves, 120);
    EXPECT_DOUBLE_EQ(machine.getConstraints().leafSpeed[0], 0.0);
    EXPECT_DOUBLE_EQ(machine.getConstraints().leafSpeed[1], 25.0);
    EXPECT_DOUBLE_EQ(machine.getGeometry().doseRateMUPerMin, 600.0);
    EXPECT_DOUBLE_EQ(machine.getData().relativeFluence(150.0), 1.0);
    EXPECT_DOUBLE_EQ(machine.getData().depthDoseCorrection(200.0), 1.0);
}

TEST_F(MachineLoaderTest, TrueBeamSTx6FFFInheritsKernelsAndOverridesBeamMode) {
    const Machine base = MachineLoader::load("photons", "TrueBeamSTx_6X", OPTIRAD_DATA_DIR);
    const Machine fff = MachineLoader::load("photons", "TrueBeamSTx_6FFF", OPTIRAD_DATA_DIR);
    EXPECT_EQ(fff.getName(), "TrueBeamSTx_6FFF");
    EXPECT_TRUE(fff.getMeta().isFFF());
    EXPECT_EQ(fff.getData().kernel.size(), base.getData().kernel.size());
    EXPECT_EQ(fff.getData().betas, base.getData().betas);
    EXPECT_EQ(fff.getGeometry().numLeaves, 120);
    EXPECT_EQ(fff.getGeometry().leafWidths.size(), base.getGeometry().leafWidths.size());
    EXPECT_DOUBLE_EQ(fff.getConstraints().leafSpeed[1], 25.0);
    EXPECT_NEAR(fff.getGeometry().doseRateMUPerMin, 1400.0, 1e-3);

    const auto& data = fff.getData();
    EXPECT_DOUBLE_EQ(data.relativeFluence(0.0), 1.0);
    EXPECT_GT(data.relativeFluence(50.0), data.relativeFluence(100.0));
    EXPECT_NEAR(data.relativeFluence(100.0), std::pow(2.0, -0.34), 1e-3);
    EXPECT_DOUBLE_EQ(data.depthDoseCorrection(data.extraAttenuationRefDepth), 1.0);
    EXPECT_LT(data.depthDoseCorrection(100.0), data.depthDoseCorrection(50.0));
}

// The cohort-calibrated variant: a pure "output" child of TrueBeamSTx_6X that inherits the whole beam
// model (kernels, MLC, constraints) and restates only data.output_cGy_per_MU = 0.900, the median
// effective output estimated from the 24-plan Burdenko vendor-RTDOSE cohort (2004-2005). Unlike the
// 6FFF child it overrides nothing physical, so every inherited field must match the parent exactly.
TEST_F(MachineLoaderTest, TrueBeamSTx6X2004InheritsBeamModelAndCarriesCohortOutput) {
    const Machine base = MachineLoader::load("photons", "TrueBeamSTx_6X", OPTIRAD_DATA_DIR);
    const Machine m = MachineLoader::load("photons", "TrueBeamSTx_6X_2004", OPTIRAD_DATA_DIR);
    EXPECT_EQ(m.getName(), "TrueBeamSTx_6X_2004");
    EXPECT_DOUBLE_EQ(m.getData().outputCGyPerMU, 0.900);

    // Same flattened beam: kernels, betas, fluence, geometry and constraints all inherited from 6X.
    EXPECT_FALSE(m.getMeta().isFFF());
    EXPECT_EQ(m.getData().betas, base.getData().betas);
    EXPECT_EQ(m.getData().kernel.size(), base.getData().kernel.size());
    EXPECT_EQ(m.getData().kernelPos, base.getData().kernelPos);
    ASSERT_EQ(m.getData().kernel.size(), base.getData().kernel.size());
    for (size_t k = 0; k < m.getData().kernel.size(); ++k) {
        SCOPED_TRACE(k);
        EXPECT_DOUBLE_EQ(m.getData().kernel[k].SSD, base.getData().kernel[k].SSD);
        EXPECT_EQ(m.getData().kernel[k].kernel1, base.getData().kernel[k].kernel1);
        EXPECT_EQ(m.getData().kernel[k].kernel2, base.getData().kernel[k].kernel2);
        EXPECT_EQ(m.getData().kernel[k].kernel3, base.getData().kernel[k].kernel3);
    }
    EXPECT_EQ(m.getData().primaryFluence, base.getData().primaryFluence);
    EXPECT_EQ(m.getGeometry().numLeaves, base.getGeometry().numLeaves);
    EXPECT_EQ(m.getGeometry().leafWidths, base.getGeometry().leafWidths);
    EXPECT_DOUBLE_EQ(m.getGeometry().doseRateMUPerMin, base.getGeometry().doseRateMUPerMin);
    EXPECT_DOUBLE_EQ(m.getConstraints().leafSpeed[1], base.getConstraints().leafSpeed[1]);
    EXPECT_DOUBLE_EQ(m.getSAD(), base.getSAD());
    EXPECT_DOUBLE_EQ(m.getSCD(), base.getSCD());
    EXPECT_EQ(m.getMeta().createdOn, base.getMeta().createdOn);
    EXPECT_DOUBLE_EQ(m.getData().energy, base.getData().energy);
    EXPECT_DOUBLE_EQ(m.getData().m, base.getData().m);
    EXPECT_DOUBLE_EQ(m.getData().penumbraFWHMatIso, base.getData().penumbraFWHMatIso);
    EXPECT_DOUBLE_EQ(m.getGeometry().leafTransmission, base.getGeometry().leafTransmission);
    EXPECT_DOUBLE_EQ(m.getGeometry().effectiveLeafTransmission(), base.getGeometry().effectiveLeafTransmission());

    // The parent stays at the uncalibrated convention (the shipped files are untouched).
    EXPECT_DOUBLE_EQ(base.getData().outputCGyPerMU, 1.0);
}

// ============================================================================
// Error cases
// ============================================================================

TEST_F(MachineLoaderTest, ThrowsOnNonExistentFile) {
    EXPECT_THROW(
        MachineLoader::load("photons", "NonExistent", OPTIRAD_DATA_DIR),
        std::runtime_error
    );
}

TEST_F(MachineLoaderTest, ThrowsOnBadPath) {
    EXPECT_THROW(
        MachineLoader::loadFromFile("/nonexistent/path/machine.json"),
        std::runtime_error
    );
}

// A child whose "inherits" parent file does not exist next to it must fail loudly, not silently fall
// back to defaults (which would deliver a beam model nobody commissioned).
TEST_F(MachineLoaderTest, ThrowsOnMissingInheritsParent) {
    const auto path = std::filesystem::temp_directory_path() / "optirad_test_inherit_missing.json";
    std::ofstream(path) << R"({"inherits":"NoSuchMachine","meta":{"name":"Orphan","radiationMode":"photons",)"
                          R"("SAD":1000.0,"SCD":500.0},"data":{"energy":6.0}})";
    EXPECT_THROW(MachineLoader::loadFromFile(path.string()), std::runtime_error);
    std::filesystem::remove(path);
}

// ============================================================================
// MLC.leaf_transmission validation (the gate that protects the VMAT deliverable-dose model)
// ============================================================================

namespace {

// Minimal generic machine file whose only interesting key is MLC.leaf_transmission.
std::string writeTransmissionMachine(const std::string& name, const std::string& transmissionJson) {
    const auto path = std::filesystem::temp_directory_path() / ("optirad_test_" + name + ".json");
    std::ofstream file(path);
    file << R"({"meta":{"name":")" << name << R"(","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
            R"("machineType":"Generic"},)"
            R"("MLC":{"type":"TestMLC","num_leaves":4,"leaf_width_mm":[5.0],"num_inner_pairs":2,)"
            R"("leaf_transmission":)" << transmissionJson << "}}";
    file.close();
    return path.string();
}

} // namespace

TEST_F(MachineLoaderTest, LeafTransmissionInRangeLoads) {
    const auto path = writeTransmissionMachine("trans_ok", "0.018");
    Machine machine = MachineLoader::loadFromFile(path);
    EXPECT_DOUBLE_EQ(machine.getGeometry().leafTransmission, 0.018);
    std::filesystem::remove(path);
}

TEST_F(MachineLoaderTest, LeafTransmissionRejectsOutOfRangeWithFileName) {
    for (const char* bad : {"1.0", "1.5", "-0.001", "-1.0"}) {
        SCOPED_TRACE(bad);
        const auto path = writeTransmissionMachine("trans_bad", bad);
        try {
            EXPECT_THROW(MachineLoader::loadFromFile(path), std::runtime_error);
        } catch (...) {}
        // The message must name the file and the key so a bad machine file is diagnosable.
        try {
            MachineLoader::loadFromFile(path);
            FAIL() << "expected a throw for leaf_transmission=" << bad;
        } catch (const std::exception& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find("leaf_transmission"), std::string::npos) << what;
            EXPECT_NE(what.find(path), std::string::npos) << what;
        }
        std::filesystem::remove(path);
    }
}

// Strict JSON rejects NaN/Infinity literals at parse time; the loader's finite checks are the second
// line of defence for programmatically built JSON. The parse error still fails the load with the file name.
TEST_F(MachineLoaderTest, LeafTransmissionNaNLiteralFailsTheLoad) {
    const auto path = writeTransmissionMachine("trans_nan", "NaN");
    EXPECT_THROW(MachineLoader::loadFromFile(path), std::runtime_error);
    std::filesystem::remove(path);
}

// The transmission model is OPT-IN: a machine file may carry the physical value without the dose
// engines applying it. The shipped files keep leaf_transmission = 0.018 (real Varian data) and must
// report an effective T of 0, so the delivered dose stays the geometric one by default.
TEST_F(MachineLoaderTest, ShippedMachinesCarryTransmissionButDoNotApplyItByDefault) {
    for (const char* name : {"Generic", "TrueBeamSTx_6X"}) {
        SCOPED_TRACE(name);
        const Machine machine = MachineLoader::load("photons", name, OPTIRAD_DATA_DIR);
        EXPECT_DOUBLE_EQ(machine.getGeometry().leafTransmission, 0.018)
            << "the physical value must stay in the file so the feature remains discoverable";
        EXPECT_FALSE(machine.getGeometry().applyLeafTransmission);
        EXPECT_DOUBLE_EQ(machine.getGeometry().effectiveLeafTransmission(), 0.0);
    }
}

// Opting in with MLC.apply_leaf_transmission restores the physical value verbatim; a machine without
// the switch (or with it false) is unaffected.
TEST_F(MachineLoaderTest, ApplyLeafTransmissionSwitchOptsIntoTheModel) {
    const auto write = [&](const std::string& name, const std::string& switchJson) {
        const auto path = std::filesystem::temp_directory_path() / ("optirad_test_" + name + ".json");
        std::ofstream(path) << R"({"meta":{"name":")" << name
                            << R"(","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                               R"("machineType":"Generic"},)"
                               R"("MLC":{"type":"TestMLC","num_leaves":4,"leaf_width_mm":[5.0],)"
                               R"("num_inner_pairs":2,"leaf_transmission":0.018)"
                            << switchJson << "}}";
        return path;
    };

    const auto on = write("trans_apply_on", R"(,"apply_leaf_transmission":true)");
    EXPECT_TRUE(MachineLoader::loadFromFile(on.string()).getGeometry().applyLeafTransmission);
    EXPECT_DOUBLE_EQ(MachineLoader::loadFromFile(on.string()).getGeometry().effectiveLeafTransmission(),
                     0.018);
    std::filesystem::remove(on);

    const auto off = write("trans_apply_off", R"(,"apply_leaf_transmission":false)");
    EXPECT_DOUBLE_EQ(MachineLoader::loadFromFile(off.string()).getGeometry().effectiveLeafTransmission(),
                     0.0);
    std::filesystem::remove(off);

    // No switch at all: the default is opt-out.
    const auto absent = write("trans_apply_absent", "");
    const Machine machine = MachineLoader::loadFromFile(absent.string());
    EXPECT_FALSE(machine.getGeometry().applyLeafTransmission);
    EXPECT_DOUBLE_EQ(machine.getGeometry().leafTransmission, 0.018);
    EXPECT_DOUBLE_EQ(machine.getGeometry().effectiveLeafTransmission(), 0.0);
    std::filesystem::remove(absent);
}

// The switch must be a JSON boolean. nlohmann's get<bool>() would throw a type_error naming neither the
// file nor the key, so the loader wraps it the way the leaf_transmission range gate does.
TEST_F(MachineLoaderTest, NonBooleanApplyLeafTransmissionNamesTheFile) {
    const auto path = std::filesystem::temp_directory_path() / "optirad_test_trans_apply_badtype.json";
    std::ofstream(path) << R"({"meta":{"name":"BadSwitch","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                          R"("machineType":"Generic"},)"
                          R"("MLC":{"type":"TestMLC","num_leaves":4,"leaf_width_mm":[5.0],)"
                          R"("num_inner_pairs":2,"leaf_transmission":0.018,"apply_leaf_transmission":"yes"}})";
    try {
        MachineLoader::loadFromFile(path.string());
        FAIL() << "expected a throw for apply_leaf_transmission=\"yes\"";
    } catch (const std::exception& e) {
        const std::string what = e.what();
        EXPECT_NE(what.find("apply_leaf_transmission"), std::string::npos) << what;
        EXPECT_NE(what.find(path.string()), std::string::npos) << what;
    }
    std::filesystem::remove(path);
}

// A machine that opted in but has no leaf_transmission key keeps T = 0 (nothing to apply).
TEST_F(MachineLoaderTest, ApplySwitchWithoutTransmissionValueIsZero) {
    const auto path = std::filesystem::temp_directory_path() / "optirad_test_trans_apply_novalue.json";
    std::ofstream(path) << R"({"meta":{"name":"NoValue","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                          R"("machineType":"Generic"},)"
                          R"("MLC":{"type":"TestMLC","num_leaves":4,"leaf_width_mm":[5.0],)"
                          R"("num_inner_pairs":2,"apply_leaf_transmission":true}})";
    const Machine machine = MachineLoader::loadFromFile(path.string());
    EXPECT_TRUE(machine.getGeometry().applyLeafTransmission);
    EXPECT_DOUBLE_EQ(machine.getGeometry().effectiveLeafTransmission(), 0.0);
    std::filesystem::remove(path);
}

TEST_F(MachineLoaderTest, MissingLeafTransmissionMeansZero) {
    const auto path = std::filesystem::temp_directory_path() / "optirad_test_trans_absent.json";
    std::ofstream(path) << R"({"meta":{"name":"Absent","radiationMode":"photons","SAD":1000.0,"SCD":500.0},)"
                          R"("MLC":{"type":"TestMLC","num_leaves":4,"leaf_width_mm":[5.0],"num_inner_pairs":2}})";
    Machine machine = MachineLoader::loadFromFile(path.string());
    EXPECT_DOUBLE_EQ(machine.getGeometry().leafTransmission, 0.0);
    std::filesystem::remove(path);
}

// ============================================================================
// data.output_cGy_per_MU: absolute machine output calibration (default 1.0)
// ============================================================================

namespace {

// Minimal generic machine file whose only interesting key is data.output_cGy_per_MU.
std::string writeOutputMachine(const std::string& name, const std::string& outputJson) {
    const auto path = std::filesystem::temp_directory_path() / ("optirad_test_" + name + ".json");
    std::ofstream file(path);
    file << R"({"meta":{"name":")" << name << R"(","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
            R"("machineType":"Generic"},"data":{"energy":6.0)"
         << (outputJson.empty() ? "" : R"(,"output_cGy_per_MU":)" + outputJson) << "}}";
    file.close();
    return path.string();
}

} // namespace

// Absent key = 1.0: the unit-integral kernels already model a beam commissioned to 1 cGy/MU, and every
// shipped machine file omits the key.
TEST_F(MachineLoaderTest, OutputCalibrationDefaultsToOne) {
    const auto path = writeOutputMachine("out_absent", "");
    Machine machine = MachineLoader::loadFromFile(path);
    EXPECT_DOUBLE_EQ(machine.getData().outputCGyPerMU, 1.0);
    std::filesystem::remove(path);

    for (const char* name : {"Generic", "TrueBeamSTx_6X"}) {
        SCOPED_TRACE(name);
        EXPECT_DOUBLE_EQ(MachineLoader::load("photons", name, OPTIRAD_DATA_DIR).getData().outputCGyPerMU,
                         1.0)
            << "shipped machine files must stay at the uncalibrated convention";
    }
}

TEST_F(MachineLoaderTest, OutputCalibrationParsesValidValue) {
    const auto path = writeOutputMachine("out_ok", "0.876");
    Machine machine = MachineLoader::loadFromFile(path);
    EXPECT_DOUBLE_EQ(machine.getData().outputCGyPerMU, 0.876);
    std::filesystem::remove(path);

    // Range endpoints are inclusive.
    const auto lo = writeOutputMachine("out_lo", "0.5");
    EXPECT_DOUBLE_EQ(MachineLoader::loadFromFile(lo).getData().outputCGyPerMU, 0.5);
    std::filesystem::remove(lo);
    const auto hi = writeOutputMachine("out_hi", "2.0");
    EXPECT_DOUBLE_EQ(MachineLoader::loadFromFile(hi).getData().outputCGyPerMU, 2.0);
    std::filesystem::remove(hi);
}

// Zero, negatives and out-of-range values would scale every dose the wrong way; the message must name
// the file and the key so a bad machine file is diagnosable.
TEST_F(MachineLoaderTest, OutputCalibrationRejectsOutOfRangeWithFileName) {
    for (const char* bad : {"0.0", "-0.876", "0.4999", "2.0001", "10.0", "0.0876"}) {
        SCOPED_TRACE(bad);
        const auto path = writeOutputMachine("out_bad", bad);
        try {
            MachineLoader::loadFromFile(path);
            FAIL() << "expected a throw for output_cGy_per_MU=" << bad;
        } catch (const std::exception& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find("output_cGy_per_MU"), std::string::npos) << what;
            EXPECT_NE(what.find(path), std::string::npos) << what;
        }
        std::filesystem::remove(path);
    }
}

// Strict JSON rejects NaN/Infinity literals at parse time; the load must still fail with the file name.
TEST_F(MachineLoaderTest, OutputCalibrationNaNLiteralFailsTheLoad) {
    const auto path = writeOutputMachine("out_nan", "NaN");
    EXPECT_THROW(MachineLoader::loadFromFile(path), std::runtime_error);
    std::filesystem::remove(path);
}

// nlohmann's get<double>() on a string throws a type_error naming neither the file nor the key, so the
// loader wraps it the way the leaf_transmission gates do.
TEST_F(MachineLoaderTest, NonNumericOutputCalibrationNamesTheFile) {
    const auto path = std::filesystem::temp_directory_path() / "optirad_test_out_badtype.json";
    std::ofstream(path) << R"({"meta":{"name":"BadOutput","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                          R"("machineType":"Generic"},"data":{"energy":6.0,"output_cGy_per_MU":"0.876"}})";
    try {
        MachineLoader::loadFromFile(path.string());
        FAIL() << "expected a throw for output_cGy_per_MU=\"0.876\"";
    } catch (const std::exception& e) {
        const std::string what = e.what();
        EXPECT_NE(what.find("output_cGy_per_MU"), std::string::npos) << what;
        EXPECT_NE(what.find(path.string()), std::string::npos) << what;
    }
    std::filesystem::remove(path);
}

// The phase-space schema carries the key next to the other beam properties, under "machine".
TEST_F(MachineLoaderTest, PhaseSpaceSchemaParsesOutputCalibration) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_phsp_out";
    std::filesystem::create_directories(dir);
    const auto path = dir / "ps_out.json";
    std::ofstream(path) << R"({"machine":{"name":"PSOut","type":"photon",)"
                          R"("source_to_isocenter_distance_cm":100.0,"output_cGy_per_MU":0.9}})";
    const Machine machine = MachineLoader::loadFromFile(path.string());
    EXPECT_DOUBLE_EQ(machine.getData().outputCGyPerMU, 0.9);
    std::filesystem::remove(path);

    const auto bad = dir / "ps_bad.json";
    {
        std::ofstream os(bad);
        os << R"({"machine":{"name":"PSBad","type":"photon",)"
              R"("source_to_isocenter_distance_cm":100.0,"output_cGy_per_MU":2.5}})";
    }
    try {
        MachineLoader::loadFromFile(bad.string());
        FAIL() << "expected a throw for output_cGy_per_MU=2.5";
    } catch (const std::exception& e) {
        EXPECT_NE(std::string(e.what()).find("output_cGy_per_MU"), std::string::npos) << e.what();
    }
    std::filesystem::remove(bad);
    std::filesystem::remove(dir);
}

// A derived beam model must keep the parent's calibration when it does not restate the key. Both schema
// branches update MachineData by reading the inherited value first (never fresh-constructing it), so this
// holds today by construction; the test exists because a refactor to a fresh MachineData in the "inherits"
// path would silently drop a commissioned output factor and scale every dose of the derived beam wrong.
TEST_F(MachineLoaderTest, OutputCalibrationIsInheritedFromParentMachine) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_inherit_out";
    std::filesystem::create_directories(dir);

    // Parent: a generic machine carrying the calibration. Named per the loader's inheritance convention,
    // machine_<radiationMode>_<inherits>.json, resolved next to the child file.
    {
        std::ofstream parent(dir / "machine_photons_CalParent.json");
        parent << R"({"meta":{"name":"CalParent","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                  R"("machineType":"Generic"},"data":{"energy":6.0,"output_cGy_per_MU":0.876}})";
    }
    // Child: inherits and overrides nothing about the output.
    {
        std::ofstream child(dir / "machine_photons_CalChild.json");
        child << R"({"meta":{"name":"CalChild","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                  R"("machineType":"Generic"},"inherits":"CalParent","data":{"energy":10.0}})";
    }

    const Machine parent = MachineLoader::loadFromFile((dir / "machine_photons_CalParent.json").string());
    const Machine child = MachineLoader::loadFromFile((dir / "machine_photons_CalChild.json").string());
    ASSERT_DOUBLE_EQ(parent.getData().outputCGyPerMU, 0.876);
    EXPECT_DOUBLE_EQ(child.getData().outputCGyPerMU, 0.876)
        << "a child machine that omits output_cGy_per_MU must keep the parent's commissioned value";
    EXPECT_DOUBLE_EQ(child.getData().energy, 10.0) << "sanity: the child's own keys still apply";

    // And a child that does restate the key wins over the parent.
    {
        std::ofstream override(dir / "machine_photons_CalOverride.json");
        override << R"({"meta":{"name":"CalOverride","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                    R"("machineType":"Generic"},"inherits":"CalParent","data":{"energy":6.0,)"
                    R"("output_cGy_per_MU":1.2}})";
    }
    EXPECT_DOUBLE_EQ(
        MachineLoader::loadFromFile((dir / "machine_photons_CalOverride.json").string())
            .getData().outputCGyPerMU,
        1.2);

    std::filesystem::remove(dir / "machine_photons_CalParent.json");
    std::filesystem::remove(dir / "machine_photons_CalChild.json");
    std::filesystem::remove(dir / "machine_photons_CalOverride.json");
    std::filesystem::remove(dir);
}

// ============================================================================
// HU -> relative electron density curve (data.hu_to_red / machine.hu_to_red)
// ============================================================================

namespace {

// Writes a minimal generic-schema machine carrying `curveJson` verbatim as data.hu_to_red (or the
// key omitted when null), loads it, and returns either the curve or the loader's message. Keeping
// the JSON fragment as text means each case states the exact spelling being rejected.
struct CurveLoadResult {
    bool threw = false;
    std::string message;
    Machine machine;
};

CurveLoadResult loadGenericWithCurve(const std::string& dirName, const char* curveJson) {
    const auto dir = std::filesystem::temp_directory_path() / dirName;
    std::filesystem::create_directories(dir);
    const auto path = dir / "machine_photons_CurveHost.json";
    {
        std::ofstream os(path);
        os << R"JSON({"meta":{"name":"CurveHost","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)JSON"
              R"JSON("machineType":"Generic"},"data":{"energy":6.0)JSON";
        if (curveJson) os << ",\"hu_to_red\":" << curveJson;
        os << "}}";
    }
    CurveLoadResult r;
    try {
        r.machine = MachineLoader::loadFromFile(path.string());
    } catch (const std::exception& e) {
        r.threw = true;
        r.message = e.what();
    }
    std::filesystem::remove(path);
    std::filesystem::remove(dir);
    return r;
}

// Asserts the file is refused and that the message says which key was at fault, which is what makes
// a rejection actionable in a log rather than a mystery.
void expectRejected(const CurveLoadResult& r, const std::string& what) {
    ASSERT_TRUE(r.threw) << what << " must be refused";
    EXPECT_NE(r.message.find("hu_to_red"), std::string::npos) << what << ": " << r.message;
}

} // namespace

// The absent-key case is the one that protects every shipped machine file: no key, shipped curve.
TEST_F(MachineLoaderTest, AbsentHuToRedKeyGivesTheShippedCurve) {
    const CurveLoadResult r = loadGenericWithCurve("optirad_curve_absent", nullptr);
    ASSERT_FALSE(r.threw) << r.message;
    EXPECT_TRUE(r.machine.getData().huToRed == HuToRedCurve::defaultCurve());
    EXPECT_EQ(r.machine.getData().huToRed.knots().size(), 5u);
}

TEST_F(MachineLoaderTest, CustomHuToRedCurveLoadsFromGenericSchema) {
    const CurveLoadResult r = loadGenericWithCurve("optirad_curve_ok",
        R"([{"hu":-1000,"red":0.001},{"hu":0,"red":1.0},{"hu":1000,"red":1.5}])");
    ASSERT_FALSE(r.threw) << r.message;
    const auto& knots = r.machine.getData().huToRed.knots();
    ASSERT_EQ(knots.size(), 3u);
    EXPECT_EQ(knots[1].hu, 0);
    EXPECT_DOUBLE_EQ(knots[2].red, 1.5);
    EXPECT_FALSE(r.machine.getData().huToRed == HuToRedCurve::defaultCurve());
}

// The phase-space schema carries the key beside the other beam properties, under "machine".
TEST_F(MachineLoaderTest, CustomHuToRedCurveLoadsFromPhaseSpaceSchema) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_curve_phsp";
    std::filesystem::create_directories(dir);
    const auto path = dir / "ps_curve.json";
    {
        std::ofstream os(path);
        os << R"({"machine":{"name":"PSCurve","type":"photon",)"
              R"("source_to_isocenter_distance_cm":100.0,)"
              R"("hu_to_red":[{"hu":-1000,"red":0.05},{"hu":0,"red":1.0}]}})";
    }
    const Machine machine = MachineLoader::loadFromFile(path.string());
    const auto& knots = machine.getData().huToRed.knots();
    ASSERT_EQ(knots.size(), 2u);
    EXPECT_DOUBLE_EQ(knots[0].red, 0.05);
    std::filesystem::remove(path);
    std::filesystem::remove(dir);
}

// A child that omits the key must keep the parent's curve: dropping it would silently dose the
// derived beam on a different density model than its parent.
TEST_F(MachineLoaderTest, HuToRedCurveIsInheritedFromParentMachine) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_curve_inherit";
    std::filesystem::create_directories(dir);
    {
        std::ofstream parent(dir / "machine_photons_CurveParent.json");
        parent << R"({"meta":{"name":"CurveParent","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                  R"("machineType":"Generic"},"data":{"energy":6.0,)"
                  R"("hu_to_red":[{"hu":-1000,"red":0.001},{"hu":0,"red":1.0},{"hu":1000,"red":1.5}]}})";
    }
    {
        std::ofstream child(dir / "machine_photons_CurveChild.json");
        child << R"({"meta":{"name":"CurveChild","radiationMode":"photons","SAD":1000.0,"SCD":500.0,)"
                  R"("machineType":"Generic"},"inherits":"CurveParent","data":{"energy":10.0}})";
    }
    const Machine parent = MachineLoader::loadFromFile((dir / "machine_photons_CurveParent.json").string());
    const Machine child = MachineLoader::loadFromFile((dir / "machine_photons_CurveChild.json").string());
    EXPECT_TRUE(child.getData().huToRed == parent.getData().huToRed);
    EXPECT_DOUBLE_EQ(child.getData().energy, 10.0) << "sanity: the child's own keys still apply";
    std::filesystem::remove(dir / "machine_photons_CurveParent.json");
    std::filesystem::remove(dir / "machine_photons_CurveChild.json");
    std::filesystem::remove(dir);
}

// One case per rejection in the gate. Each is a distinct way a hand-written curve goes wrong, and a
// gate that lost any single check would let one of them through to the dose engine.
TEST_F(MachineLoaderTest, HuToRedRejectsTooFewKnots) {
    expectRejected(loadGenericWithCurve("optirad_curve_1knot",
        R"([{"hu":0,"red":1.0}])"), "a single knot");
}

TEST_F(MachineLoaderTest, HuToRedRejectsDuplicateHu) {
    expectRejected(loadGenericWithCurve("optirad_curve_dup",
        R"([{"hu":0,"red":1.0},{"hu":0,"red":1.1}])"), "two knots at the same HU");
}

TEST_F(MachineLoaderTest, HuToRedRejectsDescendingHu) {
    expectRejected(loadGenericWithCurve("optirad_curve_desc",
        R"([{"hu":1000,"red":1.4},{"hu":-1000,"red":0.001}])"), "knots not ascending in HU");
}

TEST_F(MachineLoaderTest, HuToRedRejectsZeroDensity) {
    // A density of exactly 0 is invisible to ray tracing, so rays would carry no attenuation through
    // air. docs/core.md states why the shipped floor is 0.001 rather than 0.
    expectRejected(loadGenericWithCurve("optirad_curve_zero",
        R"([{"hu":-1000,"red":0.0},{"hu":0,"red":1.0}])"), "a zero density");
}

TEST_F(MachineLoaderTest, HuToRedRejectsDescendingDensity) {
    // Ascending HU with descending density: inside (0, 2.0] at every knot, so only the monotonicity
    // gate refuses it. A plateau is legal; a fall is not.
    expectRejected(loadGenericWithCurve("optirad_curve_red_desc",
        R"([{"hu":-1000,"red":1.9},{"hu":0,"red":1.0},{"hu":1000,"red":0.1}])"),
        "a density that falls as HU rises");
    expectRejected(loadGenericWithCurve("optirad_curve_red_bone_drop",
        R"([{"hu":0,"red":1.5},{"hu":1000,"red":0.2}])"), "bone less dense than soft tissue");
    // Descending and still reaching water: the only shape the reach-water gate cannot also refuse,
    // so it is the case that proves the two gates are separate checks.
    expectRejected(loadGenericWithCurve("optirad_curve_red_dip",
        R"([{"hu":-1000,"red":1.5},{"hu":0,"red":1.2},{"hu":1000,"red":1.4}])"),
        "a curve that dips and recovers above water");
    const CurveLoadResult plateau = loadGenericWithCurve("optirad_curve_red_flat",
        R"([{"hu":-1000,"red":0.001},{"hu":0,"red":2.0},{"hu":1000,"red":2.0}])");
    ASSERT_FALSE(plateau.threw) << plateau.message;
}

TEST_F(MachineLoaderTest, HuToRedRejectsACurveThatNeverReachesWater) {
    // The decimal-place slip in the downward direction (1.4 written 0.14) and a monotone curve whose
    // densest knot is still below water. Both are inside every bound the ceiling and floor enforce;
    // both map water below water, which contradicts the definition of HU.
    expectRejected(loadGenericWithCurve("optirad_curve_below_water",
        R"([{"hu":-1000,"red":0.001},{"hu":0,"red":0.1},{"hu":1000,"red":0.14}])"),
        "a curve that peaks below RED 1.0");
    expectRejected(loadGenericWithCurve("optirad_curve_no_surface",
        R"([{"hu":-1000,"red":0.001},{"hu":1000,"red":0.02}])"),
        "a monotone curve with no voxel above the surface threshold");
}

TEST_F(MachineLoaderTest, HuToRedRejectsNegativeDensity) {
    expectRejected(loadGenericWithCurve("optirad_curve_neg",
        R"([{"hu":-1000,"red":-0.3},{"hu":0,"red":1.0}])"), "a negative density");
}

TEST_F(MachineLoaderTest, HuToRedRejectsDensityAboveTheCeiling) {
    // The decimal-place case: 1.4 written 14.0 still looks like a curve and would move every
    // radiological depth by an order of magnitude.
    expectRejected(loadGenericWithCurve("optirad_curve_high",
        R"([{"hu":-1000,"red":0.001},{"hu":0,"red":1.0},{"hu":1000,"red":14.0}])"),
        "a density above the ceiling");
}

TEST_F(MachineLoaderTest, HuToRedRejectsNonIntegerHu) {
    // get<int> would truncate 0.5 to 0 silently; the knot must be refused, not rounded.
    expectRejected(loadGenericWithCurve("optirad_curve_frac",
        R"([{"hu":0.5,"red":1.0},{"hu":1000,"red":1.4}])"), "a fractional HU");
}

TEST_F(MachineLoaderTest, HuToRedRejectsHuOutsideTheInt16Range) {
    // get<int> would wrap 40000 silently into some in-range HU and dose on a knot nobody wrote.
    expectRejected(loadGenericWithCurve("optirad_curve_wide",
        R"([{"hu":-40000,"red":0.001},{"hu":0,"red":1.0}])"), "an HU outside the CT's own value range");
    expectRejected(loadGenericWithCurve("optirad_curve_wide_hi",
        R"([{"hu":0,"red":1.0},{"hu":40000,"red":1.4}])"), "an HU above the CT's own value range");
    // A value that wraps into the band is the dangerous case: 2^32 - 4000 becomes -4000 under a
    // 32-bit wrap, and -4000 is inside the int16 band the gate admits.
    expectRejected(loadGenericWithCurve("optirad_curve_wrap",
        R"([{"hu":4294963296,"red":0.001},{"hu":0,"red":1.0}])"), "an HU that wraps into the int16 band");
    // And the unsigned case: 2^64 - 1 read through a signed 64-bit integer is -1, which is in range.
    expectRejected(loadGenericWithCurve("optirad_curve_wrap64",
        R"([{"hu":18446744073709551615,"red":0.001},{"hu":0,"red":1.0}])"),
        "an unsigned HU that becomes -1 when read as signed");
}

TEST_F(MachineLoaderTest, HuToRedRejectsNonNumericRed) {
    expectRejected(loadGenericWithCurve("optirad_curve_str",
        R"([{"hu":-1000,"red":"0.001"},{"hu":0,"red":1.0}])"), "a density written as a string");
}

TEST_F(MachineLoaderTest, HuToRedRejectsMalformedEntry) {
    expectRejected(loadGenericWithCurve("optirad_curve_entry",
        R"([{"hu":-1000},{"hu":0,"red":1.0}])"), "an entry with no red");
    expectRejected(loadGenericWithCurve("optirad_curve_pair",
        R"([[-1000,0.001],[0,1.0]])"), "knots written as pairs");
}

// A numeric literal too large for a double (1e400) fails inside nlohmann's parser as
// out_of_range.406, before any key is read, so the raw exception names neither the key nor the
// file. The loader's parse catch puts the file back in the message; the key cannot be attributed
// from a parse-time failure and is not claimed.
TEST_F(MachineLoaderTest, HuToRedRejectsOverflowingNumericLiteralWithTheFileName) {
    const CurveLoadResult r = loadGenericWithCurve("optirad_curve_overflow",
        R"([{"hu":-1000,"red":1e400},{"hu":0,"red":1.0}])");
    ASSERT_TRUE(r.threw) << "a literal that overflows the double range must refuse the load";
    EXPECT_NE(r.message.find("1e400"), std::string::npos) << r.message;
    EXPECT_NE(r.message.find("machine_photons_CurveHost.json"), std::string::npos)
        << "the message must name the file: " << r.message;
}

TEST_F(MachineLoaderTest, HuToRedRejectsValueThatIsNotAnArray) {
    // The shape-specific wording is what makes this actionable: a curve written as an object is the
    // single most likely authoring mistake, and "an entry is not an object" would send the reader to
    // the wrong line.
    const CurveLoadResult r = loadGenericWithCurve("optirad_curve_scalar", R"({"hu":0,"red":1.0})");
    expectRejected(r, "a curve that is not an array");
    EXPECT_NE(r.message.find("must be an array"), std::string::npos) << r.message;
}

// ============================================================================
// Convenience overload (uses compiled-in data dir)
// ============================================================================

TEST_F(MachineLoaderTest, DefaultDataDirOverloadWorks) {
    Machine machine = MachineLoader::load("photons", "Generic");
    EXPECT_EQ(machine.getName(), "Generic");
    EXPECT_DOUBLE_EQ(machine.getSAD(), 1000.0);
}

} // namespace optirad::tests

int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
