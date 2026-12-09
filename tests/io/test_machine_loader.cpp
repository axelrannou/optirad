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
