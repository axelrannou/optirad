#include <gtest/gtest.h>
#include "core/Plan.hpp"
#include "geometry/Grid.hpp"
#include "geometry/Structure.hpp"
#include "geometry/StructureSet.hpp"
#include "geometry/Volume.hpp"
#include <array>
#include <memory>
#include <vector>

namespace optirad::tests {

namespace {

/// Small patient fixture for the margin fingerprint: a 6x6x4 grid of 2 mm voxels, BODY over
/// the whole grid and a 2-voxel PTV. Cheap to build and every fingerprint field is reachable.
std::shared_ptr<PatientData> makeFingerprintPatient(double spacing = 2.0) {
    Grid grid;
    grid.setDimensions(6, 6, 4);
    grid.setSpacing(spacing, spacing, spacing);
    grid.setOrigin({0.0, 0.0, 0.0});

    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();

    std::vector<size_t> body;
    for (size_t s = 0; s < 4; ++s)
        for (size_t c = 0; c < 6; ++c)
            for (size_t r = 0; r < 6; ++r) body.push_back(r + c * 6 + s * 36);

    auto bodyS = std::make_unique<Structure>();
    bodyS->setName("BODY");
    bodyS->setType("EXTERNAL");
    bodyS->setVoxelIndices(body);
    auto ptv = std::make_unique<Structure>();
    ptv->setName("PTV");
    ptv->setType("PTV");
    ptv->setVoxelIndices({20, 21});
    ptv->setPreRasterized(true);
    bodyS->setPreRasterized(true);

    auto ss = std::make_unique<StructureSet>();
    ss->addStructure(std::move(bodyS));
    ss->addStructure(std::move(ptv));

    auto patient = std::make_shared<PatientData>();
    patient->setCTVolume(std::move(ct));
    patient->setStructureSet(std::move(ss));
    return patient;
}

/// A plan carrying a margin computed from `patient` at the given bixel width, mirroring what
/// PlanBuilder does (fingerprint read before the store, bixel width stamped by the setter).
Plan makeCarryingPlan(const std::shared_ptr<PatientData>& patient, double bixelWidth) {
    Plan plan;
    plan.setPatientData(patient);
    plan.stfProperties().bixelWidth = bixelWidth;
    const auto fp = Plan::targetMarginFingerprintOf(*patient);
    plan.setTargetMarginCoords(std::vector<Vec3>{{1.0, 2.0, 3.0}}, fp);
    return plan;
}

} // namespace

class PlanTest : public ::testing::Test {
protected:
    Plan plan;
};

TEST_F(PlanTest, InitialNameIsEmpty) {
    EXPECT_EQ(plan.getName(), "");
}

TEST_F(PlanTest, SetNameWorks) {
    plan.setName("Test Plan");
    EXPECT_EQ(plan.getName(), "Test Plan");
}

TEST_F(PlanTest, InitialBeamCountIsZero) {
    EXPECT_EQ(plan.getNumBeams(), 0);
}

TEST_F(PlanTest, AddBeamIncreasesCount) {
    Beam beam;
    beam.setGantryAngle(45.0);
    plan.addBeam(beam);
    EXPECT_EQ(plan.getNumBeams(), 1);
}

TEST_F(PlanTest, GetBeamsWorks) {
    Beam beam1;
    beam1.setGantryAngle(0.0);
    plan.addBeam(beam1);
    
    Beam beam2;
    beam2.setGantryAngle(90.0);
    plan.addBeam(beam2);
    
    auto& beams = plan.getBeams();
    EXPECT_EQ(beams.size(), 2);
    EXPECT_DOUBLE_EQ(beams[0].getGantryAngle(), 0.0);
    EXPECT_DOUBLE_EQ(beams[1].getGantryAngle(), 90.0);
}

TEST_F(PlanTest, SetFractionsWorks) {
    plan.setNumOfFractions(5);
    EXPECT_EQ(plan.getNumOfFractions(), 5);
}

TEST_F(PlanTest, SetRadiationModeWorks) {
    plan.setRadiationMode("6MV");
    EXPECT_EQ(plan.getRadiationMode(), "6MV");
}

// ============================================================================
// Target margin fingerprint: reuse is only allowed while the inputs match
// ============================================================================

// A plan carrying a margin computed from unmodified patient data matches. Without this the
// run-scoped reuse would never hit and every workflow would silently re-dilate.
TEST_F(PlanTest, FingerprintMatchesUnmodifiedPatient) {
    auto patient = makeFingerprintPatient();
    const auto plan = makeCarryingPlan(patient, 5.0);
    EXPECT_TRUE(plan.targetMarginMatches(*patient));
}

// S2: a structure's type flipped in place (PTV -> OAR). The target-voxel count drops to zero,
// so the fingerprint must refuse the carried margin.
TEST_F(PlanTest, FingerprintDetectsTypeFlip) {
    auto patient = makeFingerprintPatient();
    auto plan = makeCarryingPlan(patient, 5.0);
    ASSERT_TRUE(plan.targetMarginMatches(*patient));

    patient->getStructureSet()->getStructure(1)->setType("OAR");
    EXPECT_FALSE(plan.targetMarginMatches(*patient));
}

// S3: the grid re-spaced under a live plan.
TEST_F(PlanTest, FingerprintDetectsSpacingChange) {
    auto patient = makeFingerprintPatient();
    auto plan = makeCarryingPlan(patient, 5.0);
    ASSERT_TRUE(plan.targetMarginMatches(*patient));

    Grid respaced = patient->getCTVolume()->getGrid();
    respaced.setSpacing(3.0, 3.0, 3.0);
    patient->getCTVolume()->setGrid(respaced);
    EXPECT_FALSE(plan.targetMarginMatches(*patient));
}

// S4/S6: the plan repointed at a DIFFERENT PatientData. The identity gate alone passes this
// (it compares the plan's own pointer against a caller-supplied reference), so the content
// fingerprint is what refuses the margin when the new patient's data differs.
TEST_F(PlanTest, FingerprintDetectsRepointedPatientData) {
    auto patient = makeFingerprintPatient();
    auto plan = makeCarryingPlan(patient, 5.0);
    ASSERT_TRUE(plan.targetMarginMatches(*patient));

    // Different patient: different target mask (3 voxels instead of 2).
    auto other = makeFingerprintPatient();
    other->getStructureSet()->getStructure(1)->setVoxelIndices({20, 21, 22});
    plan.setPatientData(other);
    EXPECT_FALSE(plan.targetMarginMatches(*other));

    // An identical twin passes — and that is CORRECT: identical inputs, identical margin.
    auto twin = makeFingerprintPatient();
    plan.setPatientData(twin);
    EXPECT_TRUE(plan.targetMarginMatches(*twin));
}

// S5 (CT removal): a plan built with a valid CT whose CT is later removed must not keep the
// stored margin, and must not silently use the default CT resolution either.
TEST_F(PlanTest, FingerprintDetectsCtRemoval) {
    auto patient = makeFingerprintPatient();
    auto plan = makeCarryingPlan(patient, 5.0);
    ASSERT_TRUE(plan.targetMarginMatches(*patient));

    patient->setCTVolume(nullptr);
    EXPECT_FALSE(plan.targetMarginMatches(*patient));
}

// S7: the bixel width mutated on a live plan. The margin was computed at 5 mm; at 3 mm the
// dilation would produce a different set, so the fingerprint must refuse.
TEST_F(PlanTest, FingerprintDetectsBixelWidthChange) {
    auto patient = makeFingerprintPatient();
    auto plan = makeCarryingPlan(patient, 5.0);
    ASSERT_TRUE(plan.targetMarginMatches(*patient));

    plan.stfProperties().bixelWidth = 3.0;
    EXPECT_FALSE(plan.targetMarginMatches(*patient));
}

// Every individual fingerprint field must be load-bearing: a mutation of any one of them
// alone must refuse the margin. This is the fingerprint's own mutation coverage — deleting
// any comparison from operator== (or any read from targetMarginFingerprintOf) fails here.
TEST_F(PlanTest, EveryFingerprintFieldIsLoadBearing) {
    // dims
    {
        auto p = makeFingerprintPatient();
        auto pl = makeCarryingPlan(p, 5.0);
        Grid g = p->getCTVolume()->getGrid();
        g.setDimensions(7, 6, 4);
        p->getCTVolume()->setGrid(g);
        EXPECT_FALSE(pl.targetMarginMatches(*p)) << "dims";
    }
    // origin
    {
        auto p = makeFingerprintPatient();
        auto pl = makeCarryingPlan(p, 5.0);
        Grid g = p->getCTVolume()->getGrid();
        g.setOrigin({1.0, 0.0, 0.0});
        p->getCTVolume()->setGrid(g);
        EXPECT_FALSE(pl.targetMarginMatches(*p)) << "origin";
    }
    // orientation
    {
        auto p = makeFingerprintPatient();
        auto pl = makeCarryingPlan(p, 5.0);
        Grid g = p->getCTVolume()->getGrid();
        g.setImageOrientation({0.0, 1.0, 0.0, 1.0, 0.0, 0.0});
        p->getCTVolume()->setGrid(g);
        EXPECT_FALSE(pl.targetMarginMatches(*p)) << "orientation";
    }
    // structures list: an added structure changes it
    {
        auto p = makeFingerprintPatient();
        auto pl = makeCarryingPlan(p, 5.0);
        auto extra = std::make_unique<Structure>();
        extra->setName("HEART");
        extra->setType("OAR");
        extra->setPreRasterized(true);
        extra->setVoxelIndices({0});
        p->getStructureSet()->addStructure(std::move(extra));
        EXPECT_FALSE(pl.targetMarginMatches(*p)) << "structure added";
    }
    // per-structure voxel count (target mask grown)
    {
        auto p = makeFingerprintPatient();
        auto pl = makeCarryingPlan(p, 5.0);
        p->getStructureSet()->getStructure(1)->setVoxelIndices({20, 21, 22});
        EXPECT_FALSE(pl.targetMarginMatches(*p)) << "target mask grown";
    }
    // per-structure counts, not the sum: PTV loses one voxel, BODY gains one. The total
    // voxel count over all structures is unchanged; the margin would change (the dilation
    // is constrained by the union and driven by the target set), so the fingerprint must
    // refuse. A summed targetVoxelCount field would NOT have caught this.
    {
        auto p = makeFingerprintPatient();
        auto pl = makeCarryingPlan(p, 5.0);
        p->getStructureSet()->getStructure(1)->setVoxelIndices({20});        // PTV 2 -> 1
        p->getStructureSet()->getStructure(0)->setVoxelIndices(             // BODY 144 -> 145
            [&] {
                std::vector<size_t> body;
                for (size_t s = 0; s < 4; ++s)
                    for (size_t c = 0; c < 6; ++c)
                        for (size_t r = 0; r < 6; ++r) body.push_back(r + c * 6 + s * 36);
                body.push_back(200);
                return body;
            }());
        EXPECT_FALSE(pl.targetMarginMatches(*p)) << "voxels moved between structures";
    }
}

// No carried margin can ever match, and the two-argument path with a stale fingerprint cannot
// either. Also pins that the one-argument overload leaves reuse permanently disabled.
TEST_F(PlanTest, NoMarginMeansNoMatch) {
    auto patient = makeFingerprintPatient();
    Plan bare;
    bare.setPatientData(patient);
    EXPECT_FALSE(bare.targetMarginMatches(*patient));

    bare.setTargetMarginCoords(std::vector<Vec3>{{0.0, 0.0, 0.0}});  // no fingerprint
    EXPECT_FALSE(bare.targetMarginMatches(*patient));

    // Clearing the carried margin refuses reuse again.
    bare.setTargetMarginCoords(std::nullopt, Plan::targetMarginFingerprintOf(*patient));
    EXPECT_FALSE(bare.targetMarginMatches(*patient));
}

} // namespace optirad::tests

int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
