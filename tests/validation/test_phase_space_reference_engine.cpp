#include <gtest/gtest.h>

#include "core/Machine.hpp"
#include "core/Plan.hpp"
#include "core/PatientData.hpp"
#include "core/Stf.hpp"
#include "dose/DoseEngineFactory.hpp"
#include "dose/DoseMatrix.hpp"
#include "dose/SiddonRayTracer.hpp"
#include "geometry/Grid.hpp"
#include "geometry/Volume.hpp"
#include "phsp/PhaseSpaceBeamSource.hpp"
#include "validation/PhaseSpaceReferenceEngine.hpp"
#include "../RayTracerOracle.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace optirad;

namespace {

std::string getDataDir() {
#ifdef OPTIRAD_DATA_DIR
    return OPTIRAD_DATA_DIR;
#else
    return "data";
#endif
}

// A record in the IAEA binary layout this repository reads: 1 sign byte then six little-endian
// float32 in the order (E, x, y, z, u, v). Positions are cm on disk; the reader converts to mm.
struct SyntheticRecord {
    int8_t typeCode;   // 1 = photon, 2 = electron, 3 = positron
    float energyMeV;
    float xCm, yCm, zCm;
    float u, v;
};

void writePhaseSpacePair(const std::filesystem::path& dir,
                         const std::string& baseName,
                         const std::vector<SyntheticRecord>& records,
                         int64_t photons, int64_t electrons) {
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);

    std::string header =
        "$IAEA_INDEX:\n1\n"
        "$TITLE:\nOptiRad synthetic phase space\n"
        "$FILE_TYPE:\n0\n"
        "$RECORD_CONTENTS:\n    1\n    1\n    1\n    1\n    1\n    1\n    0\n    0\n    0\n"
        "$RECORD_CONSTANT:\n     1.0000\n"
        "$RECORD_LENGTH:\n25\n"
        "$BYTE_ORDER:\n1234\n"
        "$ORIG_HISTORIES:\n100\n"
        "$PARTICLES:\n" + std::to_string(records.size()) + "\n" +
        "$PHOTONS:\n" + std::to_string(photons) + "\n" +
        "$ELECTRONS:\n" + std::to_string(electrons) + "\n" +
        "$POSITRONS:\n0\n"
        "$NOMINAL_SSD:\n100 cm\n"
        "$STATISTICAL_INFORMATION_GEOMETRY:\n -40.0  40.0\n -40.0  40.0\n  20.0  20.0\n";

    std::ofstream(dir / (baseName + ".IAEAheader")) << header;

    std::ofstream phsp(dir / (baseName + ".IAEAphsp"), std::ios::binary);
    for (const auto& r : records) {
        phsp.write(reinterpret_cast<const char*>(&r.typeCode), 1);
        const float fields[6] = {r.energyMeV, r.xCm, r.yCm, r.zCm, r.u, r.v};
        phsp.write(reinterpret_cast<const char*>(fields), sizeof(fields));
    }
}

/// A phase-space machine pointing at `dir`, with a 400 x 400 mm jaw opening so the aperture
/// filter keeps everything the synthetic records place inside +-40 mm.
Machine makeSyntheticMachine(const std::filesystem::path& dir) {
    MachineMeta meta;
    meta.name = "SyntheticPSF";
    meta.SAD = 1000.0;
    meta.machineType = MachineType::PhaseSpace;

    MachineGeometry geom;
    geom.beamEnergyMV = 6.0;
    geom.defaultFieldSize = {400.0, 400.0};
    geom.phaseSpaceDir = dir.string();
    geom.phaseSpaceFileNames = {"synthetic"};
    geom.numPhaseSpaceFiles = 1;

    Machine machine;
    machine.setMeta(meta);
    machine.setGeometry(geom);
    return machine;
}

/// The smallest grid the scorer is exercised on. Index 0 runs along LPS y and index 1 along LPS x,
/// so the 10 mm in-plane spacing is the same in both directions and the z extent is free.
Grid makeGrid(size_t nz = 5) {
    Grid grid;
    grid.setDimensions(5, 5, nz);
    grid.setSpacing(10.0, 10.0, 10.0);
    grid.setOrigin(Vec3{0.0, 0.0, 0.0});
    return grid;
}

std::shared_ptr<PhaseSpaceBeamSource> makeSource(const Machine& machine, double gantry = 0.0,
                                                 int64_t maxParticles = 1000) {
    auto source = std::make_shared<PhaseSpaceBeamSource>();
    source->configure(machine, gantry, 0.0, 0.0, {0.0, 0.0, 0.0});
    source->build(maxParticles, 0);
    return source;
}

// Chord length of a ray from `pos` along unit `dir` through the axis-aligned box, clamped to the
// forward segment [0, reach]. Independent of SiddonRayTracer on purpose: it is the yardstick.
double chordThroughBox(const Vec3& pos, const Vec3& dir, const Vec3& lo, const Vec3& hi,
                       double reach) {
    double t0 = 0.0, t1 = reach;
    for (int a = 0; a < 3; ++a) {
        if (std::abs(dir[a]) < 1e-12) {
            if (pos[a] < lo[a] || pos[a] > hi[a]) return 0.0;
            continue;
        }
        double ta = (lo[a] - pos[a]) / dir[a];
        double tb = (hi[a] - pos[a]) / dir[a];
        if (ta > tb) std::swap(ta, tb);
        t0 = std::max(t0, ta);
        t1 = std::min(t1, tb);
        if (t0 >= t1) return 0.0;
    }
    return t1 - t0;
}

/// Run `fn` with stdout captured, and return what it wrote. Logger::info and Logger::warn go to
/// std::cout, so this is how a log line is asserted on. Same technique as the optimization logging
/// tests.
template <typename Fn>
std::string captureLog(Fn&& fn) {
    testing::internal::CaptureStdout();
    fn();
    return testing::internal::GetCapturedStdout();
}

} // namespace

// ============================================================================
// Not reachable through the engine-name factory
// ============================================================================

TEST(PhaseSpaceReferenceEngineTest, FactoryDoesNotOfferReferenceEngine) {
    // Deliberately unregistered: no engine-name string anywhere can select a validation scorer
    // that is not a treatment engine.
    EXPECT_THROW(DoseEngineFactory::create("PhaseSpaceReference"), std::runtime_error);
}

TEST(PhaseSpaceReferenceEngineTest, IsNotAnOptimizerBackend) {
    PhaseSpaceReferenceEngine engine;
    const Plan plan;
    const Stf stf;
    const PatientData patient;
    const Grid grid = makeGrid();
    EXPECT_THROW(engine.buildFluenceModel(plan, stf, patient, grid), std::runtime_error);
}

TEST(PhaseSpaceReferenceEngineTest, RequiresBeamSources) {
    PhaseSpaceReferenceEngine engine;
    const Plan plan;
    const Stf stf;
    const PatientData patient;
    const Grid grid = makeGrid();
    EXPECT_THROW(engine.calculateDoseDirect(plan, stf, patient, grid, {}), std::runtime_error);
}

// ============================================================================
// Analytic scoring on a synthetic phase space
// ============================================================================

class PhaseSpaceReferenceScoring : public ::testing::Test {
protected:
    std::filesystem::path dir{std::filesystem::temp_directory_path() /
                              "optirad_psf_reference_engine_test"};
    Grid grid = makeGrid();
    PatientData patient;   // no CT: the scorer sees water everywhere
    Plan plan;
    Stf stf;

    void SetUp() override {
        std::error_code ec;
        std::filesystem::remove_all(dir, ec);
        plan.setMachine(makeSyntheticMachine(dir));
    }

    void TearDown() override {
        std::error_code ec;
        std::filesystem::remove_all(dir, ec);
    }

    /// Two photons on straight +Y tracks: A on the axis, B 30 mm above it in z. Both cross five
    /// 10 mm voxels, and both stay inside the grid when the gantry is rotated 180 degrees.
    void writeTwoPhotons() {
        writePhaseSpacePair(dir, "synthetic", {
            {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
            {1, 1.0f, 0.0f, 3.0f, 20.0f, 0.0f, 0.0f},
        }, 2, 0);
    }

    PhaseSpaceReferenceEngine engineWith(std::vector<std::shared_ptr<PhaseSpaceBeamSource>> sources,
                                         PhaseSpaceReferenceOptions opts = noAttenuation()) const {
        PhaseSpaceReferenceEngine engine;
        engine.setBeamSources(std::move(sources));
        engine.setReferenceOptions(opts);
        return engine;
    }

    /// mu = 0, so a test can assert on the geometry and the track-length estimator alone. The
    /// default in PhaseSpaceReferenceOptions is deliberately NOT zero: it is the engine's labelled
    /// generic 6 MV approximation, which this fixture does not want in its expected values.
    static PhaseSpaceReferenceOptions noAttenuation() {
        PhaseSpaceReferenceOptions opts;
        opts.attenuationPerMm = 0.0;
        return opts;
    }
};

TEST_F(PhaseSpaceReferenceScoring, UnattenuatedTrackLengthIsExact) {
    writeTwoPhotons();
    auto engine = engineWith({makeSource(plan.getMachine())});

    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, grid, {});
    ASSERT_EQ(dose.size(), grid.getNumVoxels());

    // Particle A: E = 2 MeV, 10 mm per voxel, 1000 mm^3 voxels -> 0.02 MeV/mm^2 in each of the
    // five voxels its track crosses. Particle B: half that, three voxels up in k. With the default
    // DICOM orientation the grid's index 0 runs along LPS y, which is where this beam travels.
    const double perA = 2.0 * 10.0 / 1000.0;
    const double perB = 1.0 * 10.0 / 1000.0;
    for (int i = 0; i < 5; ++i) {
        EXPECT_NEAR(dose.at(i, 0, 0), perA, 1e-12) << "i=" << i;
        EXPECT_NEAR(dose.at(i, 0, 3), perB, 1e-12) << "i=" << i;
    }

    // Everything else stays exactly zero: a stray deposit anywhere is a mis-indexed write.
    double total = 0.0;
    for (size_t k = 0; k < 5; ++k)
        for (size_t j = 0; j < 5; ++j)
            for (size_t i = 0; i < 5; ++i)
                total += dose.at(i, j, k);
    EXPECT_NEAR(total, 5.0 * (perA + perB), 1e-9);
}

TEST_F(PhaseSpaceReferenceScoring, AttenuationFollowsWaterEquivalentDepth) {
    writeTwoPhotons();
    PhaseSpaceReferenceOptions opts;
    opts.attenuationPerMm = 0.005;
    auto engine = engineWith({makeSource(plan.getMachine())}, opts);

    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, grid, {});

    // The track starts 800 mm upstream of the grid, but the exponential is accumulated from the
    // particle's recorded position only over the path it scores, so the first voxel sits at
    // (ix + 0.5) * 10 mm of water-equivalent depth.
    for (int ix = 0; ix < 5; ++ix) {
        const double expected = 2.0 * std::exp(-0.005 * (ix + 0.5) * 10.0) * 10.0 / 1000.0;
        EXPECT_NEAR(dose.at(ix, 0, 0), expected, 1e-12) << "ix=" << ix;
    }
}

TEST_F(PhaseSpaceReferenceScoring, ElectronsAreNotScored) {
    // An electron record with the same energy, position and direction as photon A. Without the
    // type filter it would double A's column.
    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
        {2, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
    }, 1, 1);
    auto engine = engineWith({makeSource(plan.getMachine())});

    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, grid, {});
    for (int ix = 0; ix < 5; ++ix) {
        EXPECT_NEAR(dose.at(ix, 0, 0), 2.0 * 10.0 / 1000.0, 1e-12) << "ix=" << ix;
    }
}

TEST_F(PhaseSpaceReferenceScoring, BeamWeightsScaleLinearly) {
    writeTwoPhotons();
    const auto source = makeSource(plan.getMachine());

    const DoseMatrix unit = engineWith({source}).calculateDoseDirect(plan, stf, patient, grid, {});
    const DoseMatrix doubled =
        engineWith({source}).calculateDoseDirect(plan, stf, patient, grid, {2.0});

    for (size_t v = 0; v < unit.size(); ++v) {
        EXPECT_NEAR(doubled.data()[v], 2.0 * unit.data()[v], 1e-12);
    }
}

TEST_F(PhaseSpaceReferenceScoring, MultipleSourcesAccumulatePerBeam) {
    writeTwoPhotons();
    const auto source = makeSource(plan.getMachine());
    const DoseMatrix single =
        engineWith({source}).calculateDoseDirect(plan, stf, patient, grid, {});
    const DoseMatrix both =
        engineWith({source, source}).calculateDoseDirect(plan, stf, patient, grid, {1.0, 2.0});

    for (size_t v = 0; v < single.size(); ++v) {
        EXPECT_NEAR(both.data()[v], 3.0 * single.data()[v], 1e-12);
    }
}

TEST_F(PhaseSpaceReferenceScoring, ConversionFactorScalesTheWholeMatrix) {
    writeTwoPhotons();
    PhaseSpaceReferenceOptions opts = noAttenuation();
    opts.conversionToMatrixUnits = 0.25;
    const auto source = makeSource(plan.getMachine());

    const DoseMatrix unit = engineWith({source}).calculateDoseDirect(plan, stf, patient, grid, {});
    const DoseMatrix scaled = engineWith({source}, opts).calculateDoseDirect(
        plan, stf, patient, grid, {});

    for (size_t v = 0; v < unit.size(); ++v) {
        EXPECT_NEAR(scaled.data()[v], 0.25 * unit.data()[v], 1e-12);
    }
}

TEST_F(PhaseSpaceReferenceScoring, RejectsWeightCountMismatch) {
    writeTwoPhotons();
    auto engine = engineWith({makeSource(plan.getMachine())});
    EXPECT_THROW(engine.calculateDoseDirect(plan, stf, patient, grid, {1.0, 2.0}),
                 std::runtime_error);
}

TEST_F(PhaseSpaceReferenceScoring, RejectsNegativeBeamWeight) {
    // A negative weight would otherwise be silently dropped and leave an all-zero matrix, which a
    // validation run could mistake for a real result.
    writeTwoPhotons();
    auto engine = engineWith({makeSource(plan.getMachine())});
    EXPECT_THROW(engine.calculateDoseDirect(plan, stf, patient, grid, {-1.0}), std::runtime_error);
}

TEST_F(PhaseSpaceReferenceScoring, ZeroWeightBeamScoresNothing) {
    writeTwoPhotons();
    auto engine = engineWith({makeSource(plan.getMachine())});
    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, grid, {0.0});
    for (size_t v = 0; v < dose.size(); ++v) EXPECT_EQ(dose.data()[v], 0.0);
}

TEST_F(PhaseSpaceReferenceScoring, RejectsUnbuiltSource) {
    auto unbuilt = std::make_shared<PhaseSpaceBeamSource>();
    unbuilt->configure(plan.getMachine(), 0.0, 0.0, 0.0, {0.0, 0.0, 0.0});
    auto engine = engineWith({unbuilt});
    EXPECT_THROW(engine.calculateDoseDirect(plan, stf, patient, grid, {}), std::runtime_error);
}

TEST_F(PhaseSpaceReferenceScoring, GantryRotationMovesTheBeamWithTheSource) {
    writeTwoPhotons();
    // At gantry 180 the source is on the +Y side and the beam travels toward -Y, so the same five
    // voxels are crossed from the far end. Unattenuated, the two matrices must be identical; a
    // source position that ignored the gantry would put the beam outside the grid instead.
    const auto source0 = makeSource(plan.getMachine(), 0.0);
    const auto source180 = makeSource(plan.getMachine(), 180.0);

    const DoseMatrix d0 = engineWith({source0}).calculateDoseDirect(plan, stf, patient, grid, {});
    const DoseMatrix d180 = engineWith({source180}).calculateDoseDirect(plan, stf, patient, grid, {});

    EXPECT_GT(d0.getMax(), 0.0);
    for (size_t v = 0; v < d0.size(); ++v) {
        EXPECT_NEAR(d180.data()[v], d0.data()[v], 1e-12);
    }
}

// ============================================================================
// Anisotropic-in-plane dose grids
// ============================================================================
//
// Grid::patientToVoxel advances index 0 along colDir (LPS y) and index 1 along rowDir (LPS x), so
// the two in-plane index axes are independent of each other and of LPS x/y. A dose grid whose
// in-plane axes differ in count or in size is therefore an ordinary shape, not a special case: the
// scorer must return the true chord for it. Index 2 advances along sliceDir, which is LPS z.

class PhaseSpaceReferenceAnisotropicGrid : public PhaseSpaceReferenceScoring {
protected:
    /// A dose grid whose z extent and z spacing both differ from the in-plane axes, which is the
    /// shape every real patient produces.
    static Grid realisticDoseGrid() {
        Grid g;
        g.setDimensions(256, 256, 101);          // nz legitimately differs from nx/ny
        g.setSpacing(2.0, 2.0, 2.5);             // z spacing may differ too
        g.setOrigin(Vec3{-255.0, -255.0, -125.0});
        return g;
    }
};

TEST_F(PhaseSpaceReferenceAnisotropicGrid, ScoresATrueChordOnAnAnisotropicInPlaneGrid) {
    // Both in-plane index axes differ in count and in size, so their physical extents differ too.
    // Index 0 is 5 voxels of 2 mm and runs along LPS y; index 1 is 7 voxels of 3 mm along LPS x.
    // The beam travels along LPS y, so the chord is the index-0 extent, 10 mm, in 5 slabs of 2 mm.
    const size_t nx = 5, ny = 7, nz = 5;
    const double sp0 = 2.0, sp1 = 3.0, sp2 = 4.0;
    Grid g;
    g.setDimensions(nx, ny, nz);
    g.setSpacing(sp0, sp1, sp2);
    g.setOrigin(Vec3{0.0, 0.0, 0.0});

    const Vec3 pos{0.0, -20.0, 0.0}, rayDir{0.0, 1.0, 0.0};
    // chordThroughBox takes an LPS box, and the origin is the centre of voxel (0,0,0): LPS x
    // carries index 1, LPS y carries index 0, LPS z carries index 2.
    const Vec3 lo{-0.5 * sp1, -0.5 * sp0, -0.5 * sp2};
    const Vec3 hi{(ny - 0.5) * sp1, (nx - 0.5) * sp0, (nz - 0.5) * sp2};
    const double truth = chordThroughBox(pos, rayDir, lo, hi, 1000.0);
    ASSERT_NEAR(truth, nx * sp0, 1e-12);

    const RayTraceResult trace =
        SiddonRayTracer::trace(pos, {pos[0], pos[1] + 1000.0, pos[2]}, g, nullptr);
    double traced = 0.0;
    for (const double l : trace.intersectionLengths) traced += l;
    EXPECT_NEAR(traced, truth, 1e-9);
    EXPECT_EQ(trace.voxelIndices.size(), nx);

    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
    }, 1, 0);
    auto source = makeSource(plan.getMachine());
    auto engine = engineWith({source});

    DoseMatrix dose;
    ASSERT_NO_THROW(dose = engine.calculateDoseDirect(plan, stf, patient, g, {}));
    ASSERT_EQ(dose.size(), nx * ny * nz);

    double total = 0.0;
    for (size_t v = 0; v < dose.size(); ++v) total += dose.data()[v];
    double expected = 0.0;
    int64_t crossing = 0;
    for (const auto& p : source->getData().particles()) {
        if (p.type != ParticleType::Photon) continue;
        const double chord = chordThroughBox(p.position, p.direction, lo, hi, 1000.0);
        if (chord <= 0.0) continue;
        expected += p.weight * p.energy * chord;
        ++crossing;
    }
    ASSERT_GT(crossing, 0);
    EXPECT_NEAR(total * sp0 * sp1 * sp2, expected, 1e-6 * expected);
}

TEST_F(PhaseSpaceReferenceAnisotropicGrid, EqualInPlaneExtentsWithTransposedSpacingScoreEveryPlane) {
    // dims 5x10 with spacing 10x5 spans 50 mm along both LPS y and LPS x, so the clip box cannot
    // be the only thing at stake: the plane enumeration has to step by each index axis's own
    // spacing. The beam runs along LPS y, which is 5 planes of 10 mm.
    Grid g;
    g.setDimensions(5, 10, 5);
    g.setSpacing(10.0, 5.0, 10.0);
    g.setOrigin(Vec3{0.0, 0.0, 0.0});
    ASSERT_EQ(g.getDimensions()[0] * g.getSpacing()[0],
              g.getDimensions()[1] * g.getSpacing()[1]) << "in-plane extents must be equal";

    const Vec3 pos{10.3, -40.0, 17.0}, rayDir{0.0, 1.0, 0.0};
    const Vec3 lo{-2.5, -5.0, -5.0}, hi{47.5, 45.0, 45.0};
    const double truth = chordThroughBox(pos, rayDir, lo, hi, 1000.0);
    ASSERT_NEAR(truth, 50.0, 1e-9);

    const RayTraceResult trace =
        SiddonRayTracer::trace(pos, {pos[0], pos[1] + 1000.0, pos[2]}, g, nullptr);
    double traced = 0.0;
    for (const double l : trace.intersectionLengths) traced += l;
    EXPECT_NEAR(traced, truth, 1e-9);
    EXPECT_EQ(trace.voxelIndices.size(), 5u);
}

TEST_F(PhaseSpaceReferenceAnisotropicGrid, ScoresATrueChordUnderANonDefaultImageOrientation) {
    // A 20 degree couch tilt. The direction matrix is orthonormal but NOT symmetric, so a tracer
    // that projects onto its rows instead of its columns scores a different path here; an axial or
    // 90-degree grid cannot tell the two apart. The chord is taken from the oracle rather than
    // chordThroughBox because a tilted grid's box is not axis-aligned in LPS.
    const size_t nx = 5, ny = 7, nz = 5;
    const double sp0 = 2.0, sp1 = 3.0, sp2 = 4.0;
    Grid g;
    g.setDimensions(nx, ny, nz);
    g.setSpacing(sp0, sp1, sp2);
    g.setOrigin(Vec3{0.0, 0.0, 0.0});
    g.setImageOrientation({1, 0, 0, 0, 0.93969262078590843, 0.34202014332566871});

    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
    }, 1, 0);
    auto source = makeSource(plan.getMachine());
    auto engine = engineWith({source});

    DoseMatrix dose;
    ASSERT_NO_THROW(dose = engine.calculateDoseDirect(plan, stf, patient, g, {}));
    ASSERT_EQ(dose.size(), nx * ny * nz);

    double total = 0.0;
    for (size_t v = 0; v < dose.size(); ++v) total += dose.data()[v];
    double expected = 0.0;
    int64_t crossing = 0;
    for (const auto& p : source->getData().particles()) {
        if (p.type != ParticleType::Photon) continue;
        const Vec3 end = {p.position[0] + p.direction[0] * 3000.0,
                          p.position[1] + p.direction[1] * 3000.0,
                          p.position[2] + p.direction[2] * 3000.0};
        double chord = 0.0;
        for (const tests::OracleCrossing& c : tests::oracleCrossings(p.position, end, g))
            chord += c.length;
        if (chord <= 0.0) continue;
        expected += p.weight * p.energy * chord;
        ++crossing;
    }
    ASSERT_GT(crossing, 0);
    EXPECT_NEAR(total * sp0 * sp1 * sp2, expected, 1e-6 * expected);
}

TEST_F(PhaseSpaceReferenceAnisotropicGrid, AcceptsARealisticDoseGridShape) {
    // Square in plane with a different z extent and z spacing: the shape a 512x512 CT produces once
    // the dose grid is coarser along the slice axis.
    writeTwoPhotons();
    const Grid g = realisticDoseGrid();
    auto engine = engineWith({makeSource(plan.getMachine())});
    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, g, {});
    EXPECT_EQ(dose.size(), g.getNumVoxels());
    EXPECT_GT(dose.getMax(), 0.0);
}

TEST_F(PhaseSpaceReferenceAnisotropicGrid, DifferentZExtentDoesNotTruncateThePath) {
    // A square-in-plane grid with fewer slices along z. The beam runs along LPS y (grid index 0),
    // so the z extent must not shorten it: the scored integral still equals E times the true
    // 50 mm chord.
    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
    }, 1, 0);
    const Grid g = makeGrid(3);
    auto engine = engineWith({makeSource(plan.getMachine())});

    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, g, {});

    double total = 0.0;
    for (size_t v = 0; v < dose.size(); ++v) total += dose.data()[v];
    const double chordIntegral = 2.0 * 50.0;                    // E * true chord [MeV.mm]
    EXPECT_NEAR(total * 10.0 * 10.0 * 10.0, chordIntegral, 1e-9 * chordIntegral);
}

// ============================================================================
// Density path: the CT/ED resample and its edge clamp
// ============================================================================

TEST_F(PhaseSpaceReferenceScoring, DensityIsReadFromTheClampedNearEdge) {
    // A CT smaller than the dose grid, so the dose voxels that fall outside it on the NEGATIVE side
    // must clamp to the near edge (index 0), not wrap to the far edge. The two edges carry different
    // electron densities here, and the path factor exposes which one was used: a cast-to-size_t
    // before the clamp reads the far edge instead and changes the first voxel's deposit.
    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
    }, 1, 0);

    // CT: 5x5x5 of 10 mm at the LPS origin. The plane at index 0 along the beam direction is soft
    // tissue and the far plane is bone, so the two edges have different relative electron densities.
    Grid ctGrid;
    ctGrid.setDimensions(5, 5, 5);
    ctGrid.setSpacing(10.0, 10.0, 10.0);
    ctGrid.setOrigin(Vec3{0.0, 0.0, 0.0});

    const int16_t softHu = 50;
    const int16_t boneHu = 1500;
    const double rhoSoft = PatientData::relativeElectronDensity(softHu);
    const double rhoBone = PatientData::relativeElectronDensity(boneHu);
    ASSERT_GT(rhoSoft, 0.0);
    ASSERT_GT(rhoBone, 0.0);
    ASSERT_NE(rhoSoft, rhoBone);

    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(ctGrid);
    ct->allocate();
    // DICOM row-major, the order DicomImporter writes and the resample reads.
    for (size_t ck = 0; ck < 5; ++ck) {
        for (size_t ci = 0; ci < 5; ++ci) {
            for (size_t cj = 0; cj < 5; ++cj) {
                ct->data()[ci * 5 + cj + ck * 5 * 5] = (ci == 0) ? softHu : boneHu;
            }
        }
    }
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED();
    ASSERT_NE(patient.getEDVolume(), nullptr);

    // Dose grid shifted by -10 mm on every axis, so along LPS y its first and last voxel centres
    // fall outside the CT and have to be clamped.
    Grid g;
    g.setDimensions(7, 7, 7);
    g.setSpacing(10.0, 10.0, 10.0);
    g.setOrigin(Vec3{-10.0, -10.0, -10.0});

    PhaseSpaceReferenceOptions opts;
    opts.attenuationPerMm = 0.01;
    auto engine = engineWith({makeSource(plan.getMachine())}, opts);
    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, g, {});

    // The beam enters at LPS y = -15, so dose index 0 is the first crossing and its midpoint sits at
    // half a voxel of water-equivalent depth taken from the clamped CT edge.
    const double expectedNear =
        2.0 * std::exp(-0.01 * 0.5 * 10.0 * rhoSoft) * 10.0 / 1000.0;
    const double wrongFarEdge =
        2.0 * std::exp(-0.01 * 0.5 * 10.0 * rhoBone) * 10.0 / 1000.0;
    ASSERT_NE(expectedNear, wrongFarEdge);

    EXPECT_NEAR(dose.at(0, 1, 1), expectedNear, 1e-12);
    EXPECT_NE(dose.at(0, 1, 1), wrongFarEdge);
}

TEST_F(PhaseSpaceReferenceAnisotropicGrid, AcceptsASquareGridWithAnAsymmetricOrigin) {
    // The tracer's clip box and its bounds check both use the same origin[axis], so the origin
    // cancels: the scored path is the true chord no matter where the grid sits. It is frozen here
    // at an origin that is symmetric about nothing.
    //
    // Grid placement is constrained by two things besides asymmetry: the jaw filter keeps records
    // whose projection lands within +-200 mm of the beam axis, and the axis itself (isocenter at the
    // LPS origin, gantry 0) must pass through the grid. So the grid straddles x = z = 0.
    const Vec3 origin{-299.4, -574.9, -125.0};
    const double sp = 2.0, spz = 2.5;
    Grid g;
    g.setDimensions(256, 256, 101);
    g.setSpacing(sp, sp, spz);
    g.setOrigin(origin);

    // Track along LPS y (grid index 0) at a fixed lateral point just off the x voxel boundary, from
    // upstream of the near face to past the far face. In the file's frame PSF x -> LPS x, PSF y ->
    // LPS z and PSF z -> LPS y + SAD, so the depth record is what puts the start upstream.
    const double x = 0.7;
    const double z = 0.3;
    const double yLo = origin[1] - sp * 0.5;
    const double yHi = origin[1] + (256.0 - 0.5) * sp;
    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, static_cast<float>(x / 10.0), static_cast<float>(z / 10.0), 20.0f, 0.0f, 0.0f},
    }, 1, 0);

    auto engine = engineWith({makeSource(plan.getMachine())});
    DoseMatrix dose;
    ASSERT_NO_THROW(dose = engine.calculateDoseDirect(plan, stf, patient, g, {}));

    // The whole scored path lies inside the grid, so the integral is E times the full in-plane
    // extent along the beam direction.
    double total = 0.0;
    for (size_t v = 0; v < dose.size(); ++v) total += dose.data()[v];
    const double truth = 2.0 * (yHi - yLo);
    ASSERT_GT(truth, 0.0);
    EXPECT_NEAR(total * sp * sp * spz, truth, 1e-6 * truth);
}

TEST_F(PhaseSpaceReferenceScoring, RejectsAnEmptyDoseGrid) {
    writeTwoPhotons();
    Grid g;   // default-constructed: dims {0,0,0}
    auto engine = engineWith({makeSource(plan.getMachine())});
    EXPECT_THROW(engine.calculateDoseDirect(plan, stf, patient, g, {}), std::runtime_error);
}

// ============================================================================
// The two knobs
// ============================================================================

TEST_F(PhaseSpaceReferenceScoring, DefaultAttenuationIsTheGenericConstant) {
    // Every other test sets attenuationPerMm explicitly, so the default branch - negative meaning
    // "use kGenericSixMvAttenuationPerMm" - would otherwise never run. That constant is the one
    // whose provenance was the clinical-honesty finding, so the expected value is written as a
    // literal rather than in terms of the constant: an expectation that reads the constant back
    // moves with it, and an edit to the constant would pass unnoticed.
    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
    }, 1, 0);

    EXPECT_DOUBLE_EQ(kGenericSixMvAttenuationPerMm, 0.0051);

    PhaseSpaceReferenceOptions defaults;   // deliberately untouched
    ASSERT_LT(defaults.attenuationPerMm, 0.0);
    auto engine = engineWith({makeSource(plan.getMachine())}, defaults);
    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, grid, {});

    const double mu = 0.0051;   // literal, on purpose
    for (int ix = 0; ix < 5; ++ix) {
        const double expected = 2.0 * std::exp(-mu * (ix + 0.5) * 10.0) * 10.0 / 1000.0;
        EXPECT_NEAR(dose.at(ix, 0, 0), expected, 1e-12) << "ix=" << ix;
    }
}

TEST_F(PhaseSpaceReferenceScoring, RejectsNonFiniteKnobs) {
    writeTwoPhotons();
    const auto source = makeSource(plan.getMachine());

    PhaseSpaceReferenceOptions badAtten;
    badAtten.attenuationPerMm = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(engineWith({source}, badAtten).calculateDoseDirect(plan, stf, patient, grid, {}),
                 std::runtime_error);

    PhaseSpaceReferenceOptions badConv = noAttenuation();
    badConv.conversionToMatrixUnits = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(engineWith({source}, badConv).calculateDoseDirect(plan, stf, patient, grid, {}),
                 std::runtime_error);
}

// ============================================================================
// Cancellation
// ============================================================================

TEST_F(PhaseSpaceReferenceScoring, CancelledRunThrowsInsteadOfReturningAPartialMatrix) {
    writeTwoPhotons();
    const auto source = makeSource(plan.getMachine());
    auto engine = engineWith({source, source});

    std::atomic<bool> cancel{true};
    engine.setCancelFlag(&cancel);
    EXPECT_THROW(engine.calculateDoseDirect(plan, stf, patient, grid, {1.0, 1.0}),
                 std::runtime_error);
}

// ============================================================================
// The scored-track counter
// ============================================================================

TEST_F(PhaseSpaceReferenceScoring, LoggedTrackCountExcludesNonPhotons) {
    // Three photons and two electrons: the log must report three. Counting the whole record set
    // would make every conservation figure in a report wrong by the electron fraction.
    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
        {2, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
        {1, 2.0f, 0.0f, 1.0f, 20.0f, 0.0f, 0.0f},
        {3, 2.0f, 0.0f, 2.0f, 20.0f, 0.0f, 0.0f},
        {1, 2.0f, 0.0f, 2.0f, 20.0f, 0.0f, 0.0f},
    }, 3, 2);

    const std::string out = captureLog([this] {
        engineWith({makeSource(plan.getMachine())})
            .calculateDoseDirect(plan, stf, patient, grid, {});
    });
    EXPECT_NE(out.find("scored 3 photon tracks"), std::string::npos) << out;
    EXPECT_EQ(out.find("scored 5 photon tracks"), std::string::npos) << out;
}

// ============================================================================
// OpenMP ICV hygiene
// ============================================================================

TEST(PhaseSpaceReferenceDeterminism, RestoresTheThreadCountAfterUse) {
    // omp_set_num_threads is a process-global write. A --threads run must not leave the whole
    // process pinned to that count.
#ifdef _OPENMP
    std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                "optirad_psf_reference_engine_icv";
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);

    writePhaseSpacePair(dir, "synthetic", {
        {1, 2.0f, 0.0f, 0.0f, 20.0f, 0.0f, 0.0f},
    }, 1, 0);

    Plan plan;
    plan.setMachine(makeSyntheticMachine(dir));
    const Stf stf;
    const PatientData patient;
    const Grid grid = makeGrid();

    const int before = omp_get_max_threads();

    // Lives for the whole test: the engine holds a raw pointer to it.
    std::atomic<bool> cancel{false};

    auto run = [&](bool expectCancel) {
        PhaseSpaceReferenceEngine engine;
        engine.setBeamSources({makeSource(plan.getMachine())});
        PhaseSpaceReferenceOptions opts;
        opts.attenuationPerMm = 0.0;
        engine.setReferenceOptions(opts);
        DoseCalcOptions dco;
        dco.numThreads = 2;
        engine.setOptions(dco);
        engine.setCancelFlag(expectCancel ? &cancel : nullptr);
        return engine.calculateDoseDirect(plan, stf, patient, grid, {});
    };

    run(false);
    EXPECT_EQ(omp_get_max_threads(), before) << "a normal run left the ICV changed";

    cancel.store(true);
    EXPECT_THROW(run(true), std::runtime_error);
    EXPECT_EQ(omp_get_max_threads(), before) << "a throwing run left the ICV changed";

    std::filesystem::remove_all(dir, ec);
#else
    GTEST_SKIP() << "Built without OpenMP";
#endif
}


TEST(PhaseSpaceReferenceDeterminism, BitwiseIdenticalAcrossThreadCounts) {
    // The engine's reason to exist is anchoring a regression, so its bits must not move with the
    // thread count or between runs. Written as one test on purpose: the comparison is the assertion.
    std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                "optirad_psf_reference_engine_determinism";
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);

    // Enough particles that the deterministic reduction actually splits into several private
    // buffers; with one buffer there is nothing to reorder and the test would prove nothing. They
    // are spread across the grid's in-plane voxels so many contributions land in the same voxel.
    std::vector<SyntheticRecord> records;
    records.reserve(20000);
    for (int n = 0; n < 20000; ++n) {
        const double xMm = 40.0 * (static_cast<double>(n % 200) / 200.0);   // lateral x, mm
        const double zMm = 40.0 * (static_cast<double>(n % 100) / 100.0);   // lateral z, mm
        // The file's third coordinate is the depth one (20 cm upstream of isocenter); x and y are
        // lateral. Spread laterally so many tracks land in the same voxels and the merge order
        // actually matters.
        records.push_back({1, 1.0f + 0.001f * (n % 7),
                           static_cast<float>(xMm / 10.0), static_cast<float>(zMm / 10.0), 20.0f,
                           0.001f * (n % 5), -0.002f * (n % 3)});
    }
    writePhaseSpacePair(dir, "synthetic", records, static_cast<int64_t>(records.size()), 0);

    Plan plan;
    plan.setMachine(makeSyntheticMachine(dir));
    const Stf stf;
    const PatientData patient;
    const Grid grid = makeGrid();

    auto runWith = [&](int threads) {
        auto source = makeSource(plan.getMachine(), 0.0, static_cast<int64_t>(records.size()));
        PhaseSpaceReferenceEngine engine;
        engine.setBeamSources({source});
        PhaseSpaceReferenceOptions opts;
        opts.attenuationPerMm = 0.006;
        engine.setReferenceOptions(opts);
        DoseCalcOptions dco;
        dco.numThreads = threads;
        engine.setOptions(dco);
        return engine.calculateDoseDirect(plan, stf, patient, grid, {});
    };

    const DoseMatrix ref = runWith(1);
    ASSERT_GT(ref.getMax(), 0.0);

    for (int threads : {2, 3, 4, 8}) {
        const DoseMatrix other = runWith(threads);
        ASSERT_EQ(other.size(), ref.size());
        for (size_t v = 0; v < ref.size(); ++v) {
            ASSERT_EQ(std::memcmp(&other.data()[v], &ref.data()[v], sizeof(double)), 0)
                << "voxel " << v << " differs at " << threads << " threads";
        }
    }

    // And the same again at one thread: repeated evaluation must be bit-identical too.
    const DoseMatrix again = runWith(1);
    for (size_t v = 0; v < ref.size(); ++v) {
        ASSERT_EQ(std::memcmp(&again.data()[v], &ref.data()[v], sizeof(double)), 0)
            << "voxel " << v << " differs between repeated runs";
    }

    std::filesystem::remove_all(dir, ec);
}

// ============================================================================
// Real TrueBeam phase space (skipped when the gitignored data is absent)
// ============================================================================

namespace {

bool realMachineAvailable(std::string& machineDir) {
    machineDir = getDataDir() + "/machines/Varian_TrueBeam6MV";
    if (!std::filesystem::exists(machineDir)) return false;
    bool hasHeader = false, hasPhsp = false;
    for (auto& entry : std::filesystem::directory_iterator(machineDir)) {
        if (entry.path().extension() == ".IAEAheader") hasHeader = true;
        if (entry.path().extension() == ".IAEAphsp") hasPhsp = true;
    }
    return hasHeader && hasPhsp;
}

Machine makeRealMachine(const std::string& machineDir) {
    MachineMeta meta;
    meta.name = "Varian_TrueBeam6MV";
    meta.SAD = 1000.0;
    meta.machineType = MachineType::PhaseSpace;

    MachineGeometry geom;
    geom.beamEnergyMV = 6.0;
    geom.defaultFieldSize = {400.0, 400.0};
    geom.phaseSpaceDir = machineDir;
    for (auto& entry : std::filesystem::directory_iterator(machineDir)) {
        if (entry.path().extension() == ".IAEAheader")
            geom.phaseSpaceFileNames.push_back(entry.path().stem().string());
    }
    geom.numPhaseSpaceFiles = static_cast<int>(geom.phaseSpaceFileNames.size());

    Machine machine;
    machine.setMeta(meta);
    machine.setGeometry(geom);
    return machine;
}

} // namespace

TEST(PhaseSpaceReferenceRealData, ScoredEnergyFluenceMatchesTrackLengthIntegral) {
    std::string machineDir;
    if (!realMachineAvailable(machineDir)) {
        GTEST_SKIP() << "Varian TrueBeam 6MV PSF files not available";
    }

    Machine machine = makeRealMachine(machineDir);
    auto source = std::make_shared<PhaseSpaceBeamSource>();
    source->configure(machine, 0.0, 0.0, 0.0, {0.0, 0.0, 0.0});
    // 60k particles across 6 files: readSampled seeks with a stride, so this stays a fast test.
    source->build(60000, 0);
    ASSERT_TRUE(source->isBuilt());
    ASSERT_GT(source->getMetrics().photonCount, 0);

    // A 300 mm cube of 5 mm voxels centred on isocenter, big enough to hold the 10x10 cm field.
    Grid grid;
    grid.setDimensions(60, 60, 60);
    grid.setSpacing(5.0, 5.0, 5.0);
    grid.setOrigin(Vec3{-147.5, -147.5, -147.5});

    Plan plan;
    plan.setMachine(machine);
    const Stf stf;
    const PatientData patient;

    PhaseSpaceReferenceOptions opts;
    opts.attenuationPerMm = 0.0;   // conservation only holds without the path factor
    PhaseSpaceReferenceEngine engine;
    engine.setBeamSources({source});
    engine.setReferenceOptions(opts);

    const DoseMatrix dose = engine.calculateDoseDirect(plan, stf, patient, grid, {});

    double total = 0.0;
    for (size_t v = 0; v < dose.size(); ++v) {
        ASSERT_GE(dose.data()[v], 0.0);
        ASSERT_TRUE(std::isfinite(dose.data()[v]));
        total += dose.data()[v];
    }
    ASSERT_GT(total, 0.0);

    // sum_voxel(fluence * V) must equal sum_particle(E * chord through the grid), because the
    // track-length estimator redistributes each track's energy over exactly the voxels it crosses.
    const double voxelVolumeMm3 = 5.0 * 5.0 * 5.0;
    const Vec3 lo{-150.0, -150.0, -150.0}, hi{-150.0 + 300.0, -150.0 + 300.0, -150.0 + 300.0};
    const double reach = 1000.0;
    double expected = 0.0;
    int64_t crossing = 0;
    for (const auto& p : source->getData().particles()) {
        if (p.type != ParticleType::Photon) continue;
        const double chord = chordThroughBox(p.position, p.direction, lo, hi, reach);
        if (chord <= 0.0) continue;
        expected += p.weight * p.energy * chord;
        ++crossing;
    }
    ASSERT_GT(crossing, 0);

    // The scorer clips at voxel boundaries and drops sub-picometre slivers, so the two agree to
    // well within a per-track rounding, not to the last bit.
    EXPECT_NEAR(total * voxelVolumeMm3, expected, 1e-6 * expected);
}
