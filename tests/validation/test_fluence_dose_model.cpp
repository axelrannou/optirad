#include <gtest/gtest.h>

#include "core/workflow/PlanBuilder.hpp"
#include "core/workflow/DoseCalculationPipeline.hpp"
#include "core/workflow/OptimizationPipeline.hpp"
#include "dose/FluenceDoseOperator.hpp"
#include "dose/engines/PencilBeamEngine.hpp"
#include "io/DicomImporter.hpp"
#include "optimization/ObjectiveProtocol.hpp"
#include "validation/GammaAnalysis.hpp"
#include "validation/WaterPhantom.hpp"
#include "optimization/optimizers/LBFGSOptimizer.hpp"
#include "optimization/objectives/NormalTissueObjective.hpp"
#include "optimization/ObjectiveBuilder.hpp"
#include "dose/CudaRayTracer.hpp"
#include "dose/SiddonRayTracer.hpp"
#include "../RayTracerOracle.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <memory>
#include <numeric>
#include <thread>
#include <vector>

namespace optirad::tests {

namespace {

// Three beams on a water cube, shared by the tests.
struct ModelFixture {
    std::shared_ptr<PatientData> patient = WaterPhantom::buildCentredPatient(5.0, 80.0, 20.0);
    PlanBuilder::Result built;
    std::unique_ptr<Grid> grid;
    PencilBeamEngine engine;
    std::vector<double> weights;
    std::vector<size_t> offsets;

    explicit ModelFixture(const std::string& machine = "Generic") {
        PlanConfig pc;
        pc.machineName = machine;
        pc.deliveryMode = DeliveryMode::SMLC;
        pc.bixelWidth = 5.0;
        pc.gantryStart = 0.0;
        pc.gantryStep = 120.0;
        pc.gantryStop = 360.0;
        built = PlanBuilder::build(pc, patient);
        grid = std::make_unique<Grid>(Grid::createDoseGrid(patient->getGrid(), {5.0, 5.0, 5.0}));

        DoseCalcOptions o;
        o.excludeExternal = false;
        o.divergentBixels = true;
        engine.setOptions(o);

        offsets.push_back(0);
        for (size_t b = 0; b < built.stf->getCount(); ++b)
            offsets.push_back(offsets.back() + built.stf->getBeam(b)->getTotalNumOfBixels());
        weights.resize(offsets.back());
        for (size_t i = 0; i < weights.size(); ++i) weights[i] = 1.0 + 0.5 * std::sin(0.37 * static_cast<double>(i));
    }

    std::vector<std::vector<float>> images(const FluenceDoseModel& model) const {
        std::vector<std::vector<float>> out(built.stf->getCount());
        for (size_t b = 0; b < out.size(); ++b)
            model.rasterizeBixels(*built.stf->getBeam(b), weights.data() + offsets[b], out[b]);
        return out;
    }
};

// Air-shell phantom: a 40 mm half-size water cube inside a 80 mm half-size air grid, so rays
// traverse ~40 mm of air before the surface and the SSD calculator returns a real (small) SSD
// instead of the all-invalid fallback of 1000 mm. With withED false the CT is left unconverted,
// which is the state a patient arrives in when the HU->RED conversion never produced a volume.
inline std::shared_ptr<PatientData> buildAirGapPatient(bool withED = true) {
    const double res = 5.0, half = 80.0, waterHalf = 40.0, targetHalf = 20.0;
    const size_t n = size_t(std::round(2.0 * half / res));
    Grid grid;
    grid.setDimensions(n, n, n);
    grid.setSpacing(res, res, res);
    grid.setOrigin(Vec3{-half, -half, -half});

    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::vector<size_t> target, body;
    for (size_t k = 0; k < n; ++k)
        for (size_t j = 0; j < n; ++j)
            for (size_t i = 0; i < n; ++i) {
                const double x = -half + j * res, y = -half + i * res, z = -half + k * res;
                const bool water = std::abs(x) <= waterHalf && std::abs(y) <= waterHalf &&
                                   std::abs(z) <= waterHalf;
                ct->data()[i + j * n + k * n * n] = water ? 0 : -1000;   // HU: water / air
                const size_t idx = i + j * n + k * n * n;
                if (water) body.push_back(idx);
                if (water && std::abs(x) <= targetHalf && std::abs(y) <= targetHalf &&
                    std::abs(z) <= targetHalf) target.push_back(idx);
            }

    auto ptv = std::make_unique<Structure>();
    ptv->setName("PTV");
    ptv->setType("PTV");
    ptv->setVoxelIndices(target);
    ptv->setPreRasterized(true);
    auto outline = std::make_unique<Structure>();
    outline->setName("BODY");
    outline->setType("EXTERNAL");
    outline->setVoxelIndices(body);
    outline->setPreRasterized(true);
    auto structures = std::make_unique<StructureSet>();
    structures->addStructure(std::move(ptv));
    structures->addStructure(std::move(outline));

    auto patient = std::make_shared<PatientData>();
    patient->setCTVolume(std::move(ct));
    patient->setStructureSet(std::move(structures));
    if (withED) patient->convertHUtoED();
    return patient;
}

// Three beams on the air-gap cube; beams 0 and 1 are centred (mean SSD ~40 mm -> kernel entry 0)
// and beam 2 is shifted 150 mm laterally so its rays miss the volume and the SSD fallback of
// 1000 mm selects a far kernel entry. The model then spans >= 2 kernel entries, so the
// first-seen-order slot assignment of the parallel record build is genuinely exercised: a
// thread-dependent assembly order would permute the slots and change recordHash().
struct HeterogeneousSsdFixture {
    std::shared_ptr<PatientData> patient = buildAirGapPatient();
    PlanBuilder::Result built;
    std::unique_ptr<Grid> grid;
    PencilBeamEngine engine;

    HeterogeneousSsdFixture() {
        PlanConfig pc;
        pc.machineName = "Generic";
        pc.deliveryMode = DeliveryMode::SMLC;
        pc.bixelWidth = 5.0;
        pc.gantryStart = 0.0;
        pc.gantryStep = 120.0;
        pc.gantryStop = 360.0;
        built = PlanBuilder::build(pc, patient);
        grid = std::make_unique<Grid>(Grid::createDoseGrid(patient->getGrid(), {5.0, 5.0, 5.0}));

        Beam* beam = built.stf->getBeam(2);
        std::vector<Vec3> positions;
        positions.reserve(beam->getNumOfRays());
        for (size_t r = 0; r < beam->getNumOfRays(); ++r)
            positions.push_back(beam->getRay(r)->getRayPosBev());
        const Mat3 rot = beam->getBeamRotationMatrix();
        const Vec3 lateral = normalize(vecMulMatTranspose(Vec3{1.0, 0.0, 0.0}, rot));
        beam->setIsocenter(vecAdd(beam->getIsocenter(), vecScale(lateral, 150.0)));
        beam->computeSourcePoints();
        beam->initRaysFromPositions(positions);
        beam->computePhotonRayCorners();

        DoseCalcOptions o;
        o.excludeExternal = false;
        o.divergentBixels = true;
        engine.setOptions(o);
    }
};

} // namespace

// The matrix-free dose must reproduce the direct ray re-trace of the same bixel weights; the
// residual is the pixel discretisation of the fluence image.
TEST(FluenceDoseModelTest, MatchesTheDirectDose) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture f;
    const auto direct = f.engine.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient, *f.grid, f.weights);
    const std::vector<double> ref(direct.data(), direct.data() + direct.size());
    const double maxRef = *std::max_element(ref.begin(), ref.end());
    ASSERT_GT(maxRef, 0.0);

    struct Case { double pixelMm, maxErr, meanErr; };
    for (const Case c : {Case{0.5, 0.01, 0.003}, Case{1.5, 0.04, 0.015}}) {
        FluenceModelOptions fo;
        fo.pixelMm = c.pixelMm;
        const auto model = f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid, fo);
        const auto dose = model.computeDose(f.images(model));
        ASSERT_EQ(dose.size(), ref.size());

        double maxErr = 0.0, sumRel = 0.0;
        size_t count = 0;
        for (size_t v = 0; v < ref.size(); ++v) {
            maxErr = std::max(maxErr, std::abs(dose[v] - ref[v]));
            if (ref[v] > 0.2 * maxRef) { sumRel += std::abs(dose[v] - ref[v]) / ref[v]; ++count; }
        }
        ASSERT_GT(count, 100u);
        const double meanRel = sumRel / static_cast<double>(count);
        std::cout << "  pixel " << c.pixelMm << " mm: max error " << 100.0 * maxErr / maxRef
                  << " % of max, mean relative error above 20 % of max " << 100.0 * meanRel << " %, model "
                  << model.memoryBytes() / 1024 << " kB\n";
        EXPECT_LT(maxErr / maxRef, c.maxErr) << "pixel " << c.pixelMm;
        EXPECT_LT(meanRel, c.meanErr) << "pixel " << c.pixelMm;
    }
}

// The absolute MU calibration (MachineData::outputCGyPerMU) is a single scale on the Gy the engine
// produces, so every dose path must scale by that factor and nothing else may change. The matrix-free
// records store it inside the per-voxel depth-dose values, which are single precision, so the ratio is
// exact up to the float rounding of those stored factors (~1e-7); the direct path applies it to the
// double per-ray weights and only sees double rounding. The default 1.0 is bit-exact at every step
// (IEEE x * 1.0 == x, x * 1.0f == x), which is what keeps the golden PDD anchors and recordHash values
// unchanged for every shipped machine.
TEST(MachineOutputCalibration, DoseScalesByTheFactorOnEveryPath) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
#endif
    const double k = 0.876;  // the audit's inferred output of Burdenko's 2004 6 MV SRS beam
    ModelFixture f;

    auto runWith = [&](double factor, bool direct) {
        Machine machine = f.built.plan->getMachine();
        MachineData data = machine.getData();
        data.outputCGyPerMU = factor;
        machine.setData(data);
        f.built.plan->setMachine(machine);
        if (direct) {
            const auto d = f.engine.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient,
                                                        *f.grid, f.weights);
            return std::vector<double>(d.data(), d.data() + d.size());
        }
        const auto model = f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient,
                                                      *f.grid);
        return model.computeDose(f.images(model));
    };

    for (const bool direct : {false, true}) {
        SCOPED_TRACE(direct ? "direct deposition" : "matrix-free gather");
        const auto base = runWith(1.0, direct);
        const auto scaled = runWith(k, direct);
        ASSERT_EQ(scaled.size(), base.size());
        const double maxBase = *std::max_element(base.begin(), base.end());
        ASSERT_GT(maxBase, 0.0);
        // Relative check where the dose is significant; the matrix-free gather also has negative
        // near-zero FFT-ringing voxels, checked absolutely against the peak instead.
        const double relTol = direct ? 1e-12 : 1e-6;
        size_t significant = 0;
        for (size_t v = 0; v < base.size(); ++v) {
            if (std::abs(base[v]) > 1e-9 * maxBase) {
                ++significant;
                EXPECT_NEAR(scaled[v], k * base[v], relTol * std::abs(k * base[v])) << "voxel " << v;
            } else {
                EXPECT_NEAR(scaled[v], k * base[v], 1e-9 * k * maxBase) << "voxel " << v;
            }
        }
        EXPECT_GT(significant, 1000u) << "the fixture must actually deposit dose";
    }
}

// The gradient (adjoint) consumes the same records, so the A^T A part of the objective gradient — the
// adjoint applied to the model's own dose — must scale by k squared (dose by k, adjoint by k). The full
// objective gradient is k^2 A^T A w - k A^T R, so the residual term scales by k, not k^2; this test checks
// the A^T A part, which is what the engine's own dose/adjoint pair produces. Without it a non-1.0 machine
// would converge to the wrong fluence.
TEST(MachineOutputCalibration, BixelGradientScalesByTheFactor) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
#endif
    const double k = 0.876;
    ModelFixture f;

    auto runWith = [&](double factor) {
        Machine machine = f.built.plan->getMachine();
        MachineData data = machine.getData();
        data.outputCGyPerMU = factor;
        machine.setData(data);
        f.built.plan->setMachine(machine);
        auto model = std::make_shared<FluenceDoseModel>(f.engine.buildFluenceModel(
            *f.built.plan, *f.built.stf, *f.patient, *f.grid));
        FluenceDoseOperator op(model, f.built.stf, FluenceDoseOperator::RequireCuda::No);
        const auto dose = op.computeDose(f.weights);
        std::vector<double> gradient(f.weights.size(), 0.0);
        op.accumulateTransposeProduct(dose, gradient);  // A^T (A w)
        return gradient;
    };

    const auto base = runWith(1.0);
    const auto scaled = runWith(k);
    ASSERT_EQ(scaled.size(), base.size());
    for (size_t b = 0; b < base.size(); ++b) {
        ASSERT_GT(base[b], 0.0) << "bixel " << b;
        EXPECT_NEAR(scaled[b], k * k * base[b], 1e-5 * k * k * base[b]) << "bixel " << b;
    }
}

// The machine's HU->RED curve reaches the dose through the patient's electron-density volume, which
// the engine aligns before any ray tracing. Two things must both hold and neither implies the other:
// a machine carrying the shipped curve must not touch a volume that already carries it, and a machine
// carrying a different one must replace it.
//
// Observed by planting a density the gate cannot produce (its ceiling is 2.0) and asking whether it
// survives. That reads the branch itself instead of recomputing what the curve would have written, so
// the test fails if the equality check is dropped (the sentinel gets overwritten) and fails if the
// comparison is inverted (the sentinel survives when it should not).
TEST(MachineDensityCurve, EngineAlignsTheVolumeOnlyWhenTheCurveDiffers) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
#endif
    const double kImpossible = 7.0;
    ModelFixture f;

    auto plantAndRun = [&](const HuToRedCurve& curve) {
        Machine machine = f.built.plan->getMachine();
        MachineData data = machine.getData();
        data.huToRed = curve;
        machine.setData(data);
        f.built.plan->setMachine(machine);

        double* ed = f.patient->getEDVolume()->data();
        const size_t n = f.patient->getEDVolume()->size();
        std::fill_n(ed, n, kImpossible);
        f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid);
        return std::all_of(ed, ed + n, [&](double v) { return v == kImpossible; });
    };

    // Shipped curve: the volume already carries it, so the engine must leave it alone.
    EXPECT_TRUE(plantAndRun(HuToRedCurve::defaultCurve()))
        << "the engine re-converted a patient whose volume already matched the machine";
    EXPECT_TRUE(f.patient->electronDensityCurve() == HuToRedCurve::defaultCurve());

    // A different curve: the volume must be replaced, and the patient must record what it now holds.
    const HuToRedCurve stiff = HuToRedCurve::fromKnots({{-1000, 0.001}, {0, 2.0}, {1000, 2.0}});
    EXPECT_FALSE(plantAndRun(stiff)) << "the machine's curve never reached the electron density";
    EXPECT_TRUE(f.patient->electronDensityCurve() == stiff);
    // HU 0 is a knot of the test curve, so the value is read off the knot, not interpolated.
    EXPECT_DOUBLE_EQ(f.patient->getEDVolume()->data()[0], 2.0);
}

// The curve must change the dose, not merely the bookkeeping. This phantom is water at HU 0
// everywhere, and HU 0 is a knot of both curves used here, so every voxel's density is known
// exactly: 1.000 on the shipped curve, 2.000 on the stiff one. Doubling every density doubles every
// radiological depth, which the beam model reads as roughly twice as much water to traverse.
TEST(MachineDensityCurve, DoseChangesWithTheCurveOnEveryPath) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (both dose paths require CUDA)";
#endif
    ModelFixture f;
    const HuToRedCurve stiff = HuToRedCurve::fromKnots({{-1000, 0.001}, {0, 2.0}, {1000, 2.0}});

    auto setCurve = [&](const HuToRedCurve& curve) {
        Machine machine = f.built.plan->getMachine();
        MachineData data = machine.getData();
        data.huToRed = curve;
        machine.setData(data);
        f.built.plan->setMachine(machine);
    };

    for (const bool direct : {false, true}) {
        SCOPED_TRACE(direct ? "direct deposition" : "matrix-free gather");
        setCurve(HuToRedCurve::defaultCurve());
        const auto base = direct
            ? [&] {
                const auto d = f.engine.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient,
                                                            *f.grid, f.weights);
                return std::vector<double>(d.data(), d.data() + d.size());
            }()
            : [&] {
                const auto m = f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient,
                                                          *f.grid);
                return m.computeDose(f.images(m));
            }();

        setCurve(stiff);
        const auto doubled = direct
            ? [&] {
                const auto d = f.engine.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient,
                                                            *f.grid, f.weights);
                return std::vector<double>(d.data(), d.data() + d.size());
            }()
            : [&] {
                const auto m = f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient,
                                                          *f.grid);
                return m.computeDose(f.images(m));
            }();

        ASSERT_EQ(doubled.size(), base.size());
        const double maxBase = *std::max_element(base.begin(), base.end());
        const double maxDoubled = *std::max_element(doubled.begin(), doubled.end());
        ASSERT_GT(maxBase, 0.0);
        std::cout << "  peak dose " << maxBase << " on the shipped curve, " << maxDoubled
                  << " with every density doubled\n";
        EXPECT_LT(maxDoubled, 0.9 * maxBase)
            << "doubling every density must attenuate the beam measurably more";

        // And switching back must restore the original numbers exactly: the volume is refilled from
        // the CT, never accumulated into, so a machine cannot leave residue on the patient.
        setCurve(HuToRedCurve::defaultCurve());
        const auto back = direct
            ? [&] {
                const auto d = f.engine.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient,
                                                            *f.grid, f.weights);
                return std::vector<double>(d.data(), d.data() + d.size());
            }()
            : [&] {
                const auto m = f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient,
                                                          *f.grid);
                return m.computeDose(f.images(m));
            }();
        size_t differing = 0;
        for (size_t v = 0; v < base.size(); ++v)
            if (std::memcmp(&base[v], &back[v], sizeof(double)) != 0) ++differing;
        EXPECT_EQ(differing, 0u) << "a machine curve left residue after being switched off";
    }
}

// <A f, g> == <f, A^T g> for the forward dose and its gradient.
TEST(FluenceDoseModelTest, GradientIsTheAdjointOfTheDose) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture f;
    const auto model = f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid);
    const auto fluence = f.images(model);
    const auto dose = model.computeDose(fluence);

    std::vector<double> g(model.numVoxels());
    for (size_t v = 0; v < g.size(); ++v) g[v] = std::cos(0.01 * static_cast<double>(v));
    const auto grads = model.computeGradient(g);

    double lhs = 0.0, rhs = 0.0;
    for (size_t v = 0; v < g.size(); ++v) lhs += dose[v] * g[v];
    for (size_t b = 0; b < fluence.size(); ++b)
        for (size_t p = 0; p < fluence[b].size(); ++p) rhs += static_cast<double>(fluence[b][p]) * grads[b][p];
    EXPECT_NEAR(lhs, rhs, 1e-4 * std::max(1.0, std::abs(lhs)));
}

TEST(FluenceDoseModelTest, ZeroFluenceGivesZeroDoseAndTimingIsReported) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture f;
    const auto model = f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid);
    std::vector<std::vector<float>> empty(model.numBeams());
    const auto zero = model.computeDose(empty);
    EXPECT_EQ(*std::max_element(zero.begin(), zero.end()), 0.0);

    const auto fluence = f.images(model);
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < 10; ++i) (void)model.computeDose(fluence);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / 10.0;
    std::cout << "  forward dose " << ms << " ms for " << model.numBeams() << " beams\n";
}

// The operator maps bixel weights to dose and back: <A w, g> == <w, A^T g>.
TEST(FluenceDoseOperatorTest, TransposeIsTheAdjointOfTheBixelDose) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture f;
    auto model = std::make_shared<FluenceDoseModel>(
        f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid));
    FluenceDoseOperator op(model, std::make_shared<Stf>(*f.built.stf));
    ASSERT_EQ(op.getNumBixels(), f.weights.size());

    const auto dose = op.computeDose(f.weights);
    std::vector<double> g(op.getNumVoxels());
    for (size_t v = 0; v < g.size(); ++v) g[v] = std::cos(0.013 * static_cast<double>(v));
    std::vector<double> grad(op.getNumBixels(), 0.0);
    op.accumulateTransposeProduct(g, grad);

    double lhs = 0.0, rhs = 0.0;
    for (size_t v = 0; v < g.size(); ++v) lhs += dose[v] * g[v];
    for (size_t i = 0; i < grad.size(); ++i) rhs += f.weights[i] * grad[i];
    EXPECT_NEAR(lhs, rhs, 1e-4 * std::max(1.0, std::abs(lhs)));
    EXPECT_GT(op.getMaxValue(), 0.0);
    EXPECT_TRUE(op.engineOptions().divergentBixels);
}

// The FFF machine's off-axis fluence and depth correction must be applied identically by the direct
// dose and the matrix-free operator, and must change the dose relative to the flattened beam.
TEST(FluenceDoseOperatorTest, FffBeamModelIsConsistentAcrossDosePaths) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture f("TrueBeamSTx_6FFF");
    ModelFixture flat("TrueBeamSTx_6X");
    const auto direct = f.engine.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient, *f.grid, f.weights);
    const auto flatDirect =
        flat.engine.calculateDoseDirect(*flat.built.plan, *flat.built.stf, *flat.patient, *flat.grid, flat.weights);
    const std::vector<double> ref(direct.data(), direct.data() + direct.size());
    const double maxRef = *std::max_element(ref.begin(), ref.end());
    ASSERT_GT(maxRef, 0.0);
    ASSERT_EQ(flatDirect.size(), ref.size());

    double maxRatio = 0.0, minRatio = 1e9;
    for (size_t v = 0; v < ref.size(); ++v)
        if (flatDirect.data()[v] > 0.2 * maxRef) {
            maxRatio = std::max(maxRatio, ref[v] / flatDirect.data()[v]);
            minRatio = std::min(minRatio, ref[v] / flatDirect.data()[v]);
        }
    EXPECT_LT(minRatio, 0.97);
    EXPECT_LT(maxRatio, 1.06);
#ifdef OPTIRAD_HAS_CUDA
    {
        // The direct path is CUDA-only; a second engine instance must reproduce it bitwise-ish.
        PencilBeamEngine gpu;
        DoseCalcOptions o = f.engine.getOptions();
        o.gpuRayTracing = true;
        gpu.setOptions(o);
        const auto gpuDirect = gpu.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient, *f.grid, f.weights);
        double gpuErr = 0.0;
        for (size_t v = 0; v < ref.size(); ++v) gpuErr = std::max(gpuErr, std::abs(gpuDirect.data()[v] - ref[v]));
        EXPECT_LT(gpuErr / maxRef, 1e-3);
    }
#endif

    FluenceModelOptions fo;
    fo.pixelMm = 0.5;
    auto model = std::make_shared<FluenceDoseModel>(
        f.engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid, fo));
    FluenceDoseOperator op(model, std::make_shared<Stf>(*f.built.stf));
    const auto dose = op.computeDose(f.weights);
    double opErr = 0.0;
    for (size_t v = 0; v < ref.size(); ++v) opErr = std::max(opErr, std::abs(dose[v] - ref[v]));
    EXPECT_LT(opErr / maxRef, 0.01);

    std::vector<double> g(op.getNumVoxels());
    for (size_t v = 0; v < g.size(); ++v) g[v] = std::cos(0.013 * static_cast<double>(v));
    std::vector<double> grad(op.getNumBixels(), 0.5);
    op.accumulateTransposeProduct(g, grad);
    double lhs = 0.0, rhs = 0.0;
    for (size_t v = 0; v < g.size(); ++v) lhs += dose[v] * g[v];
    for (size_t i = 0; i < grad.size(); ++i) rhs += f.weights[i] * (grad[i] - 0.5);
    EXPECT_NEAR(lhs, rhs, 1e-4 * std::max(1.0, std::abs(lhs)));
}

// M2: the per-beam record build runs in parallel (prepare phase) and is
// assembled beam-major (serial phase) so the record arrays are bitwise
// identical to the old serial loop regardless of thread count. recordHash()
// fingerprints kernel slots + record bytes in beam order; any reordering or
// per-thread drift changes it. The ModelFixture beams all select the same
// kernel entry, so the kernel-slot ordering is exercised by
// RecordBuildDeterminism.HeterogeneousKernelSlotsOrderStably below.
TEST(RecordBuildDeterminism, HashIsStableAcrossCallsAndThreadCounts) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture fixture;

    auto buildWithThreads = [&](int threads) {
        DoseCalcOptions o;
        o.excludeExternal = false;
        o.divergentBixels = true;
        o.numThreads = threads;
        fixture.engine.setOptions(o);
        FluenceModelOptions fo;
        fo.pixelMm = 2.0;
        return fixture.engine.buildFluenceModel(
            *fixture.built.plan, *fixture.built.stf, *fixture.patient, *fixture.grid, fo)
            .recordHash();
    };

    const auto h_serial = buildWithThreads(1);
    const auto h_parallel = buildWithThreads(4);
    const auto h_again = buildWithThreads(4);

    EXPECT_NE(h_serial, 0ULL);
    EXPECT_EQ(h_serial, h_parallel);
    EXPECT_EQ(h_parallel, h_again);

#ifdef OPTIRAD_HAS_CUDA
    // The CUDA backend builds the same host records before uploading them.
    {
        DoseCalcOptions o;
        o.excludeExternal = false;
        o.divergentBixels = true;
        o.numThreads = 4;
        fixture.engine.setOptions(o);
        FluenceModelOptions cuda;
        cuda.pixelMm = 2.0;
        cuda.backend = DoseComputeBackend::CUDA;
        const auto h_cuda = fixture.engine.buildFluenceModel(
            *fixture.built.plan, *fixture.built.stf, *fixture.patient, *fixture.grid, cuda)
            .recordHash();
        EXPECT_EQ(h_serial, h_cuda);
    }
#endif
}

// With beams on distinct kernel entries, the assembly phase must add the kernel tables in
// first-seen beam order and the recordHash (which mixes each beam's kernel slot) must be
// identical across thread counts; a thread-dependent assembly order would change it.
TEST(RecordBuildDeterminism, HeterogeneousKernelSlotsOrderStably) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    HeterogeneousSsdFixture fixture;

    auto build = [&](int threads) {
        DoseCalcOptions o;
        o.excludeExternal = false;
        o.divergentBixels = true;
        o.numThreads = threads;
        fixture.engine.setOptions(o);
        FluenceModelOptions fo;
        fo.pixelMm = 2.0;
        return fixture.engine.buildFluenceModel(
            *fixture.built.plan, *fixture.built.stf, *fixture.patient, *fixture.grid, fo);
    };

    auto serial = build(1);
    EXPECT_GE(serial.kernelCount(), 2u);   // the fixture must actually span kernel entries
    const auto h_serial = serial.recordHash();
    const auto h_parallel = build(4).recordHash();
    EXPECT_EQ(h_serial, h_parallel);
}

// A cancel flag that is already set must yield an empty model: every beam is skipped in the
// parallel phase and the assembly loop stops at the first unbuilt beam.
TEST(RecordBuildCancellation, PreSetCancelFlagYieldsEmptyModel) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture fixture;
    std::atomic<bool> cancelled{true};
    fixture.engine.setCancelFlag(&cancelled);

    FluenceModelOptions fo;
    fo.pixelMm = 2.0;
    const auto model = fixture.engine.buildFluenceModel(
        *fixture.built.plan, *fixture.built.stf, *fixture.patient, *fixture.grid, fo);

    EXPECT_EQ(model.numBeams(), 0u);
    EXPECT_EQ(model.kernelCount(), 0u);
    FluenceDoseModel empty(1, 4, 1.0, 1.0);   // no beams added: the empty-model fingerprint
    EXPECT_EQ(model.recordHash(), empty.recordHash());

    fixture.engine.setCancelFlag(nullptr);
}

// A patient with a CT and no electron-density volume is dosed as water (geometric radiological
// depths, SSD = SAD), and the engine must say so exactly once per calculation. The once-per-
// calculation part is the substance: the per-beam setup runs inside an OpenMP region, so a warning
// placed there would print once per beam and be muted as noise.
TEST(MissingElectronDensity, WarnsOncePerCalculationNotOncePerBeam) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
#else
    auto countWarnings = [](const std::string& log) {
        const std::string marker = "no electron-density volume";
        size_t count = 0;
        for (size_t pos = log.find(marker); pos != std::string::npos;
             pos = log.find(marker, pos + marker.size()))
            ++count;
        return count;
    };

    auto patient = buildAirGapPatient(/*withED*/ false);
    ASSERT_NE(patient->getCTVolume(), nullptr);
    ASSERT_EQ(patient->getEDVolume(), nullptr);

    PlanConfig pc;
    pc.machineName = "Generic";
    pc.deliveryMode = DeliveryMode::SMLC;
    pc.bixelWidth = 5.0;
    pc.gantryStart = 0.0;
    pc.gantryStep = 30.0;
    pc.gantryStop = 360.0;
    const auto built = PlanBuilder::build(pc, patient);
    ASSERT_GE(built.stf->getCount(), 8u);
    const Grid grid = Grid::createDoseGrid(patient->getGrid(), {5.0, 5.0, 5.0});

    PencilBeamEngine engine;
    DoseCalcOptions o;
    o.excludeExternal = false;
    o.divergentBixels = true;
    engine.setOptions(o);
    FluenceModelOptions fo;
    fo.pixelMm = 3.0;

    testing::internal::CaptureStdout();
    engine.buildFluenceModel(*built.plan, *built.stf, *patient, grid, fo);
    const auto first = testing::internal::GetCapturedStdout();
    EXPECT_EQ(countWarnings(first), 1u)
        << "the water warning must appear once for " << built.stf->getCount() << " beams";

    // A second calculation on the same engine warns again: the seam is the calculation, not the
    // engine instance, so a reused engine cannot swallow the warning for a later plan.
    testing::internal::CaptureStdout();
    engine.buildFluenceModel(*built.plan, *built.stf, *patient, grid, fo);
    EXPECT_EQ(countWarnings(testing::internal::GetCapturedStdout()), 1u);

    // Control: the same phantom with the HU->RED conversion run must stay silent.
    auto converted = buildAirGapPatient(/*withED*/ true);
    const auto builtC = PlanBuilder::build(pc, converted);
    const Grid gridC = Grid::createDoseGrid(converted->getGrid(), {5.0, 5.0, 5.0});
    testing::internal::CaptureStdout();
    engine.buildFluenceModel(*builtC.plan, *builtC.stf, *converted, gridC, fo);
    EXPECT_EQ(countWarnings(testing::internal::GetCapturedStdout()), 0u);

    // Control: a patient with no CT at all must stay silent. The condition is a CT that was never
    // converted, not a missing density volume - the CT-less fixtures that dose elsewhere in the
    // suite have no volume to miss, and must not start warning about one.
    testing::internal::CaptureStdout();
    engine.buildFluenceModel(*builtC.plan, *builtC.stf, PatientData{}, gridC, fo);
    EXPECT_EQ(countWarnings(testing::internal::GetCapturedStdout()), 0u);
#endif
}

TEST(CudaFluenceTest, ForwardAndAdjointMatchCpuWithAsymmetricKernels) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    FluenceDoseModel cpu(6, 8, 1.0, 1.0);
    std::array<std::vector<double>, 3> kernel;
    for (size_t component = 0; component < 3; ++component) {
        kernel[component].resize(9);
        for (size_t index = 0; index < 9; ++index)
            kernel[component][index] = (index + 1.0) * (component + 1.0) / 31.0;
    }
    cpu.addKernel(0, kernel, 3);
    for (auto& table : kernel) std::reverse(table.begin(), table.end());
    cpu.addKernel(1, kernel, 3);
    std::vector<FluenceDoseModel::VoxelRecord> records;
    for (uint32_t voxel = 0; voxel < 6; ++voxel)
        records.push_back({voxel, 0.25f + voxel, 6.75f - voxel, {0.7f, 0.2f, 0.1f}});
    cpu.addBeam(0, records);
    cpu.addBeam(1, records);
    cpu.addBeam(0, {});
    auto gpu = cpu;
    gpu.enableCuda(0);
    EXPECT_TRUE(gpu.cudaGeometryResident());
    std::vector<std::vector<float>> images(3, std::vector<float>(64));
    for (size_t beam = 0; beam < images.size(); ++beam)
        for (size_t pixel = 0; pixel < 64; ++pixel)
            images[beam][pixel] = static_cast<float>(std::sin(0.17 * pixel + beam));
    const std::vector<double> gradient{1.0, -0.2, 0.7, -0.5, 0.1, 0.4};
    const auto expectedDose = cpu.computeDose(images);
    const auto expectedGradient = cpu.computeGradient(gradient);
    auto verify = [&](const FluenceDoseModel& model) {
        const auto dose = model.computeDose(images);
        const auto adjoint = model.computeGradient(gradient);
        double forwardDot = 0.0, adjointDot = 0.0;
        for (size_t voxel = 0; voxel < dose.size(); ++voxel) {
            EXPECT_NEAR(dose[voxel], expectedDose[voxel], 2e-6);
            forwardDot += dose[voxel] * gradient[voxel];
        }
        for (size_t beam = 0; beam < images.size(); ++beam)
            for (size_t pixel = 0; pixel < 64; ++pixel) {
                EXPECT_NEAR(adjoint[beam][pixel], expectedGradient[beam][pixel], 2e-6);
                adjointDot += images[beam][pixel] * adjoint[beam][pixel];
            }
        EXPECT_NEAR(forwardDot, adjointDot, 2e-6);
        const auto zero = model.computeDose(std::vector<std::vector<float>>(3));
        for (double value : zero) EXPECT_DOUBLE_EQ(value, 0.0);
    };
    // cudaMemoryBytes() includes the record residency bytes and the eagerly built adjoint CSRs
    // ((pixels+1) offsets + 4*count indices per beam). Subtract both, then add back a headroom
    // that fits one beam (maxRecords) but not all records, forcing the streamed path.
    // Coverage note: verify(gpu) exercises the resident gather/adjoint path, verify(streamed) the
    // per-beam re-upload path; both share the same CSR built at enableCuda time.
    auto streamed = cpu;
    const size_t recordBytes = records.size() * sizeof(FluenceDoseModel::VoxelRecord);
    const size_t csrBytes = 2 * ((64 + 1) + 4 * records.size()) * sizeof(uint32_t);
    const size_t budget = gpu.cudaMemoryBytes() - 2 * recordBytes - csrBytes + recordBytes + 64;
    streamed.enableCuda(budget);
    EXPECT_FALSE(streamed.cudaGeometryResident());
    verify(gpu);
    verify(streamed);
    // Budget-too-small must throw on a fresh (pre-enableCuda) model: on an already-enabled one the
    // spectra-release guard rejects the re-enable first, as a no-op that keeps the live backend.
    auto tooSmall = cpu;
    EXPECT_THROW(tooSmall.enableCuda(1), std::runtime_error);
    EXPECT_FALSE(tooSmall.usesCuda());
    // Re-enabling an already-enabled model still throws (the spectra guard) but is now a no-op:
    // the live backend survives the rejected call.
    EXPECT_THROW(streamed.enableCuda(1), std::runtime_error);
    EXPECT_TRUE(streamed.usesCuda());
#endif
}

// F1: a forward-only backend (no adjoint CSR, no streamed-mode duplicate host records) must
// gather bitwise-identical dose to the full backend, resident and streamed alike, and must
// reject every gradient entry point with std::logic_error. The record fingerprint of the
// resident forward-only model is unchanged (its build-order records are untouched); the
// streamed one shares the voxel-ordered copy with the backend, so its fingerprint permutes
// while the gather order (and therefore the dose bits) stays identical.
TEST(CudaFluenceTest, ForwardOnlyBackendIsBitwiseIdenticalAndRejectsGradients) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    FluenceDoseModel base(6, 8, 1.0, 1.0);
    std::array<std::vector<double>, 3> kernel;
    for (size_t component = 0; component < 3; ++component) {
        kernel[component].resize(9);
        for (size_t index = 0; index < 9; ++index)
            kernel[component][index] = (index + 1.0) * (component + 1.0) / 31.0;
    }
    base.addKernel(0, kernel, 3);
    for (auto& table : kernel) std::reverse(table.begin(), table.end());
    base.addKernel(1, kernel, 3);
    std::vector<FluenceDoseModel::VoxelRecord> records;
    for (uint32_t index = 0; index < 24; ++index)
        records.push_back({index % 6, 0.25f + index % 7, 1.75f + index % 5,
            {0.7f - 0.02f * index, 0.2f + 0.01f * index, 0.1f}});
    base.addBeam(0, records);
    base.addBeam(1, records);
    base.addBeam(0, {});
    const auto baseHash = base.recordHash();

    auto full = base;
    full.enableCuda(0);
    ASSERT_TRUE(full.cudaGeometryResident());
    auto forward = base;
    forward.enableCuda(0, /*forwardOnly=*/true);
    ASSERT_TRUE(forward.cudaGeometryResident());
    EXPECT_EQ(forward.recordHash(), baseHash);   // resident: model records untouched

    std::vector<std::vector<float>> images(3, std::vector<float>(64));
    for (size_t beam = 0; beam < images.size(); ++beam)
        for (size_t pixel = 0; pixel < 64; ++pixel)
            images[beam][pixel] = static_cast<float>(std::sin(0.17 * pixel + beam));
    const auto fullDose = full.computeDose(images);
    const auto forwardDose = forward.computeDose(images);
    ASSERT_EQ(forwardDose.size(), fullDose.size());
    EXPECT_EQ(0, std::memcmp(forwardDose.data(), fullDose.data(),
        forwardDose.size() * sizeof(double))) << "resident forward-only dose differs";

    // Gradients must fail loudly on the forward-only model (programmer error, not silent-wrong).
    const std::vector<double> gradient{1.0, -0.2, 0.7, -0.5, 0.1, 0.4};
    EXPECT_THROW(forward.computeGradient(gradient), std::logic_error);
    EXPECT_NO_THROW(full.computeGradient(gradient));

    // Streamed mode: size the budget to fit one beam's records but not both. The full model's
    // device bytes include the eagerly built CSRs; the forward-only model's do not.
    const size_t recordBytes = records.size() * sizeof(FluenceDoseModel::VoxelRecord);
    const size_t csrBytes = 2 * ((64 + 1) + 4 * records.size()) * sizeof(uint32_t);
    auto fullStreamed = base;
    fullStreamed.enableCuda(full.cudaMemoryBytes() - 2 * recordBytes - csrBytes + recordBytes + 64);
    ASSERT_FALSE(fullStreamed.cudaGeometryResident());
    auto forwardStreamed = base;
    forwardStreamed.enableCuda(forward.cudaMemoryBytes() - 2 * recordBytes + recordBytes + 64,
        /*forwardOnly=*/true);
    ASSERT_FALSE(forwardStreamed.cudaGeometryResident());
    const auto fullStreamedDose = fullStreamed.computeDose(images);
    const auto forwardStreamedDose = forwardStreamed.computeDose(images);
    ASSERT_EQ(forwardStreamedDose.size(), fullStreamedDose.size());
    EXPECT_EQ(0, std::memcmp(forwardStreamedDose.data(), fullStreamedDose.data(),
        forwardStreamedDose.size() * sizeof(double))) << "streamed forward-only dose differs";
    EXPECT_EQ(0, std::memcmp(forwardStreamedDose.data(), fullDose.data(),
        fullDose.size() * sizeof(double))) << "streamed vs resident forward-only";
    // The streamed forward-only model shares the voxel-ordered records with its backend: exactly
    // one host copy survives (the build-order copy was released when the shared_ptr was replaced).
    EXPECT_NE(forwardStreamed.recordHash(), baseHash);
    EXPECT_THROW(forwardStreamed.computeGradient(gradient), std::logic_error);
#endif
}

// F1, DAO entry points: FluenceDoseOperator routes gradients through the backend's bixel
// accumulateBixelGradient/evaluateObjectives, so a forward-only model must reject them there too
// (the value-only objective evaluation must still work).
TEST(CudaFluenceTest, ForwardOnlyOperatorRejectsGradientEntryPoints) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    ModelFixture fixture;
    FluenceModelOptions options;
    options.forwardOnly = true;
    auto model = std::make_shared<FluenceDoseModel>(fixture.engine.buildFluenceModel(
        *fixture.built.plan, *fixture.built.stf, *fixture.patient, *fixture.grid, options));
    ASSERT_TRUE(model->usesCuda());
    FluenceDoseOperator op(model, std::make_shared<Stf>(*fixture.built.stf));

    const auto dose = op.computeDose(fixture.weights);   // forward path stays alive
    ASSERT_EQ(dose.size(), op.getNumVoxels());
    std::vector<double> gradient(op.getNumBixels(), 0.0);
    EXPECT_THROW(op.accumulateTransposeProduct(dose, gradient), std::logic_error);

    DoseObjectiveSpec objective;
    objective.type = 0;
    objective.threshold = 1.0;
    objective.indices.resize(op.getNumVoxels());
    std::iota(objective.indices.begin(), objective.indices.end(), size_t{0});
    double value = 0.0;
    std::vector<double> objGradient;
    EXPECT_THROW(op.evaluateObjectives(fixture.weights, {objective}, value, objGradient, true),
        std::logic_error);
    EXPECT_NO_THROW(op.evaluateObjectives(fixture.weights, {objective}, value, objGradient, false));
    EXPECT_TRUE(objGradient.empty());
#endif
}

// F3: enabling CUDA releases the host kernel spectra (6 * n^2 doubles per distinct kernel), so
// memoryBytes() drops by exactly that amount, the CPU reference paths on that model throw, and a
// copy taken before enableCuda keeps working as the reference.
TEST(CudaFluenceTest, EnablingCudaReleasesHostSpectra) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    FluenceDoseModel cpu(6, 8, 1.0, 1.0);
    std::array<std::vector<double>, 3> kernel;
    for (size_t component = 0; component < 3; ++component) {
        kernel[component].resize(9);
        for (size_t index = 0; index < 9; ++index)
            kernel[component][index] = (index + 1.0) * (component + 1.0) / 31.0;
    }
    cpu.addKernel(0, kernel, 3);
    cpu.addKernel(1, kernel, 3);
    std::vector<FluenceDoseModel::VoxelRecord> records;
    for (uint32_t voxel = 0; voxel < 6; ++voxel)
        records.push_back({voxel, 0.25f + voxel, 6.75f - voxel, {0.7f, 0.2f, 0.1f}});
    cpu.addBeam(0, records);
    ASSERT_FALSE(cpu.hostSpectraReleased());

    auto gpu = cpu;
    const size_t before = gpu.memoryBytes();
    const size_t spectraBytes = 2 * 6 * 8 * 8 * sizeof(double);   // 2 kernels * 6 * n^2 doubles
    ASSERT_GE(before, spectraBytes);
    gpu.enableCuda(0);
    EXPECT_TRUE(gpu.hostSpectraReleased());
    EXPECT_EQ(gpu.memoryBytes(), before - spectraBytes);
    EXPECT_FALSE(cpu.hostSpectraReleased());
    EXPECT_EQ(cpu.memoryBytes(), before);   // the reference copy is untouched

    std::vector<std::vector<float>> images(1, std::vector<float>(64));
    for (size_t pixel = 0; pixel < 64; ++pixel)
        images[0][pixel] = static_cast<float>(std::sin(0.17 * pixel));
    const auto reference = cpu.computeDose(images);
    const auto cuda = gpu.computeDose(images);
    ASSERT_EQ(cuda.size(), reference.size());
    for (size_t voxel = 0; voxel < cuda.size(); ++voxel)
        EXPECT_NEAR(cuda[voxel], reference[voxel], 2e-6);
    // The dead CPU paths fail loudly instead of reading empty tables.
    std::vector<float> out;
    std::vector<double> scratch(cuda.size());
    EXPECT_THROW(gpu.addBeamDose(0, images[0], scratch.data()), std::logic_error);
    EXPECT_THROW(gpu.beamGradient(0, reference.data(), out), std::logic_error);
    EXPECT_THROW(gpu.enableCuda(0), std::runtime_error);   // cannot rebuild without spectra
#endif
}

// The CUDA matrix-free path must be bitwise reproducible: the deterministic CSR gather/scatter
// replaced the atomicAdd accumulation, so repeated evaluations of the same model with the same
// inputs must return identical bits (the atomic version reordered the sums run to run).
TEST(CudaFluenceTest, RepeatedEvaluationIsBitwiseIdentical) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    FluenceDoseModel cpu(6, 8, 1.0, 1.0);
    std::array<std::vector<double>, 3> kernel;
    for (size_t component = 0; component < 3; ++component) {
        kernel[component].resize(9);
        for (size_t index = 0; index < 9; ++index)
            kernel[component][index] = (index + 1.0) * (component + 1.0) / 31.0;
    }
    cpu.addKernel(0, kernel, 3);
    for (auto& table : kernel) std::reverse(table.begin(), table.end());
    cpu.addKernel(1, kernel, 3);
    // Several records share voxels and pixels so the summation order actually matters.
    std::vector<FluenceDoseModel::VoxelRecord> records;
    for (uint32_t index = 0; index < 24; ++index)
        records.push_back({index % 6, 0.25f + index % 7, 1.75f + index % 5,
            {0.7f - 0.02f * index, 0.2f + 0.01f * index, 0.1f}});
    cpu.addBeam(0, records);
    cpu.addBeam(1, records);
    auto gpu = cpu;
    gpu.enableCuda(0);
    std::vector<std::vector<float>> images(2, std::vector<float>(64));
    for (size_t beam = 0; beam < images.size(); ++beam)
        for (size_t pixel = 0; pixel < 64; ++pixel)
            images[beam][pixel] = static_cast<float>(std::sin(0.17 * pixel + beam));
    const std::vector<double> gradient{1.0, -0.2, 0.7, -0.5, 0.1, 0.4};
    const auto firstDose = gpu.computeDose(images);
    const auto firstAdjoint = gpu.computeGradient(gradient);
    for (int repeat = 0; repeat < 5; ++repeat) {
        const auto dose = gpu.computeDose(images);
        const auto adjoint = gpu.computeGradient(gradient);
        ASSERT_EQ(dose.size(), firstDose.size());
        ASSERT_EQ(adjoint.size(), firstAdjoint.size());
        EXPECT_EQ(0, std::memcmp(dose.data(), firstDose.data(), dose.size() * sizeof(double)))
            << "repeat " << repeat;
        for (size_t beam = 0; beam < adjoint.size(); ++beam) {
            ASSERT_EQ(adjoint[beam].size(), firstAdjoint[beam].size());
            EXPECT_EQ(0, std::memcmp(adjoint[beam].data(), firstAdjoint[beam].data(),
                adjoint[beam].size() * sizeof(float))) << "repeat " << repeat << " beam " << beam;
        }
    }
#endif
}

// Coverage for the scatter CSR's multi-iteration path: one fluence pixel whose row holds more
// than a warp's worth (>32) of corner contributions exercises the strided lane walk and the
// 5-step shuffle fold (the other CudaFluenceTest models keep every row at a handful of entries,
// which only ever runs the single-iteration path). 40 records all straddle pixels (4,4), (4,5),
// (5,4), (5,5), so each of those rows has exactly 40 entries; the remaining rows are empty and
// take the zero fast path. Checked against the CPU adjoint and bitwise over repeats.
TEST(CudaFluenceTest, WidePixelRowsBitwiseIdenticalAndMatchCpu) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    FluenceDoseModel cpu(6, 8, 1.0, 1.0);
    std::array<std::vector<double>, 3> kernel;
    for (size_t component = 0; component < 3; ++component) {
        kernel[component].resize(9);
        for (size_t index = 0; index < 9; ++index)
            kernel[component][index] = (index + 1.0) * (component + 1.0) / 31.0;
    }
    cpu.addKernel(0, kernel, 3);
    std::vector<FluenceDoseModel::VoxelRecord> records;
    for (uint32_t index = 0; index < 40; ++index)
        records.push_back({index % 6, 4.05f + 0.001f * index, 4.95f - 0.001f * index,
            {0.7f - 0.013f * index, 0.2f + 0.007f * index, 0.1f + 0.003f * index}});
    cpu.addBeam(0, records);
    auto gpu = cpu;
    gpu.enableCuda(0);
    std::vector<std::vector<float>> images(1, std::vector<float>(64));
    for (size_t pixel = 0; pixel < 64; ++pixel)
        images[0][pixel] = static_cast<float>(std::sin(0.21 * pixel));
    const std::vector<double> gradient{1.0, -0.2, 0.7, -0.5, 0.1, 0.4};
    const auto expected = cpu.computeGradient(gradient);
    const auto first = gpu.computeGradient(gradient);
    ASSERT_EQ(first.size(), expected.size());
    for (size_t pixel = 0; pixel < 64; ++pixel)
        EXPECT_NEAR(first[0][pixel], expected[0][pixel], 2e-6) << "pixel " << pixel;
    // The >32-entry rows must actually carry the reduction, not just the empty fast path.
    EXPECT_NE(first[0][4 * 8 + 4], 0.0f);
    EXPECT_NE(first[0][5 * 8 + 5], 0.0f);
    for (int repeat = 0; repeat < 5; ++repeat) {
        const auto adjoint = gpu.computeGradient(gradient);
        ASSERT_EQ(adjoint.size(), first.size());
        ASSERT_EQ(adjoint[0].size(), first[0].size());
        EXPECT_EQ(0, std::memcmp(adjoint[0].data(), first[0].data(),
            adjoint[0].size() * sizeof(float))) << "repeat " << repeat;
    }
#endif
}

TEST(CudaFluenceTest, WaterCubeDoseAndBixelGradientMatchCpu) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    ModelFixture fixture;
    FluenceModelOptions options;
    options.backend = DoseComputeBackend::CPU;
    options.allowCpuModelForTests = true;  // explicit test-only opt-in (SF-3)
    auto cpu = std::make_shared<FluenceDoseModel>(fixture.engine.buildFluenceModel(
        *fixture.built.plan, *fixture.built.stf, *fixture.patient, *fixture.grid, options));
    options.backend = DoseComputeBackend::CUDA;
    auto gpu = std::make_shared<FluenceDoseModel>(fixture.engine.buildFluenceModel(
        *fixture.built.plan, *fixture.built.stf, *fixture.patient, *fixture.grid, options));
    ASSERT_TRUE(gpu->usesCuda());
    // The CPU model is the reference implementation: RequireCuda::No is the explicit test-only
    // opt-in; production callers get the default, which refuses a model without the CUDA backend.
    FluenceDoseOperator reference(cpu, fixture.built.stf, FluenceDoseOperator::RequireCuda::No),
        accelerated(gpu, fixture.built.stf);
    const auto cpuDose = reference.computeDose(fixture.weights);
    const auto gpuDose = accelerated.computeDose(fixture.weights);
    const double peak = *std::max_element(cpuDose.begin(), cpuDose.end());
    for (size_t voxel = 0; voxel < cpuDose.size(); ++voxel)
        EXPECT_NEAR(gpuDose[voxel], cpuDose[voxel], 2e-6 * peak);
    std::vector<double> voxelGradient(cpuDose.size());
    for (size_t voxel = 0; voxel < voxelGradient.size(); ++voxel)
        voxelGradient[voxel] = std::sin(0.013 * voxel);
    std::vector<double> cpuGradient(fixture.weights.size(), 0.0), gpuGradient = cpuGradient;
    reference.accumulateTransposeProduct(voxelGradient, cpuGradient);
    accelerated.accumulateTransposeProduct(voxelGradient, gpuGradient);
    for (size_t bixel = 0; bixel < cpuGradient.size(); ++bixel)
        EXPECT_NEAR(gpuGradient[bixel], cpuGradient[bixel], 2e-5 * std::max(1.0, std::abs(cpuGradient[bixel])));

    for (int type = 0; type < 5; ++type) {
        ObjectiveSpec objectiveSpec;
        objectiveSpec.structurePattern = "PTV";
        objectiveSpec.typeIdx = type;
        objectiveSpec.doseValue = peak * 0.4;
        objectiveSpec.volumePct = 35.0;
        objectiveSpec.weight = 3.0;
        auto built = ObjectiveBuilder::buildFromSpecs({objectiveSpec}, *fixture.patient, fixture.patient->getGrid(), *fixture.grid);
        ASSERT_EQ(built.ptrs.size(), 1u);
        DoseObjectiveSpec description;
        ASSERT_TRUE(built.ptrs.front()->gpuDescription(description));
        double actualValue = 0.0;
        std::vector<double> actualGradient;
        ASSERT_TRUE(accelerated.evaluateObjectives(fixture.weights, {description}, actualValue, actualGradient));
        const double expectedValue = built.ptrs.front()->compute(cpuDose);
        EXPECT_NEAR(actualValue, expectedValue, 1e-5 * std::max(1.0, std::abs(expectedValue))) << "type " << type;
        const auto voxelDerivative = built.ptrs.front()->gradient(cpuDose);
        std::vector<double> expectedGradient(fixture.weights.size(), 0.0);
        reference.accumulateTransposeProduct(voxelDerivative, expectedGradient);
        for (size_t bixel = 0; bixel < expectedGradient.size(); ++bixel)
            EXPECT_NEAR(actualGradient[bixel], expectedGradient[bixel],
                1e-4 * std::max(1.0, std::abs(expectedGradient[bixel]))) << "type " << type;
    }

    {
        // NTO: per-voxel dose limits (thresholds) must give the same cost and gradient on the GPU.
        std::vector<size_t> voxels;
        std::vector<double> limits;
        for (size_t voxel = 0; voxel < cpuDose.size(); voxel += 3) {
            voxels.push_back(voxel);
            limits.push_back(peak * (0.2 + 0.3 * std::abs(std::sin(0.07 * voxel))));
        }
        NormalTissueObjective nto(voxels, limits, "test");
        nto.setWeight(2.0);
        DoseObjectiveSpec description;
        ASSERT_TRUE(nto.gpuDescription(description));
        double actualValue = 0.0;
        std::vector<double> actual, expected(fixture.weights.size(), 0.0);
        reference.accumulateTransposeProduct(nto.gradient(cpuDose), expected);
        const double expectedValue = nto.compute(cpuDose);
        ASSERT_GT(expectedValue, 0.0);
        ASSERT_TRUE(accelerated.evaluateObjectives(fixture.weights, {description}, actualValue, actual));
        EXPECT_NEAR(actualValue, expectedValue, 1e-5 * std::max(1.0, expectedValue));
        for (size_t bixel = 0; bixel < expected.size(); ++bixel)
            EXPECT_NEAR(actual[bixel], expected[bixel], 1e-4 * std::max(1.0, std::abs(expected[bixel])));
        ASSERT_TRUE(accelerated.evaluateObjectives(fixture.weights, {description}, actualValue, actual, false));
        EXPECT_TRUE(actual.empty());
        EXPECT_NEAR(actualValue, expectedValue, 1e-5 * std::max(1.0, expectedValue));
    }

    ObjectiveSpec spec;
    spec.structurePattern = "PTV";
    spec.typeIdx = 0;
    spec.doseValue = 60.0;
    spec.weight = 1.0;
    auto objectives = ObjectiveBuilder::buildFromSpecs({spec}, *fixture.patient, fixture.patient->getGrid(), *fixture.grid);
    LBFGSOptimizer cpuOptimizer, gpuOptimizer;
    for (auto* optimizer : {&cpuOptimizer, &gpuOptimizer}) {
        optimizer->setMaxIterations(20);
        optimizer->setMaxFluence(1000.0);
    }
    const auto cpuResult = cpuOptimizer.optimize(reference, objectives.ptrs, {});
    const auto gpuResult = gpuOptimizer.optimize(accelerated, objectives.ptrs, {});
    EXPECT_NEAR(gpuResult.finalObjective, cpuResult.finalObjective,
        1e-3 * std::max(1.0, std::abs(cpuResult.finalObjective)));

    auto milliseconds = [&](const IDoseOperator& doseOperator) {
        const auto start = std::chrono::steady_clock::now();
        for (int repeat = 0; repeat < 5; ++repeat) {
            (void)doseOperator.computeDose(fixture.weights);
            std::vector<double> gradient(fixture.weights.size(), 0.0);
            doseOperator.accumulateTransposeProduct(voxelGradient, gradient);
        }
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() / 5.0;
    };
    std::cout << "Forward+adjoint: CPU " << milliseconds(reference) << " ms, CUDA "
              << milliseconds(accelerated) << " ms (3-beam water cube)\n";
#endif
}

TEST(CudaRayTracerTest, MatchesCpuAndOracleOnNonuniformDensityAndNoncubicGrid) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    // An in-plane anisotropic grid: index 0 and index 1 differ in both count and size, so a tracer
    // that clips or enumerates against the wrong axis cannot agree with the geometry here even
    // while agreeing with the other tracer.
    Grid grid;
    grid.setDimensions(19, 23, 17);
    grid.setSpacing(2.0, 3.0, 4.0);
    grid.setOrigin({-20.0, -30.0, -32.0});
    std::vector<double> density(grid.getNumVoxels());
    for (size_t voxel = 0; voxel < density.size(); ++voxel) density[voxel] = 0.2 + (voxel % 23) * 0.07;
    CudaRayTracer tracer(grid, density.data());
    std::vector<Vec3> targets;
    for (int index = 0; index < 200; ++index)
        targets.push_back({-35.0 + (index % 17) * 4.3, -33.0 + (index % 19) * 3.7, -38.0 + (index % 13) * 5.1});
    for (const Vec3 source : {Vec3{0.0, -1000.0, 0.0}, Vec3{500.0, 700.0, -600.0}, Vec3{0.0, 0.0, 0.0}}) {
        const auto actual = tracer.depths(source, targets);
        for (size_t ray = 0; ray < targets.size(); ++ray) {
            const auto cpu = SiddonRayTracer::traceRadDepth(source, targets[ray], grid, density.data());
            const double expected = oracleMidpointDepth(source, targets[ray], grid, density.data());
            EXPECT_NEAR(actual[ray], cpu.empty() ? 0.0 : cpu.back().second, 1e-7) << "ray " << ray;
            EXPECT_NEAR(actual[ray], expected, 1e-7) << "ray " << ray << " (GPU vs geometry)";
            EXPECT_NEAR(cpu.empty() ? 0.0 : cpu.back().second, expected, 1e-7)
                << "ray " << ray << " (CPU vs geometry)";
        }
    }
#endif
}

TEST(CudaRayTracerTest, LongRaysAndDegenerateDirectionsStayAccurateAndDeterministic) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    // The DDA walk advances each axis crossing additively (next += spacing / |direction|) instead of
    // recomputing (plane - source) / direction per step, which costs three double divisions per step.
    // The recurrence accumulates rounding the division form does not, so it needs a ray set long
    // enough to expose drift: the traversing rays below walk 131-770 DDA steps (measured with an
    // instrumented kernel), the clinical regime (a Burdenko arc crosses a 512x512x198 CT grid,
    // whose step cap is 1230). Degenerate directions are re-checked here because the increment is
    // spacing / |direction| and the exhausted axes retire to +inf: an axis-parallel, a zero-extent
    // and a grazing ray must all still terminate and match the CPU Siddon reference.
    //
    // 20 of the 33 source x target pairs traverse the grid; the other 13 miss it or are degenerate
    // and are asserted to return exactly 0.0. The population floor below keeps the test honest: if
    // a refactor silently converts traversing rays into misses, the pairs would still "agree" at
    // 0-vs-0 and only the floor would catch it.
    Grid grid;
    grid.setDimensions(256, 256, 256);
    grid.setSpacing(0.5, 0.5, 0.5);
    grid.setOrigin({-63.75, -63.5, -64.25});   // deliberately non-symmetric per axis
    std::vector<double> density(grid.getNumVoxels());
    for (size_t voxel = 0; voxel < density.size(); ++voxel)
        density[voxel] = 0.15 + static_cast<double>((voxel * 7 + voxel / 13) % 29) * 0.03;
    CudaRayTracer tracer(grid, density.data());

    const double far = 400.0;
    std::vector<Vec3> targets{
        {0.0, 0.0, 0.0},                       // through the centre
        {far, far, far},                       // full diagonal, longest walk
        {-far, far * 0.5, -far * 0.25},
        {0.0, 0.0, far},                       // exactly parallel to the z axis
        {0.0, far, 0.0},                       // exactly parallel to the y axis
        {far, 0.0, 0.0},                       // exactly parallel to the x axis
        {0.0, 0.0, 0.0},                       // duplicate of the first ray
        {1e-13, 1e-13, 1e-13},                 // degenerate: source == target
        {0.0, 0.0, 1e6},                       // misses the grid entirely
        {63.75, 64.0, 63.25},                  // the last voxel centre, grazed corner to corner
        {60.0, 62.0, 61.5},                    // near-parallel to the diagonal: the longest walk
    };
    int traversing = 0;
    for (const Vec3 source : {Vec3{0.0, -far, 0.0}, Vec3{-far, -far, -far}, Vec3{0.0, 0.0, 0.0}}) {
        const auto actual = tracer.depths(source, targets);
        ASSERT_EQ(actual.size(), targets.size());
        for (size_t ray = 0; ray < targets.size(); ++ray) {
            ASSERT_TRUE(std::isfinite(actual[ray])) << "ray " << ray << " is not finite";
            EXPECT_GE(actual[ray], 0.0) << "ray " << ray;
            const auto cpu = SiddonRayTracer::traceRadDepth(source, targets[ray], grid, density.data());
            if (cpu.empty()) {
                // A miss must stay a miss: 0.0 from the kernel, not a small wrong number.
                EXPECT_EQ(0.0, actual[ray]) << "ray " << ray << " misses the grid";
                continue;
            }
            ++traversing;
            // Non-vacuous: a traversing ray that regressed to 0.0 would match "0 vs 0" below.
            EXPECT_GT(actual[ray], 0.0) << "ray " << ray << " traverses the grid";
            // Same 1e-7 the existing CPU-agreement test uses: the measured incremental-vs-division
            // deviation on a clinical arc is 5.6e-10 relative (4.6e-10 absolute), so the recurrence
            // does not need a looser bound than the division form ever did.
            EXPECT_NEAR(actual[ray], cpu.back().second, 1e-7) << "ray " << ray;
        }
        // The recurrence must be reproducible bit for bit, not merely accurate.
        const auto repeat = tracer.depths(source, targets);
        EXPECT_EQ(0, std::memcmp(actual.data(), repeat.data(), actual.size() * sizeof(double)));
    }
    // Measured population: 20 of the 33 pairs traverse. A future change to the grid, the targets or
    // the kernel that shrinks this would quietly turn scored assertions into 0-vs-0 comparisons.
    EXPECT_EQ(20, traversing);
#endif
}

TEST(CudaRayTracerTest, CrossingsTiedWithTheEntryAndExitPlanesKeepEverySlab) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    // The DDA selects the next crossing with strict '<' against alphaMin/alphaMax, so a voxel-plane
    // crossing exactly tied with a boundary keeps `selected` on the axis: the axis consumes that
    // alpha, `previous` already holds it, and the boundary flag is consumed at the same alpha on the
    // following step. If the tie went the other way (or the boundary consumed the alpha without
    // advancing its axis), a slab would be lost or duplicated. A source placed exactly on a grid
    // face plane makes the first crossing of that axis equal to alphaMin (or alphaMax) exactly,
    // which is the only way to reach the tie; these rays pin it against the Siddon reference.
    Grid grid;
    grid.setDimensions(256, 256, 256);
    grid.setSpacing(0.5, 0.5, 0.5);
    grid.setOrigin({-63.75, -63.5, -64.25});   // faces: x [-64, 64], y [-63.75, 64.25], z [-64.5, 63.75]
    std::vector<double> density(grid.getNumVoxels());
    for (size_t voxel = 0; voxel < density.size(); ++voxel)
        density[voxel] = 0.15 + static_cast<double>((voxel * 7 + voxel / 13) % 29) * 0.03;
    CudaRayTracer tracer(grid, density.data());

    struct Case { Vec3 source, target; };
    // Each source sits exactly on a face plane, so that axis's first crossing equals alphaMin (or
    // alphaMax for the negative-direction cases) to the last bit. The last two pairs also tie on a
    // second axis, and the corner case ties on all three at once.
    const std::vector<Case> cases{
        {{-63.75, -63.75, -63.75}, {60.0, 60.0, 60.0}},      // y-entry face, all three axes advance
        {{-64.0, 0.0, 0.0}, {60.0, 62.0, 61.5}},             // x-entry face
        {{0.0, -63.75, 0.0}, {40.0, 60.0, -30.0}},           // y-entry face, off-centre
        {{-63.75, -63.75, -63.75}, {-63.25, 64.25, 63.75}},  // y-entry face, exits the y-max face
        {{0.0, -63.75, -64.5}, {0.0, 64.25, 63.75}},         // y and z faces, axis-parallel x
        {{-64.0, -63.75, -64.5}, {64.0, 64.25, 63.75}},      // corner: ties on all three axes
        {{10.0, 64.25, 5.0}, {-30.0, -63.75, -20.0}},        // y-exit face, negative direction
        {{64.0, 10.0, 5.0}, {-64.0, -30.0, -20.0}},          // x-exit face, negative direction
    };
    std::vector<Vec3> targets;
    targets.reserve(cases.size());
    for (const auto& c : cases) targets.push_back(c.target);

    double worst = 0.0;
    int scored = 0;    for (size_t ray = 0; ray < cases.size(); ++ray) {
        const auto actual = tracer.depths(cases[ray].source, {cases[ray].target});
        ASSERT_EQ(1u, actual.size());
        const auto cpu = SiddonRayTracer::traceRadDepth(cases[ray].source, cases[ray].target, grid,
            density.data());
        ASSERT_FALSE(cpu.empty()) << "case " << ray << " must traverse the grid to score the tie";
        EXPECT_GT(actual[0], 0.0) << "case " << ray;
        ++scored;
        // A boundary event that consumes its alpha without advancing, or a slab lost to a wrong tie,
        // is a gross error here: the mutation that keeps `next = alphaMin` but drops `selected = 3`
        // returns 0.0 for every case below. 1e-7 is the bound the long-ray test uses.
        EXPECT_NEAR(actual[0], cpu.back().second, 1e-7) << "case " << ray;
        worst = std::max(worst, std::fabs(actual[0] - cpu.back().second));
    }
    EXPECT_EQ(static_cast<int>(cases.size()), scored);
    EXPECT_LT(worst, 1e-11) << "worst tie-case deviation " << worst;
#endif
}

TEST(CudaRayTracerTest, ConcurrentDepthCallsAreBitwiseIdenticalToSequential) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    // The persistent per-thread buffers and streams of CudaRayTracer must give exactly the same
    // bits as the sequential path, including while several threads trace at once and grow their
    // slot capacities (buildFluenceModel's parallel prepare does precisely this).
    Grid grid;
    grid.setDimensions(32, 32, 24);
    grid.setSpacing(3.0, 3.0, 3.0);
    grid.setOrigin({-48.0, -48.0, -36.0});
    std::vector<double> density(grid.getNumVoxels());
    for (size_t voxel = 0; voxel < density.size(); ++voxel) density[voxel] = 0.1 + (voxel % 17) * 0.05;
    CudaRayTracer tracer(grid, density.data());
    auto makeTargets = [](int seed, size_t count) {
        std::vector<Vec3> targets(count);
        for (size_t index = 0; index < count; ++index) {
            const double value = static_cast<double>((index * 2654435761u + seed * 40503u) % 997u);
            targets[index] = {-45.0 + value * 0.09, -45.0 + std::fmod(value, 61.0) * 1.5,
                -33.0 + std::fmod(value, 37.0) * 1.9};
        }
        return targets;
    };
    // Sizes chosen to cross the 1024-entry initial capacity and a doubling boundary.
    const std::vector<size_t> sizes{64, 2000, 512, 4096};
    std::vector<std::vector<double>> reference;
    for (size_t round = 0; round < sizes.size(); ++round)
        reference.push_back(tracer.depths({0.0, -500.0, 100.0}, makeTargets(static_cast<int>(round), sizes[round])));
    const size_t expectedCapacity = tracer.capacityBytes();
    EXPECT_GT(expectedCapacity, 0u);

    constexpr int threads = 8;
    std::vector<std::thread> workers;
    std::vector<std::vector<std::vector<double>>> outputs(threads);
    for (int worker = 0; worker < threads; ++worker)
        workers.emplace_back([&, worker] {
            for (int pass = 0; pass < 3; ++pass)
                for (size_t round = 0; round < sizes.size(); ++round)
                    outputs[worker].push_back(
                        tracer.depths({0.0, -500.0, 100.0}, makeTargets(static_cast<int>(round), sizes[round])));
        });
    for (auto& worker : workers) worker.join();
    for (int worker = 0; worker < threads; ++worker) {
        ASSERT_EQ(outputs[worker].size(), reference.size() * 3);
        for (size_t index = 0; index < outputs[worker].size(); ++index) {
            const auto& expected = reference[index % reference.size()];
            ASSERT_EQ(outputs[worker][index].size(), expected.size());
            // Bitwise: the threads share nothing but the read-only grid and density.
            EXPECT_EQ(0, std::memcmp(outputs[worker][index].data(), expected.data(),
                expected.size() * sizeof(double)))
                << "worker " << worker << " entry " << index;
        }
    }
    // Grow-only: after the workers settle, repeating the largest call must not allocate again.
    const size_t capacityAfterWorkers = tracer.capacityBytes();
    EXPECT_GT(capacityAfterWorkers, expectedCapacity);
    tracer.depths({0.0, -500.0, 100.0}, makeTargets(3, sizes[3]));
    EXPECT_EQ(tracer.capacityBytes(), capacityAfterWorkers);
#endif
}

TEST(CudaDirectDoseTest, DirectDepositionIsDeterministicOnCuda) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    ModelFixture fixture;
    // calculateDoseDirect is CUDA-only now (it forces GPU depth tracing internally), so the old
    // CPU Siddon reference is gone; the repeat run pins the bitwise-stable reduction instead.
    const auto begin = std::chrono::steady_clock::now();
    const auto first = fixture.engine.calculateDoseDirect(*fixture.built.plan, *fixture.built.stf,
        *fixture.patient, *fixture.grid, fixture.weights);
    const auto middle = std::chrono::steady_clock::now();
    auto options = fixture.engine.getOptions();
    options.gpuRayTracing = true;
    options.requireGpuRayTracing = true;
    fixture.engine.setOptions(options);
    const auto gpu = fixture.engine.calculateDoseDirect(*fixture.built.plan, *fixture.built.stf,
        *fixture.patient, *fixture.grid, fixture.weights);
    const auto end = std::chrono::steady_clock::now();
    ASSERT_EQ(first.size(), gpu.size());
    const double tolerance = 1e-7 * std::max(1.0, first.getMax());
    for (size_t voxel = 0; voxel < first.size(); ++voxel)
        EXPECT_NEAR(gpu.data()[voxel], first.data()[voxel], tolerance);
    std::cout << "Direct dose CUDA run1 " << std::chrono::duration<double>(middle - begin).count()
              << " s, run2 " << std::chrono::duration<double>(end - middle).count() << " s\n";
#endif
}

// A domain-covered model reports hasAllRows() and its gather reproduces the direct dose of the
// same weights; the residual is the fluence pixel discretisation.
TEST(FluenceDoseModelTest, DomainCoveredModelReplacesTheDirectDose) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
    ModelFixture f;
    // Masked (optimize-loop style) selection: structures plus a coarse body lattice, external-only voxels skipped.
    DoseCalcOptions o;
    o.divergentBixels = true;
    PencilBeamEngine engine;
    engine.setOptions(o);

    const auto masked = engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid);
    EXPECT_FALSE(masked.hasAllRows());
    EXPECT_FALSE(masked.coversDoseDomain());
    FluenceDoseOperator maskedOp(std::make_shared<FluenceDoseModel>(masked),
                                 std::make_shared<Stf>(*f.built.stf));
    EXPECT_FALSE(maskedOp.hasAllRows());

    FluenceModelOptions fo;
    fo.coverFullDomain = true;
    auto model = std::make_shared<FluenceDoseModel>(
        engine.buildFluenceModel(*f.built.plan, *f.built.stf, *f.patient, *f.grid, fo));
    EXPECT_TRUE(model->coversDoseDomain());
    EXPECT_TRUE(model->hasAllRows());
    FluenceDoseOperator op(model, std::make_shared<Stf>(*f.built.stf));
    EXPECT_TRUE(op.hasAllRows());

    const auto direct = f.engine.calculateDoseDirect(*f.built.plan, *f.built.stf, *f.patient, *f.grid, f.weights);
    const auto dose = op.computeDose(f.weights);
    ASSERT_EQ(dose.size(), direct.size());
    const double peak = direct.getMax();
    ASSERT_GT(peak, 0.0);
    double maxErr = 0.0;
    for (size_t v = 0; v < dose.size(); ++v)
        maxErr = std::max(maxErr, std::abs(dose[v] - direct.data()[v]));
    std::cout << "  domain-covered gather vs direct: max deviation " << 100.0 * maxErr / peak
              << " % of peak\n";
    EXPECT_LT(maxErr / peak, 0.05);
}

// Patient-case validation of the final-dose gather: the domain-covered model's dose after
// OptimizationPipeline must agree with the direct ray re-trace of the same weights on the
// 4-field JOHN_DOE IMRT case. Measured on CUDA: 100 % pass at 3 %/2 mm and 99.98 % at 1 %/1 mm
// (max gamma ~1.4, max deviation 2.22 % of peak); the gate here is the 3 %/2 mm criterion.
TEST(FluenceDosePatientValidation, GatherFinalDoseMatchesDirectOnJohnDoe) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the direct dose and matrix-free model require CUDA)";
#endif
#ifdef OPTIRAD_HAS_DCMTK
    const std::filesystem::path dir = std::filesystem::path(OPTIRAD_DATA_DIR) / "dicom" / "JOHN_DOE";
    if (!std::filesystem::exists(dir)) GTEST_SKIP() << "JOHN_DOE test data not available";

    DicomImporter importer;
    std::shared_ptr<PatientData> patient(importer.importAll(dir.string()));
    ASSERT_NE(patient, nullptr);

    PlanConfig pc;
    pc.machineName = "Generic";
    pc.deliveryMode = DeliveryMode::SMLC;
    pc.bixelWidth = 7.0;
    pc.gantryStart = 0.0;
    pc.gantryStep = 90.0;
    pc.gantryStop = 360.0;
    auto built = PlanBuilder::build(pc, patient);

    DoseCalcPipelineOptions dco;
    dco.resolution = {2.5, 2.5, 2.5};
    auto doseRes = DoseCalculationPipeline::run(*built.plan, *built.stf, *patient, dco);
    const Grid& grid = *doseRes.doseGrid;

    // A few iterations are enough: the comparison is gather vs direct on the same weights,
    // not an optimization quality check.
    OptimizationConfig config;
    config.maxIterations = 50;
    config.targetDose = 60.0;
    config.finalDose.pixelMm = dco.fluencePixelMm;
    config.finalDose.backend = dco.computeBackend;
    const auto opt = OptimizationPipeline::run(*doseRes.doseOp, config,
        ObjectiveProtocol::lungIMRT(60.0), *patient, grid, built.stf.get(), built.plan.get());
    ASSERT_NE(opt.doseResult, nullptr);

    // Reference: the direct re-trace of the same weights (the pre-gather final dose).
    PencilBeamEngine engine;
    engine.setOptions(doseRes.doseOp->engineOptions());
    const DoseMatrix direct =
        engine.calculateDoseDirect(*built.plan, *built.stf, *patient, grid, opt.weights);

    GammaOptions go;
    go.doseDifferencePercent = 3.0;
    go.distanceToAgreementMm = 2.0;
    go.globalNormalization = true;
    go.lowDoseCutoffPercent = 10.0;
    const auto gamma = GammaAnalysis::compute(direct, *opt.doseResult, go);

    double maxAbs = 0.0;
    const double peak = direct.getMax();
    ASSERT_GT(peak, 0.0);
    for (size_t v = 0; v < grid.getNumVoxels(); ++v)
        maxAbs = std::max(maxAbs, std::abs(opt.doseResult->data()[v] - direct.data()[v]));
    std::cout << "  JOHN_DOE gather vs direct: pass rate " << gamma.passRate
              << " % at 3 %/2 mm, max gamma " << gamma.maxGamma << ", max deviation "
              << 100.0 * maxAbs / peak << " % of peak\n";
    EXPECT_GE(gamma.passRate, 99.9);
    EXPECT_LT(maxAbs, 0.05 * peak);
#else
    GTEST_SKIP() << "DICOM import requires DCMTK";
#endif
}

} // namespace optirad::tests
