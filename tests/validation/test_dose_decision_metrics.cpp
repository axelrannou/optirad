#include <gtest/gtest.h>
#include "validation/DoseDecisionMetrics.hpp"
#include "validation/WaterPhantom.hpp"
#include "core/workflow/PlanAnalysis.hpp"

#include <cmath>

namespace optirad::tests {

namespace {

/// Smooth blob on a 2 mm grid, peak 60 Gy at the centre: enough structure for DVH endpoints and
/// hand-comparable to a shifted/scaled copy. Same construction pattern as test_gamma_analysis.cpp.
DoseMatrix makeBlob(size_t n, double spacing, double peakGy) {
    Grid g;
    g.setDimensions(n, n, n);
    g.setSpacing(spacing, spacing, spacing);
    // Centre the grid on the patient origin so the dose peak coincides with the centred target.
    g.setOrigin(Vec3{-0.5 * (n - 1) * spacing, -0.5 * (n - 1) * spacing, -0.5 * (n - 1) * spacing});
    DoseMatrix d;
    d.setGrid(g);
    d.allocate();
    const double c = 0.5 * (n - 1) * spacing;
    for (size_t k = 0; k < n; ++k)
        for (size_t j = 0; j < n; ++j)
            for (size_t i = 0; i < n; ++i) {
                const double x = i * spacing - c, y = j * spacing - c, z = k * spacing - c;
                d.at(i, j, k) = peakGy * std::exp(-(x * x + y * y + z * z) / (2.0 * 18.0 * 18.0));
            }
    return d;
}

/// Dose everywhere equal to `value` (a plateau: every Dx endpoint equals it exactly).
DoseMatrix makeUniform(size_t n, double spacing, double value) {
    Grid g;
    g.setDimensions(n, n, n);
    g.setSpacing(spacing, spacing, spacing);
    // Centre on the patient origin (see makeBlob) so the target is fully covered.
    g.setOrigin(Vec3{-0.5 * (n - 1) * spacing, -0.5 * (n - 1) * spacing, -0.5 * (n - 1) * spacing});
    DoseMatrix d;
    d.setGrid(g);
    d.allocate();
    for (size_t i = 0; i < d.size(); ++i) d.data()[i] = value;
    return d;
}

DoseMatrix scaledBy(const DoseMatrix& src, double factor) {
    DoseMatrix out;
    out.setGrid(src.getGrid());
    out.allocate();
    for (size_t i = 0; i < out.size(); ++i) out.data()[i] = src.data()[i] * factor;
    return out;
}

DoseMatrix offsetBy(const DoseMatrix& src, double offset) {
    DoseMatrix out;
    out.setGrid(src.getGrid());
    out.allocate();
    for (size_t i = 0; i < out.size(); ++i) out.data()[i] = src.data()[i] + offset;
    return out;
}

} // namespace

// A dose grid compared against itself must be exactly identical for every endpoint. This is the
// sanity floor for the whole metric: any non-zero delta here means the two computeStats passes are
// not sampling the same voxels.
TEST(DoseDecisionMetricsTest, IdenticalDosesGiveExactlyZeroDeltas) {
    const double res = 2.0;
    const size_t n = 41;
    const auto dose = makeBlob(n, res, 60.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto rep = computeDvhDeltas(dose, dose, *patient, dose.getGrid(), 60.0);
    ASSERT_GE(rep.structures.size(), 2u);
    for (const auto& s : rep.structures) {
        for (const auto& e : s.endpoints) {
            EXPECT_DOUBLE_EQ(e.absolute, 0.0) << s.name << " " << e.label;
            EXPECT_DOUBLE_EQ(e.relative, 0.0) << s.name << " " << e.label;
        }
        for (const auto& e : s.indices) EXPECT_DOUBLE_EQ(e.absolute, 0.0) << s.name << " " << e.label;
    }
    EXPECT_DOUBLE_EQ(rep.maxAbsRelativeDoseDeltaPercent, 0.0);
    EXPECT_DOUBLE_EQ(rep.maxAbsVolumeDeltaPercent, 0.0);
}

// A uniform +3 Gy offset must move every dose endpoint by exactly +3 Gy: Dx and min/max/mean are
// pure order statistics of the sampled doses, so the delta is exact, not approximate.
TEST(DoseDecisionMetricsTest, GlobalOffsetShiftsDoseEndpointsExactly) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeBlob(n, res, 60.0);
    const auto eval = offsetBy(ref, 3.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto rep = computeDvhDeltas(ref, eval, *patient, ref.getGrid(), 60.0);
    ASSERT_GE(rep.structures.size(), 2u);
    for (const auto& s : rep.structures) {
        for (const auto& e : s.endpoints) {
            if (e.label == "min" || e.label == "max" || e.label == "mean" ||
                e.label == "D2" || e.label == "D5" || e.label == "D50" ||
                e.label == "D95" || e.label == "D98") {
                EXPECT_NEAR(e.absolute, 3.0, 1e-9) << s.name << " " << e.label;
            }
        }
    }
    // Volume endpoints must not decrease under a positive offset.
    for (const auto& s : rep.structures) {
        for (const auto& e : s.endpoints) {
            if (e.label[0] == 'V') { EXPECT_GE(e.absolute, 0.0) << s.name << " " << e.label; }
        }
    }
}

// A 2 % global scaling must give a 2 % relative delta on every dose endpoint, by construction.
TEST(DoseDecisionMetricsTest, GlobalScalingGivesKnownRelativeDelta) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeBlob(n, res, 60.0);
    const auto eval = scaledBy(ref, 1.02);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto rep = computeDvhDeltas(ref, eval, *patient, ref.getGrid(), 60.0);
    ASSERT_GE(rep.structures.size(), 2u);
    for (const auto& s : rep.structures)
        for (const auto& e : s.endpoints) {
            if (e.reference <= 0.0) continue;
            if (e.label[0] == 'V') continue;  // thresholds are absolute Gy, so V does not scale
            EXPECT_NEAR(e.relative, 2.0, 1e-9) << s.name << " " << e.label;
        }
    EXPECT_NEAR(rep.maxAbsRelativeDoseDeltaPercent, 2.0, 1e-9);
}

// CI/HI are only defined for targets (PlanAnalysis fills them for TARGET/PTV/CTV/GTV only).
TEST(DoseDecisionMetricsTest, QualityIndicesOnlyAppearForTargets) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeBlob(n, res, 60.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto rep = computeDvhDeltas(ref, ref, *patient, ref.getGrid(), 60.0);
    bool sawTarget = false;
    for (const auto& s : rep.structures) {
        const bool target = s.name.find("PTV") != std::string::npos;
        if (target) { sawTarget = true; EXPECT_EQ(s.indices.size(), 2u); }
        else        { EXPECT_TRUE(s.indices.empty()) << s.name; }
    }
    EXPECT_TRUE(sawTarget);
}

// On a plateau dose every Dx endpoint equals the plateau value, and a uniform offset moves it by
// exactly that offset, so the sensitivity must return the offset itself. Hand-checkable.
TEST(DoseDecisionMetricsTest, PlateauSensitivityIsTheOffsetItself) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeUniform(n, res, 50.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto rep = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(), {"D95", "mean"}, 1.0);
    ASSERT_EQ(rep.sensitivities.size(), 4u);  // 2 structures x 2 endpoints
    for (const auto& s : rep.sensitivities) {
        EXPECT_TRUE(s.monotoneIncreasing) << s.structure << " " << s.endpoint;
        EXPECT_NEAR(s.requiredDoseOffsetGy, 1.0, 1e-6) << s.structure << " " << s.endpoint;
        EXPECT_NEAR(s.slopePerGy, 1.0, 1e-9) << s.structure << " " << s.endpoint;
    }
}

// D95 on a Gaussian blob rises with dose but saturates; a target beyond the reachable range must
// report NaN rather than a fabricated number.
TEST(DoseDecisionMetricsTest, UnreachableTargetReportsNaN) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeBlob(n, res, 60.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    // V20 is monotonically INCREASING in a uniform dose offset (more dose crosses the 20 Gy
    // threshold as the grid rises), so a target delta of -1e6 % is outside any reachable range and
    // must come back NaN rather than as a fabricated offset.
    const auto rep = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(), {"V20"}, -1e6);
    ASSERT_EQ(rep.sensitivities.size(), 2u);
    for (const auto& s : rep.sensitivities)
        EXPECT_TRUE(std::isnan(s.requiredDoseOffsetGy)) << s.structure << " " << s.endpoint;
}

// The metric is a pure function of its inputs: two runs must agree bit for bit.
TEST(DoseDecisionMetricsTest, ResultsAreBitReproducible) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeBlob(n, res, 60.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto a = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(), {"D95", "V40"}, 2.0,
                                               lkbNtcp(45.0, 20.0), 0.05, 60.0);
    const auto b = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(), {"D95", "V40"}, 2.0,
                                               lkbNtcp(45.0, 20.0), 0.05, 60.0);
    ASSERT_EQ(a.sensitivities.size(), b.sensitivities.size());
    for (size_t i = 0; i < a.sensitivities.size(); ++i) {
        EXPECT_EQ(std::isnan(a.sensitivities[i].requiredDoseOffsetGy),
                  std::isnan(b.sensitivities[i].requiredDoseOffsetGy));
        if (!std::isnan(a.sensitivities[i].requiredDoseOffsetGy)) {
            EXPECT_EQ(a.sensitivities[i].requiredDoseOffsetGy, b.sensitivities[i].requiredDoseOffsetGy);
        }
    }
    ASSERT_EQ(a.decisionFlipOffsets.size(), b.decisionFlipOffsets.size());
    for (size_t i = 0; i < a.decisionFlipOffsets.size(); ++i) {
        EXPECT_EQ(a.decisionFlipOffsets[i].structure, b.decisionFlipOffsets[i].structure);
        EXPECT_EQ(a.decisionFlipOffsets[i].offsetGy, b.decisionFlipOffsets[i].offsetGy);
    }
}

// Response-model shapes. These assert only monotonicity and the analytic fixed points, because the
// parameters are illustrative: nothing here is a clinical probability.
TEST(DoseDecisionMetricsTest, ResponseModelsHaveTheirAnalyticFixedPoints) {
    const auto tcp = poissonTcp(10.0, 0.2);
    EXPECT_GT(tcp(80.0), tcp(60.0));          // TCP rises with dose
    EXPECT_LT(tcp(80.0), 1.0);
    EXPECT_DOUBLE_EQ(tcp(0.0), std::exp(-10.0));

    const auto ntcp = lkbNtcp(45.0, 20.0);
    EXPECT_GT(ntcp(60.0), ntcp(30.0));        // NTCP rises with dose
    EXPECT_NEAR(ntcp(45.0), 0.5, 1e-12);      // probit crosses 50 % at d50
    EXPECT_LT(ntcp(0.0), 1e-6);                // far below d50 the probit is essentially zero
    EXPECT_GT(ntcp(90.0), 0.99);               // far above d50 it saturates towards one
}

// With a response function supplied, the flip offset must be the dose increase that moves the
// response of the mean dose by the threshold. Checked directly against the function itself.
TEST(DoseDecisionMetricsTest, DecisionFlipOffsetMatchesTheResponseFunction) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeUniform(n, res, 50.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto ntcp = lkbNtcp(45.0, 20.0);
    const double threshold = 0.05;
    const auto rep = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(), {"mean"}, 1.0,
                                                 ntcp, threshold, 60.0);
    ASSERT_EQ(rep.decisionFlipOffsets.size(), 2u);
    for (const auto& flip : rep.decisionFlipOffsets) {
        EXPECT_FALSE(flip.structure.empty()) << "flip offsets must be labelled by structure";
        ASSERT_FALSE(std::isnan(flip.offsetGy));
        EXPECT_GT(flip.offsetGy, 0.0);
        // Plateau dose of 50 Gy: mean = 50, so response(50 + offset) - response(50) == threshold.
        EXPECT_NEAR(ntcp(50.0 + flip.offsetGy) - ntcp(50.0), threshold, 1e-6);
    }
}

// The offset evaluations are memoised by offset value so one computeStats pass serves every
// structure and endpoint. That caching must not change any answer: an endpoint probed alone must
// return EXACTLY the bits it returns when probed alongside others (a cache keyed wrongly, or state
// bleeding between endpoints, would perturb at least one of them), and the cached value must agree
// with a freshly computed stats pass at the same offset.
TEST(DoseDecisionMetricsTest, MemoisedOffsetsMatchFreshComputation) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeBlob(n, res, 60.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);
    const double targetDelta = 2.0;

    const auto solo = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(), {"D95"}, targetDelta);
    const auto many = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(),
                                                 {"D95", "V40", "mean", "D50"}, targetDelta);
    ASSERT_EQ(solo.sensitivities.size(), 2u);
    ASSERT_EQ(many.sensitivities.size(), 8u);

    for (size_t i = 0; i < solo.sensitivities.size(); ++i) {
        const auto& s = solo.sensitivities[i];
        const auto* m = [&] {
            for (const auto& c : many.sensitivities)
                if (c.structure == s.structure && c.endpoint == s.endpoint) return &c;
            return static_cast<const EndpointSensitivity*>(nullptr);
        }();
        ASSERT_NE(m, nullptr) << s.structure;
        // Bit-identical, not merely close: the same offsets must be visited in the same order.
        EXPECT_EQ(s.slopePerGy, m->slopePerGy) << s.structure;
        EXPECT_EQ(s.monotoneIncreasing, m->monotoneIncreasing) << s.structure;
        if (std::isnan(s.requiredDoseOffsetGy)) {
            EXPECT_TRUE(std::isnan(m->requiredDoseOffsetGy)) << s.structure;
            continue;
        }
        EXPECT_EQ(s.requiredDoseOffsetGy, m->requiredDoseOffsetGy) << s.structure;

        // Cross-check the cached answer against an independent fresh pass at that offset. The
        // bisection resolves the bracket in 30 halvings, so the achieved delta is within ~1e-8 Gy
        // of the target rather than exactly on it.
        auto endpointFresh = [&](const DoseMatrix& d) {
            for (const auto& st : PlanAnalysis::computeStats(d, *patient, ref.getGrid(), 60.0))
                if (st.name == s.structure) {
                    double v = 0.0;
                    return readEndpoint(st, "D95", v) ? v : std::numeric_limits<double>::quiet_NaN();
                }
            return std::numeric_limits<double>::quiet_NaN();
        };
        const double fresh = endpointFresh(offsetBy(ref, s.requiredDoseOffsetGy));
        const double base = endpointFresh(ref);
        EXPECT_NEAR(fresh - base, targetDelta, 1e-6) << s.structure;
    }
}

// --- endpoint label mapping ------------------------------------------------
//
// Every other test in this file is offset- or scale-invariant, or compares a function to itself, so
// none of them can notice if a label is wired to the WRONG field of StructureDoseStats: a silent
// D95 -> d50 swap would leave every one of them green while reporting the wrong endpoint per
// structure, which is the entire purpose of the metric. These two tests pin the mapping itself.
//
// First the pure mapping, with a hand-populated struct whose fields are all distinct sentinels.
TEST(DoseDecisionMetricsTest, EndpointLabelsMapToTheirOwnFields) {
    StructureDoseStats s;
    s.minDose = 1.0;  s.maxDose = 2.0;  s.meanDose = 3.0;
    s.d2 = 4.0;       s.d5 = 5.0;       s.d50 = 6.0;   s.d95 = 7.0;  s.d98 = 8.0;
    s.v20 = 9.0;      s.v40 = 10.0;     s.v50 = 11.0;  s.v60 = 12.0;
    s.conformityIndex = 13.0;           s.homogeneityIndex = 14.0;

    const char* labels[14] = {"min", "max", "mean", "D2", "D5", "D50", "D95",
                              "D98", "V20", "V40", "V50", "V60", "CI", "HI"};
    const double expected[14] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};
    for (int i = 0; i < 14; ++i) {
        double v = 0.0;
        ASSERT_TRUE(readEndpoint(s, labels[i], v)) << labels[i];
        EXPECT_EQ(v, expected[i]) << "label '" << labels[i] << "' reads the wrong field";
    }
    // The sentinels must be mutually distinct, otherwise a swap could pass unnoticed above.
    for (int i = 0; i < 14; ++i)
        for (int j = i + 1; j < 14; ++j) EXPECT_NE(expected[i], expected[j]);
}

// Then the same mapping end-to-end: the values computeDvhDeltas reports must be the fields
// PlanAnalysis actually produced, label by label. This catches the mapping being right in isolation
// but bypassed (or re-labelled) inside the report builder.
TEST(DoseDecisionMetricsTest, DvhDeltaReportCarriesTheRightFieldPerLabel) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeBlob(n, res, 60.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 25.0);

    const auto stats = PlanAnalysis::computeStats(ref, *patient, ref.getGrid(), 60.0);
    ASSERT_FALSE(stats.empty());
    const auto rep = computeDvhDeltas(ref, ref, *patient, ref.getGrid(), 60.0);
    ASSERT_EQ(rep.structures.size(), stats.size());

    for (size_t k = 0; k < stats.size(); ++k) {
        const auto& st = stats[k];
        const auto& sd = rep.structures[k];
        ASSERT_EQ(sd.name, st.name);
        // A Gaussian blob gives most dose endpoints a different value, so a swapped field cannot
        // hide behind a coincidence. Assert that precondition over the non-zero endpoints: several
        // volume endpoints are legitimately 0 together (nothing reaches 60 Gy), and a swap between
        // two fields that happen to share a value is caught by the pure-mapping test above anyway.
        std::vector<double> vals;
        for (const auto& e : sd.endpoints) if (e.reference != 0.0) vals.push_back(e.reference);
        for (const auto& e : sd.indices) if (e.reference != 0.0) vals.push_back(e.reference);
        for (size_t a = 0; a < vals.size(); ++a)
            for (size_t b = a + 1; b < vals.size(); ++b)
                EXPECT_NE(vals[a], vals[b]) << st.name << ": endpoints collide, swap-proof weakened";

        // Each reported reference must equal the corresponding field, exactly.
        const std::pair<const char*, double> expect[] = {
            {"min", st.minDose}, {"max", st.maxDose}, {"mean", st.meanDose},
            {"D2", st.d2}, {"D5", st.d5}, {"D50", st.d50}, {"D95", st.d95}, {"D98", st.d98},
            {"V20", st.v20}, {"V40", st.v40}, {"V50", st.v50}, {"V60", st.v60},
            {"CI", st.conformityIndex}, {"HI", st.homogeneityIndex}};
        for (const auto& e : expect) {
            const auto* d = sd.find(e.first);
            if (d == nullptr) continue;  // CI/HI absent for non-targets, by design
            EXPECT_EQ(d->reference, e.second) << st.name << " " << e.first;
        }
    }
}

/// Linear cone: dose falls off as (1 - r/R), so the volume above a fixed threshold varies as
/// (peak - threshold)^3. Unlike a Gaussian blob, whose Vx staircase is locally uniform over a 1 Gy
/// step, this makes Vx visibly CURVED in a dose offset.
DoseMatrix makeCone(size_t n, double spacing, double peakGy, double radiusMm) {
    Grid g;
    g.setDimensions(n, n, n);
    g.setSpacing(spacing, spacing, spacing);
    // Centre on the patient origin (see makeBlob).
    g.setOrigin(Vec3{-0.5 * (n - 1) * spacing, -0.5 * (n - 1) * spacing, -0.5 * (n - 1) * spacing});
    DoseMatrix d;
    d.setGrid(g);
    d.allocate();
    const double c = 0.5 * (n - 1) * spacing;
    for (size_t k = 0; k < n; ++k)
        for (size_t j = 0; j < n; ++j)
            for (size_t i = 0; i < n; ++i) {
                const double x = i * spacing - c, y = j * spacing - c, z = k * spacing - c;
                const double r = std::sqrt(x * x + y * y + z * z);
                d.at(i, j, k) = peakGy * std::max(0.0, 1.0 - r / radiusMm);
            }
    return d;
}

// The reported slope must be the CENTRAL difference (endpoint(+1) - endpoint(-1)) / 2, not a forward
// difference. This needs an endpoint that is NON-linear in the offset: a Dx endpoint is an order
// statistic, so a uniform offset shifts it by exactly that offset and the two definitions coincide
// by construction. Vx on a linear cone is curved in the offset, so the definitions differ and the
// test can tell them apart.
TEST(DoseDecisionMetricsTest, SlopeIsTheCentralDifference) {
    const double res = 2.0;
    const size_t n = 41;
    const auto ref = makeCone(n, res, 60.0, 35.0);
    auto patient = WaterPhantom::buildCentredPatient(res, 0.5 * n * res, 20.0);

    const auto rep = computeDoseErrorSensitivity(ref, *patient, ref.getGrid(), {"V20"}, 2.0);
    ASSERT_EQ(rep.sensitivities.size(), 2u);
    for (const auto& s : rep.sensitivities) {
        auto v20At = [&](double off) {
            for (const auto& st : PlanAnalysis::computeStats(
                     offsetBy(ref, off), *patient, ref.getGrid(), 60.0))
                if (st.name == s.structure) return st.v20;
            return std::numeric_limits<double>::quiet_NaN();
        };
        const double central = 0.5 * (v20At(1.0) - v20At(-1.0));
        const double forward = v20At(1.0) - v20At(0.0);
        EXPECT_NEAR(s.slopePerGy, central, 1e-12) << s.structure;
        // Only meaningful if the two candidate definitions actually differ here.
        EXPECT_GT(std::abs(central - forward), 1e-6) << s.structure;
    }
}

// Unknown endpoint labels are skipped with a warning, not silently read as zero.
TEST(DoseDecisionMetricsTest, UnknownEndpointIsRejected) {
    double v = 1.0;
    StructureDoseStats s;
    EXPECT_FALSE(readEndpoint(s, "D42", v));
    EXPECT_DOUBLE_EQ(v, 1.0);
    EXPECT_TRUE(readEndpoint(s, "D95", v));
    EXPECT_DOUBLE_EQ(v, 0.0);
}

} // namespace optirad::tests
