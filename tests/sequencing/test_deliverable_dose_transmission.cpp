#include <gtest/gtest.h>
#include "sequencing/DeliverableDoseCalculator.hpp"
#include "sequencing/LeafSequencer.hpp"
#include "sequencing/ApertureFluence.hpp"
#include "core/Beam.hpp"
#include "core/FluenceMap.hpp"
#include "core/PatientData.hpp"
#include "core/Plan.hpp"
#include "core/Stf.hpp"
#include "core/Machine.hpp"
#include "core/workflow/LeafSequencingPipeline.hpp"
#include "geometry/Grid.hpp"

#include "../DenseDoseOperator.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace optirad;

// ─────────────────────── Helpers ───────────────────────
//
// DeliverableDoseCalculator reconstructs w_del = D0 / numLevels * calFac from the quantized fluence of a
// leaf sequence, so a sequence result can be built by hand: no sequencer needed. The dose operator is the
// shared test-local dense fake, set to the identity (dose[v] = weight[v]) so the weights are readable from
// the returned dose.
//
// The transmission model is w_eff = T * MU_beam + (1 - T) * w_del, with MU_beam the sum of the beam's
// segment weights (the fluence incident on the MLC at every bixel).

namespace {

constexpr double kBw = 10.0;      // bixel width (mm)
constexpr int kCols = 3;          // BEV x
constexpr int kRows = 2;          // BEV z
constexpr int kNumLevels = 5;
constexpr double kCalFac = 100.0;
constexpr double kSegMU = 50.0;   // one segment's MU; two segments -> MU_beam = 100

/// `cols` x `rows` bixel grid of width `bw`, centred on the BEV origin; ray order row-major (r * cols + c),
/// which is the indexing DeliverableDoseCalculator assumes for quantizedFluence.
Beam makeBeam(int cols, int rows, double bw)
{
    Beam beam;
    beam.setBixelWidth(bw);
    for (int r = 0; r < rows; ++r)
        for (int c = 0; c < cols; ++c) {
            Ray ray;
            ray.setRayPosBev(Vec3{(c - (cols - 1) / 2.0) * bw, 0.0, (r - (rows - 1) / 2.0) * bw});
            beam.addRay(ray);
        }
    return beam;
}

Grid makeGrid(size_t numVoxels)
{
    Grid grid;
    grid.setDimensions(numVoxels, 1, 1);
    grid.setSpacing(2.0, 2.0, 2.0);
    grid.setOrigin(Vec3{0.0, 0.0, 0.0});
    return grid;
}

/// Identity dose operator over the single beam's bixels.
DenseDoseOperator makeIdentityOperator(size_t numBixels)
{
    DenseDoseOperator op(numBixels, numBixels);
    for (size_t b = 0; b < numBixels; ++b) op.setValue(b, b, 1.0);
    return op;
}

/// One beam, one sequence result: the given quantized levels plus `numSegments` segments of `kSegMU` each,
/// so the beam's incident fluence is MU_beam = numSegments * kSegMU.
struct Fixture {
    Stf stf;
    std::vector<LeafSequenceResult> sequences;
    DenseDoseOperator op;
    Grid grid;
    MachineGeometry mlc;
    double muBeam = 0.0;

    Fixture(const std::vector<int>& levels, int numSegments = 2)
        : op(makeIdentityOperator(static_cast<size_t>(kCols * kRows))), grid(makeGrid(kCols * kRows)) {
        stf.addBeam(makeBeam(kCols, kRows, kBw));
        LeafSequenceResult seq;
        seq.beamIndex = 0;
        seq.quantizedFluence = levels;
        seq.calFac = kCalFac;
        seq.numLevels = kNumLevels;
        for (int s = 0; s < numSegments; ++s) {
            Aperture ap;
            ap.weight = kSegMU;
            ap.segmentIndex = s;
            seq.segments.push_back(ap);
        }
        seq.totalMU = numSegments * kSegMU;
        muBeam = seq.totalMU;
        sequences.push_back(std::move(seq));
    }
};

/// Plain (pre-transmission) weight of a quantized level.
double plainWeight(int level) { return static_cast<double>(level) / kNumLevels * kCalFac; }

} // namespace

// ═══════════════════════════════════════════════════════════════
//  Transmission model: w_eff = T * MU_beam + (1 - T) * w_del
// ═══════════════════════════════════════════════════════════════

// (a) T = 0 reproduces the plain quantized weights bitwise, and so does the defaulted argument.
TEST(DeliverableDoseTransmission, ZeroTransmissionIsBitwisePlainWeights)
{
    const std::vector<int> levels = {0, 3, 5, 2, 4, 1};
    Fixture f(levels);

    const auto zero = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, 0.0);
    const auto defaulted = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid);

    ASSERT_EQ(zero.deliverableWeights.size(), levels.size());
    for (size_t i = 0; i < levels.size(); ++i) {
        EXPECT_EQ(zero.deliverableWeights[i], plainWeight(levels[i])) << "bixel " << i;
        EXPECT_EQ(defaulted.deliverableWeights[i], zero.deliverableWeights[i]) << "bixel " << i;
    }
    // The dose really is A x w with the identity operator.
    for (size_t i = 0; i < levels.size(); ++i) EXPECT_EQ(zero.dose->data()[i], zero.deliverableWeights[i]);
}

// (b) A fully shielded bixel (w_del = 0) yields exactly T * MU_beam: the leakage floor.
TEST(DeliverableDoseTransmission, ShieldedBixelYieldsExactlyTtimesBeamMU)
{
    const double T = 0.018;
    const std::vector<int> levels(kCols * kRows, 0);
    Fixture f(levels, /*numSegments=*/3);            // MU_beam = 150

    const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    ASSERT_EQ(r.deliverableWeights.size(), levels.size());
    for (size_t i = 0; i < levels.size(); ++i) {
        EXPECT_EQ(r.deliverableWeights[i], T * f.muBeam) << "bixel " << i;
        EXPECT_GT(r.deliverableWeights[i], 0.0) << "bixel " << i;
    }
    EXPECT_DOUBLE_EQ(r.deliverableWeights[0], 0.018 * 150.0);   // = 2.7
}

// (c) A bixel open in every segment (w_del == MU_beam) is unchanged: nothing is blocked, so nothing leaks
// extra. This is the VMAT path's f = 1 -> 1 endpoint.
TEST(DeliverableDoseTransmission, FullyOpenBixelIsUnchanged)
{
    const double T = 0.018;
    const std::vector<int> levels(kCols * kRows, kNumLevels);   // w_del = calFac = 100 = MU_beam
    Fixture f(levels, /*numSegments=*/2);                        // MU_beam = 100

    const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    for (size_t i = 0; i < levels.size(); ++i) {
        EXPECT_DOUBLE_EQ(r.deliverableWeights[i], f.muBeam) << "bixel " << i;
        EXPECT_DOUBLE_EQ(r.deliverableWeights[i], plainWeight(levels[i])) << "bixel " << i;
    }
}

// (d) Partially open bixels match the hand-computed T * MU_beam + (1 - T) * w_del.
TEST(DeliverableDoseTransmission, PartialBixelsMatchHandComputedModel)
{
    const double T = 0.018;
    const std::vector<int> levels = {0, 1, 2, 3, 4, 5};
    Fixture f(levels, /*numSegments=*/2);                        // MU_beam = 100
    const double muBeam = f.muBeam;

    const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    ASSERT_EQ(r.deliverableWeights.size(), levels.size());
    const double expected[kCols * kRows] = {
        T * muBeam + (1.0 - T) * 0.0,        // shielded: 1.8
        T * muBeam + (1.0 - T) * 20.0,       // 21.44
        T * muBeam + (1.0 - T) * 40.0,       // 41.08
        T * muBeam + (1.0 - T) * 60.0,       // 60.72
        T * muBeam + (1.0 - T) * 80.0,       // 80.36
        T * muBeam + (1.0 - T) * 100.0       // 100.0 (open in every segment)
    };
    for (size_t i = 0; i < levels.size(); ++i) {
        EXPECT_NEAR(r.deliverableWeights[i], expected[i], 1e-12) << "bixel " << i;
        // Equivalent form: w_del + T * (MU_beam - w_del), the open weight plus transmission through the
        // leaf material that blocked the rest.
        EXPECT_NEAR(r.deliverableWeights[i],
                    plainWeight(levels[i]) + T * (muBeam - plainWeight(levels[i])), 1e-12) << "bixel " << i;
    }
    // Transmission only ever adds fluence here (w_del <= MU_beam), and never exceeds the unblocked beam.
    const auto zero = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, 0.0);
    for (size_t i = 0; i < levels.size(); ++i) {
        EXPECT_GE(r.deliverableWeights[i], zero.deliverableWeights[i]) << "bixel " << i;
        EXPECT_LE(r.deliverableWeights[i], muBeam) << "bixel " << i;
    }
}

// The gain over the plain weight is exactly T times the blocked fluence, T * (MU_beam - w_del), and it
// scales linearly in both T and the amount of shielding.
TEST(DeliverableDoseTransmission, LeakageGainIsProportionalToBlockedFluence)
{
    const std::vector<int> levels = {0, 1, 2, 3, 4, 5};
    Fixture f(levels, /*numSegments=*/2);
    const double muBeam = f.muBeam;
    const auto zero = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, 0.0);

    for (double T : {0.005, 0.018, 0.05, 0.5}) {
        const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
        for (size_t i = 0; i < levels.size(); ++i) {
            const double blocked = muBeam - plainWeight(levels[i]);
            EXPECT_NEAR(r.deliverableWeights[i] - zero.deliverableWeights[i], T * blocked, 1e-12)
                << "T = " << T << " bixel " << i;
        }
    }
}

// The model's algebra: a bixel open for a fraction f of the beam's MU delivers (T + f (1 - T)) * MU_beam,
// checked against that hand-written expression. SameAperturesGiveSameFluenceAsVmatPath below compares the
// same quantity against the real ApertureFluence code path instead.
TEST(DeliverableDoseTransmission, MatchesOpenFractionModelAlgebraically)
{
    const double T = 0.018;
    const std::vector<int> levels(kCols * kRows, 0);
    Fixture f(levels, /*numSegments=*/0);
    // Five segments of 20 MU (MU_beam = 100); the level of bixel 0 says it is open in two of them, so
    // w_del = 40 = f * MU_beam with f = 0.4.
    for (int s = 0; s < 5; ++s) {
        Aperture ap;
        ap.weight = 20.0;
        ap.segmentIndex = s;
        f.sequences[0].segments.push_back(ap);
    }
    f.sequences[0].totalMU = 100.0;
    f.sequences[0].quantizedFluence[0] = 2;                 // w_del = 40, f = 0.4
    const double muBeam = 100.0;

    const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    const double vmat = (T + 0.4 * (1.0 - T)) * muBeam;     // ApertureFluence model x incident fluence
    EXPECT_NEAR(r.deliverableWeights[0], vmat, 1e-12);
    EXPECT_NEAR(r.deliverableWeights[0], 41.08, 1e-12);
    // A shielded bixel of the same beam gets the floor.
    EXPECT_NEAR(r.deliverableWeights[1], T * muBeam, 1e-12);
}

// ─────────────── Cross-mode agreement, measured through BOTH code paths ───────────────
//
// `MatchesOpenFractionModelAlgebraically` above asserts the SMLC weight against a hand-written formula. This
// test instead runs the *real* VMAT path (ApertureFluence::bixelOpenFractions, the function ArcPipeline multiplies
// by control-point MU) over the same apertures and compares the resulting per-bixel fluence with the SMLC
// path's. The same aperture pattern delivered as step-and-shoot or as VMAT must give the same
// transmission-aware fluence — that mode independence is the whole point of R4b.
//
// The apertures are built so every bixel is exactly fully open or fully closed (tips on bixel edges, leaf
// pairs aligned with bixel rows), so the VMAT open fractions are exactly 0 or 1 and the SMLC quantized level
// can represent the same pattern without quantization error.
TEST(DeliverableDoseTransmission, SameAperturesGiveSameFluenceAsVmatPath)
{
    const double T = 0.018;
    const double mu = 25.0;                       // per-segment MU; 4 segments -> MU_beam = 100
    const int numSeg = 4;

    // Leaf pair boundaries aligned with the two bixel rows of makeBeam(kCols, kRows, kBw).
    const std::vector<double> zBounds = {-kBw, 0.0, kBw};

    // Per segment, which columns are open (leaf tips on bixel edges): all / leftmost / none / all.
    const std::vector<std::pair<double, double>> tips = {
        {-1.5 * kBw, 1.5 * kBw}, {-1.5 * kBw, -0.5 * kBw}, {0.0, 0.0}, {-1.5 * kBw, 1.5 * kBw}};

    Beam beam = makeBeam(kCols, kRows, kBw);

    // ── VMAT path: sum_j (T + f_jr (1 - T)) * mu_j, exactly as ArcPipeline::bixelWeights does ──
    const size_t numRays = beam.getNumOfRays();
    std::vector<double> vmat(numRays, 0.0);
    std::vector<int> openCount(numRays, 0);
    for (int s = 0; s < numSeg; ++s) {
        Aperture ap;
        ap.bankA = {tips[s].first, tips[s].first};
        ap.bankB = {tips[s].second, tips[s].second};
        ap.weight = mu;
        ap.segmentIndex = s;
        const auto open = ApertureFluence::bixelOpenFractions(beam, ap, zBounds, T);
        ASSERT_EQ(open.size(), numRays);
        for (size_t r = 0; r < numRays; ++r) {
            // Sanity: the geometry really is binary, so the two paths are comparable without tolerance.
            EXPECT_TRUE(open[r] == 0.0 || open[r] == T || open[r] == 1.0) << "seg " << s << " ray " << r;
            if (open[r] == 1.0) ++openCount[r];
            vmat[r] += open[r] * mu;
        }
    }

    // ── SMLC path over the same segments: level = number of segments the bixel is open in ──
    // w_del = level / numLevels * calFac with numLevels = numSeg and calFac = numSeg * mu gives exactly
    // level * mu = sum_j f_jr mu_j, the quantity the derivation needs. The fixture's beam is the same
    // makeBeam(kCols, kRows, kBw) grid the VMAT path above used, so the bixel indexing matches.
    Fixture f({}, /*numSegments=*/0);
    auto& seq = f.sequences[0];
    seq.quantizedFluence.assign(numRays, 0);
    for (size_t r = 0; r < numRays; ++r) seq.quantizedFluence[r] = openCount[r];
    seq.numLevels = numSeg;
    seq.calFac = numSeg * mu;
    for (int s = 0; s < numSeg; ++s) {
        Aperture ap;
        ap.weight = mu;
        ap.segmentIndex = s;
        seq.segments.push_back(ap);
    }
    seq.totalMU = numSeg * mu;

    const auto smlc = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    ASSERT_EQ(smlc.deliverableWeights.size(), numRays);

    for (size_t r = 0; r < numRays; ++r) {
        EXPECT_NEAR(smlc.deliverableWeights[r], vmat[r], 1e-12)
            << "bixel " << r << " (open in " << openCount[r] << " of " << numSeg << " segments)";
    }
    // Spot-check the hand values: open in 3 of 4 -> 75 + 25 T; open in 2 of 4 -> 50 + 50 T.
    EXPECT_NEAR(vmat[0], 75.0 + 25.0 * T, 1e-12);
    EXPECT_NEAR(vmat[2], 50.0 + 50.0 * T, 1e-12);

    // And with T = 0 both paths still agree (they reduce to the same geometric fluence).
    const auto vmatZero = [&] {
        std::vector<double> w(numRays, 0.0);
        for (int s = 0; s < numSeg; ++s) {
            Aperture ap;
            ap.bankA = {tips[s].first, tips[s].first};
            ap.bankB = {tips[s].second, tips[s].second};
            const auto open = ApertureFluence::bixelOpenFractions(beam, ap, zBounds, 0.0);
            for (size_t r = 0; r < numRays; ++r) w[r] += open[r] * mu;
        }
        return w;
    }();
    const auto smlcZero = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, 0.0);
    for (size_t r = 0; r < numRays; ++r) EXPECT_EQ(smlcZero.deliverableWeights[r], vmatZero[r]) << "bixel " << r;
}

// (e) Out-of-range or non-finite transmission is rejected at the calculator (the caller's second line of
// defence; MachineLoader rejects bad machine files at load).
TEST(DeliverableDoseTransmission, InvalidTransmissionIsRejected)
{
    const std::vector<int> levels = {0, 1, 2, 3, 4, 5};
    Fixture f(levels);
    const auto bad = std::numeric_limits<double>::quiet_NaN();
    const auto inf = std::numeric_limits<double>::infinity();

    for (double T : {-0.001, -1.0, 1.0, 1.5, bad, inf, -inf}) {
        EXPECT_THROW(DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T),
                     std::invalid_argument) << "T = " << T;
    }
    // Admissible endpoints do not throw.
    EXPECT_NO_THROW(DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, 0.0));
    EXPECT_NO_THROW(DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, 0.999));
}

// A beam with quantized fluence but no segment MU has no known incident fluence: the calculator leaves
// its weights alone (applying the model with MU = 0 would lower them) instead of inventing a floor.
TEST(DeliverableDoseTransmission, BeamWithoutSegmentMuIsLeftUnattenuated)
{
    const double T = 0.018;
    Fixture f({0, 1, 2, 3, 4, 5}, /*numSegments=*/0);

    const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    for (size_t i = 0; i < r.deliverableWeights.size(); ++i) {
        EXPECT_EQ(r.deliverableWeights[i], plainWeight(f.sequences[0].quantizedFluence[i])) << "bixel " << i;
    }
}

// A hand-built input can violate the w_del <= MU_beam invariant the model assumes (e.g. a full-scale
// bixel with a truncated segment list). The model would *lower* that bixel; the calculator must keep the
// larger weight and warn, never silently reduce a deliverable dose. Bixels that do satisfy the invariant
// are still modelled normally.
TEST(DeliverableDoseTransmission, OvershootingBixelIsNeverLowered)
{
    const double T = 0.018;
    // One segment of 50 MU (MU_beam = 50), but bixel 0 carries level 5 of 5 with calFac 100 -> w_del = 100
    // > MU_beam. Bixel 1 sits at level 2 -> w_del = 40 <= MU_beam, so it is modelled normally.
    Fixture f({kNumLevels, 2, 0, 0, 0, 0}, /*numSegments=*/1);
    const double muBeam = f.muBeam;
    ASSERT_DOUBLE_EQ(muBeam, 50.0);

    const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    const auto zero = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, 0.0);

    // Overshooting bixel: kept at its plain weight 100 instead of the model's
    // T * 50 + (1 - T) * 100 = 0.9 + 98.2 = 99.1, which would lower it.
    ASSERT_GT(plainWeight(kNumLevels), muBeam);
    EXPECT_LT(T * muBeam + (1.0 - T) * plainWeight(kNumLevels), plainWeight(kNumLevels));
    EXPECT_EQ(r.deliverableWeights[0], zero.deliverableWeights[0]);
    EXPECT_EQ(r.deliverableWeights[0], plainWeight(kNumLevels));

    // Well-formed bixels are unaffected by the guard.
    EXPECT_NEAR(r.deliverableWeights[1], T * muBeam + (1.0 - T) * plainWeight(2), 1e-12);
    EXPECT_NEAR(r.deliverableWeights[2], T * muBeam, 1e-12);   // shielded: the leakage floor
    for (size_t i = 0; i < r.deliverableWeights.size(); ++i)
        EXPECT_GE(r.deliverableWeights[i], zero.deliverableWeights[i]) << "bixel " << i;
}

// Bixels outside the sequence (a beam with no quantized fluence) stay at zero: the leakage floor is
// applied per bixel the sequencer actually handled, not as a blanket offset over the whole grid.
TEST(DeliverableDoseTransmission, UnsequencedBeamsStayAtZero)
{
    const double T = 0.018;
    Fixture f({0, 1, 2, 3, 4, 5});
    f.sequences[0].quantizedFluence.clear();

    const auto r = DeliverableDoseCalculator::compute(f.sequences, f.stf, f.op, f.mlc, f.grid, T);
    for (size_t i = 0; i < r.deliverableWeights.size(); ++i) EXPECT_EQ(r.deliverableWeights[i], 0.0);
}

// ─────────────────────── Sequencer integration ───────────────────────
//
// The model's MU_beam is summed from the *sequenced* segments, so check the whole chain with the real
// LeafSequencer: every deliverable weight must be T * (sum of segment weights) + (1 - T) * w_del, and the
// T = 0 weights must be exactly what the quantized fluence implies.

TEST(DeliverableDoseTransmission, AppliesToRealSequencerOutput)
{
    const double T = 0.018;
    const int numLevels = 8;

    Fixture f({}, /*numSegments=*/0);
    // A peaked fluence with the corner bixels explicitly unweighted, so the sequencer shields them
    // (quantized level 0) and the leakage floor has something to act on.
    std::vector<double> weights(static_cast<size_t>(kCols * kRows));
    const double peak = 120.0;
    for (int r = 0; r < kRows; ++r)
        for (int c = 0; c < kCols; ++c) {
            const double dx = std::abs(c - (kCols - 1) / 2.0), dz = std::abs(r - (kRows - 1) / 2.0);
            const bool corner = (c == 0 || c == kCols - 1);
            weights[static_cast<size_t>(r) * kCols + c] =
                corner ? 0.0 : peak / (1.0 + 4.0 * dz * dz);
        }

    LeafSequencerOptions opts;
    opts.numLevels = numLevels;
    opts.leafPositionResolution = 0.5;
    // mlc.numLeaves == 0: the sequencer falls back to one leaf pair per bixel row, no leaf geometry needed.
    const auto seq = LeafSequencer::sequenceBeam(
        FluenceMap::fromBeamWeights(*f.stf.getBeam(0), weights, 0), f.mlc, opts);
    ASSERT_FALSE(seq.segments.empty());
    ASSERT_EQ(static_cast<int>(seq.quantizedFluence.size()), kCols * kRows);

    double muBeam = 0.0;
    for (const auto& seg : seq.segments) muBeam += seg.weight;
    ASSERT_GT(muBeam, 0.0);
    EXPECT_DOUBLE_EQ(muBeam, seq.totalMU);   // the sequencer's own total is the same sum

    std::vector<LeafSequenceResult> sequences{seq};
    const auto withT = DeliverableDoseCalculator::compute(sequences, f.stf, f.op, f.mlc, f.grid, T);
    const auto plain = DeliverableDoseCalculator::compute(sequences, f.stf, f.op, f.mlc, f.grid, 0.0);
    ASSERT_EQ(withT.deliverableWeights.size(), plain.deliverableWeights.size());

    int shielded = 0;
    for (size_t i = 0; i < plain.deliverableWeights.size(); ++i) {
        const double wDel = plain.deliverableWeights[i];
        EXPECT_NEAR(withT.deliverableWeights[i], T * muBeam + (1.0 - T) * wDel, 1e-12) << "bixel " << i;
        EXPECT_GE(withT.deliverableWeights[i], wDel) << "bixel " << i;   // never removes fluence
        if (wDel == 0.0) {
            ++shielded;
            EXPECT_DOUBLE_EQ(withT.deliverableWeights[i], T * muBeam) << "bixel " << i;
        }
    }
    EXPECT_GT(shielded, 0) << "the test fluence produced no shielded bixel to check the floor against";
}

// ─────────────────────── Opt-in wiring through the SMLC pipeline ───────────────────────
//
// The calculator takes T as an explicit argument, so the tests above cannot catch a pipeline that reads
// the wrong field. LeafSequencingPipeline::run is the SMLC application site: it must pass
// MachineGeometry::effectiveLeafTransmission(), i.e. 0 unless the machine sets apply_leaf_transmission.
// Same assertion pattern as the VMAT end-to-end test in tests/validation/test_vmat.cpp: the default
// (physical value present, switch off) must be *bitwise* the T = 0 result, and opting in must restore
// the transmission-aware weights.
TEST(DeliverableDoseTransmission, PipelineAppliesTransmissionOnlyWhenTheMachineOptsIn)
{
    const int numLevels = 8;

    Fixture f({}, /*numSegments=*/0);
    // A peaked fluence with unweighted corner bixels, so the sequencer shields them and the leakage floor
    // has somewhere to show up (same pattern as AppliesToRealSequencerOutput).
    std::vector<double> weights(static_cast<size_t>(kCols * kRows));
    const double peak = 120.0;
    for (int r = 0; r < kRows; ++r)
        for (int c = 0; c < kCols; ++c) {
            const double dz = std::abs(r - (kRows - 1) / 2.0);
            const bool corner = (c == 0 || c == kCols - 1);
            weights[static_cast<size_t>(r) * kCols + c] =
                corner ? 0.0 : peak / (1.0 + 4.0 * dz * dz);
        }

    LeafSequencerOptions opts;
    opts.numLevels = numLevels;
    opts.leafPositionResolution = 0.5;

    auto runWith = [&](double rawT, bool apply) {
        Machine machine;
        MachineGeometry geometry = f.mlc;
        geometry.leafTransmission = rawT;
        geometry.applyLeafTransmission = apply;
        machine.setGeometry(geometry);
        Plan plan;
        plan.setMachine(machine);
        plan.setPrescribedDose(60.0);
        PatientData patient;   // no structure set: statistics are simply omitted
        return LeafSequencingPipeline::run(weights, f.stf, f.op, plan, patient, f.grid, opts);
    };

    const auto noValue = runWith(0.0, false);      // a machine with no leakage at all
    const auto byDefault = runWith(0.018, false);  // physical value present, model declined
    const auto optedIn = runWith(0.018, true);

    ASSERT_NE(byDefault.deliverableDose, nullptr);
    ASSERT_EQ(byDefault.deliverableWeights.size(), noValue.deliverableWeights.size());
    ASSERT_FALSE(byDefault.deliverableWeights.empty());
    for (size_t i = 0; i < byDefault.deliverableWeights.size(); ++i) {
        EXPECT_EQ(byDefault.deliverableWeights[i], noValue.deliverableWeights[i])
            << "bixel " << i << ": declining the model must deliver the plain weights exactly";
        EXPECT_EQ(byDefault.deliverableDose->data()[i], noValue.deliverableDose->data()[i]) << "bixel " << i;
    }
    // The sequence itself is machine-independent here, so only the deliverable dose may differ.
    EXPECT_EQ(byDefault.totalMU, noValue.totalMU);
    EXPECT_EQ(byDefault.totalSegments, noValue.totalSegments);

    ASSERT_EQ(optedIn.deliverableWeights.size(), noValue.deliverableWeights.size());
    int lifted = 0;
    for (size_t i = 0; i < optedIn.deliverableWeights.size(); ++i) {
        EXPECT_GE(optedIn.deliverableWeights[i], noValue.deliverableWeights[i]) << "bixel " << i;
        if (optedIn.deliverableWeights[i] > noValue.deliverableWeights[i]) ++lifted;
    }
    EXPECT_GT(lifted, 0) << "an opted-in machine must raise the deliverable weights somewhere";
    EXPECT_DOUBLE_EQ(optedIn.totalMU, noValue.totalMU);       // MU semantics unchanged by transmission
    EXPECT_EQ(optedIn.totalSegments, noValue.totalSegments);
}
