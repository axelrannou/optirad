#include "HuToRedCurve.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace optirad {

namespace {

// RED is electron density per unit of water's, and HU is itself defined from attenuation relative to
// water, so a knot outside (0, kMaxRed] is not a stiffer tissue model but a transcription error:
// the densest material a diagnostic CT resolves in a patient is cortical bone at RED ~1.4, and a
// decimal-place slip (1.4 written 14.0) moves every radiological depth by an order of magnitude
// while still "looking" like a curve. These bounds are what makes a machine-supplied curve safe to
// dose on; they are a constraint on the input, not a measurement of which tissues exist.
//
// The lower bound is exclusive because a density of exactly 0 is invisible to ray tracing and rays
// would carry no attenuation through air; docs/core.md ("HU -> Electron Density Conversion") states
// that and why the shipped floor is 0.001. It is not about the surface threshold, to which 0.001 is
// as invisible as 0 - kMinReachableRed below is what keeps a surface reachable.
constexpr double kMinRed = 0.0;
constexpr double kMaxRed = 2.0;

// A curve must reach RED 1.0 somewhere. HU is itself defined from attenuation RELATIVE TO WATER, so
// a curve that never does maps water below water and contradicts the definition of its own input; it
// also leaves no voxel above the surface threshold, which monotonicity alone does not prevent. The
// densest knot is the last one because the loop above already refuses a fall in density.
constexpr double kMinReachableRed = 1.0;

// The curve is only ever evaluated on the CT's own value type, so a knot outside that range can
// never be reached and silently re-shapes the whole mapping instead (a first knot below the domain
// turns every near-air voxel into an interpolation from a HU value no CT can report).
constexpr std::int64_t kMinHu = std::numeric_limits<std::int16_t>::min();
constexpr std::int64_t kMaxHu = std::numeric_limits<std::int16_t>::max();

} // namespace

const HuToRedCurve& HuToRedCurve::defaultCurve() {
    static const HuToRedCurve curve = fromKnots({
        {-1000, 0.001}, {-700, 0.300}, {0, 1.000}, {100, 1.100}, {1000, 1.400}});
    return curve;
}

HuToRedCurve HuToRedCurve::fromKnots(std::vector<Knot> knots) {
    if (knots.size() < 2) {
        throw std::invalid_argument("HU->RED curve needs at least 2 knots, got " +
                                    std::to_string(knots.size()) + " - one knot has no segment to interpolate on");
    }
    for (size_t i = 0; i < knots.size(); ++i) {
        const Knot& k = knots[i];
        if (!std::isfinite(k.red)) {
            throw std::invalid_argument("HU->RED knot " + std::to_string(i) + " (HU " +
                                        std::to_string(k.hu) + ") has a non-finite density");
        }
        if (k.red <= kMinRed || k.red > kMaxRed) {
            throw std::invalid_argument("HU->RED knot " + std::to_string(i) + " (HU " +
                                        std::to_string(k.hu) + ") has density " + std::to_string(k.red) +
                                        ", outside (0, " + std::to_string(kMaxRed) + "]");
        }
        if (static_cast<std::int64_t>(k.hu) < kMinHu || static_cast<std::int64_t>(k.hu) > kMaxHu) {
            throw std::invalid_argument("HU->RED knot " + std::to_string(i) + " (HU " +
                                        std::to_string(k.hu) + ") is outside the int16 CT range [" +
                                        std::to_string(kMinHu) + ", " + std::to_string(kMaxHu) + "]");
        }
        if (i > 0 && k.hu <= knots[i - 1].hu) {
            throw std::invalid_argument("HU->RED knot " + std::to_string(i) + " (HU " + std::to_string(k.hu) +
                                        ") must be strictly above the previous knot (HU " +
                                        std::to_string(knots[i - 1].hu) + ")");
        }
        // Densities may hold flat (a bone plateau is a legitimate stiff model) but never fall; a
        // descending ramp makes radiological depth decrease with attenuation, which no later check
        // can distinguish from a curve.
        if (i > 0 && k.red < knots[i - 1].red) {
            throw std::invalid_argument("HU->RED knot " + std::to_string(i) + " (HU " + std::to_string(k.hu) +
                                        ") has density " + std::to_string(k.red) + ", below the previous knot's " +
                                        std::to_string(knots[i - 1].red) + " - the mapping must be non-decreasing");
        }
    }
    if (knots.back().red < kMinReachableRed) {
        throw std::invalid_argument("HU->RED curve peaks at density " + std::to_string(knots.back().red) +
                                    ", below " + std::to_string(kMinReachableRed) + " - HU is defined relative to "
                                    "water, so a curve that never reaches water maps water below water and leaves "
                                    "no voxel above the surface threshold");
    }
    return HuToRedCurve{std::move(knots)};
}

double HuToRedCurve::eval(int hu) const {
    const size_t numKnots = m_knots.size();

    size_t seg = 0;   // segment [knots[seg], knots[seg+1]] containing (or bounding) hu
    while (seg + 2 < numKnots && hu >= m_knots[seg + 1].hu) ++seg;
    const int h0 = m_knots[seg].hu;
    const int h1 = m_knots[seg + 1].hu;
    const double e0 = m_knots[seg].red;
    const double e1 = m_knots[seg + 1].red;
    if (hu <= h0) return e0;   // floor below the first knot
    if (hu >= h1) return e1;   // cap above the last knot (seg is the final segment here)
    return e0 + (e1 - e0) * (static_cast<double>(hu) - h0) / (h1 - h0);
}

} // namespace optirad
