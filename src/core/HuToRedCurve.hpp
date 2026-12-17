#pragma once

#include <utility>
#include <vector>

namespace optirad {

/**
 * A CT-Hounsfield -> relative-electron-density curve: the piecewise-linear mapping a machine file
 * may carry (docs/io.md, "Density curve"). One curve object is the whole description of a density
 * model; there is no other place knots live.
 *
 * The default instance is the curve the code has always shipped. Its status - generic,
 * uncalibrated, not a commissioned mapping - is stated once in docs/core.md
 * ("HU -> Electron Density Conversion"); a machine-supplied curve inherits that status, it does
 * not acquire validity by coming from a file.
 */
class HuToRedCurve {
public:
    struct Knot {
        int hu;
        double red;

        bool operator==(const Knot& other) const { return hu == other.hu && red == other.red; }
    };

    /// The curve shipped with the code: five knots, clamped at both ends. docs/core.md.
    /// There is no default constructor: `eval` reads the segment table unguarded, so a member that
    /// must never be empty is initialised from here rather than from an empty curve.
    static const HuToRedCurve& defaultCurve();

    /// A curve through `knots`, validated by the same rules a machine file is held to - see the
    /// bounds in HuToRedCurve.cpp for why they are enforced here rather than at the file boundary.
    /// Throws std::invalid_argument naming the failing condition.
    static HuToRedCurve fromKnots(std::vector<Knot> knots);

    /// Density at one CT Hounsfield value. The arithmetic is load-bearing: every segment is
    /// evaluated as `e0 + (e1 - e0) * (hu - h0) / (h1 - h0)` on the knot walk below. Forms that are
    /// algebraically identical - a precomputed slope, a per-segment closed form - disagree with the
    /// shipped table on a subset of the int16 domain, so "same formula" is not close enough to
    /// preserve the golden anchors. docs/core.md states the closed-form count and how to reproduce
    /// it; tests/core/test_hu_to_ed.cpp pins this table bit-for-bit and by hash.
    double eval(int hu) const;

    const std::vector<Knot>& knots() const { return m_knots; }

    /// True when both curves carry the same knots. This is the predicate the dose path uses to
    /// decide whether a patient's stored electron-density volume may be reused, so it must compare
    /// the knots themselves and not an identity flag that can go stale.
    bool operator==(const HuToRedCurve& other) const { return m_knots == other.m_knots; }

private:
    explicit HuToRedCurve(std::vector<Knot> knots) : m_knots(std::move(knots)) {}

    std::vector<Knot> m_knots;
};

} // namespace optirad
