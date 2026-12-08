#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

namespace optirad {

enum class DeliveryMode { SMLC, VMAT };

/// One gantry arc. Angles are in degrees on the 0..360 scale.
struct ArcSpec {
    double startAngle = 0.0;
    double stopAngle  = 360.0;
    bool   clockwise  = true;   // clockwise = gantry angle increases
    double couchAngle = 0.0;
    double collimatorAngle = 0.0;

    /// Angular extent travelled from start to stop (0 < span <= 360).
    double span() const {
        double d = clockwise ? std::fmod(stopAngle - startAngle, 360.0)
                             : std::fmod(startAngle - stopAngle, 360.0);
        if (d < 0.0) d += 360.0;
        return d < 1e-9 ? 360.0 : d;
    }

    /// Gantry angle after travelling `distance` degrees from the start, wrapped to [0, 360).
    double angleAt(double distance) const {
        double a = std::fmod(startAngle + (clockwise ? distance : -distance), 360.0);
        return a < 0.0 ? a + 360.0 : a;
    }
};

struct VmatSettings {
    std::vector<ArcSpec> arcs{ArcSpec{}};
    double optimizationSpacingDeg = 10.0; // angular width of one arc sector (one STF beam)
    double controlPointSpacingDeg = 2.0;  // angular width of one delivered control point

    /// Sector width matching a control point spacing: the smallest multiple of
    /// `cpSpacing` at or near 10 degrees. Keeps the number of ray-traced
    /// optimization beams stable while the user only sets the control points.
    static double deriveOptimizationSpacingDeg(double cpSpacing) {
        if (!(cpSpacing > 0.0)) return 0.0;
        return cpSpacing * static_cast<double>(std::max(1L, std::lround(10.0 / cpSpacing)));
    }
};

/// A fluence-optimization beam covering one angular sector of an arc.
struct ArcSector {
    size_t arcIndex = 0;
    double startOffset = 0.0;   // degrees from the arc start
    double width = 0.0;         // degrees
    double centerAngle = 0.0;   // gantry angle at the sector centre
    double couchAngle = 0.0;
    double collimatorAngle = 0.0;
};

/// A delivered control point: a short angular slice of an arc with a static aperture.
struct ArcControlPoint {
    size_t arcIndex = 0;
    size_t sectorIndex = 0;     // index into the sector list
    double offset = 0.0;        // degrees from the arc start to the slice centre
    double width = 0.0;         // degrees
    double gantryAngle = 0.0;
    double couchAngle = 0.0;
    double collimatorAngle = 0.0;
};

/// Splits arcs into optimization sectors and delivery control points.
/// Sectors are listed arc by arc, in travel order; control points likewise.
class ArcGeometry {
public:
    static std::vector<ArcSector> sectors(const VmatSettings& s) {
        std::vector<ArcSector> out;
        for (size_t a = 0; a < s.arcs.size(); ++a) {
            const ArcSpec& arc = s.arcs[a];
            const double span = arc.span();
            const int n = std::max(1, static_cast<int>(std::lround(span / std::max(s.optimizationSpacingDeg, 1e-6))));
            const double w = span / n;
            for (int i = 0; i < n; ++i) {
                ArcSector sec;
                sec.arcIndex = a;
                sec.startOffset = i * w;
                sec.width = w;
                sec.centerAngle = arc.angleAt((i + 0.5) * w);
                sec.couchAngle = arc.couchAngle;
                sec.collimatorAngle = arc.collimatorAngle;
                out.push_back(sec);
            }
        }
        return out;
    }

    /// Control points, each assigned to the sector that contains its centre.
    ///
    /// The grid is UNIFORM: `lround(span / controlPointSpacingDeg)` slices of
    /// `span / n` degrees each. For a plan built from an imported RTPLAN,
    /// `controlPointSpacingDeg` is the MEAN delivered slice width that
    /// `ImportedPlanConverter::toVmatSettings` derives from the arc's own
    /// control points (total gantry travel divided by the number of
    /// non-degenerate Voronoi slices), NOT a per-slice angular step. A
    /// non-uniform imported arc therefore yields an approximate grid here: its
    /// slice count can differ from the number of slices the Voronoi sampler
    /// reconstructs from the same control points. For a multi-arc plan the scalar
    /// is the FINEST arc's mean, so the grid is an approximation for the coarser
    /// arcs by construction. `arcPlanMismatches` reports a plan whose spacing
    /// could not have come from the RTPLAN at all, i.e. one outside every arc's
    /// `lround` interval; a spacing that matches some arcs but not others is a
    /// warning, since the delivered slices are the RTPLAN's own.
    static std::vector<ArcControlPoint> controlPoints(const VmatSettings& s) {
        const std::vector<ArcSector> secs = sectors(s);
        std::vector<ArcControlPoint> out;
        size_t firstSector = 0;
        for (size_t a = 0; a < s.arcs.size(); ++a) {
            const ArcSpec& arc = s.arcs[a];
            const double span = arc.span();
            const int n = std::max(1, static_cast<int>(std::lround(span / std::max(s.controlPointSpacingDeg, 1e-6))));
            const double w = span / n;

            size_t sectorsInArc = 0;
            while (firstSector + sectorsInArc < secs.size() && secs[firstSector + sectorsInArc].arcIndex == a)
                ++sectorsInArc;

            for (int j = 0; j < n; ++j) {
                ArcControlPoint cp;
                cp.arcIndex = a;
                cp.offset = (j + 0.5) * w;
                cp.width = w;
                cp.gantryAngle = arc.angleAt(cp.offset);
                cp.couchAngle = arc.couchAngle;
                cp.collimatorAngle = arc.collimatorAngle;
                size_t local = 0;
                while (local + 1 < sectorsInArc &&
                       cp.offset >= secs[firstSector + local].startOffset + secs[firstSector + local].width)
                    ++local;
                cp.sectorIndex = firstSector + local;
                out.push_back(cp);
            }
            firstSector += sectorsInArc;
        }
        return out;
    }
};

} // namespace optirad
