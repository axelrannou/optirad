#pragma once

#include "core/workflow/PlanAnalysis.hpp"
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace optirad {

/// Quote a CSV field if it contains a comma, quote, or newline.
inline std::string csvQuote(const std::string& field) {
    if (field.find_first_of(",\"\n") == std::string::npos) return field;
    std::string out = "\"";
    for (char c : field) {
        if (c == '"') out += "\"\"";
        else out += c;
    }
    out += "\"";
    return out;
}

/// Replace characters unsafe for filenames with '_'.
inline std::string sanitizeFilename(const std::string& name) {
    std::string out = name;
    for (char& c : out) {
        if (c == '/' || c == '\\' || c == ':' || c == '*' || c == '?' ||
            c == '"' || c == '<' || c == '>' || c == '|' || c == ' ')
            c = '_';
    }
    return out;
}

/// CSV header. The plan-quality columns are APPENDED after the pre-existing ones so that an
/// old CSV reader (or a diff against an exported file) keeps its column positions for
/// everything it already knew about.
///
/// The plan-quality columns are geometric descriptors computed on estimated, not commissioned,
/// beam data: reporting quantities with no clinical interpretation.
///   Vol(cm3)        physical volume of the SAMPLED structure (coverage < 100 % ⇒ common region only)
///   ID(Gy*cm3)      integral dose Σ dose·voxel volume over the structure, in Gy·cm³
///   BodySource      provenance of an external/body contour: imported-external | generated-body.
///                   A generated BODY fills internal cavities (lung air, airways), so its integral
///                   dose is NOT comparable with one measured on an imported EXTERNAL contour.
///   PaddickCI       (V_TV,RI)² / (V_TV · V_RI)          — target only
///   R50             V_50% / V_target                    — target only
///   GI              Σ V_RI,i / V_PI,i over 1.0…0.2 × Rx — target only
///   DSC             (V_100% / V_50%)^(1/3)              — target only
///   VRI(cm3) / V50(cm3)  reference and 50 % isodose volumes over the whole dose grid
///   VTVdg(cm3)           the target volume those ratios actually used: the target mask resampled
///                        onto the DOSE lattice. Not the same as Vol(cm3), which is CT-sampled and
///                        pairs with the Dx/Vx samples. Without it, PaddickCI and R50 cannot be
///                        reproduced from the volumes in this row whenever the grids differ.
///   Note               non-empty when PaddickCI/R50/GI/DSC could NOT be measured for this target,
///                      and why. Without it a zeroed index family reads as "a plan with no
///                      conformity" when the truth is "not measurable on this dose grid" — the
///                      thin-target / unreachable-slice case. Empty for every measurable structure.
/// CI is the legacy coverage ratio (fraction of the target reaching the reference isodose),
/// NOT Paddick's index — read PaddickCI for that.
inline void writeDoseStatsCsvHeader(std::ofstream& f) {
    f << "Dose,Structure,Type,NumVoxels,Min(Gy),Max(Gy),Mean(Gy),Std(Gy),"
         "D2(Gy),D5(Gy),D50(Gy),D95(Gy),D98(Gy),V20(%),V40(%),V50(%),V60(%),CI,HI,"
         "TotalStructureVoxels,Coverage(%),"
         "Vol(cm3),ID(Gy*cm3),BodySource,PaddickCI,R50,GI,DSC,VRI(cm3),V50(cm3),VTVdg(cm3),Note\n";
}

inline void writeDoseStatsCsvRows(std::ofstream& f, const std::string& doseName,
                                   const std::vector<StructureDoseStats>& stats) {
    for (const auto& s : stats) {
        f << csvQuote(doseName) << ',' << csvQuote(s.name) << ',' << csvQuote(s.type) << ','
          << s.numVoxels << ','
          << s.minDose << ',' << s.maxDose << ',' << s.meanDose << ',' << s.stdDose << ','
          << s.d2 << ',' << s.d5 << ',' << s.d50 << ',' << s.d95 << ',' << s.d98 << ','
          << s.v20 << ',' << s.v40 << ',' << s.v50 << ',' << s.v60 << ','
          << s.conformityIndex << ',' << s.homogeneityIndex << ','
          << s.totalStructureVoxels << ',' << s.coveragePercent() << ','
          << s.volumeCm3 << ',' << s.integralDoseGyCm3 << ',' << csvQuote(s.bodySource) << ','
          << s.paddickCI << ',' << s.r50 << ',' << s.gradientIndex << ','
          << s.doseGradientScore << ',' << s.refIsoDoseVolumeCm3 << ','
          << s.halfRefIsoDoseVolumeCm3 << ',' << s.targetVolumeDoseGridCm3 << ','
          << csvQuote(s.indicesUnavailableReason) << '\n';
    }
}

/// Header of the SIBLING course-level file.
///
/// The aggregate deliberately does NOT live in the per-structure CSV. That file's header declares
/// a fixed number of columns, and appending `key,value` rows (or `#` comment lines) to it makes
/// the whole export unparseable — a strict reader fails with "Expected 30 fields, saw 2" and the
/// per-structure table, which is what downstream consumers actually load, is lost with it. One row
/// per dose here, with the same width whether or not the aggregate is valid.
///
/// `Valid` is 0 when no target/body pair could be selected; every measurement field is then EMPTY
/// rather than 0, so a reader cannot mistake "not computed" for "measured zero". `Note` carries the
/// reason. `TargetWellCovered` is 0 when the aggregate fell back to the largest target because none
/// reached `PlanQualityIndices::kMinTargetCoverage` of the prescription — the indices are still
/// reported, but they describe a target the prescription does not cover.
///
/// `PrescriptionIsAssumed` is 1 when `Prescription(Gy)` is `kDefaultPrescriptionGy` because the plan
/// carries no prescription. Without it the two cases are byte-identical in the export, and a
/// fabricated divisor — the divisor of every index on the row — gets quoted as a plan fact. It is a
/// separate column rather than a suffix on the number so the value stays parseable as a double.
inline void writePlanQualityCsvHeader(std::ofstream& f) {
    f << "Dose,Valid,TargetWellCovered,Prescription(Gy),PrescriptionIsAssumed,Target,TargetVol(cm3),"
         "TargetVolDoseGrid(cm3),Body,BodySource,BodyVol(cm3),IntegralDose(Gy*cm3),"
         "MeanBodyDose(Gy),VRI(cm3),V50(cm3),CI(coverage),HI,PaddickCI,R50,GI,DSC,Note\n";
}

/// One row of the course-level file. `doseName` labels which dose the aggregate belongs to, so the
/// multi-dose export keeps its rows attributable.
inline void writePlanQualityCsvRow(std::ofstream& f, const std::string& doseName,
                                   const PlanQualityIndices& q) {
    f << csvQuote(doseName) << ',' << (q.valid ? 1 : 0) << ','
      << (q.targetWellCovered ? 1 : 0);
    if (!q.valid) {
        // The 18 measurement columns stay empty, not zero: see writePlanQualityCsvHeader. That
        // includes PrescriptionIsAssumed — with no indices computed, no divisor was ever applied, so
        // claiming "assumed" or "stated" here would both be wrong and would break the width.
        for (int i = 0; i < 18; ++i) f << ',';
        // The reason comes from computePlanQualityIndices, which names the specific cause. A
        // hardcoded generic string here would re-introduce the defect the note exists to remove: a
        // target whose indices were zeroed because the dose grid cannot resolve it DOES have
        // indices, and "needs one target with indices" sends the reader hunting for a missing
        // structure instead of a grid too coarse for the target. The generic wording is only a
        // last resort for a note that was never set.
        f << ',' << csvQuote(q.note.empty()
              ? std::string("unavailable: needs one target with indices and exactly one body "
                            "convention (imported EXTERNAL or generated BODY, not both)")
              : q.note) << '\n';
        return;
    }
    f << ',' << q.prescribedDoseGy << ',' << (q.prescriptionIsFallback ? 1 : 0) << ','
      << csvQuote(q.targetName) << ','
      << q.targetVolumeCm3 << ',' << q.targetVolumeDoseGridCm3 << ','
      << csvQuote(q.bodyName) << ',' << csvQuote(q.bodySource) << ','
      << q.bodyVolumeCm3 << ',' << q.integralDoseGyCm3 << ',' << q.meanBodyDoseGy << ','
      << q.referenceIsoDoseVolumeCm3 << ',' << q.halfRefIsoDoseVolumeCm3 << ','
      << q.conformityIndex << ',' << q.homogeneityIndex << ','
      << q.paddickCI << ',' << q.r50 << ',' << q.gradientIndex << ','
      << q.doseGradientScore << ','      // 20 fields so far; the Note column follows
      << csvQuote(q.note) << '\n';       // empty when the aggregate is valid
}

/// Sibling path for the course-level aggregate: the per-structure file's stem plus
/// "_PlanQuality", in the same directory and with the same extension.
inline std::string planQualityCsvPath(const std::string& statsCsvPath) {
    std::filesystem::path p(statsCsvPath);
    p.replace_filename(p.stem().string() + "_PlanQuality" + p.extension().string());
    return p.string();
}

} // namespace optirad
