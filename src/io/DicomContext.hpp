#pragma once

#include <string>

namespace optirad {

/// DICOM context captured during import.
/// Stores the UIDs needed to cross-reference the exported RT Plan with the
/// original study (CT, RT Struct) so that a compatible DICOM dataset is produced.
struct DicomContext {
    // Study-level UIDs (from CT slices)
    std::string studyInstanceUID;
    std::string frameOfReferenceUID;

    // RT Struct SOP Instance UID — to populate the Referenced Structure Set Sequence
    std::string rtStructSOPInstanceUID;

    // RT Dose identity and integrity (filled when an RTDOSE is imported; empty otherwise). These
    // let a comparison against the vendor dose be *gated* before it is trusted: an RTDOSE whose
    // ReferencedRTPlanSequence points at another plan (a MIM subtraction file, for instance) is not
    // the dose of the plan being recomputed, and a ratio against it is meaningless, not inaccurate.
    std::string rtDoseSOPInstanceUID;
    std::string rtDoseFrameOfReferenceUID;
    std::string rtDoseReferencedRTPlanUID;   // first ReferencedRTPlanSequence item
    std::string rtDoseDoseType;              // PHYSICAL, REFLECTED, ...
    std::string rtDoseDoseUnits;             // GY (what OptiRad reads the pixels as), otherwise the values are not Gy
    std::string rtDoseDoseSummationType;     // PLAN, BEAM, FRACTION, IORT, ...
    bool   rtDoseHasDoseGridScaling = false;  // false when the tag is absent (the importer's 1.0 is a default)
    double rtDoseDoseGridScaling = 1.0;

    // Study date/time (from CT, YYYYMMDD / HHMMSS)
    std::string studyDate;
    std::string studyTime;

    // VMAT export options.
    // Control point layout of dynamic arcs written by DicomExporter::exportVmatPlan:
    // false (default) = OptiRad pair-boundary layout (2 x slices CPs, proven to
    // round-trip through our importer); true = Eclipse-style centre-angle layout
    // (N + 2 CPs, one per slice at its centre angle), which relies on the
    // Voronoi/boundary-interval sampler in ImportedPlanConverter. See docs/io.md.
    bool vmatCentreAngleLayout = false;

    // Patient demographic tags (from CT)
    std::string patientBirthDate;
    std::string patientSex;

    // PatientPosition (0018,5100) of the CT series the context was built from
    // ("HFS", "FFS", "HFP", ...). Both RT Plan exports copy it into their
    // Patient Setup Sequence. It is filled by the single read of the tag, in
    // DicomImporter::importCTVolume() after the series is sorted by slice
    // position, which is also what feeds Grid::setPatientPosition — so the GUI
    // (Grid) and the exported RT Plan (this field) always agree. It defaults to
    // "HFS" when the CT series carries no PatientPosition, matching the
    // importer's own fallback.
    std::string patientPosition = "HFS";

    /// Returns true when the minimum required UIDs are present.
    bool isValid() const { return !studyInstanceUID.empty(); }
};

} // namespace optirad
