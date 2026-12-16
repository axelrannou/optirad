#pragma once

#include "IDataExporter.hpp"
#include "core/ArcSequence.hpp"
#include "dose/DoseMatrix.hpp"
#include <string>
#include <vector>

namespace optirad {

/// DICOM RT Plan exporter using DCMTK.
///
/// Writes a valid RT Plan DICOM file (SOP Class 1.2.840.10008.5.1.4.1.1.481.5)
/// from a completed leaf sequencing pipeline result. The exported file:
///   - Carries over the StudyInstanceUID and FrameOfReferenceUID from the original import,
///     so the RT Plan is part of the same study as the CT and RT Struct.
///   - Contains one Beam per entry in the Stf with full gantry/couch geometry.
///   - Encodes each aperture segment as a pair of control points (step-and-shoot).
///   - Stores MLC leaf positions in bankA/bankB order matching the DICOM MLCX convention.
///
/// Requires DCMTK at build time (OPTIRAD_HAS_DCMTK). Falls back to a stub
/// that logs an error and returns false when DCMTK is not available.
class DicomExporter : public IDataExporter {
public:
    DicomExporter() = default;

    bool exportRTPlan(const Plan& plan,
                      const Stf& stf,
                      const std::vector<LeafSequenceResult>& sequences,
                      const DicomContext& context,
                      const std::string& outputDir,
                      std::string* outSOPInstanceUID = nullptr) override;

    /// Export a VMAT (dynamic arc) plan as a DICOM RT Plan file.
    ///
    /// Two control point layouts, selected by DicomContext::vmatCentreAngleLayout:
    ///   - pair-boundary (default): each slice boundary appears as a pair of
    ///     control points at the same gantry angle and cumulative weight,
    ///     carrying the apertures of the slices before and after it. The MLC
    ///     moves between slices at zero dose, so every slice is delivered with
    ///     exactly the aperture the dose was computed with, and
    ///     ImportedPlanConverter::toArcSequence reconstructs the sequence
    ///     within DICOM DS field rounding. This is the proven-round-trip layout.
    ///   - centre-angle (Eclipse-style, N + 2 CPs): one CP per slice at its
    ///     centre angle with the cumulative weight, plus CPs at the arc ends.
    ///     Re-import is lossless under the Voronoi/boundary-interval sampler in
    ///     ImportedPlanConverter; export logs a warning.
    /// Conventions (see docs/io.md — do not drift them):
    ///   - FinalCumulativeMetersetWeight = 1.0; control point CumulativeMetersetWeight
    ///     is the normalized cumulative weight in [0,1] (first CP 0, last CP 1).
    ///   - Fraction group BeamMeterset is machine MU per fraction: arc MU (weight
    ///     units) x Plan::machineMuPerWeight().
    ///   - MLCX LeafJawPositions are [bankA..., bankB...] in mm at isocenter,
    ///     matching the LeafPositionBoundaries ordering read by DicomImporter.
    ///   - Multi-arc plans are multiple DYNAMIC beams in one fraction group.
    bool exportVmatPlan(const Plan& plan,
                        const ArcSequenceResult& sequence,
                        const DicomContext& context,
                        const std::string& outputDir,
                        std::string* outSOPInstanceUID = nullptr);

    /// Export a dose volume as a DICOM RT Dose file.
    /// @param dose       Dose matrix (values in Gy).
    /// @param context    DICOM context from the original import (for UIDs).
    /// @param outputDir  Directory where the RD.*.dcm file will be written.
    /// @param label      Optional comment string stored in DoseComment tag.
    /// @param referencedRTPlanSOPInstanceUID  Optional SOP Instance UID of an RT Plan
    ///                                        exported alongside this dose; when set,
    ///                                        a Referenced RT Plan Sequence is written
    ///                                        (required by the RT Dose IOD when
    ///                                        DoseSummationType is PLAN).
    bool exportRTDose(const DoseMatrix& dose,
                      const DicomContext& context,
                      const std::string& outputDir,
                      const std::string& label = "",
                      const std::string& referencedRTPlanSOPInstanceUID = "");

    /// Generate a new DICOM UID using DCMTK's UID generator.
    /// Returns an empty string when DCMTK is not available.
    static std::string generateUID();
};

} // namespace optirad
