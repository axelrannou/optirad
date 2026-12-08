#include "DicomExporter.hpp"
#include "utils/Logger.hpp"

#include <filesystem>
#include <sstream>
#include <iomanip>
#include <ctime>
#include <algorithm>
#include <cstring>

#ifdef OPTIRAD_HAS_DCMTK
#include <dcmtk/dcmdata/dctk.h>
#include <dcmtk/dcmdata/dcuid.h>
#include <dcmtk/dcmdata/dcfilefo.h>
#include <dcmtk/dcmdata/dcdeftag.h>
#include <dcmtk/dcmdata/dcsequen.h>
#include <dcmtk/dcmdata/dcitem.h>
#include <dcmtk/dcmdata/dcvrus.h>
#endif

namespace optirad {

// ─────────────────────── helpers ───────────────────────

/// Format a double as a DICOM DS (Decimal String) value.
static std::string toDS(double v, int precision = 6) {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(precision) << v;
    // Strip trailing zeros after decimal point
    std::string s = ss.str();
    auto dot = s.find('.');
    if (dot != std::string::npos) {
        size_t last = s.find_last_not_of('0');
        if (last != std::string::npos && last > dot)
            s = s.substr(0, last + 1);
        else if (last == dot)
            s = s.substr(0, dot);
    }
    return s;
}

/// Format a vector of doubles as a backslash-separated DICOM DS multi-value.
static std::string toDSMulti(const std::vector<double>& vals, int precision = 6) {
    std::string out;
    for (size_t i = 0; i < vals.size(); ++i) {
        if (i > 0) out += '\\';
        out += toDS(vals[i], precision);
    }
    return out;
}

/// Wrap an angle to [0, 360), the range DICOM gantry/couch angles use.
static double wrap360export(double a) {
    double w = std::fmod(a, 360.0);
    if (w < 0.0) w += 360.0;
    return w;
}

/// YYYYMMDD from current local time.
static std::string currentDate() {
    std::time_t t = std::time(nullptr);
    std::tm* tm = std::localtime(&t);
    char buf[16];
    std::strftime(buf, sizeof(buf), "%Y%m%d", tm);
    return buf;
}

/// HHMMSS from current local time.
static std::string currentTime() {
    std::time_t t = std::time(nullptr);
    std::tm* tm = std::localtime(&t);
    char buf[16];
    std::strftime(buf, sizeof(buf), "%H%M%S", tm);
    return buf;
}

#ifdef OPTIRAD_HAS_DCMTK
/// Write the modules shared by both RT Plan exports (step-and-shoot and VMAT):
/// Patient, General Study, RT Series, General Equipment, Frame of Reference,
/// SOP Common, RT General Plan, and the Referenced Structure Set Sequence.
static void writeRtPlanHeader(DcmDataset* ds,
                              const optirad::Plan& plan,
                              const optirad::DicomContext& context,
                              const std::string& sopInstanceUID,
                              const std::string& seriesInstanceUID,
                              const std::string& today,
                              const std::string& now)
{
    std::string patientName, patientID;
    if (plan.getPatientData() && plan.getPatientData()->getPatient()) {
        patientName = plan.getPatientData()->getPatient()->getName();
        patientID   = plan.getPatientData()->getPatient()->getID();
    }

    // ── Patient Module ──
    ds->putAndInsertString(DCM_PatientName,      patientName.c_str());
    ds->putAndInsertString(DCM_PatientID,        patientID.c_str());
    ds->putAndInsertString(DCM_PatientBirthDate, context.patientBirthDate.c_str());
    ds->putAndInsertString(DCM_PatientSex,       context.patientSex.c_str());

    // ── General Study Module ──
    std::string studyUID = context.studyInstanceUID.empty() ? optirad::DicomExporter::generateUID() : context.studyInstanceUID;
    ds->putAndInsertString(DCM_StudyInstanceUID, studyUID.c_str());
    ds->putAndInsertString(DCM_StudyDate,        context.studyDate.empty() ? today.c_str() : context.studyDate.c_str());
    ds->putAndInsertString(DCM_StudyTime,        context.studyTime.empty() ? now.c_str()   : context.studyTime.c_str());
    ds->putAndInsertString(DCM_AccessionNumber,  "");
    ds->putAndInsertString(DCM_StudyID,          "1");

    // ── RT Series Module ──
    ds->putAndInsertString(DCM_SeriesInstanceUID, seriesInstanceUID.c_str());
    ds->putAndInsertString(DCM_SeriesNumber,      "1");
    ds->putAndInsertString(DCM_Modality,          "RTPLAN");

    // ── General Equipment Module ──
    ds->putAndInsertString(DCM_Manufacturer, "OptiRad");

    // ── Frame of Reference Module ──
    std::string forUID = context.frameOfReferenceUID.empty() ? optirad::DicomExporter::generateUID() : context.frameOfReferenceUID;
    ds->putAndInsertString(DCM_FrameOfReferenceUID,       forUID.c_str());
    ds->putAndInsertString(DCM_PositionReferenceIndicator, "");

    // ── SOP Common Module ──
    ds->putAndInsertString(DCM_SOPClassUID,           UID_RTPlanStorage);
    ds->putAndInsertString(DCM_SOPInstanceUID,        sopInstanceUID.c_str());
    ds->putAndInsertString(DCM_InstanceCreationDate,  today.c_str());
    ds->putAndInsertString(DCM_InstanceCreationTime,  now.c_str());
    ds->putAndInsertString(DCM_SpecificCharacterSet,  "ISO_IR 6");

    // ── RT General Plan Module ──
    // RTPlanLabel is type 1: never leave it empty.
    const std::string planName = plan.getName().empty() ? std::string("OptiRad") : plan.getName();
    ds->putAndInsertString(DCM_RTPlanLabel, planName.substr(0, 16).c_str()); // max 16 chars
    ds->putAndInsertString(DCM_RTPlanName,     planName.c_str());
    ds->putAndInsertString(DCM_RTPlanGeometry, "PATIENT");
    ds->putAndInsertString(DCM_RTPlanDate,     today.c_str());
    ds->putAndInsertString(DCM_RTPlanTime,     now.c_str());

    // ── Referenced Structure Set Sequence ──
    // Type 1C with RTPlanGeometry = PATIENT: a checker rejects a plan without
    // it. We warn loudly rather than refuse so standalone exports (no import
    // context available) still produce a file — see docs/io.md.
    if (!context.rtStructSOPInstanceUID.empty()) {
        auto* refSSSeq = new DcmSequenceOfItems(DCM_ReferencedStructureSetSequence);
        auto* refSSItem = new DcmItem();
        refSSItem->putAndInsertString(DCM_ReferencedSOPClassUID,    UID_RTStructureSetStorage);
        refSSItem->putAndInsertString(DCM_ReferencedSOPInstanceUID, context.rtStructSOPInstanceUID.c_str());
        refSSSeq->insert(refSSItem);
        ds->insert(refSSSeq, OFTrue);
    } else {
        Logger::warn("DicomExporter: no RT Structure Set SOP Instance UID in the DICOM context — "
                     "writing RTPlanGeometry PATIENT without ReferencedStructureSetSequence "
                     "(type 1C); DICOM conformance checkers will flag this file");
    }
}

/// Isocenter (LPS mm) of the plan as a DICOM DS triple, from the STF properties.
/// Both RT Plan exports use it for the dataset-level Dose Reference Sequence; a
/// static plan's beams share one isocenter and a dynamic plan's arcs do too, so
/// the first entry is the right reference for both.
static std::string isocenterDS(const optirad::Plan& plan) {
    const auto& isoCenters = plan.getStfProperties().isoCenters;
    if (isoCenters.empty()) return "0\\0\\0";
    const auto& p = isoCenters.front();
    return toDS(p[0]) + "\\" + toDS(p[1]) + "\\" + toDS(p[2]);
}

/// Tolerance Table Sequence (300A,0040): one table referenced by every beam of
/// both exports (300C,00A0). Values from the TrueBeam spec / Eclipse's tolerance
/// table; they describe machine delivery accuracy, not the delivery technique,
/// so the static and the dynamic path share the identical table.
static void writeToleranceTableSequence(DcmDataset* ds) {
    auto* tolSeq = new DcmSequenceOfItems(DCM_ToleranceTableSequence);
    auto* tol = new DcmItem();
    tol->putAndInsertString(DCM_ToleranceTableNumber, "1");
    tol->putAndInsertString(DCM_ToleranceTableLabel, "OptiRad");
    tol->putAndInsertString(DCM_GantryAngleTolerance, "0.1");
    tol->putAndInsertString(DCM_BeamLimitingDeviceAngleTolerance, "0.1");
    auto* bldTolSeq = new DcmSequenceOfItems(DCM_BeamLimitingDeviceToleranceSequence);
    for (const char* dev : {"ASYMX", "ASYMY", "MLCX"}) {
        auto* bldTol = new DcmItem();
        bldTol->putAndInsertString(DCM_RTBeamLimitingDeviceType, dev);
        bldTol->putAndInsertString(DCM_BeamLimitingDevicePositionTolerance,
                                   std::string(dev) == "MLCX" ? "2" : "1");
        bldTolSeq->insert(bldTol);
    }
    tol->insert(bldTolSeq, OFTrue);
    tol->putAndInsertString(DCM_PatientSupportAngleTolerance, "1");
    tolSeq->insert(tol);
    ds->insert(tolSeq, OFTrue);
}

/// Patient Setup Sequence (300A,0180): a single setup referenced by every beam of
/// both exports (300C,006A). The position comes from the CT series
/// (DicomContext::patientPosition, "HFS" when the CT does not state one); it is
/// never invented here, since asserting the wrong position is worse than the tag
/// being absent.
static void writePatientSetupSequence(DcmDataset* ds, const std::string& patientPosition) {
    auto* setupSeq = new DcmSequenceOfItems(DCM_PatientSetupSequence);
    auto* setup = new DcmItem();
    setup->putAndInsertString(DCM_PatientSetupNumber, "1");
    setup->putAndInsertString(DCM_PatientSetupLabel, patientPosition.c_str());
    setup->putAndInsertString(DCM_PatientPosition, patientPosition.c_str());
    setupSeq->insert(setup);
    ds->insert(setupSeq, OFTrue);
}

/// Dose Reference Sequence (300A,0010): the isocenter as a COORDINATES target
/// carrying the prescription. Written only when the plan has a prescription
/// (Target Prescription Dose is type 1C under DoseReferenceType TARGET, so an
/// empty prescription would produce a non-conformant item); both exports use it
/// unchanged.
static void writeDoseReferenceSequence(DcmDataset* ds, const std::string& isoStr,
                                       double prescribedDose) {
    if (!(prescribedDose > 0.0)) return;
    auto* drSeq = new DcmSequenceOfItems(DCM_DoseReferenceSequence);
    auto* dr = new DcmItem();
    dr->putAndInsertString(DCM_DoseReferenceNumber, "1");
    dr->putAndInsertString(DCM_DoseReferenceUID, optirad::DicomExporter::generateUID().c_str());
    dr->putAndInsertString(DCM_DoseReferenceStructureType, "COORDINATES");
    dr->putAndInsertString(DCM_DoseReferenceDescription, "Isocenter");
    dr->putAndInsertString(DCM_DoseReferencePointCoordinates, isoStr.c_str());
    dr->putAndInsertString(DCM_DoseReferenceType, "TARGET");
    dr->putAndInsertString(DCM_TargetPrescriptionDose, toDS(prescribedDose).c_str());
    drSeq->insert(dr);
    ds->insert(drSeq, OFTrue);
}

/// Presence check for the mandatory attributes each export intends to write.
///
/// putAndInsert* return codes are ignored at the call sites (the pre-existing
/// house style), so a silent failure would produce a non-conformant file. This
/// pass runs over the finished dataset before saveFile and logs every expected
/// tag that is missing. The lists are exactly what each export writes, so a
/// pass here means the intended attributes are all present.
static bool validateRtPlanTags(DcmDataset* ds,
                               const std::vector<DcmTagKey>& topLevel,
                               const std::vector<DcmTagKey>& perBeam,
                               const std::vector<DcmTagKey>& perControlPoint,
                               const char* what)
{
    bool ok = true;
    DcmElement* elt = nullptr;
    for (const auto& key : topLevel)
        if (ds->findAndGetElement(key, elt).bad() || !elt) {
            Logger::error(std::string("DicomExporter: ") + what +
                          " is missing mandatory tag " + DcmTag(key).getTagName());
            ok = false;
        }

    DcmSequenceOfItems* beamSeq = nullptr;
    if (ds->findAndGetSequence(DCM_BeamSequence, beamSeq).bad() || !beamSeq) {
        Logger::error(std::string("DicomExporter: ") + what + " has no BeamSequence");
        return false;
    }
    const unsigned long nBeams = beamSeq->card();
    for (unsigned long b = 0; b < nBeams; ++b) {
        DcmItem* beamItem = OFstatic_cast(DcmItem*, beamSeq->getItem(b));
        if (!beamItem) continue;
        for (const auto& key : perBeam)
            if (beamItem->findAndGetElement(key, elt).bad() || !elt) {
                Logger::error(std::string("DicomExporter: ") + what + " beam " +
                              std::to_string(b + 1) + " is missing mandatory tag " + DcmTag(key).getTagName());
                ok = false;
            }
        DcmSequenceOfItems* cpSeq = nullptr;
        if (beamItem->findAndGetSequence(DCM_ControlPointSequence, cpSeq).good() && cpSeq) {
            const unsigned long nCP = cpSeq->card();
            for (unsigned long c = 0; c < nCP; ++c) {
                DcmItem* cp = OFstatic_cast(DcmItem*, cpSeq->getItem(c));
                if (!cp) continue;
                for (const auto& key : perControlPoint)
                    if (cp->findAndGetElement(key, elt).bad() || !elt) {
                        Logger::error(std::string("DicomExporter: ") + what + " beam " +
                                      std::to_string(b + 1) + " CP " + std::to_string(c) +
                                      " is missing mandatory tag " + DcmTag(key).getTagName());
                        ok = false;
                    }
            }
        }
    }
    return ok;
}

// Mandatory tags both RT Plan exports write at dataset level (type 1/2 of the
// Patient, Study, Series, Equipment, Frame of Reference, SOP Common and RT
// General Plan modules, plus the module sequences). DoseReferenceSequence is
// deliberately absent: it is conditional on the plan having a prescription.
static const std::vector<DcmTagKey> kRtPlanTopLevelTags = {
    DCM_PatientName, DCM_PatientID, DCM_PatientBirthDate, DCM_PatientSex,
    DCM_StudyInstanceUID, DCM_StudyDate, DCM_StudyTime, DCM_AccessionNumber, DCM_StudyID,
    DCM_SeriesInstanceUID, DCM_SeriesNumber, DCM_Modality,
    DCM_Manufacturer,
    DCM_FrameOfReferenceUID, DCM_PositionReferenceIndicator,
    DCM_SOPClassUID, DCM_SOPInstanceUID, DCM_InstanceCreationDate, DCM_InstanceCreationTime,
    DCM_SpecificCharacterSet,
    DCM_RTPlanLabel, DCM_RTPlanName, DCM_RTPlanGeometry, DCM_RTPlanDate, DCM_RTPlanTime,
    DCM_ToleranceTableSequence, DCM_PatientSetupSequence,
    DCM_FractionGroupSequence, DCM_BeamSequence,
};

// Beam-level tags shared by the static and dynamic exports. Every beam
// references the single tolerance table and patient setup both exports write.
static const std::vector<DcmTagKey> kRtPlanBeamTags = {
    DCM_BeamNumber, DCM_BeamName, DCM_BeamDescription, DCM_BeamType,
    DCM_RadiationType, DCM_TreatmentDeliveryType, DCM_TreatmentMachineName,
    DCM_PrimaryDosimeterUnit, DCM_SourceAxisDistance,
    DCM_ReferencedToleranceTableNumber, DCM_ReferencedPatientSetupNumber,
    DCM_NumberOfWedges, DCM_NumberOfCompensators, DCM_NumberOfBoli, DCM_NumberOfBlocks,
    DCM_FinalCumulativeMetersetWeight, DCM_NumberOfControlPoints,
    DCM_BeamLimitingDeviceSequence, DCM_ControlPointSequence,
};

static const std::vector<DcmTagKey> kRtPlanControlPointTags = {
    DCM_ControlPointIndex, DCM_GantryAngle, DCM_CumulativeMetersetWeight,
    DCM_BeamLimitingDevicePositionSequence,
};

#endif

// ─────────────────────── public API ───────────────────────

std::string DicomExporter::generateUID() {
#ifdef OPTIRAD_HAS_DCMTK
    char uid[128];
    dcmGenerateUniqueIdentifier(uid, SITE_INSTANCE_UID_ROOT);
    return std::string(uid);
#else
    return "";
#endif
}

bool DicomExporter::exportRTPlan(const Plan& plan,
                                  const Stf& stf,
                                  const std::vector<LeafSequenceResult>& sequences,
                                  const DicomContext& context,
                                  const std::string& outputDir,
                                  std::string* outSOPInstanceUID)
{
#ifndef OPTIRAD_HAS_DCMTK
    Logger::error("DicomExporter: DCMTK not available — cannot export RT Plan");
    return false;
#else
    namespace fs = std::filesystem;

    if (sequences.empty()) {
        Logger::error("DicomExporter: no leaf sequencing results provided");
        return false;
    }
    if (stf.isEmpty()) {
        Logger::error("DicomExporter: Stf is empty");
        return false;
    }

    // Ensure output directory exists
    if (!fs::exists(outputDir)) {
        std::error_code ec;
        if (!fs::create_directories(outputDir, ec)) {
            Logger::error("DicomExporter: cannot create output directory: " + outputDir
                          + " (" + ec.message() + ")");
            return false;
        }
    }

    // ── Build a map from beamIndex → LeafSequenceResult ──
    std::vector<const LeafSequenceResult*> seqByBeam(stf.getCount(), nullptr);
    for (const auto& seq : sequences) {
        if (seq.beamIndex < stf.getCount())
            seqByBeam[seq.beamIndex] = &seq;
    }

    // ── SOP Instance UID (new for this file) ──
    const std::string sopInstanceUID = generateUID();
    const std::string seriesInstanceUID = generateUID();
    const std::string today = currentDate();
    const std::string now   = currentTime();

    // ─────────────────────── DICOM dataset ───────────────────────
    DcmFileFormat fileFormat;
    DcmDataset* ds = fileFormat.getDataset();

    writeRtPlanHeader(ds, plan, context, sopInstanceUID, seriesInstanceUID, today, now);

    // Tolerance table, patient setup and dose reference modules: the same
    // helpers the VMAT export calls, so both paths emit identical content and
    // every beam (static or dynamic) references table 1 / setup 1.
    {
        const std::string isoStr = isocenterDS(plan);
        writeToleranceTableSequence(ds);
        writePatientSetupSequence(ds, context.patientPosition);
        writeDoseReferenceSequence(ds, isoStr, plan.getPrescribedDose());
    }

    // ─────────────────────── Fraction Group Sequence ───────────────────────
    {
        auto* fgSeq = new DcmSequenceOfItems(DCM_FractionGroupSequence);
        auto* fgItem = new DcmItem();

        fgItem->putAndInsertString(DCM_FractionGroupNumber,        "1");
        fgItem->putAndInsertString(DCM_NumberOfFractionsPlanned,   std::to_string(plan.getNumOfFractions()).c_str());
        fgItem->putAndInsertString(DCM_NumberOfBeams,              std::to_string(stf.getCount()).c_str());
        fgItem->putAndInsertString(DCM_NumberOfBrachyApplicationSetups, "0");

        // Referenced Beam Sequence (one item per beam)
        auto* refBeamSeq = new DcmSequenceOfItems(DCM_ReferencedBeamSequence);
        for (size_t i = 0; i < stf.getCount(); ++i) {
            auto* rbItem = new DcmItem();
            rbItem->putAndInsertString(DCM_ReferencedBeamNumber,
                                       std::to_string(static_cast<int>(i) + 1).c_str());

            // Segment weights deliver the whole course; BeamMeterset is machine MU per fraction.
            // Control point cumulative weights stay relative (DICOM scales them by BeamMeterset).
            double meterset = 0.0;
            if (seqByBeam[i]) meterset = seqByBeam[i]->totalMU * plan.machineMuPerWeight();
            rbItem->putAndInsertString(DCM_BeamMeterset, toDS(meterset).c_str());

            refBeamSeq->insert(rbItem);
        }
        fgItem->insert(refBeamSeq, OFTrue);

        fgSeq->insert(fgItem);
        ds->insert(fgSeq, OFTrue);
    }

    // ─────────────────────── Beam Sequence ───────────────────────
    {
        auto* beamSeq = new DcmSequenceOfItems(DCM_BeamSequence);

        for (size_t beamIdx = 0; beamIdx < stf.getCount(); ++beamIdx) {
            const Beam* beam = stf.getBeam(beamIdx);
            if (!beam) continue;

            const LeafSequenceResult* seq = seqByBeam[beamIdx];
            int numSegments = (seq && !seq->segments.empty())
                              ? static_cast<int>(seq->segments.size()) : 0;
            int numCP       = 2 * numSegments; // step-and-shoot: 2 CPs per segment

            auto* beamItem = new DcmItem();

            // ── Beam identification ──
            beamItem->putAndInsertString(DCM_BeamNumber,
                std::to_string(static_cast<int>(beamIdx) + 1).c_str());
            beamItem->putAndInsertString(DCM_BeamName,
                ("Beam_" + std::to_string(static_cast<int>(beamIdx) + 1)).c_str());
            std::string beamDesc = "Gantry " + toDS(beam->getGantryAngle(), 1) + " Couch " + toDS(beam->getCouchAngle(), 1);
            beamItem->putAndInsertString(DCM_BeamDescription, beamDesc.c_str());
            beamItem->putAndInsertString(DCM_BeamType,              "STATIC");
            beamItem->putAndInsertString(DCM_RadiationType,         "PHOTON");
            beamItem->putAndInsertString(DCM_TreatmentDeliveryType, "TREATMENT");
            beamItem->putAndInsertString(DCM_TreatmentMachineName,
                plan.getMachine().getName().substr(0, 16).c_str());
            beamItem->putAndInsertString(DCM_PrimaryDosimeterUnit,  "MU");
            beamItem->putAndInsertString(DCM_SourceAxisDistance,
                toDS(beam->getSAD()).c_str());
            // Same single tolerance table and setup as the dynamic export.
            beamItem->putAndInsertString(DCM_ReferencedToleranceTableNumber, "1");
            beamItem->putAndInsertString(DCM_ReferencedPatientSetupNumber, "1");

            // ── Counts (mandatory attributes) ──
            beamItem->putAndInsertString(DCM_NumberOfWedges,       "0");
            beamItem->putAndInsertString(DCM_NumberOfCompensators, "0");
            beamItem->putAndInsertString(DCM_NumberOfBoli,         "0");
            beamItem->putAndInsertString(DCM_NumberOfBlocks,       "0");
            beamItem->putAndInsertString(DCM_FinalCumulativeMetersetWeight,
                toDS(seq ? seq->totalMU : 0.0).c_str());
            beamItem->putAndInsertString(DCM_NumberOfControlPoints,
                std::to_string(numCP).c_str());

            // ── Beam Limiting Device Sequence (static geometry) ──
            {
                auto* bldSeq = new DcmSequenceOfItems(DCM_BeamLimitingDeviceSequence);

                // ASYMX jaw
                auto* asymx = new DcmItem();
                asymx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMX");
                asymx->putAndInsertString(DCM_NumberOfLeafJawPairs,     "1");
                bldSeq->insert(asymx);

                // ASYMY jaw
                auto* asymy = new DcmItem();
                asymy->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMY");
                asymy->putAndInsertString(DCM_NumberOfLeafJawPairs,     "1");
                bldSeq->insert(asymy);

                // MLCX — include Leaf Position Boundaries if available
                if (seq && !seq->leafPairBoundariesZ.empty()) {
                    auto* mlcx = new DcmItem();
                    mlcx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "MLCX");
                    int numLeafPairs = static_cast<int>(seq->leafPairBoundariesZ.size()) - 1;
                    mlcx->putAndInsertString(DCM_NumberOfLeafJawPairs,
                        std::to_string(numLeafPairs).c_str());
                    mlcx->putAndInsertString(DCM_LeafPositionBoundaries,
                        toDSMulti(seq->leafPairBoundariesZ).c_str());
                    bldSeq->insert(mlcx);
                } else if (seq && !seq->segments.empty() && !seq->segments[0].bankA.empty()) {
                    // Fallback: infer boundaries from bankA size and bixel width
                    int numLeafPairs = static_cast<int>(seq->segments[0].bankA.size());
                    auto* mlcx = new DcmItem();
                    mlcx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "MLCX");
                    mlcx->putAndInsertString(DCM_NumberOfLeafJawPairs,
                        std::to_string(numLeafPairs).c_str());
                    bldSeq->insert(mlcx);
                }

                beamItem->insert(bldSeq, OFTrue);
            }

            // ── Control Point Sequence (2 CPs per aperture segment) ──
            if (numCP > 0 && seq) {
                auto* cpSeq = new DcmSequenceOfItems(DCM_ControlPointSequence);

                // Beam isocenter (from beam geometry)
                const Vec3& iso = beam->getIsocenter();
                std::string isoStr = toDS(iso[0]) + "\\" + toDS(iso[1]) + "\\" + toDS(iso[2]);

                // Nominal beam energy (from first ray)
                double energy = 6.0;
                if (!beam->getRays().empty())
                    energy = beam->getRays()[0].getEnergy();

                std::string gantryAngleStr = toDS(beam->getGantryAngle(), 4);
                std::string couchAngleStr  = toDS(beam->getCouchAngle(), 4);

                double cumulativeMU = 0.0;

                for (int s = 0; s < numSegments; ++s) {
                    const Aperture& seg = seq->segments[static_cast<size_t>(s)];
                    double segMU = seg.weight;

                    // Compute jaw extent from current segment's leaf positions
                    double jawXmin = 0.0, jawXmax = 0.0;
                    double jawYmin = 0.0, jawYmax = 0.0;

                    if (!seg.bankA.empty() && !seg.bankB.empty()) {
                        jawXmin = *std::min_element(seg.bankA.begin(), seg.bankA.end());
                        jawXmax = *std::max_element(seg.bankB.begin(), seg.bankB.end());
                    }
                    if (!seq->leafPairBoundariesZ.empty()) {
                        jawYmin = seq->leafPairBoundariesZ.front();
                        jawYmax = seq->leafPairBoundariesZ.back();
                    }

                    // Build MLCX position string: [bankA[0..N-1], bankB[0..N-1]]
                    std::string mlcPositions;
                    {
                        std::vector<double> allPos;
                        allPos.insert(allPos.end(), seg.bankA.begin(), seg.bankA.end());
                        allPos.insert(allPos.end(), seg.bankB.begin(), seg.bankB.end());
                        mlcPositions = toDSMulti(allPos, 2);
                    }

                    // ── CP start (index 2*s) ──
                    {
                        auto* cp = new DcmItem();
                        cp->putAndInsertString(DCM_ControlPointIndex,
                            std::to_string(2 * s).c_str());
                        // Full beam geometry is only required in the first CP,
                        // but we write it in every start CP for robustness.
                        cp->putAndInsertString(DCM_NominalBeamEnergy,     toDS(energy, 2).c_str());
                        cp->putAndInsertString(DCM_GantryAngle,           gantryAngleStr.c_str());
                        cp->putAndInsertString(DCM_GantryRotationDirection,"NONE");
                        cp->putAndInsertString(DCM_BeamLimitingDeviceAngle,"0");
                        cp->putAndInsertString(DCM_BeamLimitingDeviceRotationDirection, "NONE");
                        cp->putAndInsertString(DCM_PatientSupportAngle,   couchAngleStr.c_str());
                        cp->putAndInsertString(DCM_PatientSupportRotationDirection, "NONE");
                        cp->putAndInsertString(DCM_TableTopEccentricAngle,"0");
                        cp->putAndInsertString(DCM_TableTopEccentricRotationDirection, "NONE");
                        cp->putAndInsertString(DCM_TableTopVerticalPosition,    "");
                        cp->putAndInsertString(DCM_TableTopLongitudinalPosition, "");
                        cp->putAndInsertString(DCM_TableTopLateralPosition,     "");
                        cp->putAndInsertString(DCM_IsocenterPosition,     isoStr.c_str());
                        cp->putAndInsertString(DCM_CumulativeMetersetWeight,
                            toDS(cumulativeMU).c_str());

                        // Beam Limiting Device Position Sequence
                        auto* bldpSeq = new DcmSequenceOfItems(DCM_BeamLimitingDevicePositionSequence);

                        auto* jawX = new DcmItem();
                        jawX->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMX");
                        jawX->putAndInsertString(DCM_LeafJawPositions,
                            (toDS(jawXmin, 2) + "\\" + toDS(jawXmax, 2)).c_str());
                        bldpSeq->insert(jawX);

                        auto* jawY = new DcmItem();
                        jawY->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMY");
                        jawY->putAndInsertString(DCM_LeafJawPositions,
                            (toDS(jawYmin, 2) + "\\" + toDS(jawYmax, 2)).c_str());
                        bldpSeq->insert(jawY);

                        if (!seg.bankA.empty()) {
                            auto* mlcx = new DcmItem();
                            mlcx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "MLCX");
                            mlcx->putAndInsertString(DCM_LeafJawPositions, mlcPositions.c_str());
                            bldpSeq->insert(mlcx);
                        }

                        cp->insert(bldpSeq, OFTrue);
                        cpSeq->insert(cp);
                    }

                    cumulativeMU += segMU;

                    // ── CP end (index 2*s + 1) ──
                    {
                        auto* cp = new DcmItem();
                        cp->putAndInsertString(DCM_ControlPointIndex,
                            std::to_string(2 * s + 1).c_str());
                        cp->putAndInsertString(DCM_CumulativeMetersetWeight,
                            toDS(cumulativeMU).c_str());

                        // Repeat device positions at end of segment (required by some viewers)
                        auto* bldpSeq = new DcmSequenceOfItems(DCM_BeamLimitingDevicePositionSequence);

                        auto* jawX = new DcmItem();
                        jawX->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMX");
                        jawX->putAndInsertString(DCM_LeafJawPositions,
                            (toDS(jawXmin, 2) + "\\" + toDS(jawXmax, 2)).c_str());
                        bldpSeq->insert(jawX);

                        auto* jawY = new DcmItem();
                        jawY->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMY");
                        jawY->putAndInsertString(DCM_LeafJawPositions,
                            (toDS(jawYmin, 2) + "\\" + toDS(jawYmax, 2)).c_str());
                        bldpSeq->insert(jawY);

                        if (!seg.bankA.empty()) {
                            auto* mlcx = new DcmItem();
                            mlcx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "MLCX");
                            mlcx->putAndInsertString(DCM_LeafJawPositions, mlcPositions.c_str());
                            bldpSeq->insert(mlcx);
                        }

                        cp->insert(bldpSeq, OFTrue);
                        cpSeq->insert(cp);
                    }
                }

                beamItem->insert(cpSeq, OFTrue);
            }

            beamSeq->insert(beamItem);
        }

        ds->insert(beamSeq, OFTrue);
    }

    // Static export: end-of-segment CPs carry only index, weight and device
    // positions (the gantry does not move between them).
    if (!validateRtPlanTags(ds, kRtPlanTopLevelTags, kRtPlanBeamTags,
                            {DCM_ControlPointIndex, DCM_CumulativeMetersetWeight,
                             DCM_BeamLimitingDevicePositionSequence},
                            "RT Plan"))
        return false;

    // ── Write the file ──
    std::string filename = (fs::path(outputDir) / ("RP." + sopInstanceUID + ".dcm")).string();

    OFCondition status = fileFormat.saveFile(filename.c_str(), EXS_LittleEndianExplicit,
                                             EET_ExplicitLength, EGL_recalcGL,
                                             EPD_withoutPadding,
                                             OFstatic_cast(Uint32, 0),
                                             OFstatic_cast(Uint32, 0),
                                             EWM_fileformat);
    if (status.bad()) {
        Logger::error("DicomExporter: failed to save RT Plan: " + std::string(status.text()));
        return false;
    }

    Logger::info("DicomExporter: RT Plan written to " + filename);
    if (outSOPInstanceUID) *outSOPInstanceUID = sopInstanceUID;
    return true;
#endif
}

// ─────────────────────── VMAT (dynamic arc) export ───────────────────────
//
// Conventions (DICOM PS3.3 C.8.8.14; the control point layout is selectable
// and the default is OptiRad-specific — see docs/io.md before changing any of
// this):
//   * One BeamSequence item (BeamType DYNAMIC) per arc, all referenced from a
//     single FractionGroup; BeamNumbers are sequential. This is the same
//     representation the Eclipse plans in data/dicom use (N DYNAMIC beams, no
//     session attributes).
//   * FinalCumulativeMetersetWeight = 1.0 and control point
//     CumulativeMetersetWeight is the normalized cumulative weight in [0,1]:
//     first CP 0, last CP 1 (normative). Delivered MU at a CP is
//     BeamMeterset x weight, so FractionGroup BeamMeterset carries the arc's
//     machine MU per fraction (arc MU in weight units x machineMuPerWeight()).
//   * Control points use one of two layouts (DicomContext::vmatCentreAngleLayout):
//     - pair-boundary (default, 2 x slices CPs): CP 0 sits at the arc start
//       angle with weight 0 and the first slice's aperture. For slice k, CP
//       2k+1 sits at the slice's end (boundary) angle with its cumulative
//       weight and its own aperture; CP 2k+2 repeats that angle and weight
//       with the next slice's aperture. The gantry "holds" at each boundary
//       while the MLC moves at zero dose. This is the proven-round-trip
//       layout: it reconstructs exactly under either midpoint or Voronoi
//       aperture sampling.
//     - centre-angle (Eclipse-compatible, slices + 2 CPs): one CP per slice at
//       its centre angle carrying the cumulative weight delivered through the
//       slice, plus CPs at the arc start (weight 0) and stop (weight 1). Loss-
//       less re-import relies on the Voronoi/boundary-interval sampler in
//       ImportedPlanConverter::toArcSequence; export logs a warning.
//   * Geometry attributes (energy, dose rate, collimator, couch, isocenter) are
//     written in CP 0 only; readers carry them forward.
//   * MLCX LeafJawPositions = [bankA..., bankB...] in mm at isocenter, ordered
//     like LeafPositionBoundaries (Leaf 1 first). Jaws bound the aperture so
//     that clamping leaves to jaws cannot change it (per-CP jaws are an
//     OptiRad artifact — we do not model jaws; see docs/io.md).
//   * Tolerances use ToleranceTableSequence (300A,0040). The RT Plan IOD has no
//     session module (session structures live in the Treatment Record IODs,
//     C.8.8.19/C.8.8.21), and DCMTK 3.6.6 has no DRTTreatmentSessionSequence
//     class outside ion beam; N DYNAMIC beams in one FractionGroup is what
//     Eclipse's own RTPLANs contain.
bool DicomExporter::exportVmatPlan(const Plan& plan,
                                   const ArcSequenceResult& sequence,
                                   const DicomContext& context,
                                   const std::string& outputDir,
                                   std::string* outSOPInstanceUID)
{
#ifndef OPTIRAD_HAS_DCMTK
    Logger::error("DicomExporter: DCMTK not available — cannot export RT Plan");
    return false;
#else
    namespace fs = std::filesystem;

    if (sequence.controlPoints.empty()) {
        Logger::error("DicomExporter: arc sequence is empty");
        return false;
    }
    if (!plan.isVmat())
        Logger::warn("DicomExporter: exporting an arc sequence for a plan that is not in VMAT mode");

    // ── Group control points into arcs: contiguous runs of arcIndex ──
    struct ArcRun { size_t arcIndex; size_t first; size_t count; double mu; };
    std::vector<ArcRun> runs;
    for (const auto& cp : sequence.controlPoints) {
        if (runs.empty() || runs.back().arcIndex != cp.geometry.arcIndex)
            runs.push_back({cp.geometry.arcIndex, runs.empty() ? 0 : runs.back().first + runs.back().count, 0, 0.0});
        runs.back().count++;
        runs.back().mu += cp.mu;
    }
    for (const auto& run : runs)
        if (!(run.mu > 0.0))
            Logger::warn("DicomExporter: arc " + std::to_string(run.arcIndex + 1)
                         + " carries zero MU; its control points will all share weight 1");

    // One warning per export, not per arc: the layout is a property of the file.
    if (context.vmatCentreAngleLayout)
        Logger::warn("DicomExporter: centre-angle VMAT layout; lossless re-import "
                     "relies on the Voronoi sampler in ImportedPlanConverter");

    // Arc geometry: prefer the plan's VmatSettings (start/stop angles), fall
    // back to the first/last slice centre of the run when unavailable.
    auto arcSpecFor = [&plan, &sequence](const ArcRun& run) {
        ArcSpec spec;
        const auto& arcs = plan.getVmatSettings().arcs;
        if (run.arcIndex < arcs.size()) {
            spec = arcs[run.arcIndex];
        } else {
            const auto& cps = sequence.controlPoints;
            const auto& first = cps[run.first].geometry;
            const auto& last  = cps[run.first + run.count - 1].geometry;
            spec.startAngle = first.gantryAngle - 0.5 * first.width;
            spec.stopAngle  = last.gantryAngle + 0.5 * last.width;
            spec.clockwise = true;
            spec.couchAngle = first.couchAngle;
            spec.collimatorAngle = first.collimatorAngle;
            for (size_t k = run.first + 1; k < run.first + run.count; ++k)
                if (cps[k].geometry.gantryAngle < cps[k - 1].geometry.gantryAngle) { spec.clockwise = false; break; }
        }
        return spec;
    };

    const double muPerWeight = plan.machineMuPerWeight();
    const auto& machine = plan.getMachine();
    const auto& geom = machine.getGeometry();

    // Ensure output directory exists
    if (!fs::exists(outputDir)) {
        std::error_code ec;
        if (!fs::create_directories(outputDir, ec)) {
            Logger::error("DicomExporter: cannot create output directory: " + outputDir
                          + " (" + ec.message() + ")");
            return false;
        }
    }

    const std::string sopInstanceUID = generateUID();
    const std::string seriesInstanceUID = generateUID();
    const std::string today = currentDate();
    const std::string now   = currentTime();

    DcmFileFormat fileFormat;
    DcmDataset* ds = fileFormat.getDataset();
    writeRtPlanHeader(ds, plan, context, sopInstanceUID, seriesInstanceUID, today, now);

    // Isocenter (LPS mm) from the plan's STF properties.
    const std::string isoStr = isocenterDS(plan);

    // ── Tolerance Table Sequence (300A,0040) ── shared with the static export
    writeToleranceTableSequence(ds);

    // ── Patient Setup Sequence (single setup from the CT position, referenced by every arc) ──
    writePatientSetupSequence(ds, context.patientPosition);

    // ── Dose Reference Sequence (isocenter target with the prescription) ──
    writeDoseReferenceSequence(ds, isoStr, plan.getPrescribedDose());

    // ── Fraction Group Sequence: one item per arc with its MU per fraction ──
    {
        auto* fgSeq = new DcmSequenceOfItems(DCM_FractionGroupSequence);
        auto* fgItem = new DcmItem();
        fgItem->putAndInsertString(DCM_FractionGroupNumber, "1");
        fgItem->putAndInsertString(DCM_NumberOfFractionsPlanned,
                                   std::to_string(std::max(1, plan.getNumOfFractions())).c_str());
        fgItem->putAndInsertString(DCM_NumberOfBeams, std::to_string(runs.size()).c_str());
        fgItem->putAndInsertString(DCM_NumberOfBrachyApplicationSetups, "0");

        auto* refBeamSeq = new DcmSequenceOfItems(DCM_ReferencedBeamSequence);
        for (size_t a = 0; a < runs.size(); ++a) {
            auto* rbItem = new DcmItem();
            rbItem->putAndInsertString(DCM_ReferencedBeamNumber, std::to_string(a + 1).c_str());
            // Arc MU are weight units delivering the whole course; BeamMeterset
            // is machine MU per fraction (PS3.3 C.8.8.14.1 scales CP weights by it).
            rbItem->putAndInsertString(DCM_BeamMeterset, toDS(runs[a].mu * muPerWeight).c_str());
            refBeamSeq->insert(rbItem);
        }
        fgItem->insert(refBeamSeq, OFTrue);
        fgSeq->insert(fgItem);
        ds->insert(fgSeq, OFTrue);
    }

    // ── Beam Sequence: one DYNAMIC beam per arc ──
    {
        auto* beamSeq = new DcmSequenceOfItems(DCM_BeamSequence);

        for (size_t a = 0; a < runs.size(); ++a) {
            const ArcRun& run = runs[a];
            const ArcSpec arc = arcSpecFor(run);
            const auto& cps = sequence.controlPoints;

            // Leaf boundaries from the first control point of the run. A dose
            // writer must not silently drop them: without LeafPositionBoundaries
            // (type 1C with MLCX) a reader falls back to jaw-only apertures.
            const std::vector<double>& boundaries = cps[run.first].leafPairBoundariesZ;
            const size_t pairs = cps[run.first].aperture.bankA.size();
            if (pairs == 0 || boundaries.size() != pairs + 1) {
                Logger::error("DicomExporter: arc " + std::to_string(a + 1) + " has " +
                              std::to_string(pairs) + " leaf pairs but " +
                              std::to_string(boundaries.size()) +
                              " leaf boundaries — refusing to export an ambiguous MLC geometry");
                return false;
            }
            for (size_t k = run.first; k < run.first + run.count; ++k) {
                const auto& ap = cps[k].aperture;
                if (ap.bankA.size() != pairs || ap.bankB.size() != pairs) {
                    Logger::error("DicomExporter: control point " + std::to_string(k) +
                                  " has a different leaf-pair count than the arc — refusing to export");
                    return false;
                }
            }

            auto* beamItem = new DcmItem();
            beamItem->putAndInsertString(DCM_BeamNumber, std::to_string(a + 1).c_str());
            beamItem->putAndInsertString(DCM_BeamName, ("Arc_" + std::to_string(a + 1)).c_str());
            beamItem->putAndInsertString(DCM_BeamDescription,
                ("Arc " + toDS(arc.startAngle, 1) + " -> " + toDS(arc.stopAngle, 1) +
                 (arc.clockwise ? " CW" : " CC")).c_str());
            beamItem->putAndInsertString(DCM_BeamType, "DYNAMIC");
            beamItem->putAndInsertString(DCM_RadiationType, "PHOTON");
            beamItem->putAndInsertString(DCM_TreatmentDeliveryType, "TREATMENT");
            beamItem->putAndInsertString(DCM_TreatmentMachineName,
                machine.getName().substr(0, 16).c_str());
            beamItem->putAndInsertString(DCM_PrimaryDosimeterUnit, "MU");
            beamItem->putAndInsertString(DCM_SourceAxisDistance, toDS(machine.getSAD()).c_str());
            beamItem->putAndInsertString(DCM_ReferencedToleranceTableNumber, "1");
            beamItem->putAndInsertString(DCM_ReferencedPatientSetupNumber, "1");

            // Primary Fluence Mode: NON_STANDARD/"FFF" for flattening-filter-free beams.
            {
                auto* fmSeq = new DcmSequenceOfItems(DCM_PrimaryFluenceModeSequence);
                auto* fm = new DcmItem();
                if (machine.getMeta().isFFF()) {
                    fm->putAndInsertString(DCM_FluenceMode, "NON_STANDARD");
                    fm->putAndInsertString(DCM_FluenceModeID, "FFF");
                } else {
                    fm->putAndInsertString(DCM_FluenceMode, "STANDARD");
                }
                fmSeq->insert(fm);
                beamItem->insert(fmSeq, OFTrue);
            }

            beamItem->putAndInsertString(DCM_NumberOfWedges, "0");
            beamItem->putAndInsertString(DCM_NumberOfCompensators, "0");
            beamItem->putAndInsertString(DCM_NumberOfBoli, "0");
            beamItem->putAndInsertString(DCM_NumberOfBlocks, "0");
            // Normalized meterset convention: weights in [0,1], BeamMeterset in MU.
            beamItem->putAndInsertString(DCM_FinalCumulativeMetersetWeight, "1");
            // Pair-boundary layout: one CP at the arc start, then a pair of CPs
            // at every interior slice boundary (same angle and weight, the
            // apertures of the slices before and after it), then one CP at the
            // arc stop: 2 * slices CPs. Centre-angle layout (Eclipse-style):
            // one CP per slice at its centre angle plus CPs at the arc ends:
            // slices + 2 CPs. See DicomContext::vmatCentreAngleLayout.
            const bool centreAngle = context.vmatCentreAngleLayout;
            const int numCP = centreAngle ? static_cast<int>(run.count) + 2
                                          : 2 * static_cast<int>(run.count);
            beamItem->putAndInsertString(DCM_NumberOfControlPoints, std::to_string(numCP).c_str());

            // ── Beam Limiting Device Sequence (static geometry) ──
            {
                auto* bldSeq = new DcmSequenceOfItems(DCM_BeamLimitingDeviceSequence);
                auto* asymx = new DcmItem();
                asymx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMX");
                asymx->putAndInsertString(DCM_NumberOfLeafJawPairs, "1");
                bldSeq->insert(asymx);
                auto* asymy = new DcmItem();
                asymy->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMY");
                asymy->putAndInsertString(DCM_NumberOfLeafJawPairs, "1");
                bldSeq->insert(asymy);
                auto* mlcx = new DcmItem();
                mlcx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "MLCX");
                mlcx->putAndInsertString(DCM_NumberOfLeafJawPairs, std::to_string(pairs).c_str());
                mlcx->putAndInsertString(DCM_LeafPositionBoundaries, toDSMulti(boundaries).c_str());
                bldSeq->insert(mlcx);
                beamItem->insert(bldSeq, OFTrue);
            }

            // ── Control Point Sequence ──
            auto* cpSeq = new DcmSequenceOfItems(DCM_ControlPointSequence);
            const std::string gantryDir = arc.clockwise ? "CW" : "CC";

            // Emits one control point. `fullGeometry` writes the attributes a
            // reader carries forward (Eclipse writes them in CP 0 only).
            auto emitCP = [&](int index, double gantryAngle, double cumWeight,
                              const Aperture& ap, const std::vector<double>& bounds,
                              bool fullGeometry) {
                auto* cp = new DcmItem();
                cp->putAndInsertString(DCM_ControlPointIndex, std::to_string(index).c_str());
                cp->putAndInsertString(DCM_GantryAngle, toDS(wrap360export(gantryAngle), 4).c_str());
                cp->putAndInsertString(DCM_GantryRotationDirection, gantryDir.c_str());
                cp->putAndInsertString(DCM_CumulativeMetersetWeight, toDS(cumWeight).c_str());

                if (fullGeometry) {
                    cp->putAndInsertString(DCM_NominalBeamEnergy, toDS(geom.beamEnergyMV, 2).c_str());
                    cp->putAndInsertString(DCM_DoseRateSet, toDS(geom.doseRateMUPerMin, 1).c_str());
                    cp->putAndInsertString(DCM_BeamLimitingDeviceAngle, toDS(arc.collimatorAngle, 2).c_str());
                    cp->putAndInsertString(DCM_BeamLimitingDeviceRotationDirection, "NONE");
                    cp->putAndInsertString(DCM_PatientSupportAngle, toDS(wrap360export(arc.couchAngle), 2).c_str());
                    cp->putAndInsertString(DCM_PatientSupportRotationDirection, "NONE");
                    cp->putAndInsertString(DCM_TableTopEccentricAngle, "0");
                    cp->putAndInsertString(DCM_TableTopEccentricRotationDirection, "NONE");
                    cp->putAndInsertString(DCM_TableTopVerticalPosition, "");
                    cp->putAndInsertString(DCM_TableTopLongitudinalPosition, "");
                    cp->putAndInsertString(DCM_TableTopLateralPosition, "");
                    cp->putAndInsertString(DCM_IsocenterPosition, isoStr.c_str());
                }

                // Device positions: every CP carries them (a moving MLC is the
                // definition of a dynamic beam).
                // Jaws bound the aperture so that the reader's jaw clamping is a
                // no-op. They are widened to the outside of the 0.01 mm grid the
                // leaves are written on: rounding min/max to the nearest 0.01
                // could otherwise clip the aperture by up to 0.01 mm.
                double jawXmin = 0.0, jawXmax = 0.0;
                if (!ap.bankA.empty() && !ap.bankB.empty()) {
                    jawXmin = std::floor(*std::min_element(ap.bankA.begin(), ap.bankA.end()) * 100.0) / 100.0;
                    jawXmax = std::ceil(*std::max_element(ap.bankB.begin(), ap.bankB.end()) * 100.0) / 100.0;
                }
                double jawYmin = 0.0, jawYmax = 0.0;
                if (bounds.size() >= 2) {
                    jawYmin = std::floor(bounds.front() * 100.0) / 100.0;
                    jawYmax = std::ceil(bounds.back() * 100.0) / 100.0;
                }

                auto* bldpSeq = new DcmSequenceOfItems(DCM_BeamLimitingDevicePositionSequence);
                auto* jawX = new DcmItem();
                jawX->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMX");
                jawX->putAndInsertString(DCM_LeafJawPositions,
                    (toDS(jawXmin, 2) + "\\" + toDS(jawXmax, 2)).c_str());
                bldpSeq->insert(jawX);
                auto* jawY = new DcmItem();
                jawY->putAndInsertString(DCM_RTBeamLimitingDeviceType, "ASYMY");
                jawY->putAndInsertString(DCM_LeafJawPositions,
                    (toDS(jawYmin, 2) + "\\" + toDS(jawYmax, 2)).c_str());
                bldpSeq->insert(jawY);
                if (!ap.bankA.empty()) {
                    std::vector<double> allPos;
                    allPos.insert(allPos.end(), ap.bankA.begin(), ap.bankA.end());
                    allPos.insert(allPos.end(), ap.bankB.begin(), ap.bankB.end());
                    auto* mlcx = new DcmItem();
                    mlcx->putAndInsertString(DCM_RTBeamLimitingDeviceType, "MLCX");
                    mlcx->putAndInsertString(DCM_LeafJawPositions, toDSMulti(allPos, 2).c_str());
                    bldpSeq->insert(mlcx);
                }
                cp->insert(bldpSeq, OFTrue);
                cpSeq->insert(cp);
            };

            // CP 0: arc start angle, zero weight, first slice's aperture.
            const double startAngle =
                arc.angleAt(cps[run.first].geometry.offset - 0.5 * cps[run.first].geometry.width);
            emitCP(0, startAngle, 0.0, cps[run.first].aperture, cps[run.first].leafPairBoundariesZ, true);

            double cumMU = 0.0;
            for (size_t k = 0; k < run.count; ++k) {
                const auto& dcp = cps[run.first + k];
                cumMU += dcp.mu;
                const double w = run.mu > 0.0 ? cumMU / run.mu : 1.0;
                if (centreAngle) {
                    // Eclipse-style: one CP at the slice's CENTRE angle carrying
                    // the cumulative weight delivered through the slice. The
                    // reader's Voronoi sampler gives the CP exactly its slice.
                    emitCP(static_cast<int>(k + 1),
                           arc.angleAt(dcp.geometry.offset), w,
                           dcp.aperture, dcp.leafPairBoundariesZ, false);
                    continue;
                }
                // Pair-boundary: at each slice boundary, a pair of CPs at the
                // same angle and weight carrying the apertures of the slices
                // before and after it: the gantry holds and the MLC moves at
                // zero dose, so the reader reconstructs every slice with its
                // exact aperture and MU.
                const double endAngle =
                    arc.angleAt(dcp.geometry.offset + 0.5 * dcp.geometry.width);
                emitCP(static_cast<int>(2 * k + 1), endAngle, w,
                       dcp.aperture, dcp.leafPairBoundariesZ, false);
                if (k + 1 < run.count)
                    emitCP(static_cast<int>(2 * k + 2), endAngle, w,
                           cps[run.first + k + 1].aperture,
                           cps[run.first + k + 1].leafPairBoundariesZ, false);
            }
            if (centreAngle) {
                // Final CP: arc stop angle, full weight, last slice's aperture.
                const double stopAngle =
                    arc.angleAt(cps[run.first + run.count - 1].geometry.offset +
                                0.5 * cps[run.first + run.count - 1].geometry.width);
                emitCP(static_cast<int>(run.count) + 1, stopAngle, 1.0,
                       cps[run.first + run.count - 1].aperture,
                       cps[run.first + run.count - 1].leafPairBoundariesZ, false);
            }

            beamItem->insert(cpSeq, OFTrue);
            beamSeq->insert(beamItem);
        }

        ds->insert(beamSeq, OFTrue);
    }

    // Arc export: every control point carries its gantry angle and direction.
    if (!validateRtPlanTags(ds, kRtPlanTopLevelTags, kRtPlanBeamTags,
                            {DCM_ControlPointIndex, DCM_GantryAngle,
                             DCM_GantryRotationDirection, DCM_CumulativeMetersetWeight,
                             DCM_BeamLimitingDevicePositionSequence},
                            "VMAT RT Plan"))
        return false;

    // ── Write the file ──
    std::string filename = (fs::path(outputDir) / ("RP." + sopInstanceUID + ".dcm")).string();

    OFCondition status = fileFormat.saveFile(filename.c_str(), EXS_LittleEndianExplicit,
                                             EET_ExplicitLength, EGL_recalcGL,
                                             EPD_withoutPadding,
                                             OFstatic_cast(Uint32, 0),
                                             OFstatic_cast(Uint32, 0),
                                             EWM_fileformat);
    if (status.bad()) {
        Logger::error("DicomExporter: failed to save VMAT RT Plan: " + std::string(status.text()));
        return false;
    }

    Logger::info("DicomExporter: VMAT RT Plan written to " + filename);
    if (outSOPInstanceUID) *outSOPInstanceUID = sopInstanceUID;
    return true;
#endif
}

bool DicomExporter::exportRTDose(const DoseMatrix& dose,
                                  const DicomContext& context,
                                  const std::string& outputDir,
                                  const std::string& label,
                                  const std::string& referencedRTPlanSOPInstanceUID)
{
#ifndef OPTIRAD_HAS_DCMTK
    Logger::error("DicomExporter: DCMTK not available — cannot export RT Dose");
    return false;
#else
    namespace fs = std::filesystem;

    const Grid& grid = dose.getGrid();
    auto dims = grid.getDimensions();
    const size_t nx = dims[0], ny = dims[1], nz = dims[2];
    if (nx == 0 || ny == 0 || nz == 0) {
        Logger::error("DicomExporter: empty dose grid");
        return false;
    }

    // Ensure output directory exists
    if (!fs::exists(outputDir)) {
        std::error_code ec;
        if (!fs::create_directories(outputDir, ec)) {
            Logger::error("DicomExporter: cannot create output dir: " + outputDir
                          + " (" + ec.message() + ")");
            return false;
        }
    }

    const std::string sopInstanceUID  = generateUID();
    const std::string seriesInstanceUID = generateUID();
    const std::string today = currentDate();
    const std::string now   = currentTime();

    // ── Dose grid scaling: scale max dose to near UINT32_MAX ──
    double maxDose = dose.getMax();
    if (maxDose <= 0.0) maxDose = 1.0;
    const double doseGridScaling = maxDose / static_cast<double>(0xFFFFFFFEu);

    // ── Build uint32 pixel array ──
    // Grid convention (matches DicomImporter): dims[0]/at(i,..)=DICOM Rows (Y),
    // dims[1]/at(.,j,.)=DICOM Columns (X). DICOM pixel data is row-major with
    // Columns varying fastest, so the column index (j) must be the inner loop.
    std::vector<Uint32> pixelData(nx * ny * nz);
    for (size_t k = 0; k < nz; ++k) {
        for (size_t i = 0; i < nx; ++i) {
            for (size_t j = 0; j < ny; ++j) {
                double d = dose.at(i, j, k);
                pixelData[k * nx * ny + i * ny + j] =
                    static_cast<Uint32>(d / doseGridScaling + 0.5);
            }
        }
    }

    // ── GridFrameOffsetVector (relative z-offset of each frame from first) ──
    auto zCoords = grid.getZCoordinates();
    const double z0 = zCoords.empty() ? 0.0 : zCoords[0];
    const double dz = grid.getSpacing()[2];
    std::vector<double> frameOffsets(nz);
    for (size_t k = 0; k < nz; ++k)
        frameOffsets[k] = (k < zCoords.size() ? zCoords[k] : z0 + k * dz) - z0;

    // ────────────────────────── Dataset ──────────────────────────
    DcmFileFormat fileFormat;
    DcmDataset* ds = fileFormat.getDataset();

    // Patient Module
    ds->putAndInsertString(DCM_PatientName,      "");
    ds->putAndInsertString(DCM_PatientID,        "");
    ds->putAndInsertString(DCM_PatientBirthDate, context.patientBirthDate.c_str());
    ds->putAndInsertString(DCM_PatientSex,       context.patientSex.c_str());

    // General Study Module
    std::string studyUID = context.studyInstanceUID.empty() ? generateUID() : context.studyInstanceUID;
    ds->putAndInsertString(DCM_StudyInstanceUID, studyUID.c_str());
    ds->putAndInsertString(DCM_StudyDate,
        context.studyDate.empty() ? today.c_str() : context.studyDate.c_str());
    ds->putAndInsertString(DCM_StudyTime,
        context.studyTime.empty() ? now.c_str()   : context.studyTime.c_str());
    ds->putAndInsertString(DCM_AccessionNumber,  "");
    ds->putAndInsertString(DCM_StudyID,          "1");

    // RT Series
    ds->putAndInsertString(DCM_SeriesInstanceUID, seriesInstanceUID.c_str());
    ds->putAndInsertString(DCM_SeriesNumber,      "2");
    ds->putAndInsertString(DCM_Modality,          "RTDOSE");

    // General Equipment
    ds->putAndInsertString(DCM_Manufacturer, "OptiRad");

    // Frame of Reference
    std::string forUID = context.frameOfReferenceUID.empty() ? generateUID() : context.frameOfReferenceUID;
    ds->putAndInsertString(DCM_FrameOfReferenceUID,        forUID.c_str());
    ds->putAndInsertString(DCM_PositionReferenceIndicator, "");

    // SOP Common
    ds->putAndInsertString(DCM_SOPClassUID,           UID_RTDoseStorage);
    ds->putAndInsertString(DCM_SOPInstanceUID,        sopInstanceUID.c_str());
    ds->putAndInsertString(DCM_InstanceCreationDate,  today.c_str());
    ds->putAndInsertString(DCM_InstanceCreationTime,  now.c_str());
    ds->putAndInsertString(DCM_SpecificCharacterSet,  "ISO_IR 6");

    // Image Pixel Module
    ds->putAndInsertString(DCM_SamplesPerPixel,          "1");
    ds->putAndInsertString(DCM_PhotometricInterpretation, "MONOCHROME2");
    ds->putAndInsertString(DCM_NumberOfFrames,           std::to_string(nz).c_str());
    ds->putAndInsertUint16(DCM_Rows,                     static_cast<Uint16>(nx));
    ds->putAndInsertUint16(DCM_Columns,                  static_cast<Uint16>(ny));
    ds->putAndInsertUint16(DCM_BitsAllocated,            32);
    ds->putAndInsertUint16(DCM_BitsStored,               32);
    ds->putAndInsertUint16(DCM_HighBit,                  31);
    ds->putAndInsertUint16(DCM_PixelRepresentation,      0);

    // Image geometry
    auto spacing = grid.getSpacing();
    // PixelSpacing = row spacing (spacing[0]), col spacing (spacing[1])
    ds->putAndInsertString(DCM_PixelSpacing,
        (toDS(spacing[0], 6) + "\\" + toDS(spacing[1], 6)).c_str());

    auto origin = grid.getOrigin();
    ds->putAndInsertString(DCM_ImagePositionPatient,
        (toDS(origin[0]) + "\\" + toDS(origin[1]) + "\\" + toDS(origin[2])).c_str());

    const auto& orient = grid.getImageOrientation();
    ds->putAndInsertString(DCM_ImageOrientationPatient,
        (toDS(orient[0]) + "\\" + toDS(orient[1]) + "\\" + toDS(orient[2]) + "\\" +
         toDS(orient[3]) + "\\" + toDS(orient[4]) + "\\" + toDS(orient[5])).c_str());

    ds->putAndInsertString(DCM_SliceThickness, toDS(spacing[2]).c_str());

    // Frame Increment Pointer → GridFrameOffsetVector (tag 3004,000C)
    {
        auto* fip = new DcmAttributeTag(DCM_FrameIncrementPointer);
        fip->putTagVal(DCM_GridFrameOffsetVector, 0);
        ds->insert(fip, OFTrue);
    }
    ds->putAndInsertString(DCM_GridFrameOffsetVector, toDSMulti(frameOffsets, 4).c_str());

    // RT Dose Module
    ds->putAndInsertString(DCM_DoseUnits,         "GY");
    ds->putAndInsertString(DCM_DoseType,          "PHYSICAL");
    ds->putAndInsertString(DCM_DoseSummationType, "PLAN");
    ds->putAndInsertString(DCM_DoseGridScaling,   toDS(doseGridScaling, 10).c_str());
    if (!label.empty())
        ds->putAndInsertString(DCM_DoseComment, label.c_str());

    // Referenced RT Plan Sequence — required by the RT Dose IOD when
    // DoseSummationType is PLAN; without it, some viewers (e.g. 3D Slicer's
    // RT plugin) refuse to load the file even though a generic reader would accept it.
    if (!referencedRTPlanSOPInstanceUID.empty()) {
        auto* refPlanSeq = new DcmSequenceOfItems(DCM_ReferencedRTPlanSequence);
        auto* refPlanItem = new DcmItem();
        refPlanItem->putAndInsertString(DCM_ReferencedSOPClassUID,    UID_RTPlanStorage);
        refPlanItem->putAndInsertString(DCM_ReferencedSOPInstanceUID, referencedRTPlanSOPInstanceUID.c_str());
        refPlanSeq->insert(refPlanItem);
        ds->insert(refPlanSeq, OFTrue);
    }

    // Pixel data (uint32 values). PixelData has the ambiguous "px" dictionary VR,
    // and DCMTK's Uint32-array putter only accepts VR OL/UL, so the 32-bit words
    // must be written via the Uint16-array putter instead (VR ox / OW), matching
    // how RTDOSE files with BitsAllocated=32 are conventionally encoded.
    OFCondition pixStatus = ds->putAndInsertUint16Array(
        DcmTag(DCM_PixelData), reinterpret_cast<const Uint16*>(pixelData.data()),
        static_cast<unsigned long>(pixelData.size() * 2));
    if (pixStatus.bad()) {
        Logger::error("DicomExporter: failed to write RT Dose pixel data: "
                      + std::string(pixStatus.text()));
        return false;
    }

    // ── Write the file ──
    std::string filename = (fs::path(outputDir) / ("RD." + sopInstanceUID + ".dcm")).string();
    OFCondition status = fileFormat.saveFile(filename.c_str(), EXS_LittleEndianExplicit,
                                             EET_ExplicitLength, EGL_recalcGL,
                                             EPD_withoutPadding,
                                             OFstatic_cast(Uint32, 0),
                                             OFstatic_cast(Uint32, 0),
                                             EWM_fileformat);
    if (status.bad()) {
        Logger::error("DicomExporter: failed to save RT Dose: " + std::string(status.text()));
        return false;
    }

    Logger::info("DicomExporter: RT Dose written to " + filename);
    return true;
#endif
}

} // namespace optirad
