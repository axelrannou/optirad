#pragma once

#include "Machine.hpp"
#include "../steering/StfProperties.hpp"
#include "ArcPlan.hpp"
#include "Beam.hpp"
#include "PatientData.hpp"
#include "../geometry/MathUtils.hpp"

#include <string>
#include <vector>
#include <memory>
#include <array>
#include <optional>

namespace optirad {

class Plan {
public:
    Plan() = default;

    // Name
    void setName(const std::string& name);
    const std::string& getName() const;

    // Radiation mode
    void setRadiationMode(const std::string& mode) { m_radiationMode = mode; }
    const std::string& getRadiationMode() const { return m_radiationMode; }

    // Machine
    void setMachine(const Machine& machine) { m_machine = machine; }
    const Machine& getMachine() const { return m_machine; }

    // Fractions
    void setNumOfFractions(int n) { m_numOfFractions = n; }
    int getNumOfFractions() const { return m_numOfFractions; }

    /// Machine MU per fraction of one unit of optimized weight (bixel/segment/control point "MU",
    /// which deliver the dose of the whole course). matRad photon calibration:
    /// weight 1 per fraction = 100 MU x (SAD / 1000 mm)^2.
    double machineMuPerWeight() const;

    // STF properties
    void setStfProperties(const StfProperties& stf) { m_stfProperties = stf; }
    const StfProperties& getStfProperties() const { return m_stfProperties; }
    StfProperties& stfProperties() { return m_stfProperties; }

    // Patient data reference
    void setPatientData(std::shared_ptr<PatientData> data) { m_patientData = data; }
    std::shared_ptr<PatientData> getPatientData() const { return m_patientData; }

    // Beams (kept for compatibility)
    void addBeam(const Beam& beam);
    const std::vector<Beam>& getBeams() const;
    size_t getNumBeams() const;

    /// Compute isocenter from CT volume center of mass (simplified)
    std::array<double, 3> computeIsoCenter() const;

    // Dose grid resolution
    void setDoseGridResolution(const std::array<double, 3>& res) { m_doseGridResolution = res; }
    const std::array<double, 3>& getDoseGridResolution() const { return m_doseGridResolution; }

    // Delivery technique. For VMAT the STF holds the fluence-optimization beams (one per arc sector).
    void setDeliveryMode(DeliveryMode mode) { m_deliveryMode = mode; }
    DeliveryMode getDeliveryMode() const { return m_deliveryMode; }
    bool isVmat() const { return m_deliveryMode == DeliveryMode::VMAT; }
    void setVmatSettings(const VmatSettings& s) { m_vmat = s; }
    const VmatSettings& getVmatSettings() const { return m_vmat; }

    // Prescribed dose (single source of truth)
    void setPrescribedDose(double dose) { m_prescribedDose = dose; }
    double getPrescribedDose() const { return m_prescribedDose; }

    /// Cheap METADATA fingerprint of the inputs the target margin was computed from: the CT
    /// grid geometry, a (type, voxel count) entry per structure, and whether a valid CT
    /// exists at all. O(structures) to read, no mask access. It cannot see WHICH voxels
    /// changed (that would mean reading or hashing the masks), but it catches the misuse
    /// scenarios that matter: a structure's type flipped, structures added/removed or
    /// re-ordered, a mask grown or shrunk, the grid re-dimensioned/re-spaced/re-originated,
    /// the CT removed, the bixel width changed, or the plan repointed at a different
    /// PatientData whose metadata differs.
    struct TargetMarginFingerprint {
        /// Per-structure metadata. Fingerprinted per structure rather than as one summed
        /// target-voxel count, so a voxel moved from one target structure to another (equal
        /// totals, different margin) is detected.
        struct StructureStamp {
            std::string type;
            size_t voxelCount = 0;
            bool operator==(const StructureStamp& o) const {
                return type == o.type && voxelCount == o.voxelCount;
            }
        };

        std::array<size_t, 3> dims = {0, 0, 0};
        Vec3 spacing = {0.0, 0.0, 0.0};
        Vec3 origin = {0.0, 0.0, 0.0};
        std::array<double, 6> orientation = {1, 0, 0, 0, 1, 0};
        std::vector<StructureStamp> structures;
        bool hasValidCT = false;
        double bixelWidth = 0.0;  // not read from PatientData; set at store time, compared live

        bool operator==(const TargetMarginFingerprint& o) const {
            return dims == o.dims && spacing == o.spacing && origin == o.origin &&
                   orientation == o.orientation && structures == o.structures &&
                   hasValidCT == o.hasValidCT && bixelWidth == o.bixelWidth;
        }
    };

    /// Read the fingerprint from live patient data. The per-structure types are recorded
    /// verbatim, so a type flip shows up as a changed entry; StructureSet::isTargetType is
    /// the predicate the dilation itself applies.
    static TargetMarginFingerprint targetMarginFingerprintOf(const PatientData& patientData) {
        TargetMarginFingerprint fp;
        fp.hasValidCT = patientData.hasValidCT();
        if (fp.hasValidCT) {
            const auto& grid = patientData.getCTVolume()->getGrid();
            fp.dims = grid.getDimensions();
            fp.spacing = grid.getSpacing();
            fp.origin = grid.getOrigin();
            fp.orientation = grid.getImageOrientation();
        }
        if (const auto* ss = patientData.getStructureSet()) {
            fp.structures.reserve(ss->getCount());
            for (size_t i = 0; i < ss->getCount(); ++i) {
                const auto* s = ss->getStructure(i);
                fp.structures.push_back({s ? s->getType() : std::string{},
                                         s ? s->getVoxelIndices().size() : 0});
            }
        }
        return fp;
    }

    /// Target voxel world coordinates with the 3D margin already applied, computed once when
    /// the plan is built, together with the fingerprint of the inputs it was computed from.
    /// The DAO pipeline rebuilds a fresh STF generator for every resolution stage and for the
    /// control-point beams, all of which need the same margin; carrying it on the plan means
    /// the dilation runs once per plan instead of once per stage.
    ///
    /// PRECONDITION: callers MUST NOT mutate the structures, the CT grid or the bixel width
    /// after setTargetMarginCoords without rebuilding the plan. Reuse additionally verifies
    /// the metadata fingerprint against the live patient data (targetMarginMatches), so a
    /// mutation it can detect falls back to a fresh dilation instead of serving a stale
    /// margin. Known blind spots — contract violations, not detected:
    ///  (A) a same-size edit of a target mask (voxels redrawn, count unchanged);
    ///  (C) a same-size edit of a NON-target mask: the dilation is constrained by the union
    ///      of all structure voxels, so e.g. BODY shrinking by one voxel changes the margin
    ///      but changes only BODY's voxel count — detected if the count changes, missed if
    ///      the edit preserves it.
    /// (Voxels moved between structures ARE detected: the fingerprint is per structure.)
    /// Whoever adds an in-place contour editor MUST invalidate the plan margin on edit — a
    /// version counter bumped by every mutation path is the clean way; do not extend the
    /// fingerprint to mask contents (that reintroduces an O(voxels) scan and a TOCTOU).
    void setTargetMarginCoords(std::optional<std::vector<Vec3>> coords,
                               TargetMarginFingerprint fingerprint) {
        // Stamp the bixel width the margin was computed at; the caller cannot observe it
        // through PatientData, and targetMarginMatches compares it against the live value.
        fingerprint.bixelWidth = m_stfProperties.bixelWidth;
        m_targetMarginCoords = std::move(coords);
        m_targetMarginFingerprint = fingerprint;
    }
    /// Overload without a fingerprint: the default fingerprint matches only a patient with
    /// no valid CT and no structures, so any real patient fails targetMarginMatches and the
    /// reuse sites always re-dilate. For tests and hand-assembled plans only.
    void setTargetMarginCoords(std::optional<std::vector<Vec3>> coords) {
        setTargetMarginCoords(std::move(coords), TargetMarginFingerprint{});
    }
    const std::optional<std::vector<Vec3>>& getTargetMarginCoords() const { return m_targetMarginCoords; }

    /// True when carried margin coordinates exist and their fingerprint matches the live
    /// patient data. False (never stale) when no coordinates are carried or anything
    /// observable about the inputs changed.
    bool targetMarginMatches(const PatientData& patientData) const {
        if (!m_targetMarginCoords.has_value()) return false;
        auto live = targetMarginFingerprintOf(patientData);
        // bixelWidth is not a property of the patient data; it comes from the plan's own STF
        // properties, which are mutable through stfProperties(). Comparing it here closes the
        // "bixel width changed under a live plan" hole.
        live.bixelWidth = m_stfProperties.bixelWidth;
        return m_targetMarginFingerprint == live;
    }

    /// Print plan summary
    void printSummary() const;

private:
    std::string m_name;
    std::string m_radiationMode = "photons";
    Machine m_machine;
    int m_numOfFractions = 30;
    StfProperties m_stfProperties;
    std::shared_ptr<PatientData> m_patientData;
    std::vector<Beam> m_beams;
    std::array<double, 3> m_doseGridResolution = {2.5, 2.5, 2.5}; // mm
    double m_prescribedDose = 0.0; // Gy (0 = not set, use default)
    DeliveryMode m_deliveryMode = DeliveryMode::SMLC;
    VmatSettings m_vmat;
    std::optional<std::vector<Vec3>> m_targetMarginCoords;
    TargetMarginFingerprint m_targetMarginFingerprint;
};

} // namespace optirad
