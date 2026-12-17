#pragma once

#include "Patient.hpp"
#include "ImportedPlan.hpp"
#include "HuToRedCurve.hpp"
#include "geometry/Volume.hpp"
#include "geometry/StructureSet.hpp"
#include "geometry/Grid.hpp"
#include <array>
#include <memory>
#include <optional>
#include <vector>

namespace optirad {

/**
 * Central container for all patient-related data
 * Analogous to matRad's ct + cst structures
 */
class PatientData {
public:
    PatientData() = default;
    
    // Patient info
    void setPatient(std::unique_ptr<Patient> patient) { m_patient = std::move(patient); }
    Patient* getPatient() { return m_patient.get(); }
    const Patient* getPatient() const { return m_patient.get(); }
    
    // CT volume (HU values stored as int16_t)
    /// The electron-density volume is derived from the CT, so replacing the CT drops it along with
    /// the isocenter cache: an ED volume left behind is laid out on the old grid while the CT is the
    /// new one, and the dose engine reads the pair as if they agreed.
    void setCTVolume(std::unique_ptr<Volume<int16_t>> ct) {
        m_ctVolume = std::move(ct);
        m_isocenterCache.reset();
        m_edVolume.reset();
        m_edCurve = HuToRedCurve::defaultCurve();
    }
    Volume<int16_t>* getCTVolume() { return m_ctVolume.get(); }
    const Volume<int16_t>* getCTVolume() const { return m_ctVolume.get(); }
    
    // CT in electron density (for dose calculation)
    Volume<double>* getEDVolume() { return m_edVolume.get(); }
    const Volume<double>* getEDVolume() const { return m_edVolume.get(); }

    /// The curve that produced `getEDVolume()`. Carried as the curve itself rather than a
    /// "converted" flag, so no caller can be told a volume is usable when it came from a different
    /// mapping. The shipped default while no conversion has run.
    const HuToRedCurve& electronDensityCurve() const { return m_edCurve; }

    /// Align the stored electron-density volume with `curve`: refill in place when it came from another
    /// curve, no-op when it already carries `curve` or no volume exists (convertHUtoED() makes one).
    /// The dose-time hook: docs/io.md, "Density curve".
    ///
    /// const because the volume is a derived cache of the CT, like the isocenter cache below.
    ///
    /// Not safe against a concurrent reader: PlanningPanel's matrix-free-model button gates on the
    /// plan, not on taskRunning, so that worker can run beside the DAO or delivered-dose worker -
    /// benign only while all three read the same plan, and so write the same curve.
    void applyElectronDensityCurve(const HuToRedCurve& curve) const;
    
    // Structures
    void setStructureSet(std::unique_ptr<StructureSet> structures) { m_structures = std::move(structures); m_isocenterCache.reset(); }
    StructureSet* getStructureSet() { return m_structures.get(); }
    const StructureSet* getStructureSet() const { return m_structures.get(); }
    
    // Plan imported from a DICOM RTPLAN (nullptr when the patient has none)
    void setImportedPlan(std::shared_ptr<const ImportedPlan> plan) { m_importedPlan = std::move(plan); m_isocenterCache.reset(); }
    const ImportedPlan* getImportedPlan() const { return m_importedPlan.get(); }
    bool hasImportedPlan() const { return m_importedPlan != nullptr && !m_importedPlan->beams.empty(); }

    /// Isocenter in patient LPS mm: the imported RTPLAN's when present, else the centroid of the
    /// rasterized target (PTV/GTV/CTV) voxels. nullopt when neither source is available yet.
    /// The target-centroid result is cached and invalidated when structures or CT change.
    std::optional<std::array<double, 3>> getIsocenter() const;

    /// Centroid of the rasterized target (PTV/GTV/CTV) voxels (deduplicated across structures).
    std::optional<std::array<double, 3>> computeTargetIsocenter() const;

    // Voxel spacing (x, y, z mm) of the imported RTDOSE grid, used as the default dose-grid resolution
    void setImportedDoseGridResolution(const std::array<double, 3>& res) { m_importedDoseResolution = res; }
    const std::optional<std::array<double, 3>>& getImportedDoseGridResolution() const { return m_importedDoseResolution; }

    // Grid information
    const Grid& getGrid() const { return m_ctVolume ? m_ctVolume->getGrid() : m_emptyGrid; }
    
    // Validation
    bool hasValidCT() const { return m_ctVolume != nullptr && m_ctVolume->size() > 0; }
    bool hasStructures() const { return m_structures != nullptr && m_structures->getCount() > 0; }
    bool isValid() const { return hasValidCT(); }
    
    // HU to relative-electron-density conversion via a piecewise-linear HLUT. The lung/fat/soft-
    // tissue segments keep the physical 1 + HU/1000 density ramp; only the air floor (0.001 instead
    // of 0) and the bone segment are corrected, with HU 1000 -> 1.400 per Schneider et al.
    // (Phys. Med. Biol. 41:111, 1996) and a clamp above. Water (HU 0) is pinned to exactly 1.000.
    // Monotone, continuous, branchless per-voxel lookup. The curve itself is a HuToRedCurve; this is
    // the evaluation machinery.
    //
    // Allocates a fresh ED volume on the CT grid and records `curve` as the curve that produced it.
    // Import calls it with no argument, so a patient always arrives at the dose stage carrying the
    // shipped curve; a machine's own curve reaches the volume through
    // applyElectronDensityCurve(), which is where the cost of a re-conversion is paid once instead
    // of once per plan rebuild.
    void convertHUtoED(const HuToRedCurve& curve = HuToRedCurve::defaultCurve());

    /// Relative electron density of a single CT Hounsfield value under the shipped curve: the
    /// entry point for anything outside the engine that must predict what density an HU produces
    /// (the slab harness, tests). Delegates to HuToRedCurve::defaultCurve(), which holds the
    /// arithmetic; there is no second copy of the knots. Status of the curve: docs/core.md
    /// ("HU -> Electron Density Conversion").
    static double relativeElectronDensity(int hu);
    
private:
    std::unique_ptr<Patient> m_patient;
    std::unique_ptr<Volume<int16_t>> m_ctVolume;   // Hounsfield Units
    std::unique_ptr<Volume<double>> m_edVolume;    // Electron Density
    std::unique_ptr<StructureSet> m_structures;
    std::shared_ptr<const ImportedPlan> m_importedPlan;
    std::optional<std::array<double, 3>> m_importedDoseResolution;
    mutable std::optional<std::array<double, 3>> m_isocenterCache;
    // The curve behind m_edVolume. Kept next to it because the pair is one fact: an ED volume is
    // only interpretable together with the mapping that produced it. mutable because
    // applyElectronDensityCurve() updates it from a const object, exactly as m_isocenterCache is.
    mutable HuToRedCurve m_edCurve = HuToRedCurve::defaultCurve();
    Grid m_emptyGrid;
};

} // namespace optirad
