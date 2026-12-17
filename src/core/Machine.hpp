#pragma once

#include "HuToRedCurve.hpp"

#include <string>
#include <vector>
#include <array>
#include <cstdint>

namespace optirad {

/// Machine type: Generic (pencil-beam kernel) vs PhaseSpace (IAEA PSF data)
enum class MachineType {
    Generic,      ///< Traditional pencil-beam kernel machine (e.g., machine_photons_Generic.json)
    PhaseSpace    ///< Phase-space based machine with IAEA PSF files (e.g., Varian TrueBeam)
};

struct MachineMeta {
    std::string radiationMode = "photons";
    std::string dataType = "-";
    std::string createdOn;
    std::string createdBy;
    std::string description;
    std::string name;
    double SAD = 1000.0;  // Source-Axis Distance (mm)
    double SCD = 500.0;   // Source-Collimator Distance (mm)
    MachineType machineType = MachineType::Generic;
    /// DICOM Primary Fluence Mode of the beam model: "STANDARD" (flattened) or "FFF" (flattening-filter free).
    std::string fluenceMode = "STANDARD";

    bool isFFF() const { return fluenceMode == "FFF"; }
};

struct KernelEntry {
    double SSD;                       // Source-Surface Distance (mm)
    std::vector<double> kernel1;      // Primary kernel values (one per kernelPos)
    std::vector<double> kernel2;      // First scatter kernel values
    std::vector<double> kernel3;      // Second scatter kernel values
};

struct MachineData {
    std::array<double, 3> betas = {0.3252, 0.0160, 0.0051};
    double energy = 6.0;  // MV
    double m = 0.0051;
    std::vector<std::array<double, 2>> primaryFluence;
    std::vector<KernelEntry> kernel;
    std::vector<double> kernelPos;
    double penumbraFWHMatIso = 5.0;  // mm

    /// Apply `primaryFluence` (radius in the isocenter plane in mm, relative fluence) to every bixel, like matRad's
    /// useCustomPrimaryPhotonFluence. Off by default: the kernels then model a flat beam.
    bool useCustomPrimaryFluence = false;
    /// Depth-dose correction for a spectrum softer than the kernel fit: dose x exp(-extraAttenuation (d - refDepth)),
    /// d the radiological depth (mm). 1 at the reference depth, so the MU calibration is unchanged.
    double extraAttenuation = 0.0;          // 1/mm
    double extraAttenuationRefDepth = 15.0; // mm

    /// Absolute machine output: dose in cGy delivered by 1 MU at the reference depth and field, divided by the
    /// 1 cGy/MU the unit-integral kernels assume. The pencil-beam model is normalized so 1 MU = 1 cGy at
    /// reference by construction (machineMuPerWeight gives 100 MU per weight unit at SAD = 1000 mm); beams
    /// commissioned to a different output need this factor. It multiplies every Gy the dose engine produces —
    /// optimization objectives and delivered dose alike — never the MU bookkeeping (weight conversion, DICOM
    /// MUs, delivery timing). Default 1.0 is exact and leaves all results bit-identical.
    double outputCGyPerMU = 1.0;

    /// HU -> relative electron density mapping this machine doses on. A machine file that omits
    /// `data.hu_to_red` keeps the shipped curve, so every shipped file doses on the densities it
    /// produces today, bit for bit; a file that supplies the key replaces it and the dose engine
    /// re-converts the patient's CT once for it (docs/io.md, "Density curve").
    HuToRedCurve huToRed = HuToRedCurve::defaultCurve();

    /// Relative primary fluence of a bixel centred `radiusMm` from the beam axis in the isocenter plane.
    double relativeFluence(double radiusMm) const;
    /// Depth-dose correction factor at radiological depth `radDepthMm`.
    double depthDoseCorrection(double radDepthMm) const;
};

struct MachineConstraints {
    std::array<double, 2> gantryRotationSpeed = {0.0, 6.0};   // deg/s
    std::array<double, 2> leafSpeed = {0.0, 60.0};             // mm/s
    std::array<double, 2> monitorUnitRate = {1.25, 10.0};      // MU/s
};

/// Geometry description for machines with jaws, MLC, and collimator.
/// Populated from folder-based machine JSON (e.g., Varian_TrueBeam6MV.json).
struct MachineGeometry {
    // Jaw limits (mm)
    double jawX1Min = 0.0, jawX1Max = 200.0;
    double jawX2Min = 0.0, jawX2Max = 200.0;
    double jawY1Min = 0.0, jawY1Max = 200.0;
    double jawY2Min = 0.0, jawY2Max = 200.0;
    std::array<double, 2> defaultFieldSize = {100.0, 100.0}; // mm

    // Collimator angle range (deg)
    std::array<double, 2> collimatorRange = {-180.0, 180.0};
    double defaultCollimatorAngle = 0.0;

    // Couch angle range (deg)
    std::array<double, 2> couchRange = {-90.0, 90.0};
    double defaultCouchAngle = 0.0;

    // MLC
    std::string mlcType;
    int numLeaves = 0;
    std::vector<double> leafWidths; // mm (e.g., 5.0 and 10.0)
    int numInnerPairs = 0;          // Number of central inner-width leaf pairs (e.g., 40 for Millennium 120)
    double maxLeafTravel = 0.0;     // mm
    bool interdigitation = false;
    double leafPositionResolution = 0.5; // mm (Varian spec: 0.5mm)
    double tongueAndGrooveWidth = 0.0;   // mm (typical ~0.4mm)
    double leafTipRadius = 0.0;          // mm (rounded tip for penumbra modeling)
    /// Physical primary transmission fraction of closed leaf material (e.g., 0.018 = 1.8% for 6MV).
    /// Data only: nothing applies it unless `applyLeafTransmission` is set.
    double leafTransmission = 0.0;       // fraction
    /// Opt-in switch for the MLC transmission model (machine JSON `MLC.apply_leaf_transmission`).
    /// Off by default: a machine file may carry the physical `leafTransmission` without the dose
    /// engines modelling it, because the low-dose pedestal it adds has not been clinically validated.
    bool applyLeafTransmission = false;

    /// Transmission T the dose engines must use: the machine value when the model is opted in, 0
    /// otherwise (T = 0 reproduces the geometric-aperture results bitwise).
    double effectiveLeafTransmission() const {
        return applyLeafTransmission ? leafTransmission : 0.0;
    }

    // Phase-space files directory (absolute path to folder containing .IAEAphsp/.IAEAheader pairs)
    std::string phaseSpaceDir;
    int numPhaseSpaceFiles = 0;
    std::vector<std::string> phaseSpaceFileNames; // base names without extension

    // Beam energy
    double beamEnergyMV = 6.0;
    double doseRateMUPerMin = 600.0;
    double apertureSamplingResolutionMm = 2.0;
};

class Machine {
public:
    Machine() = default;

    const MachineMeta& getMeta() const { return m_meta; }
    const MachineData& getData() const { return m_data; }
    const MachineConstraints& getConstraints() const { return m_constraints; }
    const MachineGeometry& getGeometry() const { return m_geometry; }

    void setMeta(const MachineMeta& meta) { m_meta = meta; }
    void setData(const MachineData& data) { m_data = data; }
    void setConstraints(const MachineConstraints& constraints) { m_constraints = constraints; }
    void setGeometry(const MachineGeometry& geometry) { m_geometry = geometry; }

    const std::string& getName() const { return m_meta.name; }
    const std::string& getRadiationMode() const { return m_meta.radiationMode; }
    double getSAD() const { return m_meta.SAD; }
    double getSCD() const { return m_meta.SCD; }
    MachineType getMachineType() const { return m_meta.machineType; }
    bool isPhaseSpace() const { return m_meta.machineType == MachineType::PhaseSpace; }

private:
    MachineMeta m_meta;
    MachineData m_data;
    MachineConstraints m_constraints;
    MachineGeometry m_geometry;
};

} // namespace optirad
