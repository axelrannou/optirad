#pragma once

#include "dose/IDoseEngine.hpp"
#include "phsp/PhaseSpaceBeamSource.hpp"

#include <memory>
#include <string>
#include <vector>

namespace optirad {

/// Default for PhaseSpaceReferenceOptions::attenuationPerMm when the caller does not supply one.
/// A generic narrow-beam attenuation coefficient for a 6 MV photon spectrum in water, used only to
/// give the path factor a plausible shape. It is NOT this machine's attenuation, it is not
/// commissioned, and it is not read from the machine file: a phase-space machine file carries no
/// pencil-beam parameters at all.
inline constexpr double kGenericSixMvAttenuationPerMm = 0.0051;

/// Upper bound on the private dose buffers `calculateDoseDirect` merges, and the byte budget that
/// caps that COUNT (a grid larger than the budget still gets one buffer, since one is the minimum a
/// merge can have). Exported because a caller sizing a dose grid needs the same arithmetic: the
/// scoring pass needs at least one buffer of `numVoxels * sizeof(double)`, on top of the dose matrix
/// and the resampled density.
inline constexpr int kMaxScoringBuffers = 8;
inline constexpr size_t kScoringBufferBudgetBytes = 256u * 1024u * 1024u;

/**
 * Tunables of PhaseSpaceReferenceEngine.
 *
 * Both are conversion knobs, not physics: OptiRad ships no fluence-to-dose coefficient table and
 * this engine does not invent one. Whatever number it returns is the scored quantity times the
 * factor the caller supplied.
 */
struct PhaseSpaceReferenceOptions {
    /// Water-equivalent attenuation coefficient applied along each track [1/mm]. Zero means no
    /// path factor at all, which is what a conservation check wants. Negative means "use
    /// kGenericSixMvAttenuationPerMm", the labelled generic approximation.
    double attenuationPerMm = -1.0;

    /// Multiplier from the scored quantity [MeV/mm^2] to the value written in the DoseMatrix.
    /// 1.0 (default) is the identity, so the matrix carries energy fluence and NOT dose. This is
    /// not a calibration factor; there is no in-repo basis for choosing it.
    double conversionToMatrixUnits = 1.0;
};

/// Largest dose grid, in voxels, whose single private scoring buffer fits
/// kScoringBufferBudgetBytes. Above this the engine still runs - it allocates one oversized buffer -
/// so it is not a hard limit, but it is the point past which a grid is a memory decision rather than
/// a scoring one, and a caller should refuse it and ask for a coarser resolution before allocating.
inline constexpr size_t kMaxBudgetedScoringVoxels =
    kScoringBufferBudgetBytes / sizeof(double);

/**
 * Reference scorer over an IAEA phase-space source term, living with the other validation
 * harnesses rather than in the dose path.
 *
 * It deposits the recorded primary photons along their own straight-line tracks into the dose
 * grid, with an exponential path attenuation, and returns the track-length integral
 *
 *   sum_particles  w * E * exp(-mu * d_rad) * dl / V_voxel        [MeV/mm^2]
 *
 * scaled by PhaseSpaceReferenceOptions::conversionToMatrixUnits. With the default conversion of
 * 1.0 that is energy fluence, not dose.
 *
 * The full list of what it does not model is stated once, in docs/dose.md. Its one advantage over
 * PencilBeamEngine is that the source term is Monte Carlo truth instead of a parametric fit; it
 * models strictly less physics than the pencil beam engine.
 *
 * buildFluenceModel() is deliberately left at the base-class throw: this engine is not an
 * optimizer backend and cannot serve an IDoseOperator. It is also absent from DoseEngineFactory,
 * so no engine-name string anywhere can select it.
 */
class PhaseSpaceReferenceEngine : public IDoseEngine {
public:
    std::string getName() const override;

    /// One source per beam, already built (see PhaseSpaceBuilder). calculateDoseDirect() scores
    /// source i with weight i.
    void setBeamSources(std::vector<std::shared_ptr<PhaseSpaceBeamSource>> sources);

    void setReferenceOptions(const PhaseSpaceReferenceOptions& opts) { m_ref = opts; }

    /// The Stf is unused: a phase-space machine has no rays, the beam geometry lives in the sources.
    ///
    /// The dose grid needs non-zero dimensions and positive spacing. Its in-plane axes need not
    /// match each other and its image orientation need not be the default: the tracer reads the
    /// grid's own direction cosines, so an anisotropic or rotated dose grid scores the true chord.
    /// Those cosines are assumed orthonormal, which is what a conformant DICOM carries.
    DoseMatrix calculateDoseDirect(
        const Plan& plan,
        const Stf& stf,
        const PatientData& patientData,
        const Grid& doseGrid,
        const std::vector<double>& weights) override;

private:
    std::vector<std::shared_ptr<PhaseSpaceBeamSource>> m_sources;
    PhaseSpaceReferenceOptions m_ref;
};

} // namespace optirad
