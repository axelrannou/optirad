#pragma once

#include "Plan.hpp"
#include "Grid.hpp"
#include "Stf.hpp"
#include "PatientData.hpp"
#include "DoseMatrix.hpp"
#include "DoseCalcOptions.hpp"
#include "FluenceDoseModel.hpp"
#include <string>
#include <functional>
#include <atomic>
#include <stdexcept>

namespace optirad {

/// Progress callback: (currentBeam, totalBeams, message)
using DoseCalcProgressCallback = std::function<void(int, int, const std::string&)>;

class IDoseEngine {
public:
    virtual ~IDoseEngine() = default;

    virtual std::string getName() const = 0;

    /// Compute the dose of a weight vector directly (no matrix kept in memory), over all structure voxels.
    /// Needed for the full dose cube when the matrix-free model skips external voxels, and for
    /// deliverable dose.
    virtual DoseMatrix calculateDoseDirect(
        const Plan& plan,
        const Stf& stf,
        const PatientData& patientData,
        const Grid& doseGrid,
        const std::vector<double>& weights) {
        (void)plan; (void)stf; (void)patientData; (void)doseGrid; (void)weights;
        throw std::runtime_error("calculateDoseDirect is not supported by engine " + getName());
    }

    /// Build the matrix-free fluence dose model over the given dose grid.
    /// Engines that can serve the optimizer/sequencer through an IDoseOperator implement this;
    /// the rest throw, matching calculateDoseDirect's pattern.
    virtual FluenceDoseModel buildFluenceModel(
        const Plan& plan,
        const Stf& stf,
        const PatientData& patientData,
        const Grid& doseGrid,
        const FluenceModelOptions& options = {}) {
        (void)plan; (void)stf; (void)patientData; (void)doseGrid; (void)options;
        throw std::runtime_error("buildFluenceModel is not supported by engine " + getName());
    }

    /// Set progress callback for GUI/CLI progress reporting
    void setProgressCallback(DoseCalcProgressCallback cb) { m_progressCallback = std::move(cb); }

    /// Set cancellation flag (atomic, thread-safe)
    void setCancelFlag(std::atomic<bool>* flag) { m_cancelFlag = flag; }

    /// Set options for dose calculation (thresholds, parallelism).
    void setOptions(const DoseCalcOptions& opts) { m_options = opts; }

    /// Get current options.
    const DoseCalcOptions& getOptions() const { return m_options; }

protected:
    DoseCalcProgressCallback m_progressCallback;
    std::atomic<bool>* m_cancelFlag = nullptr;
    DoseCalcOptions m_options;
};

} // namespace optirad
