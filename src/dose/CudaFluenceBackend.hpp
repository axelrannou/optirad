#pragma once

#include <cstddef>
#include <memory>
#include <vector>

namespace optirad {

class FluenceDoseModel;
class Stf;
struct DoseObjectiveSpec;

class CudaFluenceBackend {
public:
    /// forwardOnly omits the adjoint-only structures (device scatter CSR, streamed-mode host
    /// record copy); gradient calls then throw std::logic_error. The gather is bitwise identical
    /// to the full backend; see FluenceModelOptions::forwardOnly. In forwardOnly + streamed mode
    /// the constructor replaces the model's per-beam records with the voxel-ordered copy it
    /// uploads from, so the ordered records exist exactly once (shared ownership).
    explicit CudaFluenceBackend(FluenceDoseModel& model, size_t memoryBudgetBytes,
                                bool forwardOnly = false);
    ~CudaFluenceBackend();
    std::vector<double> computeDose(const std::vector<std::vector<float>>& fluence);
    std::vector<std::vector<float>> computeGradient(const std::vector<double>& voxelGradient);
    size_t memoryBytes() const;
    bool geometryResident() const;
    struct BixelLayout;
    std::shared_ptr<BixelLayout> createBixelLayout(const Stf& stf, double pixelMm, double boxMm);
    std::vector<double> computeBixelDose(BixelLayout& layout, const std::vector<double>& weights);
    void accumulateBixelGradient(BixelLayout& layout, const std::vector<double>& voxelGradient,
                                 std::vector<double>& gradient);
    bool evaluateObjectives(BixelLayout& layout, const std::vector<double>& weights,
        const std::vector<DoseObjectiveSpec>& objectives, double& value, std::vector<double>& gradient,
        bool needGradient);

private:
    struct Impl;
    std::unique_ptr<Impl> m_impl;
};

} // namespace optirad