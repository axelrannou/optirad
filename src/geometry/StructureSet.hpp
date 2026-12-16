#pragma once

#include "Structure.hpp"
#include <vector>
#include <memory>
#include <string>

namespace optirad {

class Grid; // Forward declaration

class StructureSet {
public:
    StructureSet() = default;
    ~StructureSet() = default;
    
    // Move-only (unique_ptr is not copyable)
    StructureSet(const StructureSet&) = delete;
    StructureSet& operator=(const StructureSet&) = delete;
    StructureSet(StructureSet&&) = default;
    StructureSet& operator=(StructureSet&&) = default;
    
    void addStructure(std::unique_ptr<Structure> structure);
    const Structure* getStructure(size_t index) const;
    Structure* getStructure(size_t index);
    const Structure* getStructureByName(const std::string& name) const;
    size_t getCount() const { return m_structures.size(); }
    
    /// Exact target-type predicate for the margin path: the type is exactly one of
    /// PTV, GTV, CTV, TARGET. Single home for the dilation, its pre-scan and the plan
    /// margin fingerprint, so those can never disagree. (Structure::isTarget() is looser — it also
    /// accepts a name match and a type containing PTV/CTV/GTV; PatientData::computeTargetIsocenter()
    /// is narrower — it omits the type "TARGET". Unifying them is a separate decision — do not add
    /// new variants here.)
    static bool isTargetType(const std::string& type) {
        return type == "PTV" || type == "GTV" || type == "CTV" || type == "TARGET";
    }

    /// Total voxel count across all target-typed structures. O(structures), no copying.
    size_t countTargetVoxels() const {
        size_t total = 0;
        for (const auto& s : m_structures) {
            if (s && isTargetType(s->getType())) total += s->getVoxelIndices().size();
        }
        return total;
    }

    /// Whether any structure has a target type (regardless of voxel count).
    bool hasTargetStructures() const {
        for (const auto& s : m_structures) {
            if (s && isTargetType(s->getType())) return true;
        }
        return false;
    }

    /// Check if any structure has the given type (e.g., "EXTERNAL", "PTV")
    bool hasStructureOfType(const std::string& type) const {
        for (const auto& s : m_structures) {
            if (s && s->getType() == type) return true;
        }
        return false;
    }
    
    void clear() { m_structures.clear(); }

    /// Rasterize all structure contours to voxel indices
    void rasterizeContours(const Grid& ctGrid);

private:
    std::vector<std::unique_ptr<Structure>> m_structures;
};

} // namespace optirad
