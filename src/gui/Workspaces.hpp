#pragma once

#include <array>
#include <cstddef>

namespace optirad {

/// Task-based workspaces (like Blender/3ds Max workspaces or Eclipse TPS modules).
/// Each workspace rebuilds the dock layout and shows only the panels relevant
/// to the current planning step, so the user is never faced with every
/// parameter of the whole pipeline at once.
enum class Workspace : int {
    ImportContouring = 0, ///< DICOM import, patient info, structures, slice navigation
    Planning,             ///< Prescription, beams, fractions, dose grid
    Optimization,         ///< STF, objectives, DAO/fluence optimization, DVH feedback
    Count
};

inline constexpr std::size_t kWorkspaceCount = static_cast<std::size_t>(Workspace::Count);

inline constexpr std::array<const char*, kWorkspaceCount> kWorkspaceNames = {
    "Import & Contouring",
    "Planning",
    "Optimization",
};

/// Short labels for the one-click buttons in the menu bar.
inline constexpr std::array<const char*, kWorkspaceCount> kWorkspaceShortNames = {
    "Import", "Planning", "Optimize",
};

} // namespace optirad
