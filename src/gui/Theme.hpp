#pragma once

#include <imgui.h>

namespace optirad {

enum class AppTheme { Dark, Light };

struct ThemeColors {
    ImVec4 phaseSpace;
    ImVec4 generic;
    ImVec4 passText;
    ImVec4 failText;
    ImVec4 warningText;
    ImVec4 progressText;

    // Primary action button (one per panel: Create Plan, Run DAO, ...)
    ImVec4 primaryButton;
    ImVec4 primaryButtonHovered;
    ImVec4 primaryButtonActive;
    ImVec4 primaryButtonText;
    // Accent for section headers and menu-bar control groups
    ImVec4 headerText;
    ImVec4 menuGroupBg;
    
    // DVH plot colors
    ImVec4 dvhBackground;
    ImVec4 dvhGrid;
    ImVec4 dvhLabel;
    ImVec4 dvhBorder;
};

const ThemeColors& getThemeColors();

/// The theme last passed to applyTheme().
AppTheme currentTheme();

/// Apply the chosen color theme globally to ImGui::GetStyle().
void applyTheme(AppTheme theme);

} // namespace optirad
