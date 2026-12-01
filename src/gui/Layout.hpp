#pragma once

#include <imgui.h>
#include "Theme.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdio>

namespace optirad::layout {

// Keep columns content-sized; scroll instead of squeezing or restoring stale widths.
inline constexpr ImGuiTableFlags contentTableFlags =
    ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_ScrollX |
    ImGuiTableFlags_NoSavedSettings;

inline float framedTextWidth(const char* text) {
    return ImGui::CalcTextSize(text, nullptr, true).x + ImGui::GetStyle().FramePadding.x * 2.0f;
}

inline float comboWidth(const char* text) {
    return framedTextWidth(text) + ImGui::GetFrameHeight();
}

inline bool combo(const char* label, int* currentItem, const char* const items[], int count) {
    float width = 0.0f;
    for (int i = 0; i < count; ++i)
        width = std::max(width, comboWidth(items[i]));
    ImGui::SetNextItemWidth(width);
    return ImGui::Combo(label, currentItem, items, count);
}

inline float floatInputWidth(float value) {
    char text[64];
    std::snprintf(text, sizeof(text), "%.1f", value);
    return framedTextWidth(text);
}

inline ImVec2 tableSize(std::size_t rows, float rowHeight, float headerHeight = 0.0f) {
    const auto& style = ImGui::GetStyle();
    // Exact content height: these tables do not scroll vertically, so no
    // scrollbar allowance is reserved (it would render as an empty row).
    return ImVec2(0, std::max(headerHeight, ImGui::GetTextLineHeight()) + style.CellPadding.y * 2.0f +
                     static_cast<float>(rows) * (rowHeight + style.CellPadding.y * 2.0f) +
                     2.0f);
}

inline void sameLineIfFits(float nextWidth) {
    const float nextX = ImGui::GetItemRectMax().x + ImGui::GetStyle().ItemSpacing.x;
    const float right = ImGui::GetWindowPos().x + ImGui::GetWindowContentRegionMax().x;
    if (nextX + nextWidth <= right)
        ImGui::SameLine();
}

inline ImVec2 fullWidthButtonSize(const char* label, float height = 0.0f) {
    return ImVec2(std::max(ImGui::GetContentRegionAvail().x, framedTextWidth(label)),
                  height > 0.0f ? std::max(height, ImGui::GetFrameHeight()) : 0.0f);
}

// --- Visual hierarchy helpers -------------------------------------------

/// Accent a section header's text so panels read top-down (C2).
inline bool accentHeader(const char* label, ImGuiTreeNodeFlags flags = 0) {
    const auto& col = getThemeColors();
    ImGui::PushStyleColor(ImGuiCol_Text, col.headerText);
    bool open = ImGui::CollapsingHeader(label, flags);
    ImGui::PopStyleColor();
    return open;
}

/// The panel's single primary action: accent-filled button (C1).
inline bool primaryButton(const char* label, const ImVec2& size = ImVec2(0, 0)) {
    const auto& col = getThemeColors();
    ImGui::PushStyleColor(ImGuiCol_Button, col.primaryButton);
    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, col.primaryButtonHovered);
    ImGui::PushStyleColor(ImGuiCol_ButtonActive, col.primaryButtonActive);
    ImGui::PushStyleColor(ImGuiCol_Text, col.primaryButtonText);
    bool clicked = ImGui::Button(label, size);
    ImGui::PopStyleColor(4);
    return clicked;
}

/// Consistent "next step" hint at the bottom of a panel (C3).
inline void nextStepHint(const char* text) {
    ImGui::Spacing();
    ImGui::TextColored(getThemeColors().headerText, "Next: %s", text);
}

/// Data tables with tighter rows (C4).
inline void pushDenseTable() {
    ImGui::PushStyleVar(ImGuiStyleVar_CellPadding, ImVec2(ImGui::GetStyle().CellPadding.x, 2.0f));
}
inline void popDenseTable() { ImGui::PopStyleVar(); }

} // namespace optirad::layout
