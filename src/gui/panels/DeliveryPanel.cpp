#include "DeliveryPanel.hpp"
#include "../Layout.hpp"
#include <imgui.h>
#include <imgui_internal.h>
#include <algorithm>

namespace optirad {

namespace {

/// Label column width for the slider/telemetry grids.
float labelColWidth() {
    return std::max(ImGui::CalcTextSize("Gantry speed").x,
                    ImGui::CalcTextSize("Control point").x) + 4.0f;
}

bool isTabBarButtonHovered(ImGuiWindow* window, const ImVec2& min, const ImVec2& max) {
    ImGuiContext& g = *ImGui::GetCurrentContext();
    if (window->DockNode && window->DockNode->VisibleWindow != window) return false;
    ImGuiWindow* hovered = g.HoveredWindow;
    bool windowIsHovered = hovered == window;
    if (!windowIsHovered && window->DockNode && hovered && hovered->DockNodeAsHost) {
        windowIsHovered = ImGui::DockNodeGetRootNode(window->DockNode) == hovered->DockNodeAsHost;
    }
    if (!windowIsHovered || ImGui::IsPopupOpen(
            "##none", ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel))
        return false;
    const ImVec2 mouse = ImGui::GetMousePos();
    return mouse.x >= min.x && mouse.x < max.x && mouse.y >= min.y && mouse.y < max.y;
}

void consumeTabBarButtonClick(ImGuiWindow* window) {
    ImGuiContext& g = *ImGui::GetCurrentContext();
    if (g.ActiveId == window->MoveId) ImGui::ClearActiveID();
    if (g.MovingWindow &&
        g.MovingWindow->RootWindowDockTree == window->RootWindowDockTree)
        g.MovingWindow = nullptr;
}

} // namespace

void DeliveryPanel::renderTabBarQuickControls(DeliveryPlayback& delivery) {
    if (!delivery.available()) return;

    ImGuiWindow* win = ImGui::GetCurrentWindow();
    const ImVec2 wpos = win->Pos;
    const ImVec2 wsize = win->Size;
    const float barH = ImGui::GetFrameHeight();
    // Docked windows show their tabs in a bar ABOVE the window rect; windows
    // with a title bar (floating / no tab bar) have it INSIDE the window rect.
    const float titleH = win->TitleBarHeight;
    float y1, y2;
    if (titleH > 0.0f) {
        y1 = wpos.y + 1.0f;
        y2 = wpos.y + titleH - 1.0f;
    } else {
        y1 = wpos.y - barH + 1.0f;
        y2 = wpos.y - 1.0f;
    }
    if (y2 - y1 < 8.0f) return;

    auto* dl = ImGui::GetForegroundDrawList();
    const ImU32 col = ImGui::GetColorU32(ImGuiCol_Text);
    const float s = barH - 6.0f;   // icon button size
    const float gap = 2.0f;
    const float yc = (y1 + y2) * 0.5f;

    // Two slots at the right end, keeping clear of the window close button.
    const ImVec2 rewindA(wpos.x + wsize.x - 2.0f * s - gap - barH - 6.0f, yc - s * 0.5f);
    const ImVec2 rewindB(rewindA.x + s, rewindA.y + s);
    const ImVec2 playA(rewindB.x + gap, yc - s * 0.5f);
    const ImVec2 playB(playA.x + s, playA.y + s);

    const bool inPlay = isTabBarButtonHovered(win, playA, playB);
    const bool inRewind = isTabBarButtonHovered(win, rewindA, rewindB);
    const bool clicked = ImGui::IsMouseClicked(ImGuiMouseButton_Left);

    if (inPlay)
        dl->AddRectFilled(playA, playB, ImGui::GetColorU32(ImGuiCol_HeaderHovered), 3.0f);
    if (inRewind)
        dl->AddRectFilled(rewindA, rewindB, ImGui::GetColorU32(ImGuiCol_HeaderHovered), 3.0f);
    if (inPlay && clicked) {
        delivery.togglePlaying();
        consumeTabBarButtonClick(win);
    }
    if (inRewind && clicked) {
        delivery.rewind();
        consumeTabBarButtonClick(win);
    }

    // Rewind icon: left triangle centered in its slot.
    {
        const float cx = (rewindA.x + rewindB.x) * 0.5f;
        dl->AddTriangleFilled({cx + s * 0.30f, yc - s * 0.38f},
                              {cx + s * 0.30f, yc + s * 0.38f},
                              {cx - s * 0.36f, yc}, col);
    }
    // Play/pause icon centered in its slot.
    {
        const float cx = (playA.x + playB.x) * 0.5f;
        if (delivery.playing) {
            const float bw = s * 0.20f;
            dl->AddRectFilled({cx - bw * 1.5f, yc - s * 0.38f}, {cx - bw * 0.5f, yc + s * 0.38f}, col);
            dl->AddRectFilled({cx + bw * 0.5f, yc - s * 0.38f}, {cx + bw * 1.5f, yc + s * 0.38f}, col);
        } else {
            dl->AddTriangleFilled({cx - s * 0.30f, yc - s * 0.38f},
                                  {cx - s * 0.30f, yc + s * 0.38f},
                                  {cx + s * 0.36f, yc}, col);
        }
    }

    if (inPlay)
        ImGui::SetTooltip("%s", delivery.playing ? "Pause delivery" : "Play whole plan");
    else if (inRewind)
        ImGui::SetTooltip("Rewind whole plan");
}

void DeliveryPanel::renderControls(DeliveryPlayback& delivery) {
    if (!delivery.available()) {
        ImGui::TextWrapped("%s", delivery.description().c_str());
        return;
    }

    // Everything lives in one label-column grid so all rows line up.
    layout::pushDenseTable();
    if (ImGui::BeginTable("DeliveryControls", 2,
                          ImGuiTableFlags_NoSavedSettings | ImGuiTableFlags_SizingFixedFit)) {
        ImGui::TableSetupColumn("##label", ImGuiTableColumnFlags_WidthFixed, labelColWidth());
        ImGui::TableSetupColumn("##value", ImGuiTableColumnFlags_WidthStretch);

        // Playback: play/pause + rewind buttons, then speed slider filling
        // the rest of the row.
        const float size = ImGui::GetFrameHeight();
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted("Playback");
        ImGui::TableNextColumn();
        if (delivery.playing) {
            if (ImGui::Button("##playArc", ImVec2(size, size))) delivery.togglePlaying();
            const ImVec2 min = ImGui::GetItemRectMin();
            const float barW = size * 0.18f, gap = size * 0.16f, top = size * 0.25f, bottom = size * 0.75f;
            const float left = min.x + (size - 2.0f * barW - gap) * 0.5f;
            auto* draw = ImGui::GetWindowDrawList();
            const ImU32 color = ImGui::GetColorU32(ImGuiCol_Text);
            draw->AddRectFilled({left, min.y + top}, {left + barW, min.y + bottom}, color);
            draw->AddRectFilled({left + barW + gap, min.y + top}, {left + 2.0f * barW + gap, min.y + bottom}, color);
        } else if (ImGui::ArrowButton("##playArc", ImGuiDir_Right)) {
            delivery.togglePlaying();
        }
        if (ImGui::IsItemHovered()) ImGui::SetTooltip(delivery.playing ? "Pause delivery" : "Play whole plan");
        ImGui::SameLine();
        if (ImGui::ArrowButton("##rewindArc", ImGuiDir_Left)) delivery.rewind();
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Rewind whole plan");
        ImGui::SameLine();
        ImGui::SetNextItemWidth(-1);
        ImGui::SliderFloat("##speed", &delivery.playbackSpeed, 0.1f, 10.0f, "%.1fx");
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Playback speed");

        // Time: scrub slider filling the row.
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted("Time");
        ImGui::TableNextColumn();
        double time = delivery.time();
        const double tmin = 0.0, tmax = delivery.duration();
        ImGui::SetNextItemWidth(-1);
        if (ImGui::SliderScalar("##time", ImGuiDataType_Double, &time, &tmin, &tmax, "%.2f s"))
            delivery.seek(time);

        // Arc/Beam: full-width slider with tick marks for each group.
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(delivery.isVmat() ? "Arc" : "Beam");
        ImGui::TableNextColumn();
        int group = static_cast<int>(delivery.frame().group);
        const int groupMax = static_cast<int>(delivery.groupCount()) - 1;
        ImGui::SetNextItemWidth(-1);
        if (ImGui::SliderInt("##group", &group, 0, groupMax, "%d",
                             ImGuiSliderFlags_AlwaysClamp))
            delivery.selectGroup(static_cast<size_t>(group));
        // Draw full-height dividers between groups so the slider reads as
        // discrete segments. Boundaries sit halfway between group positions.
        if (groupMax > 0) {
            const ImVec2 mn = ImGui::GetItemRectMin(), mx = ImGui::GetItemRectMax();
            const float halfGrab = ImGui::GetFrameHeight() * 0.5f;
            const float x0 = mn.x + halfGrab, x1 = mx.x - halfGrab;
            auto* dl = ImGui::GetWindowDrawList();
            const ImU32 tickCol = ImGui::GetColorU32(ImGuiCol_Text, 0.85f);
            for (int i = 0; i < groupMax; ++i) {
                const float t = (static_cast<float>(i) + 0.5f) / groupMax;
                const float x = x0 + (x1 - x0) * t;
                dl->AddLine({x, mn.y + 2.0f}, {x, mx.y - 2.0f}, tickCol, 2.0f);
            }
        }

        ImGui::EndTable();
    }
    layout::popDenseTable();

    // --- Frame telemetry: aligned key/value grid ---
    const auto& frame = delivery.frame();
    if (ImGui::BeginTable("DeliveryTelemetry", 2,
                          ImGuiTableFlags_NoSavedSettings | ImGuiTableFlags_SizingFixedFit)) {
        ImGui::TableSetupColumn("##label", ImGuiTableColumnFlags_WidthFixed, labelColWidth());
        ImGui::TableSetupColumn("##value", ImGuiTableColumnFlags_WidthStretch);

        auto row = [&](const char* label, const char* value) {
            ImGui::TableNextRow();
            ImGui::TableNextColumn();
            ImGui::TextDisabled("%s", label);
            ImGui::TableNextColumn();
            ImGui::TextUnformatted(value);
        };
        char buf[64];
        snprintf(buf, sizeof(buf), "%zu", frame.controlPoint);
        row("Control point", buf);
        snprintf(buf, sizeof(buf), "%.1f deg", frame.beam.getGantryAngle());
        row("Gantry", buf);
        snprintf(buf, sizeof(buf), "%.1f deg", frame.beam.getCouchAngle());
        row("Couch", buf);
        snprintf(buf, sizeof(buf), "%.2f MU/s", frame.doseRate);
        row("Dose rate", buf);
        snprintf(buf, sizeof(buf), "%.1f mm/s", frame.leafSpeed);
        row("Leaf speed", buf);
        snprintf(buf, sizeof(buf), "%.2f deg/s (%s)", frame.gantrySpeed,
                 delivery.estimated() ? "estimated" : "delivery");
        row("Gantry speed", buf);

        ImGui::EndTable();
    }

    if (!delivery.isVmat())
        ImGui::Text("%s", frame.beamOn ? "Beam on: shooting" : "Beam off: repositioning");
    else if (!frame.beamOn)
        ImGui::TextDisabled("Beam off: repositioning");
}

void DeliveryPanel::render() {
    if (!m_visible) return;
    ImGui::Begin("Delivery", &m_visible, ImGuiWindowFlags_HorizontalScrollbar);
    m_state.delivery.synchronize(m_state);

    ImGui::Checkbox("Show delivery overlays", &m_state.delivery.showOverlays);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Yellow overlays in 3D and slice views. Playback is shared with BEV.");

    if (m_state.delivery.available()) {
        ImGui::Separator();
        renderControls(m_state.delivery);
        ImGui::Separator();
        ImGui::TextDisabled("%s", m_state.delivery.description().c_str());
        ImGui::TextDisabled("%s", m_state.delivery.frame().hasAperture ?
            "MLC aperture at source-collimator distance" : "Field outline only (no MLC results)");
    } else {
        renderControls(m_state.delivery);
    }

    ImGui::End();
}

} // namespace optirad
