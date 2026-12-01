#pragma once

#include "Window.hpp"
#include "Renderer.hpp"
#include "AppState.hpp"
#include "Theme.hpp"
#include "Workspaces.hpp"
#include "panels/IPanel.hpp"
#include <vector>
#include <memory>
#include <string>
#include <GL/glew.h>
#include <GLFW/glfw3.h>

namespace optirad {

class PatientPanel;
class PlanningPanel;
class StfPanel;
class PhaseSpacePanel;
class OptimizationPanel;
class LeafSequencingPanel;
class DoseStatsPanel;
class DVHPanel;
class SliceView;
class View3D;
class BevView;
class DeliveryPanel;

class Application {
public:
    Application();
    ~Application();

    bool init();
    void run();
    void shutdown();

private:
    void renderMenuBar();
    void renderWorkspacesMenu();
    /// One-click workspace buttons + F1..F4 shortcuts shown in the menu bar.
    void renderWorkspaceButtons();
    /// Toast suggesting the next workspace after a workflow step completes.
    void renderWorkspaceSuggestion();
    void suggestWorkspace(Workspace ws, const char* reason);
    /// Compact play/pause + speed + overlay toggle for delivery, always
    /// available in the menu bar regardless of the active workspace.
    void renderDeliveryQuickControls();
    void render3DViewWindow();
    void setupDockLayout();
    void setupDockLayoutFor(Workspace ws);
    /// Switch to a task-based workspace: shows the relevant panels/views and
    /// rebuilds the dock layout around them.
    void applyWorkspace(Workspace ws);
    // Switches the top-right cell between BEV on top and DVH + Dose Stats.
    void setTopRightMode(bool bevMode);
    void setAllPanelsVisible(bool visible);
    /// Load a PNG file into an OpenGL RGBA texture. Returns false on failure.
    static bool loadTexture(const std::string& path, GLuint* outTexture);
    static bool loadMaskTexture(const std::string& path, GLuint* outTexture);
    
    GLFWwindow* m_window = nullptr;
    
    // DPI scale factor
    float m_dpiScale = 1.0f;

    // Theme
    AppTheme m_theme = AppTheme::Dark;
    GLuint m_themeIconTexture = 0;
    GLuint m_eyeOpenTexture = 0;
    GLuint m_eyeClosedTexture = 0;
    GLuint m_csvIconTexture = 0;  // white mask, tinted per theme at draw time

    // Layout state
    bool m_layoutInitialized = false;
    bool m_view3DVisible = true;
    Workspace m_workspace = Workspace::ImportContouring;
    bool m_workspaceJustSwitched = false;
    // Top-right cell mode: true = BEV on top (Dose Stats hidden, e.g. after a
    // plan clears the imported dose); false = DVH on top + Dose Stats below.
    bool m_bevMode = false;
    // Raise the DVH tab repeatedly until it takes focus (the import modal
    // steals focus back while it is closing).
    bool m_raiseDvhTab = false;
    bool m_useLegacyLayout = false;

    // Workspace suggestion toast
    bool m_suggestionActive = false;
    Workspace m_suggestionWorkspace = Workspace::Planning;
    std::string m_suggestionReason;
    double m_suggestionExpireTime = 0.0;
    
    // Shared state
    GuiAppState m_appState;

    // Views
    std::unique_ptr<View3D> m_view3D;
    std::unique_ptr<SliceView> m_axialView;
    std::unique_ptr<SliceView> m_sagittalView;
    std::unique_ptr<SliceView> m_coronalView;
    std::unique_ptr<BevView> m_bevView;
    
    // Panels
    std::unique_ptr<PatientPanel> m_patientPanel;
    std::unique_ptr<PlanningPanel> m_planningPanel;
    std::unique_ptr<StfPanel> m_stfPanel;
    std::unique_ptr<PhaseSpacePanel> m_phaseSpacePanel;
    std::unique_ptr<OptimizationPanel> m_optimizationPanel;
    std::unique_ptr<LeafSequencingPanel> m_leafSequencingPanel;
    std::unique_ptr<DoseStatsPanel> m_doseStatsPanel;
    std::unique_ptr<DVHPanel> m_dvhPanel;
    std::unique_ptr<DeliveryPanel> m_deliveryPanel;

    bool focus3DView = false;
};

} // namespace optirad
