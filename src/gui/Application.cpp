#include "Application.hpp"
#include "Theme.hpp"
#include "Layout.hpp"
#include "../../external/stb_image.h"
#include "panels/PatientPanel.hpp"
#include "panels/PlanningPanel.hpp"
#include "panels/StfPanel.hpp"
#include "panels/PhaseSpacePanel.hpp"
#include "panels/OptimizationPanel.hpp"
#include "panels/LeafSequencingPanel.hpp"
#include "panels/DoseStatsPanel.hpp"
#include "panels/DVHPanel.hpp"
#include "panels/DeliveryPanel.hpp"
#include "views/SliceView.hpp"
#include "views/View3D.hpp"
#include "views/BevView.hpp"
#include "views/renderers/PhaseSpaceRenderer.hpp"
#include "utils/Logger.hpp"

#include <imgui.h>
#include <imgui_internal.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>

namespace optirad {

namespace {
// F1..F3 switch workspaces one-for-one.
constexpr std::array<ImGuiKey, kWorkspaceCount> kWorkspaceKeys = {
    ImGuiKey_F1, ImGuiKey_F2, ImGuiKey_F3};
constexpr char kWorkspaceKeyNames[kWorkspaceCount][4] = {
    "F1", "F2", "F3"};
} // namespace

Application::Application() = default;
Application::~Application() = default;

bool Application::loadTexture(const std::string& path, GLuint* outTexture) {
    int w, h, channels;
    stbi_set_flip_vertically_on_load(false);
    unsigned char* pixels = stbi_load(path.c_str(), &w, &h, &channels, 4);
    if (!pixels) {
        Logger::error("loadTexture: failed to load '" + path + "': " +
                      std::string(stbi_failure_reason()));
        return false;
    }
    GLuint tex = 0;
    glGenTextures(1, &tex);
    glBindTexture(GL_TEXTURE_2D, tex);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, pixels);
    glBindTexture(GL_TEXTURE_2D, 0);
    stbi_image_free(pixels);
    *outTexture = tex;
    return true;
}

// Loads a monochrome glyph (black on transparent) as an all-white texture that
// keeps only the alpha channel, so ImGui can tint it per theme at draw time.
bool Application::loadMaskTexture(const std::string& path, GLuint* outTexture) {
    int w, h, channels;
    stbi_set_flip_vertically_on_load(false);
    unsigned char* pixels = stbi_load(path.c_str(), &w, &h, &channels, 4);
    if (!pixels) {
        Logger::error("loadMaskTexture: failed to load '" + path + "': " +
                      std::string(stbi_failure_reason()));
        return false;
    }
    for (int i = 0; i < w * h; ++i) {
        pixels[i * 4 + 0] = 255;
        pixels[i * 4 + 1] = 255;
        pixels[i * 4 + 2] = 255;
    }
    GLuint tex = 0;
    glGenTextures(1, &tex);
    glBindTexture(GL_TEXTURE_2D, tex);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, pixels);
    glBindTexture(GL_TEXTURE_2D, 0);
    stbi_image_free(pixels);
    *outTexture = tex;
    return true;
}

bool Application::init() {
    // Initialize GLFW
    if (!glfwInit()) {
        Logger::error("Failed to initialize GLFW");
        return false;
    }
    
    // Create window
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_SAMPLES, 4); // 4x MSAA

    // Detect primary monitor resolution (supports 4K etc.)
    const GLFWvidmode* mode = glfwGetVideoMode(glfwGetPrimaryMonitor());
    int initW = mode ? mode->width  : 1920;
    int initH = mode ? mode->height : 1080;
    m_window = glfwCreateWindow(initW, initH, "OptiRad TPS", nullptr, nullptr);
    if (!m_window) {
        Logger::error("Failed to create GLFW window");
        glfwTerminate();
        return false;
    }
    
    glfwMaximizeWindow(m_window);
    glfwMakeContextCurrent(m_window);
    glfwSwapInterval(1); // VSync

    // Initialize GLEW
    glewExperimental = GL_TRUE;
    if (glewInit() != GLEW_OK) {
        Logger::error("Failed to initialize GLEW");
        glfwDestroyWindow(m_window);
        glfwTerminate();
        return false;
    }

    glEnable(GL_MULTISAMPLE); // Enable MSAA
    
    // Initialize ImGui
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    
    ImGuiIO& io = ImGui::GetIO();
    io.ConfigFlags |= ImGuiConfigFlags_DockingEnable;
    
    // Apply initial dark theme
    applyTheme(m_theme);

    // DPI scaling
    // On Linux/X11, glfwGetWindowContentScale often returns the desktop scale
    // factor (e.g. 2.0 on 4K) but the framebuffer is already at native resolution,
    // so we query framebuffer vs window size to detect actual content scaling.
    float xscale = 1.0f, yscale = 1.0f;
    glfwGetWindowContentScale(m_window, &xscale, &yscale);
    int fbW, fbH, winW, winH;
    glfwGetFramebufferSize(m_window, &fbW, &fbH);
    glfwGetWindowSize(m_window, &winW, &winH);
    // If framebuffer == window size, the OS is NOT doing pixel-doubling,
    // so content scale > 1 likely just means a high-DPI panel at native res.
    if (winW > 0 && fbW > 0) {
        float actualScale = static_cast<float>(fbW) / static_cast<float>(winW);
        if (actualScale < 1.5f) {
            // No pixel doubling — use 1.0 so we don't double-scale
            xscale = 1.0f;
        }
    }
    m_dpiScale = xscale;
    
    // Use a clean, readable font size
    float fontSize = 20.0f * m_dpiScale;
    ImFontConfig fontConfig;
    fontConfig.SizePixels = fontSize;
    // FONT COVERAGE IS A HARD CONSTRAINT ON EVERY RENDERED STRING. AddFontDefault is the embedded
    // ProggyClean bitmap font, whose glyph ranges are 0x0020-0x00FF only. A codepoint outside that
    // range has no glyph and ImGui substitutes its fallback, which for ProggyClean draws as '?'.
    // So any non-ASCII character in a string that reaches ImGui — an em dash, a degree sign, an
    // arrow — silently renders as a question mark on screen. That already bit this codebase once:
    // the clinical hedge "(geometric descriptors on estimated dose - not clinical)" was written with
    // an em dash and displayed as "estimated dose ? not clinical", i.e. the sentence that exists to
    // stop a reader treating reporting numbers as clinical became unreadable. Keep rendered GUI text
    // ASCII. Strings going to std::cout / std::ostream (CLI printers, Logger) are unaffected and may
    // use typographic characters. Enforced by `RenderedGuiStrings.AreAsciiOnly` (tests/gui), which
    // scans every file under src/gui that calls ImGui, and `DefaultFontHasNoEmDashGlyph`, which pins
    // the premise so the rule can be relaxed deliberately if a wider font is ever loaded here.
    io.Fonts->AddFontDefault(&fontConfig);
    
    if (!ImGui_ImplGlfw_InitForOpenGL(m_window, true)) {
        Logger::error("Failed to initialize ImGui GLFW backend");
        ImGui::DestroyContext();
        glfwDestroyWindow(m_window);
        glfwTerminate();
        return false;
    }
    
    if (!ImGui_ImplOpenGL3_Init("#version 330")) {
        Logger::error("Failed to initialize ImGui OpenGL3 backend");
        ImGui_ImplGlfw_Shutdown();
        ImGui::DestroyContext();
        glfwDestroyWindow(m_window);
        glfwTerminate();
        return false;
    }
    
    // Load theme toggle icon
    loadTexture(OPTIRAD_GUI_IMG_DIR "/day-and-night.png", &m_themeIconTexture);
    loadTexture(OPTIRAD_GUI_IMG_DIR "/eye_open.png", &m_eyeOpenTexture);
    loadTexture(OPTIRAD_GUI_IMG_DIR "/eye_closed.png", &m_eyeClosedTexture);
    loadMaskTexture(OPTIRAD_GUI_IMG_DIR "/import_csv.png", &m_csvIconTexture);

    // Create 3D view
    m_view3D = std::make_unique<View3D>();
    m_view3D->init();
    m_view3D->setDarkMode(m_theme == AppTheme::Dark);
    
    // Create panels
    m_patientPanel = std::make_unique<PatientPanel>(m_appState, m_eyeOpenTexture, m_eyeClosedTexture);
    m_planningPanel = std::make_unique<PlanningPanel>(m_appState);
    m_stfPanel = std::make_unique<StfPanel>(m_appState);
    m_phaseSpacePanel = std::make_unique<PhaseSpacePanel>(m_appState);
    m_optimizationPanel = std::make_unique<OptimizationPanel>(m_appState);
    m_leafSequencingPanel = std::make_unique<LeafSequencingPanel>(m_appState);
    m_doseStatsPanel = std::make_unique<DoseStatsPanel>(m_appState, m_csvIconTexture);
    m_dvhPanel = std::make_unique<DVHPanel>(m_appState);
    m_deliveryPanel = std::make_unique<DeliveryPanel>(m_appState);
    
    // Phase Space panel hidden by default
    m_phaseSpacePanel->setVisible(false);
    // Create slice views
    m_axialView = std::make_unique<SliceView>(SliceOrientation::Axial);
    m_sagittalView = std::make_unique<SliceView>(SliceOrientation::Sagittal);
    m_coronalView = std::make_unique<SliceView>(SliceOrientation::Coronal);
    m_bevView = std::make_unique<BevView>(m_appState);
    m_view3D->setDelivery(&m_appState.delivery);
    m_axialView->setDelivery(&m_appState.delivery);
    m_sagittalView->setDelivery(&m_appState.delivery);
    m_coronalView->setDelivery(&m_appState.delivery);

    // Start in the first workspace of the planning workflow.
    applyWorkspace(Workspace::ImportContouring);

    return true;
}

namespace {

// Shared scaffolding for every workspace: rebuild the dockspace from scratch
// and split it into a left "panels" column and a right "views" column.
struct DockScaffold {
    ImGuiID dockspace;
    ImGuiID panels;
    ImGuiID views;

    explicit DockScaffold(float panelFraction) {
        dockspace = ImGui::GetID("MainDockSpace");
        ImGui::DockBuilderRemoveNode(dockspace);
        ImGui::DockBuilderAddNode(dockspace, ImGuiDockNodeFlags_DockSpace);
        ImGuiViewport* viewport = ImGui::GetMainViewport();
        ImGui::DockBuilderSetNodeSize(dockspace, viewport->WorkSize);
        ImGui::DockBuilderSetNodePos(dockspace, viewport->WorkPos);
        ImGui::DockBuilderSplitNode(dockspace, ImGuiDir_Left, panelFraction, &panels, &views);
    }
    void finish() { ImGui::DockBuilderFinish(dockspace); }
};

// Shared 2x2 view grid used by every workspace so the anatomy views never
// move: Axial | Sagittal on top, Coronal | 3D at the bottom.
struct ViewGrid {
    ImGuiID axial, sagittal, coronal, view3d;
    explicit ViewGrid(ImGuiID area) {
        ImGuiID top, bottom;
        ImGui::DockBuilderSplitNode(area, ImGuiDir_Down, 0.5f, &bottom, &top);
        ImGui::DockBuilderSplitNode(top, ImGuiDir_Left, 0.5f, &axial, &sagittal);
        ImGui::DockBuilderSplitNode(bottom, ImGuiDir_Left, 0.5f, &coronal, &view3d);
    }
    void dock() const {
        ImGui::DockBuilderDockWindow("Axial", axial);
        ImGui::DockBuilderDockWindow("Sagittal", sagittal);
        ImGui::DockBuilderDockWindow("Coronal", coronal);
        ImGui::DockBuilderDockWindow("3D View", view3d);
    }
};

// 3D Slicer-style plot layout: top row = 3D View | DVH, bottom row = the
// three slice views side by side. Used by Import and Planning.
struct SlicerGrid {
    ImGuiID view3d, dvh, axial, coronal, sagittal;
    explicit SlicerGrid(ImGuiID area) {
        ImGuiID top, bottom;
        // The node taken in the split direction comes first: cut Down for the
        // bottom slice row, leaving the 3D/DVH row on top.
        ImGui::DockBuilderSplitNode(area, ImGuiDir_Down, 0.45f, &bottom, &top);
        ImGui::DockBuilderSplitNode(top, ImGuiDir_Left, 0.5f, &view3d, &dvh);
        ImGuiID axialRest;
        ImGui::DockBuilderSplitNode(bottom, ImGuiDir_Left, 0.34f, &axial, &axialRest);
        ImGui::DockBuilderSplitNode(axialRest, ImGuiDir_Left, 0.5f, &coronal, &sagittal);
    }
    void dock() const {
        ImGui::DockBuilderDockWindow("3D View", view3d);
        ImGui::DockBuilderDockWindow("DVH", dvh);
        ImGui::DockBuilderDockWindow("Axial", axial);
        ImGui::DockBuilderDockWindow("Coronal", coronal);
        ImGui::DockBuilderDockWindow("Sagittal", sagittal);
    }
};

} // namespace

void Application::setupDockLayout() {
    if (m_useLegacyLayout) {
        // Original all-in-one layout: two sidebars + 2x2 views + bottom strip.
        DockScaffold d(0.35f);
        ImGuiID sidebar1Node, sidebar2Node;
        ImGui::DockBuilderSplitNode(d.panels, ImGuiDir_Left, 0.40f, &sidebar1Node, &sidebar2Node);

        ImGuiID viewsNode, bottomNode;
        ImGui::DockBuilderSplitNode(d.views, ImGuiDir_Down, 0.25f, &bottomNode, &viewsNode);
        ImGuiID topRow, bottomRow;
        ImGui::DockBuilderSplitNode(viewsNode, ImGuiDir_Down, 0.50f, &bottomRow, &topRow);
        ImGuiID axialNode, sagittalNode;
        ImGui::DockBuilderSplitNode(topRow, ImGuiDir_Left, 0.50f, &axialNode, &sagittalNode);
        ImGuiID view3dNode, coronalNode;
        ImGui::DockBuilderSplitNode(bottomRow, ImGuiDir_Left, 0.50f, &view3dNode, &coronalNode);

        ImGuiID sidebar1Top, sidebar1Bottom;
        ImGui::DockBuilderSplitNode(sidebar1Node, ImGuiDir_Down, 0.65f, &sidebar1Bottom, &sidebar1Top);
        ImGuiID sidebar2Top, sidebar2Bottom;
        ImGui::DockBuilderSplitNode(sidebar2Node, ImGuiDir_Down, 0.65f, &sidebar2Bottom, &sidebar2Top);

        ImGui::DockBuilderDockWindow("Patient Data", sidebar1Top);
        ImGui::DockBuilderDockWindow("Planning", sidebar1Bottom);

        ImGuiID stfNode, deliveryNode;
        ImGui::DockBuilderSplitNode(sidebar2Top, ImGuiDir_Down, 0.5f, &deliveryNode, &stfNode);
        ImGui::DockBuilderDockWindow("STF Generation", stfNode);
        ImGui::DockBuilderDockWindow("Delivery", deliveryNode);
        ImGui::DockBuilderDockWindow("Optimization", sidebar2Bottom);
        ImGui::DockBuilderDockWindow("Leaf Sequencing", sidebar2Bottom);
        ImGui::DockBuilderDockWindow("Phase Space", stfNode);

        ImGui::DockBuilderDockWindow("Axial", axialNode);
        ImGui::DockBuilderDockWindow("Sagittal", sagittalNode);
        ImGui::DockBuilderDockWindow("Coronal", coronalNode);
        ImGui::DockBuilderDockWindow("3D View", view3dNode);
        ImGui::DockBuilderDockWindow("DVH", view3dNode);
        ImGui::DockBuilderDockWindow("BEV", view3dNode);
        ImGui::DockBuilderDockWindow("Dose Statistics", bottomNode);
        d.finish();
        return;
    }
    setupDockLayoutFor(m_workspace);
}

void Application::setupDockLayoutFor(Workspace ws) {
    // Import/Planning/Optimize share the exact same view area: Slicer-style
    // grid with DVH + BEV tabbed on top of the top-right cell and Dose
    // Statistics below. Only the left column changes between workspaces.
    DockScaffold d(0.21f);
    ImGuiID patientNode;
    switch (ws) {
    case Workspace::ImportContouring:
        // Patient panel fills the left column.
        patientNode = d.panels;
        ImGui::DockBuilderDockWindow("Patient Data", patientNode);
        break;
    case Workspace::Planning:
        // Patient (compact, top) + Planning below.
        {
            ImGuiID planningNode;
            ImGui::DockBuilderSplitNode(d.panels, ImGuiDir_Down, 0.72f, &planningNode, &patientNode);
            ImGui::DockBuilderDockWindow("Patient Data", patientNode);
            ImGui::DockBuilderDockWindow("Planning", planningNode);
        }
        break;
    case Workspace::Optimization:
        // Patient (compact, top) + Optimization (+ Leaf Sequencing tab) below.
        {
            ImGuiID optNode;
            ImGui::DockBuilderSplitNode(d.panels, ImGuiDir_Down, 0.72f, &optNode, &patientNode);
            ImGui::DockBuilderDockWindow("Patient Data", patientNode);
            ImGui::DockBuilderDockWindow("Optimization", optNode);
            ImGui::DockBuilderDockWindow("Leaf Sequencing", optNode); // tabbed
        }
        break;
    default:
        break;
    }

    SlicerGrid g(d.views);
    g.dock();
    // Top-right cell: DVH + BEV always tabbed on top, Dose Statistics below
    // (50/50). The BEV mode (m_bevMode) simply hides Dose Statistics, letting
    // the tab pair fill the cell.
    ImGuiID dvhTop, doseStatsNode;
    ImGui::DockBuilderSplitNode(g.dvh, ImGuiDir_Down, 0.5f, &doseStatsNode, &dvhTop);
    // DVH first so it's the first tab; the active tab is set explicitly.
    ImGui::DockBuilderDockWindow("DVH", dvhTop);
    ImGui::DockBuilderDockWindow("BEV", dvhTop);
    ImGui::DockBuilderDockWindow("Dose Statistics", doseStatsNode);
    // Dock nodes default their active tab to the last-docked window; pin it
    // to the mode's preferred window instead. TabId = GetID("#TAB") of the
    // window, i.e. ImHashStr("#TAB") seeded with ImHashStr(window name).
    if (ImGuiDockNode* pairNode = ImGui::DockBuilderGetNode(dvhTop)) {
        const char* want = m_bevMode ? "BEV" : "DVH";
        pairNode->SelectedTabId = ImHashStr("#TAB", 0, ImHashStr(want));
    }

    // Hidden windows stay pre-docked so re-enabling them from the View menu
    // docks them in place instead of floating.
    ImGui::DockBuilderDockWindow("STF Generation", d.panels);
    ImGui::DockBuilderDockWindow("Phase Space", d.panels);
    ImGui::DockBuilderDockWindow("Delivery", d.panels);
    if (ws != Workspace::Planning) ImGui::DockBuilderDockWindow("Planning", d.panels);
    if (ws != Workspace::Optimization) {
        ImGui::DockBuilderDockWindow("Optimization", d.panels);
        ImGui::DockBuilderDockWindow("Leaf Sequencing", d.panels);
    }
    d.finish();
}

void Application::setAllPanelsVisible(bool visible) {
    m_patientPanel->setVisible(visible);
    m_planningPanel->setVisible(visible);
    m_stfPanel->setVisible(visible);
    m_optimizationPanel->setVisible(visible);
    m_leafSequencingPanel->setVisible(visible);
    m_doseStatsPanel->setVisible(visible);
    m_dvhPanel->setVisible(visible);
    m_deliveryPanel->setVisible(visible);
    m_axialView->setVisible(visible);
    m_sagittalView->setVisible(visible);
    m_coronalView->setVisible(visible);
    m_bevView->setVisible(visible);
    m_view3DVisible = visible;
    // Phase Space stays opt-in in every layout.
    m_phaseSpacePanel->setVisible(visible && m_phaseSpacePanel->isVisible());
}

void Application::applyWorkspace(Workspace ws) {
    m_workspace = ws;
    m_useLegacyLayout = false;
    // A manual switch makes any pending suggestion toast irrelevant.
    m_suggestionActive = false;
    m_patientPanel->setWorkspace(ws);
    setAllPanelsVisible(false);
    // The anatomy view grid is identical in every workspace.
    m_axialView->setVisible(true);
    m_sagittalView->setVisible(true);
    m_coronalView->setVisible(true);
    m_view3DVisible = true;
    switch (ws) {
    case Workspace::ImportContouring:
        m_patientPanel->setVisible(true);
        break;
    case Workspace::Planning:
        m_patientPanel->setVisible(true);
        m_planningPanel->setVisible(true);
        break;
    case Workspace::Optimization:
        m_patientPanel->setVisible(true);
        m_optimizationPanel->setVisible(true);
        m_leafSequencingPanel->setVisible(true);
        break;
    default:
        break;
    }
    // Shared view area: DVH + BEV tabs always visible, Dose Statistics below
    // unless the BEV mode hides it.
    m_dvhPanel->setVisible(true);
    m_bevView->setVisible(true);
    m_doseStatsPanel->setVisible(!m_bevMode);
    m_layoutInitialized = false; // rebuild the dock layout next frame
    m_workspaceJustSwitched = true;
}

// Switches the top-right cell between BEV on top (bevMode, after a plan
// clears the imported dose) and DVH on top with Dose Statistics below. BEV and
// DVH stay tabbed together; only Dose Statistics visibility and the active tab
// change, so no dock rebuild is needed.
void Application::setTopRightMode(bool bevMode) {
    if (m_bevMode == bevMode) return;
    m_bevMode = bevMode;
    m_doseStatsPanel->setVisible(!bevMode);
    if (bevMode) m_raiseDvhTab = false; // a BEV click cancels a pending raise
    if (!m_useLegacyLayout) {
        ImGui::SetWindowFocus(bevMode ? "BEV" : "DVH");
    }
}

void Application::run() {
    while (!glfwWindowShouldClose(m_window)) {
        glfwPollEvents();
        
        // Clear default framebuffer
        int display_w, display_h;
        glfwGetFramebufferSize(m_window, &display_w, &display_h);
        glViewport(0, 0, display_w, display_h);
        glClearColor(0.1f, 0.1f, 0.1f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
        
        // Start ImGui frame
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();

        // Re-apply theme every frame (ImGui immediate-mode best practice)
        applyTheme(m_theme);

        // F1..F4: one-key workspace switching.
        for (int i = 0; i < static_cast<int>(Workspace::Count); ++i) {
            if (ImGui::IsKeyPressed(kWorkspaceKeys[i], false)) {
                applyWorkspace(static_cast<Workspace>(i));
                break;
            }
        }
        
        // Create fullscreen dockspace host window
        ImGuiViewport* viewport = ImGui::GetMainViewport();
        ImGui::SetNextWindowPos(viewport->WorkPos);
        ImGui::SetNextWindowSize(viewport->WorkSize);
        ImGui::SetNextWindowViewport(viewport->ID);
        
        ImGuiWindowFlags hostFlags = 
            ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoTitleBar |
            ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoResize |
            ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBringToFrontOnFocus |
            ImGuiWindowFlags_NoNavFocus | ImGuiWindowFlags_NoBackground |
            ImGuiWindowFlags_MenuBar;
        
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
        
        ImGui::Begin("DockSpaceHost", nullptr, hostFlags);
        ImGui::PopStyleVar(3);
        
        // Render menu bar inside host window
        renderMenuBar();
        
        // Setup initial layout BEFORE the first DockSpace call
        ImGuiID dockspace_id = ImGui::GetID("MainDockSpace");
        if (!m_layoutInitialized) {
            setupDockLayout();
            m_layoutInitialized = true;
        }
        
        // Create the dockspace
        ImGui::DockSpace(dockspace_id, ImVec2(0.0f, 0.0f), ImGuiDockNodeFlags_None);
        
        ImGui::End(); // DockSpaceHost
        
        // Render panels
        m_patientPanel->render();

        // Imports can replace the patient and reset the plan in this frame.
        auto* data = m_patientPanel->getPatientData();
        m_view3D->setPatientData(data);
        m_axialView->setPatientData(data);
        m_sagittalView->setPatientData(data);
        m_coronalView->setPatientData(data);

        // Complete async jobs even when their owning panel is hidden by the
        // active workspace; render() is intentionally visibility-gated.
        m_planningPanel->update();
        m_optimizationPanel->update();
        m_leafSequencingPanel->update();

        m_view3D->setStf(m_appState.displayStf());
        m_stfPanel->setBeamRenderer(m_view3D->getBeamRenderer());

        std::vector<const PhaseSpaceBeamSource*> sources;
        if (m_appState.phaseSpaceLoaded()) {
            sources.reserve(m_appState.phaseSpaceSources.size());
            for (const auto& src : m_appState.phaseSpaceSources) {
                sources.push_back(src.get());
            }
        }
        m_view3D->setPhaseSpaceSources(sources);
        m_phaseSpacePanel->setPhaseSpaceRenderer(m_view3D->getPhaseSpaceRenderer());

        m_planningPanel->render();
        m_stfPanel->render();
        if (m_phaseSpacePanel->isVisible()) {
            m_phaseSpacePanel->render();
        }
        m_optimizationPanel->render();
        m_leafSequencingPanel->render();
        m_doseStatsPanel->render();
        m_appState.delivery.synchronize(m_appState);
        m_appState.delivery.advance(ImGui::GetIO().DeltaTime);
        m_deliveryPanel->render();
        // DVH renders before BEV: docked tab order (and the initial selected
        // tab) follows the order windows first appear, and BEV/DVH share a cell.
        m_dvhPanel->render();
        // Both sets of controls act before any patient view renders this frame.
        m_bevView->render();
        
        // Pass dose data to slice views AFTER panels render
        if (m_appState.doseAvailable() && m_appState.doseResult && m_appState.displayGrid) {
            m_axialView->setDoseData(m_appState.doseResult.get(), m_appState.displayGrid.get());
            m_sagittalView->setDoseData(m_appState.doseResult.get(), m_appState.displayGrid.get());
            m_coronalView->setDoseData(m_appState.doseResult.get(), m_appState.displayGrid.get());
        } else {
            m_axialView->setDoseData(nullptr, nullptr);
            m_sagittalView->setDoseData(nullptr, nullptr);
            m_coronalView->setDoseData(nullptr, nullptr);
        }
        
        // Render slice views (each creates its own ImGui window)
        m_axialView->render();
        m_sagittalView->render();
        m_coronalView->render();
        
        // Render 3D View inside an ImGui window
        render3DViewWindow();

        // Drive the shared DVH/BEV layout from the selected dock tab, not
        // NavWindow: focusing a checkbox or starting a plot interaction must
        // not be mistaken for switching tabs.
        if (!m_useLegacyLayout && m_dvhPanel->isVisible() && m_bevView->isVisible()) {
            ImGuiWindow* dvhWindow = ImGui::FindWindowByName("DVH");
            ImGuiWindow* bevWindow = ImGui::FindWindowByName("BEV");
            if (dvhWindow && bevWindow && dvhWindow->DockNode &&
                dvhWindow->DockNode == bevWindow->DockNode) {
                const ImGuiID selectedTab = dvhWindow->DockNode->SelectedTabId;
                if (selectedTab == dvhWindow->TabId) setTopRightMode(false);
                else if (selectedTab == bevWindow->TabId) setTopRightMode(true);
            }
        }

        //After a workspace switch, focus the view that matters most there.
        if (m_workspaceJustSwitched) {
            m_workspaceJustSwitched = false;
            const char* focusWindow =
                (m_workspace == Workspace::Optimization) ? "Optimization" :
                (m_bevMode) ? "BEV" : "3D View";
            ImGui::SetWindowFocus(focusWindow);
        } else if (!focus3DView) {
            ImGui::SetWindowFocus("3D View");
            focus3DView = true;
        }

        // Show the DVH (and Dose Stats) when optimization finishes.
        if (m_appState.optimizationJustFinished.exchange(false)) {
            setTopRightMode(false);
            ImGui::SetWindowFocus("DVH");
        }
        // Suggest the next workspace when a workflow step completes.
        if (m_appState.dicomImportJustFinished.exchange(false)) {
            // Fresh dose data: show the DVH + Dose Stats stack again. The
            // tab pair keeps the last-focused window active, so raise DVH —
            // and keep retrying until it sticks (the import modal steals
            // focus back while it closes).
            setTopRightMode(false);
            m_raiseDvhTab = true;
            suggestWorkspace(Workspace::Planning, "DICOM import complete.");
        }
        if (m_raiseDvhTab && !m_useLegacyLayout) {
            ImGui::SetWindowFocus("DVH");
            ImGuiWindow* dvhWindow = ImGui::FindWindowByName("DVH");
            if (dvhWindow && dvhWindow->DockNode &&
                dvhWindow->DockNode->SelectedTabId == dvhWindow->TabId)
                m_raiseDvhTab = false;
        }
        if (m_appState.planJustCreated.exchange(false)) {
            // The new plan clears the imported dose, so the DVH is empty:
            // switch the top-right cell to BEV (no Dose Stats).
            setTopRightMode(true);
            suggestWorkspace(Workspace::Optimization, "Plan created.");
        }
        if (m_appState.doseModelJustComputed.exchange(false)) {
            suggestWorkspace(Workspace::Optimization, "Dose model ready.");
        }
        renderWorkspaceSuggestion();

        // Finalize ImGui frame
        ImGui::Render();
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        
        glfwSwapBuffers(m_window);
    }
}

void Application::render3DViewWindow() {
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    if (!m_view3DVisible) {
        ImGui::PopStyleVar();
        return;
    }
    ImGui::Begin("3D View", &m_view3DVisible, ImGuiWindowFlags_HorizontalScrollbar);
    ImGui::PopStyleVar();

    DeliveryPanel::renderTabBarQuickControls(m_appState.delivery);

    ImVec2 avail = ImGui::GetContentRegionAvail();
    int w = static_cast<int>(avail.x);
    int h = static_cast<int>(avail.y);
    
    if (w > 0 && h > 0) {
        // Render the 3D scene to FBO
        m_view3D->render(w, h);
        
        // Display the FBO texture (flipped vertically since OpenGL coordinates are bottom-up)
        ImGui::Image(
            reinterpret_cast<void*>(static_cast<intptr_t>(m_view3D->getTextureID())),
            avail,
            ImVec2(0, 1), ImVec2(1, 0) // UV flipped for OpenGL
        );
        
        // Handle mouse input when 3D view is hovered
        if (ImGui::IsItemHovered()) {
            m_view3D->handleImGuiInput();
        }
    }
    
    ImGui::End();
}

void Application::shutdown() {
    if (m_view3D) {
        m_view3D->cleanup();
    }
    
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
    
    if (m_themeIconTexture) {
        glDeleteTextures(1, &m_themeIconTexture);
        m_themeIconTexture = 0;
    }
    if (m_eyeOpenTexture) {
        glDeleteTextures(1, &m_eyeOpenTexture);
        m_eyeOpenTexture = 0;
    }
    if (m_eyeClosedTexture) {
        glDeleteTextures(1, &m_eyeClosedTexture);
        m_eyeClosedTexture = 0;
    }
    if (m_csvIconTexture) {
        glDeleteTextures(1, &m_csvIconTexture);
        m_csvIconTexture = 0;
    }
    if (m_window) {
        glfwDestroyWindow(m_window);
    }
    glfwTerminate();
}

void Application::renderWorkspacesMenu() {
    if (ImGui::BeginMenu("Workspaces")) {
        for (int i = 0; i < static_cast<int>(Workspace::Count); ++i) {
            bool selected = (m_workspace == static_cast<Workspace>(i));
            if (ImGui::MenuItem(kWorkspaceNames[i], kWorkspaceKeyNames[i], &selected)) {
                applyWorkspace(static_cast<Workspace>(i));
            }
        }
        ImGui::Separator();
        if (ImGui::MenuItem("Show All Panels (legacy layout)")) {
            m_useLegacyLayout = true;
            m_patientPanel->setWorkspace(Workspace::ImportContouring);
            setAllPanelsVisible(true);
            m_phaseSpacePanel->setVisible(false);
            m_layoutInitialized = false;
        }
        ImGui::EndMenu();
    }
}

void Application::renderWorkspaceButtons() {
    // One-click workspace switcher styled like the plain menu items (File,
    // Workspaces): no button frame, no group tint, no inner separators.
    // The active workspace is shown with accent-colored text.
    const ImVec4 accent = (m_theme == AppTheme::Dark) ? ImVec4(0.478f, 0.631f, 0.851f, 1.0f)
                                                      : ImVec4(0.153f, 0.275f, 0.471f, 1.0f);
    ImGui::Separator();
    ImGui::SameLine();

    // Flat like menu-bar items: transparent, hover uses the menu highlight color.
    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0, 0, 0, 0));
    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImGui::GetStyleColorVec4(ImGuiCol_Header));
    ImGui::PushStyleColor(ImGuiCol_ButtonActive, ImGui::GetStyleColorVec4(ImGuiCol_HeaderActive));
    for (int i = 0; i < static_cast<int>(Workspace::Count); ++i) {
        const bool active = (m_workspace == static_cast<Workspace>(i));
        if (active) {
            // Selected workspace: accent-filled like a menu tab, white text.
            ImGui::PushStyleColor(ImGuiCol_Button, accent);
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent);
            ImGui::PushStyleColor(ImGuiCol_ButtonActive, accent);
            ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1, 1, 1, 1));
        }
        if (ImGui::Button((std::string(kWorkspaceShortNames[i]) + "##wsBtn").c_str(),
                          ImVec2(0, ImGui::GetFrameHeight()))) {
            applyWorkspace(static_cast<Workspace>(i));
        }
        if (active)
            ImGui::PopStyleColor(4);
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("%s  (%s)", kWorkspaceNames[i], kWorkspaceKeyNames[i]);
    }
    ImGui::PopStyleColor(3);
    ImGui::Separator();
}

void Application::suggestWorkspace(Workspace ws, const char* reason) {
    if (m_workspace == ws) return; // already there, nothing to suggest
    m_suggestionActive = true;
    m_suggestionWorkspace = ws;
    m_suggestionReason = reason;
    m_suggestionExpireTime = ImGui::GetTime() + 12.0;
}

void Application::renderWorkspaceSuggestion() {
    if (!m_suggestionActive) return;
    if (ImGui::GetTime() > m_suggestionExpireTime) {
        m_suggestionActive = false;
        return;
    }

    ImGuiViewport* viewport = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(ImVec2(viewport->WorkPos.x + viewport->WorkSize.x * 0.5f,
                                   viewport->WorkPos.y + 60.0f),
                            ImGuiCond_Always, ImVec2(0.5f, 0.0f));
    ImGui::SetNextWindowBgAlpha(0.95f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 6.0f);
    ImGui::Begin("##WorkspaceSuggestion", nullptr,
                 ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize |
                     ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoCollapse |
                     ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoSavedSettings |
                     ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav |
                     ImGuiWindowFlags_Tooltip);

    ImGui::TextColored(ImVec4(1.0f, 0.85f, 0.4f, 1.0f), "%s", m_suggestionReason.c_str());
    const char* targetName = kWorkspaceNames[static_cast<int>(m_suggestionWorkspace)];
    const char* targetKey = kWorkspaceKeyNames[static_cast<int>(m_suggestionWorkspace)];
    ImGui::Text("Next step: %s (%s)", targetName, targetKey);
    ImGui::SameLine();
    const ImVec4 accent = (m_theme == AppTheme::Dark) ? ImVec4(0.245f, 0.420f, 0.655f, 1.0f)
                                                      : ImVec4(0.153f, 0.275f, 0.471f, 1.0f);
    ImGui::PushStyleColor(ImGuiCol_Button, accent);
    ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1, 1, 1, 1));
    if (ImGui::Button("Switch")) {
        applyWorkspace(m_suggestionWorkspace);
        m_suggestionActive = false;
    }
    ImGui::PopStyleColor(2);
    ImGui::SameLine();
    if (ImGui::Button("Keep current")) {
        m_suggestionActive = false;
    }
    ImGui::End();
    ImGui::PopStyleVar();
}

void Application::renderDeliveryQuickControls() {
    auto& delivery = m_appState.delivery;
    if (!delivery.available()) return;

    ImGui::Separator();
    ImGui::SameLine();

    const float size = ImGui::GetFrameHeight();

    // Same subtle tint as the workspace group (C5).
    {
        const ImVec2 cur = ImGui::GetCursorScreenPos();
        const float top = ImGui::GetWindowPos().y;
        const float bottom = top + ImGui::GetWindowSize().y; // the menu bar is its own window
        const float w = 3.0f * size + 80.0f * m_dpiScale + 3.0f * ImGui::GetStyle().ItemSpacing.x;
        ImGui::GetWindowDrawList()->AddRectFilled(
            ImVec2(cur.x - 4.0f, top + 2.0f),
            ImVec2(cur.x + w + 4.0f, bottom - 2.0f),
            ImGui::GetColorU32(getThemeColors().menuGroupBg), 3.0f);
    }

    // Play / pause (pause drawn as two thick bars, matching the other icons).
    auto* barDraw = ImGui::GetWindowDrawList();
    if (delivery.playing) {
        if (ImGui::Button("##deliveryQuickPlay", ImVec2(size, size)))
            delivery.togglePlaying();
        const ImVec2 bmin = ImGui::GetItemRectMin();
        const float barW = size * 0.18f, barGap = size * 0.16f;
        const float top = bmin.y + size * 0.25f, bottom = bmin.y + size * 0.75f;
        const float left = bmin.x + (size - 2.0f * barW - barGap) * 0.5f;
        const ImU32 iconCol = ImGui::GetColorU32(ImGuiCol_Text);
        barDraw->AddRectFilled({left, top}, {left + barW, bottom}, iconCol);
        barDraw->AddRectFilled({left + barW + barGap, top},
                               {left + 2.0f * barW + barGap, bottom}, iconCol);
    } else if (ImGui::ArrowButton("##deliveryQuickPlay", ImGuiDir_Right)) {
        delivery.togglePlaying();
    }
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip(delivery.playing ? "Pause delivery" : "Play delivery");

    // Rewind
    ImGui::SameLine();
    if (ImGui::ArrowButton("##deliveryQuickRewind", ImGuiDir_Left))
        delivery.rewind();
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Rewind whole plan");

    // Speed
    ImGui::SameLine();
    ImGui::SetNextItemWidth(80.0f * m_dpiScale);
    ImGui::SliderFloat("##deliveryQuickSpeed", &delivery.playbackSpeed, 0.1f, 10.0f, "%.1fx");
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Delivery playback speed");

    // Remove / restore the delivery overlays everywhere (3D, slices, BEV).
    // Same yellow cross in both states: solid when overlays are visible,
    // faded when they are hidden (click toggles).
    ImGui::SameLine();
    auto* draw = ImGui::GetWindowDrawList();
    // Bright yellow reads well on the dark button background; in light mode
    // use a darker amber so the cross stays visible on white.
    const ImVec4 crossColor = (m_theme == AppTheme::Dark)
        ? ImVec4(1.0f, 0.9f, 0.2f, 1.0f)
        : ImVec4(0.72f, 0.55f, 0.0f, 1.0f);
    const ImU32 kYellow = ImGui::GetColorU32(delivery.showOverlays
        ? crossColor
        : ImVec4(crossColor.x, crossColor.y, crossColor.z, 0.35f));
    if (ImGui::Button("##deliveryQuickOverlays", ImVec2(size, size)))
        delivery.showOverlays = !delivery.showOverlays;
    const ImVec2 mn = ImGui::GetItemRectMin(), mx = ImGui::GetItemRectMax();
    const float pad = size * 0.30f;
    draw->AddLine({mn.x + pad, mn.y + pad}, {mx.x - pad, mx.y - pad}, kYellow, 2.5f);
    draw->AddLine({mn.x + pad, mx.y - pad}, {mx.x - pad, mn.y + pad}, kYellow, 2.5f);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip(delivery.showOverlays ? "Remove the yellow delivery overlays"
                                                : "Restore the yellow delivery overlays");
}

void Application::renderMenuBar() {
    if (ImGui::BeginMenuBar()) {
        if (ImGui::BeginMenu("File")) {
            if (ImGui::MenuItem("Import DICOM...")) {
                // Trigger import dialog in patient panel
            }
            ImGui::Separator();
            if (ImGui::MenuItem("Exit")) {
                glfwSetWindowShouldClose(m_window, true);
            }
            ImGui::EndMenu();
        }

        renderWorkspacesMenu();
        renderWorkspaceButtons();

        if (ImGui::BeginMenu("View")) {
            // Toggle panel visibility
            bool patientVis = m_patientPanel->isVisible();
            if (ImGui::MenuItem("Patient Panel", nullptr, &patientVis)) {
                m_patientPanel->setVisible(patientVis);
            }
            
            bool planningVis = m_planningPanel->isVisible();
            if (ImGui::MenuItem("Planning Panel", nullptr, &planningVis)) {
                m_planningPanel->setVisible(planningVis);
            }
            
            bool stfVis = m_stfPanel->isVisible();
            if (ImGui::MenuItem("STF Panel", nullptr, &stfVis)) {
                m_stfPanel->setVisible(stfVis);
            }
            
            bool phaseVis = m_phaseSpacePanel->isVisible();
            if (ImGui::MenuItem("Phase Space Panel", nullptr, &phaseVis)) {
                m_phaseSpacePanel->setVisible(phaseVis);
            }
            
            bool optVis = m_optimizationPanel->isVisible();
            if (ImGui::MenuItem("Optimization Panel", nullptr, &optVis)) {
                m_optimizationPanel->setVisible(optVis);
            }
            
            bool lsVis = m_leafSequencingPanel->isVisible();
            if (ImGui::MenuItem("Leaf Sequencing Panel", nullptr, &lsVis)) {
                m_leafSequencingPanel->setVisible(lsVis);
            }
            
            bool doseVis = m_doseStatsPanel->isVisible();
            if (ImGui::MenuItem("Dose Statistics", nullptr, &doseVis)) {
                m_doseStatsPanel->setVisible(doseVis);
            }

            bool dvhVis = m_dvhPanel->isVisible();
            if (ImGui::MenuItem("DVH", nullptr, &dvhVis)) {
                m_dvhPanel->setVisible(dvhVis);
            }
            bool deliveryVis = m_deliveryPanel->isVisible();
            if (ImGui::MenuItem("Delivery Panel", nullptr, &deliveryVis))
                m_deliveryPanel->setVisible(deliveryVis);
            
            ImGui::Separator();
            
            bool axialVis = m_axialView->isVisible();
            if (ImGui::MenuItem("Axial View", nullptr, &axialVis)) {
                m_axialView->setVisible(axialVis);
            }
            
            bool sagVis = m_sagittalView->isVisible();
            if (ImGui::MenuItem("Sagittal View", nullptr, &sagVis)) {
                m_sagittalView->setVisible(sagVis);
            }
            
            bool corVis = m_coronalView->isVisible();
            if (ImGui::MenuItem("Coronal View", nullptr, &corVis)) {
                m_coronalView->setVisible(corVis);
            }
            
            bool view3DVis = m_view3DVisible;
            if (ImGui::MenuItem("3D View", nullptr, &view3DVis)) {
                m_view3DVisible = view3DVis;
            }
            
            bool bevVis = m_bevView->isVisible();
            if (ImGui::MenuItem("BEV", nullptr, &bevVis)) {
                m_bevView->setVisible(bevVis);
            }
            
            ImGui::Separator();
            
            if (ImGui::MenuItem("Reset Layout")) {
                // Re-apply the current workspace's layout and panel set.
                if (m_useLegacyLayout) {
                    m_layoutInitialized = false;
                    m_patientPanel->setWorkspace(Workspace::ImportContouring);
                    setAllPanelsVisible(true);
                    m_phaseSpacePanel->setVisible(false);
                } else {
                    applyWorkspace(m_workspace);
                }
            }
            
            ImGui::EndMenu();
        }

        // --- Right-aligned group: delivery quick controls + theme toggle ---
        {
            const ImGuiStyle& style = ImGui::GetStyle();
            const float sepW = style.SeparatorSize;
            const float themeW = 20.0f * m_dpiScale + 2.0f * style.FramePadding.x;
            // Must match exactly what renderDeliveryQuickControls() + the theme
            // toggle consume, otherwise the group is not flush right.
            float stripW = sepW + style.ItemSpacing.x + themeW;
            if (m_appState.delivery.available()) {
                const float size = ImGui::GetFrameHeight();
                stripW += sepW + style.ItemSpacing.x +        // leading separator
                          size + style.ItemSpacing.x +        // play/pause
                          size + style.ItemSpacing.x +        // rewind
                          80.0f * m_dpiScale + style.ItemSpacing.x +  // speed
                          size;                               // overlay toggle
            }
            const float avail = ImGui::GetContentRegionAvail().x;
            if (avail > stripW + 40.0f)
                ImGui::SetCursorPosX(ImGui::GetCursorPosX() + avail - stripW);
            renderDeliveryQuickControls();
        }

        // --- Theme toggle (right side of menu bar) ---
        ImGui::Separator();

        // Draw the icon button
        ImVec2 iconSize(20.0f * m_dpiScale, 20.0f * m_dpiScale);
        ImGui::PushStyleColor(ImGuiCol_Button,        ImVec4(0, 0, 0, 0));
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.3f, 0.3f, 0.3f, 0.4f));
        ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(0.5f, 0.5f, 0.5f, 0.4f));
        if (m_themeIconTexture) {
            if (ImGui::ImageButton("##themeToggle",
                    reinterpret_cast<void*>(static_cast<intptr_t>(m_themeIconTexture)),
                    iconSize)) {
                m_theme = (m_theme == AppTheme::Dark) ? AppTheme::Light : AppTheme::Dark;
                applyTheme(m_theme);
                m_view3D->setDarkMode(m_theme == AppTheme::Dark);
            }
        } else {
            // Fallback text button if icon didn't load
            if (ImGui::Button(m_theme == AppTheme::Dark ? "Light" : "Dark")) {
                m_theme = (m_theme == AppTheme::Dark) ? AppTheme::Light : AppTheme::Dark;
                applyTheme(m_theme);
                m_view3D->setDarkMode(m_theme == AppTheme::Dark);
            }
        }
        ImGui::PopStyleColor(3);
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("%s mode", m_theme == AppTheme::Dark ? "Switch to Light" : "Switch to Dark");
        }

        ImGui::EndMenuBar();
    }
}

} // namespace optirad
