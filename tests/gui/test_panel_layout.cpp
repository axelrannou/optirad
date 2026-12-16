#include <gtest/gtest.h>
#include "gui/panels/DVHPanel.hpp"
#include "gui/panels/DoseStatsPanel.hpp"
#include "gui/panels/OptimizationPanel.hpp"
#include "gui/panels/PatientPanel.hpp"
#include <imgui.h>
#include <imgui_internal.h>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

namespace optirad::tests {

class PanelLayoutTest : public testing::Test {
protected:
    GuiAppState state;

    void SetUp() override {
        ImGui::CreateContext();
        auto& io = ImGui::GetIO();
        io.IniFilename = nullptr;
        io.DisplaySize = ImVec2(1600, 1200);
        io.DeltaTime = 1.0f / 60.0f;
        unsigned char* pixels;
        int width, height;
        io.Fonts->GetTexDataAsRGBA32(&pixels, &width, &height);

        auto grid = std::make_shared<Grid>();
        grid->setDimensions(1, 1, 1);
        grid->setSpacing(1, 1, 1);
        auto dose = std::make_shared<DoseMatrix>();
        dose->setGrid(*grid);
        dose->allocate();
        dose->at(0, 0, 0) = 60.0;
        state.patientData = std::make_shared<PatientData>();
        auto ct = std::make_unique<Volume<int16_t>>();
        ct->setGrid(*grid);
        ct->allocate();
        state.patientData->setCTVolume(std::move(ct));
        auto structures = std::make_unique<StructureSet>();
        for (int i = 0; i < 12; ++i) {
            auto structure = std::make_unique<Structure>();
            structure->setName("Structure_" + std::to_string(i));
            structure->setType("PTV");
            structure->setVoxelIndices({0});
            structures->addStructure(std::move(structure));
        }
        state.patientData->setStructureSet(std::move(structures));
        state.doseStore.addDose("Dose", dose, grid);
        state.syncSelectedDose();
    }

    void TearDown() override { ImGui::DestroyContext(); }

    void frame(IPanel& panel, ImVec2 size = ImVec2(420, 750)) {
        ImGui::NewFrame();
        ImGui::SetNextWindowPos(ImVec2(0, 0), ImGuiCond_Always);
        ImGui::SetNextWindowSize(size, ImGuiCond_Always);
        panel.render();
        ImGui::Render();
    }

    ImGuiTable* table(const char* windowName, const char* tableName) {
        const auto* window = ImGui::FindWindowByName(windowName);
        if (!window) return nullptr;
        return GImGui->Tables.GetByKey(ImHashStr(tableName, 0, window->ID));
    }
};

TEST_F(PanelLayoutTest, LastDvhStructureWrapsAndCanBeClickedWithoutResizing) {
    DVHPanel panel(state);
    frame(panel);
    frame(panel);
    auto* window = ImGui::FindWindowByName("DVH");
    ASSERT_NE(window, nullptr);
    // Since the 0185db7 redesign the toggles live in a "Structures (N/N
    // visible)" section that is collapsed by default. Open it exactly the way
    // a header click does: CollapsingHeader stores its open flag in the panel
    // window's state storage under the header's ImGui ID. The label pins that
    // ID with "###DvhStructures" so it no longer depends on the visible count.
    const ImGuiID headerId = ImHashStr("DvhStructures", 0, window->ID);
    window->DC.StateStorage->SetInt(headerId, 1);
    frame(panel);
    // The checkboxes are inside BeginChild("DVHStructList"); their IDs are
    // hashed against the child window's ID. BeginChild registers the window
    // under the generated name "DVH/DVHStructList_<childid>" and the window's
    // own ID is ImHashStr of that full name, which is NOT
    // window->GetID("DVHStructList") (BeginChild pushes the child id on the
    // ID stack only for the items, not for the window registration), so
    // FindWindowByID(GetID(...)) cannot work and we scan by name prefix.
    ImGuiWindow* child = nullptr;
    for (int i = 0; i < GImGui->Windows.Size; ++i) {
        ImGuiWindow* w = GImGui->Windows[i];
        if (strncmp(w->Name, "DVH/DVHStructList", sizeof("DVH/DVHStructList") - 1) == 0) { child = w; break; }
    }
    ASSERT_NE(child, nullptr) << "Structures section must contain the list child window";
    const ImGuiID lastToggle = ImHashStr("Structure_11", 0, child->ID);
    auto& io = ImGui::GetIO();
    ImVec2 hit(-1, -1);
    for (int y = 100; y < 500 && hit.x < 0; y += 8) {
        for (int x = 10; x < 400; x += 8) {
            io.AddMousePosEvent(static_cast<float>(x), static_cast<float>(y));
            frame(panel);
            if (GImGui->HoveredId == lastToggle) {
                hit = ImVec2(static_cast<float>(x), static_cast<float>(y));
                break;
            }
        }
    }
    ASSERT_GE(hit.x, 0) << "Last structure toggle must remain inside the narrow panel";
    EXPECT_LE(window->ScrollMax.x, 1.0f);
    io.AddMousePosEvent(-100, -100);
    frame(panel);
    // Count only the DVH window's own draw list: the plot curves are drawn
    // there, while the checkbox list lives in the child window's draw list.
    // TotalVtxCount would let the (unrelated) collapse of the whole section
    // dominate the delta and mask a checkbox that never flips visibility.
    const int withCurve = window->DrawList->VtxBuffer.Size;
    EXPECT_GT(withCurve, 0);
    io.AddMousePosEvent(hit.x, hit.y);
    frame(panel);
    io.AddMouseButtonEvent(ImGuiMouseButton_Left, true);
    frame(panel);
    io.AddMouseButtonEvent(ImGuiMouseButton_Left, false);
    frame(panel);
    io.AddMousePosEvent(-100, -100);
    frame(panel);
    EXPECT_LT(window->DrawList->VtxBuffer.Size, withCurve);
    // The header's ID is pinned (###DvhStructures), so hiding one curve must
    // NOT collapse the section: the child list stays open and interactive.
    EXPECT_EQ(window->DC.StateStorage->GetInt(headerId, -1), 1);
    EXPECT_TRUE(child->WasActive) << "Structures section must stay open across toggles";
}

// The plan-quality columns are the part of this table most likely to be silently mis-wired: a DSC
// printed under the "R50" header looks entirely plausible on screen. The panel declares headers and
// fills cells from one shared list, so the list alone cannot be checked against itself — the header
// strings are asserted as literals here, and each header's value is asserted to be the field it
// names. Together they pin header ↔ field for every column.
TEST_F(PanelLayoutTest, PlanQualityColumnsAreLabelledWithTheirOwnField) {
    StructureDoseStats probe;
    probe.volumeCm3 = 11.0;
    probe.integralDoseGyCm3 = 12.0;
    probe.paddickCI = 13.0;
    probe.r50 = 14.0;
    probe.gradientIndex = 15.0;
    probe.doseGradientScore = 16.0;

    const auto cols = doseStatsQualityColumns(probe);
    const char* expectedHeaders[6] = {"Vol (cm3)", "ID (Gy*cm3)", "PaddickCI", "R50", "GI", "DSC"};
    const double expectedValues[6] = {probe.volumeCm3, probe.integralDoseGyCm3, probe.paddickCI,
                                      probe.r50, probe.gradientIndex,
                                      probe.doseGradientScore};
    ASSERT_EQ(static_cast<int>(cols.size()), 6);
    for (int i = 0; i < 6; ++i) {
        EXPECT_STREQ(cols[i].header, expectedHeaders[i]);
        EXPECT_EQ(cols[i].value, expectedValues[i])
            << "column '" << expectedHeaders[i] << "' carries the wrong field";
    }
    // The sentinels must be mutually distinct or a swap could pass unnoticed.
    for (int i = 0; i < 6; ++i)
        for (int j = i + 1; j < 6; ++j) EXPECT_NE(expectedValues[i], expectedValues[j]);
}

// And the rendered table must actually declare those headers, in that order, after the 16
// established columns. This catches the list being right in isolation but bypassed (or the column
// count drifting from the TableSetupColumn calls, which silently drops the last column).
TEST_F(PanelLayoutTest, DoseStatsTableDeclaresThePlanQualityHeaders) {
    DoseStatsPanel panel(state);
    for (int i = 0; i < 3; ++i) frame(panel);
    auto* data = table("Dose Statistics", "DoseStatsTable");
    ASSERT_NE(data, nullptr);
    // 16 established + 6 numeric plan-quality + the per-structure Note column.
    ASSERT_EQ(data->ColumnsCount, 16 + 6 + 1);
    const char* expected[6] = {"Vol (cm3)", "ID (Gy*cm3)", "PaddickCI", "R50", "GI", "DSC"};
    for (int i = 0; i < 6; ++i)
        EXPECT_STREQ(ImGui::TableGetColumnName(data, 16 + i), expected[i]) << "column " << 16 + i;
    EXPECT_STREQ(ImGui::TableGetColumnName(data, 16 + 6), "Note");
}

// The Note column is the only surface on which a thin target's reason reaches the GUI in the mixed
// case. The aggregate is VALID there (another target is measurable) and its note is empty, so the
// aggregate-level note row is blank; and the numeric columns render "-", identical to an
// organ-at-risk. Without this column the reason exists in the struct, the CLI and both CSVs and
// nowhere in the panel a clinician is looking at.
TEST_F(PanelLayoutTest, UnmeasurableTargetReasonReachesTheTable) {
    state.getOrComputeStats(0, *state.patientData);
    auto& stats = state.statsCache.at(state.doseStore.getSelected()->id);
    ASSERT_FALSE(stats.empty());
    stats.front().indicesUnavailableReason = "not measurable on this dose grid";

    DoseStatsPanel panel(state);
    for (int i = 0; i < 3; ++i) frame(panel);
    auto* data = table("Dose Statistics", "DoseStatsTable");
    ASSERT_NE(data, nullptr);

    const int noteCol = 16 + 6;
    ASSERT_LT(noteCol, data->ColumnsCount);

    // The cell text must actually be submitted, not merely declared as a column. ImGui's draw lists
    // do not retain strings, so the capture goes through ImGui's own text log, which records every
    // RenderText call including the ones a hidden column clips away.
    // Every plan-quality column is DefaultHide, and BeginTable re-derives IsUserEnabled from
    // IsUserEnabledNextFrame each frame, so both have to be forced or the cells are never submitted.
    for (int c = 0; c < data->ColumnsCount; ++c) {
        data->Columns[c].IsUserEnabled = 1;
        data->Columns[c].IsUserEnabledNextFrame = 1;
    }
    // ImGui's draw lists do not retain strings, so the capture goes through ImGui's own text log,
    // which records every RenderText call. LogBegin needs a current window, hence the capture
    // window opened inside the frame before the panel renders.
    ImGui::NewFrame();
    ImGui::SetNextWindowPos(ImVec2(0, 0), ImGuiCond_Always);
    ImGui::SetNextWindowSize(ImVec2(420, 750), ImGuiCond_Always);
    ImGui::Begin("capture");
    ImGui::LogToBuffer(200);
    // EndWindow() calls LogFinish() when the window being ended is the log's own window. Detach it
    // so the capture survives the End() below and covers panel.render().
    GImGui->LogWindow = nullptr;
    ImGui::End();
    panel.render();
    // LogFinish() clears the buffer, so the text has to be copied out first.
    const std::string logged(GImGui->LogBuffer.begin(), GImGui->LogBuffer.end());
    ImGui::LogFinish();
    ImGui::Render();
    EXPECT_NE(logged.find("not measurable on this dose grid"), std::string::npos)
        << "the per-structure reason is declared as a column but never rendered";
}

TEST_F(PanelLayoutTest, StatisticsFitLongNamesCountsAndHeadersAndScrollBothWays) {
    state.patientData->getStructureSet()->getStructure(0)->setName("A_very_long_structure_name_for_statistics");
    state.getOrComputeStats(0, *state.patientData);
    auto& stats = state.statsCache.at(state.doseStore.getSelected()->id);
    stats.front().numVoxels = 1000000;
    stats.front().totalStructureVoxels = 10000000;
    DoseStatsPanel panel(state);
    for (int i = 0; i < 5; ++i) frame(panel, ImVec2(420, 200));
    auto* data = table("Dose Statistics", "DoseStatsTable");
    ASSERT_NE(data, nullptr);
    // Since 0185db7 the "Voxels" and "Coverage (%)" columns are
    // ImGuiTableColumnFlags_DefaultHide: hidden until enabled from the table
    // header menu. Flip the same flag that menu uses and lay out again so the
    // fit invariant below covers all three columns.
    data->Columns[1].IsUserEnabledNextFrame = true;
    data->Columns[2].IsUserEnabledNextFrame = true;
    for (int i = 0; i < 3; ++i) frame(panel, ImVec2(420, 200));
    EXPECT_GE(data->Columns[0].WidthGiven, ImGui::CalcTextSize(stats.front().name.c_str()).x);
    EXPECT_LE(data->Columns[0].WidthGiven, ImGui::CalcTextSize(stats.front().name.c_str()).x + 2.0f);
    EXPECT_GE(data->Columns[1].WidthGiven, ImGui::CalcTextSize("1000000 / 10000000").x);
    EXPECT_GE(data->Columns[2].WidthGiven, ImGui::CalcTextSize("Coverage (%)").x);
    EXPECT_GT(data->InnerWindow->ScrollMax.x, 0);
    EXPECT_GT(data->InnerWindow->ScrollMax.y, 0);
}

TEST_F(PanelLayoutTest, StructureTableFitsCustomAndPlainHeadersWhenTheyAreLongest) {
    ImGui::GetStyle().ItemSpacing.x = 0.0f;
    auto* structures = state.patientData->getStructureSet();
    for (size_t i = 0; i < structures->getCount(); ++i) {
        structures->getStructure(i)->setName("I");
        structures->getStructure(i)->setType("X");
    }

    PatientPanel panel(state, 1, 2);
    for (int i = 0; i < 5; ++i) frame(panel, ImVec2(800, 700));
    auto* data = table("Patient Data", "Structures");
    ASSERT_NE(data, nullptr);
    const float visibilityWidth = ImGui::GetTextLineHeight() * 1.58f +
                                  ImGui::GetStyle().FramePadding.x * 2.0f;
    EXPECT_GE(data->Columns[0].WidthGiven + 1.0f, visibilityWidth + ImGui::CalcTextSize("Name").x);
    EXPECT_GE(data->Columns[1].WidthGiven, ImGui::CalcTextSize("Type").x);
    EXPECT_GE(data->Columns[2].WidthGiven, ImGui::CalcTextSize("Contours").x);

    structures->getStructure(0)->setType("Longer structure type");
    for (int i = 0; i < 5; ++i) frame(panel, ImVec2(800, 700));
    EXPECT_GE(data->Columns[1].WidthGiven, ImGui::CalcTextSize("Longer structure type").x);

    for (int i = 0; i < 5; ++i) frame(panel, ImVec2(140, 700));
    ASSERT_GT(data->InnerWindow->ScrollMax.x, 0.0f);
    ImGui::SetScrollX(data->InnerWindow, data->InnerWindow->ScrollMax.x);
    for (int i = 0; i < 5; ++i) frame(panel, ImVec2(140, 700));
    const auto& contours = data->Columns[2];
    EXPECT_LE(contours.ClipRect.Min.x, contours.WorkMinX);
    EXPECT_GE(contours.ClipRect.Max.x, contours.WorkMinX + ImGui::CalcTextSize("Contours").x);
}

TEST_F(PanelLayoutTest, ObjectiveCombosFitLongestOptionsAndDoseNamesGrowWithData) {
    ImGui::GetIO().FontGlobalScale = 1.5f;
    ImGui::GetStyle().ScaleAllSizes(1.5f);
    const std::string longName = "A_very_long_target_structure_name";
    state.patientData->getStructureSet()->getStructure(0)->setName(longName);
    state.plan = std::make_shared<Plan>();
    state.plan->setDeliveryMode(DeliveryMode::VMAT);
    state.plan->setPrescribedDose(60);
    OptimizationPanel optimization(state);
    for (int i = 0; i < 5; ++i) frame(optimization);
    auto* objectives = table("Optimization", "ObjTable");
    ASSERT_NE(objectives, nullptr);
    const float decoration = ImGui::GetStyle().FramePadding.x * 2 + ImGui::GetFrameHeight();
    EXPECT_GE(objectives->Columns[0].WidthGiven, ImGui::CalcTextSize(longName.c_str()).x + decoration);
    EXPECT_GE(objectives->Columns[1].WidthGiven, ImGui::CalcTextSize("Squared Deviation").x + decoration);
    EXPECT_GT(objectives->InnerWindow->ScrollMax.x, 0);

    PatientPanel patient(state);
    for (int i = 0; i < 5; ++i) frame(patient);
    auto* doses = table("Patient Data", "DoseList");
    ASSERT_NE(doses, nullptr);
    const float initialWidth = doses->Columns[1].WidthGiven;
    const std::string renamed = "Dose_with_a_much_longer_name_than_the_original";
    state.doseStore.renameDose(0, renamed);
    for (int i = 0; i < 5; ++i) frame(patient);
    EXPECT_GT(doses->Columns[1].WidthGiven, initialWidth);
    EXPECT_GE(doses->Columns[1].WidthGiven, ImGui::CalcTextSize(renamed.c_str()).x);
    EXPECT_GT(doses->InnerWindow->ScrollMax.x, 0);
    state.doseStore.renameDose(0, "Dose");
    for (int i = 0; i < 5; ++i) frame(patient);
    EXPECT_FLOAT_EQ(doses->Columns[1].WidthGiven, initialWidth);
}


// The CSV export truncates two files. `std::ofstream`'s constructor truncates on open, so the
// sibling plan-quality file must be opened and VERIFIED FIRST: opening the per-structure file first,
// writing it, and only then failing to open the sibling leaves a header-only per-structure CSV where
// a previous successful export had written a complete one. The export destroys its own good output
// and reports failure. `PatientPanel`'s multi-dose export already had this order; this pins that the
// single-dose one keeps it.
TEST_F(PanelLayoutTest, FailedPlanQualitySiblingLeavesThePerStructureCsvIntact) {
    namespace fs = std::filesystem;
    const auto dir = fs::temp_directory_path() / "optirad_panel_export_order";
    fs::remove_all(dir);
    fs::create_directories(dir);
    state.exportDir = dir.string();

    // Populate the panel's stats the way render() does.
    DoseStatsPanel panel(state);
    for (int i = 0; i < 3; ++i) frame(panel);

    const fs::path statsPath = dir / "DoseStats_UnknownPatient_Dose.csv";
    const fs::path qualityPath = dir / "DoseStats_UnknownPatient_Dose_PlanQuality.csv";

    // A previous, good export sitting on disk.
    {
        std::ofstream prev(statsPath);
        ASSERT_TRUE(prev);
        prev << "SENTINEL previous good per-structure export\n";
    }
    // Make the sibling impossible to open: a directory cannot be opened as an ofstream target.
    fs::create_directories(qualityPath);

    panel.exportStatsCSV();

    std::ifstream back(statsPath);
    ASSERT_TRUE(back);
    const std::string content((std::istreambuf_iterator<char>(back)),
                              std::istreambuf_iterator<char>());
    fs::remove_all(dir);
    EXPECT_EQ(content, "SENTINEL previous good per-structure export\n")
        << "the per-structure CSV was truncated before the sibling was known to be writable";
}

// ── Font coverage: no rendered GUI string may use a codepoint ProggyClean lacks ──────────────
//
// The application's ONLY font is `io.Fonts->AddFontDefault()` (src/gui/Application.cpp), i.e. the
// embedded ProggyClean bitmap font, whose glyph ranges are 0x0020-0x00FF. A codepoint outside that
// range has no glyph: ImGui substitutes the fallback, and for ProggyClean that fallback renders as
// '?'. The first two non-ASCII GUI strings this feature added were the clinical hedge itself —
// "(geometric descriptors on estimated dose — not clinical)" with a U+2014 EM DASH — which on screen
// reads "estimated dose ? not clinical". A hedge that cannot render is worse than no hedge, so the
// constraint is enforced rather than commented.
//
// Two guards here, plus a third one elsewhere, because they see different things:
//   * `RenderedGuiStringsAreAscii` scans the SOURCE of every file under src/gui that calls ImGui and
//     fails on any non-ASCII character inside a string literal. It catches the literal before it is
//     ever rendered. Comments, char literals and raw strings are skipped, so prose in a comment may
//     still use typographic dashes (and the GLSL shader bodies stay out of scope).
//   * `DefaultFontHasNoEmDashGlyph` pins the underlying premise at runtime, so the source rule
//     cannot silently become obsolete if a real font with wider coverage is ever loaded.
//   * Strings that are BUILT OUTSIDE src/gui and then rendered — `PlanQualityIndices::note` and
//     `StructureDoseStats::indicesUnavailableReason`, both produced in core/workflow and printed by
//     DoseStatsPanel — are invisible to a scan of src/gui. They are pinned by
//     `PlanQualityIndices.ReasonStringsReachTheGuiAsAscii` in tests/core/test_plan_quality.cpp.
//
// Strings that go to std::cout / std::ostream (the CLI printers in PlanAnalysis, Logger messages)
// are NOT constrained by this — a terminal renders U+2014 fine — and are deliberately out of scope:
// only files that call ImGui are scanned. That is why the CLI prints "(assumed - plan carries no
// prescription)" with a hyphen while `PlanAnalysis::print` keeps its box-drawing characters.
namespace {

/// One decoded UTF-8 codepoint plus the byte offset it was found at.
struct BadCodepoint {
    int line;
    unsigned int cp;
};

/// Extracts every string literal from C++ source, skipping comments, char literals and raw strings.
///
/// Deliberately a tiny state machine rather than a regex: a regex cannot tell a string from a
/// comment, and a false negative here is exactly the bug being prevented.
std::vector<BadCodepoint> nonAsciiInStringLiterals(const std::string& src) {
    std::vector<BadCodepoint> out;
    int line = 1;
    enum class St { Code, LineComment, BlockComment, CharLit, StrLit, RawStrLit };
    St st = St::Code;
    std::string rawDelim;
    size_t i = 0;
    auto decodeUtf8 = [&](const std::string& s, size_t p) -> unsigned int {
        const unsigned char b0 = static_cast<unsigned char>(s[p]);
        if (b0 < 0x80) return b0;
        int extra = (b0 >= 0xF0) ? 3 : (b0 >= 0xE0) ? 2 : 1;
        unsigned int cp = b0 & (0xFFu >> (extra + 1));
        for (int k = 1; k <= extra && p + k < s.size(); ++k)
            cp = (cp << 6) | (static_cast<unsigned char>(s[p + k]) & 0x3Fu);
        return cp;
    };
    while (i < src.size()) {
        const char c = src[i];
        if (c == '\n') ++line;
        switch (st) {
        case St::Code:
            if (c == '/' && i + 1 < src.size() && src[i + 1] == '/') { st = St::LineComment; i += 2; }
            else if (c == '/' && i + 1 < src.size() && src[i + 1] == '*') { st = St::BlockComment; i += 2; }
            else if (c == '"' && i > 0 && src[i - 1] == 'R' &&
                     !(i > 1 && (std::isalnum(static_cast<unsigned char>(src[i - 2])) ||
                                 src[i - 2] == '_'))) {
                // Raw string R"( ... )" / R"delim( ... )delim". Skipped entirely: in this tree the
                // only raw strings in GUI sources are GLSL shader bodies, which never reach ImGui,
                // and scanning them as ordinary literals would report their comments as violations.
                const size_t open = src.find('(', i + 1);
                if (open == std::string::npos) { st = St::StrLit; ++i; break; }
                rawDelim = src.substr(i + 1, open - (i + 1));
                i = open + 1;
                st = St::RawStrLit;
            }
            else if (c == '"') { st = St::StrLit; ++i; }
            else if (c == '\'') { st = St::CharLit; ++i; }
            else ++i;
            break;
        case St::LineComment:
            if (c == '\n') st = St::Code;
            ++i;
            break;
        case St::BlockComment:
            if (c == '*' && i + 1 < src.size() && src[i + 1] == '/') { st = St::Code; i += 2; }
            else ++i;
            break;
        case St::CharLit:
            if (c == '\\') i += 2;
            else { if (c == '\'') st = St::Code; ++i; }
            break;
        case St::StrLit:
            if (c == '\\') { i += 2; }
            else if (c == '"') { st = St::Code; ++i; }
            else {
                const unsigned char b = static_cast<unsigned char>(c);
                if (b >= 0x80) {
                    out.push_back({line, decodeUtf8(src, i)});
                    const int extra = (b >= 0xF0) ? 3 : (b >= 0xE0) ? 2 : 1;
                    i += static_cast<size_t>(extra) + 1;
                } else ++i;
            }
            break;
        case St::RawStrLit: {
            // End of a raw string is `)` + delimiter + `"`.
            const std::string term = ")" + rawDelim + "\"";
            if (c == ')' && src.compare(i, term.size(), term) == 0) {
                for (size_t k = 0; k < term.size(); ++k)
                    if (src[i + k] == '\n') ++line;
                i += term.size();
                st = St::Code;
            } else {
                const unsigned char b = static_cast<unsigned char>(c);
                if (b >= 0x80) {
                    out.push_back({line, decodeUtf8(src, i)});
                    const int extra = (b >= 0xF0) ? 3 : (b >= 0xE0) ? 2 : 1;
                    i += static_cast<size_t>(extra) + 1;
                } else ++i;
            }
            break;
        }
        }
    }
    return out;
}

std::string readFile(const std::filesystem::path& p) {
    std::ifstream in(p, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

} // namespace

TEST(RenderedGuiStrings, AreAsciiOnly) {
    const auto guiDir = std::filesystem::path(OPTIRAD_SOURCE_DIR) / "src" / "gui";
    if (!std::filesystem::is_directory(guiDir)) {
        GTEST_SKIP() << "src/gui not found from " << OPTIRAD_SOURCE_DIR;
    }
    std::vector<std::string> offenders;
    int scanned = 0;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(guiDir)) {
        if (!entry.is_regular_file()) continue;
        const auto ext = entry.path().extension().string();
        if (ext != ".cpp" && ext != ".hpp") continue;
        const std::string src = readFile(entry.path());
        // Only files that can put text on screen. Renderers that draw with OpenGL only have no
        // ImGui call at all; the CLI printers in core/ are not scanned either, because a terminal
        // renders U+2014 correctly.
        if (src.find("ImGui::") == std::string::npos) continue;
        ++scanned;
        for (const auto& bad : nonAsciiInStringLiterals(src)) {
            char buf[256];
            std::snprintf(buf, sizeof(buf), "%s:%d U+%04X",
                          entry.path().string().c_str(), bad.line, bad.cp);
            offenders.emplace_back(buf);
        }
    }
    EXPECT_GT(scanned, 10) << "the scan found almost no ImGui-using files — the guard is vacuous";
    EXPECT_TRUE(offenders.empty())
        << "non-ASCII codepoint in a string literal of a file that calls ImGui. The only font is "
           "AddFontDefault (ProggyClean, 0x0020-0x00FF); anything outside renders as '?'. "
           "Offenders:\n  "
        << [&] {
               std::string s;
               for (const auto& o : offenders) s += "\n  " + o;
               return s;
           }();
}

TEST(RenderedGuiStrings, DefaultFontHasNoEmDashGlyph) {
    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr;
    io.DisplaySize = ImVec2(800, 600);
    unsigned char* pixels;
    int w = 0, h = 0;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);   // builds the atlas with the default font
    ImGui::NewFrame();
    ImFont* font = ImGui::GetFont();
    ASSERT_NE(font, nullptr);
    // The premise of the source rule above: ASCII is covered, U+2014 is not. If a future change
    // loads a font that DOES cover U+2014, this fails and the source rule can be relaxed on purpose
    // rather than by accident.
    EXPECT_TRUE(font->IsGlyphInFont('A'));
    EXPECT_TRUE(font->IsGlyphInFont('-'));
    EXPECT_FALSE(font->IsGlyphInFont(0x2014))   // EM DASH
        << "the default font now covers U+2014 — the ASCII-only source rule can be relaxed";
    ImGui::EndFrame();
    ImGui::DestroyContext();
}

} // namespace optirad::tests
