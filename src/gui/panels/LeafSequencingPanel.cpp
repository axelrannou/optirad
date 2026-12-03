#include "LeafSequencingPanel.hpp"
#include "Theme.hpp"
#include "../Layout.hpp"
#include "utils/Logger.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>

namespace optirad {

LeafSequencingPanel::LeafSequencingPanel(GuiAppState& state) : m_state(state) {}

LeafSequencingPanel::~LeafSequencingPanel() {
    if (m_thread.joinable()) m_thread.join();
}

void LeafSequencingPanel::update() {
    if (!m_isRunning || !m_isDone.exchange(false)) return;

    if (m_thread.joinable()) m_thread.join();
    m_isRunning = false;
    m_state.taskRunning = false;

    if (m_pipelineResult.beamSequences.empty()) return;

    m_state.leafSequences = std::move(m_pipelineResult.beamSequences);
    m_state.deliverableWeights = std::move(m_pipelineResult.deliverableWeights);
    m_state.deliverableStats = std::move(m_pipelineResult.deliverableStats);

    if (m_pipelineResult.deliverableDose) {
        m_state.deliverableDoseResult = m_pipelineResult.deliverableDose;
        int seqNum = m_state.nextLeafSeqNumber();
        int doseId = m_state.doseStore.addDose(
            "Leaf Sequencing #" + std::to_string(seqNum),
            m_pipelineResult.deliverableDose,
            m_state.computeGrid);
        m_state.incrementLeafSeqCount();
        m_state.cacheLeafSequencing(doseId, m_state.activeOptDoseId);
        m_displayCache[doseId] = {m_statusMessage};
        m_state.syncSelectedDose();
    }
}

void LeafSequencingPanel::renderArc() {
    const bool imported = m_state.arcResult && m_state.arcResult->fromGivenSequence;
    ImGui::TextUnformatted(imported ? "VMAT: leaf positions and MU of the imported RTPLAN (no DAO)"
                                    : "VMAT: apertures from direct aperture optimization");
    if (!m_state.arcResult) {
        ImGui::TextDisabled("Select a VMAT DAO dose, or run DAO from the Optimization panel.");
        return;
    }
    // ── Results ──
    {
        const auto& seq = m_state.arcResult->sequence;
        ImGui::TextColored(getThemeColors().passText,
            "%zu control points | %.0f MU/fraction (weight %.0f) | %.0f s | %d slowed | %.1f mm leaf travel/cp",
            seq.controlPoints.size(), seq.totalMU * (m_state.plan ? m_state.plan->machineMuPerWeight() : 1.0),
            seq.totalMU, seq.totalTimeSec, seq.slowedControlPoints, seq.meanLeafTravel);
        if (!imported)
            ImGui::Text("DAO: %d accepted steps | objective %.3e -> %.3e",
                m_state.arcResult->leafIterations, m_state.arcResult->initialLeafObjective,
                m_state.arcResult->finalLeafObjective);
        ImGui::Text("Slowest gantry speed: %.2f deg/s | max leaf speed: %.1f mm/s",
                    seq.minGantrySpeed, seq.maxLeafSpeed);

        if (layout::accentHeader("Control Points")) {
            layout::pushDenseTable();
            if (ImGui::BeginTable("CpTable", 6,
                    ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg | layout::contentTableFlags |
                    ImGuiTableFlags_ScrollY, ImVec2(0, 220))) {
                ImGui::TableSetupScrollFreeze(0, 1);
                ImGui::TableSetupColumn("#");
                ImGui::TableSetupColumn("Gantry");
                ImGui::TableSetupColumn("MU");
                ImGui::TableSetupColumn("Time s");
                ImGui::TableSetupColumn("deg/s");
                ImGui::TableSetupColumn("Leaf mm/s");
                ImGui::TableHeadersRow();
                for (size_t i = 0; i < seq.controlPoints.size(); ++i) {
                    const auto& cp = seq.controlPoints[i];
                    ImGui::TableNextRow();
                    ImGui::TableSetColumnIndex(0); ImGui::Text("%zu", i);
                    ImGui::TableSetColumnIndex(1); ImGui::Text("%.1f", cp.geometry.gantryAngle);
                    ImGui::TableSetColumnIndex(2); ImGui::Text("%.2f", cp.mu);
                    ImGui::TableSetColumnIndex(3); ImGui::Text("%.2f", cp.timeSec);
                    ImGui::TableSetColumnIndex(4); ImGui::Text("%.2f", cp.gantrySpeed);
                    ImGui::TableSetColumnIndex(5); ImGui::Text("%.1f", cp.leafSpeed);
                }
                ImGui::EndTable();
            }
            layout::popDenseTable();
        }
    }
}

void LeafSequencingPanel::renderImportedSegments() {
    ImGui::TextUnformatted("Step-and-shoot: segments and MU of the imported RTPLAN (no sequencing)");
    const auto& seqs = m_state.importedSequences;
    const double muScale = m_state.plan->machineMuPerWeight();
    double total = 0.0;
    size_t segments = 0;
    for (const auto& seq : seqs) {
        total += seq.totalMU;
        segments += seq.segments.size();
    }
    ImGui::TextColored(getThemeColors().passText, "%zu beams | %zu segments | %.1f MU/fraction (weight %.2f)",
                       seqs.size(), segments, total * muScale, total);
    layout::pushDenseTable();
    if (ImGui::BeginTable("ImportedSeqTable", 4,
            ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg | layout::contentTableFlags | ImGuiTableFlags_ScrollY)) {
        ImGui::TableSetupScrollFreeze(0, 1);
        ImGui::TableSetupColumn("Beam");
        ImGui::TableSetupColumn("Gantry");
        ImGui::TableSetupColumn("Segments");
        ImGui::TableSetupColumn("MU/fx");
        ImGui::TableHeadersRow();
        for (size_t i = 0; i < seqs.size(); ++i) {
            const Beam* beam = m_state.stf ? m_state.stf->getBeam(seqs[i].beamIndex) : nullptr;
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0); ImGui::Text("%zu", i);
            ImGui::TableSetColumnIndex(1);
            if (beam) ImGui::Text("%.1f", beam->getGantryAngle()); else ImGui::TextUnformatted("-");
            ImGui::TableSetColumnIndex(2); ImGui::Text("%zu", seqs[i].segments.size());
            ImGui::TableSetColumnIndex(3); ImGui::Text("%.1f", seqs[i].totalMU * muScale);
        }
        ImGui::EndTable();
    }
    layout::popDenseTable();
}

void LeafSequencingPanel::render() {
    if (!m_visible) return;

    ImGui::Begin("Leaf Sequencing", &m_visible, ImGuiWindowFlags_HorizontalScrollbar);

    if (m_state.directDao()) {
        renderArc();
        ImGui::End();
        return;
    }
    if (m_state.plan && m_state.plan == m_state.importedPlan && !m_state.importedSequences.empty()) {
        renderImportedSegments();
        ImGui::End();
        return;
    }
    if (!m_state.optimizationDone()) {
        ImGui::TextDisabled("Run optimization first to enable leaf sequencing.");
        ImGui::End();
        return;
    }

    // Auto-restore display state when selected dose changes
    if (!m_isRunning) {
        int ver = m_state.doseStore.version();
        if (ver != m_doseVersion) {
            m_doseVersion = ver;
            // Find the active seq cache entry for this dose selection
            // Check if selected dose is a deliverable dose directly
            auto* sel = m_state.doseStore.getSelected();
            int selId = sel ? sel->id : -1;
            auto it = m_displayCache.find(selId);
            if (it != m_displayCache.end()) {
                m_statusMessage = it->second.statusMessage;
            } else {
                // Check if an optimization dose is selected that has a linked seq
                bool found = false;
                for (const auto& [seqDoseId, seqEntry] : m_state.seqCache) {
                    if (seqEntry.linkedOptDoseId == selId) {
                        auto dit = m_displayCache.find(seqDoseId);
                        if (dit != m_displayCache.end()) {
                            m_statusMessage = dit->second.statusMessage;
                            found = true;
                        }
                        break;
                    }
                }
                if (!found) {
                    m_statusMessage.clear();
                }
            }
        }
    }

    // ── Settings ──
    if (m_isRunning) ImGui::BeginDisabled();
    if (layout::accentHeader("Sequencer Settings", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::SliderInt("Intensity Levels", &m_numLevels, 5, 30);
        ImGui::InputFloat("Min Segment MU", &m_minSegmentMU, 0.1f, 1.0f, "%.1f");
        if (m_minSegmentMU < 0.0f) m_minSegmentMU = 0.0f;
    }
    if (m_isRunning) ImGui::EndDisabled();

    ImGui::Separator();
    ImGui::Spacing();

    // ── Run button / progress ──
    if (m_isRunning) {
        ImGui::TextColored(getThemeColors().progressText, "Sequencing...");
        int cur = m_currentBeam.load();
        int tot = m_totalBeams.load();
        if (tot > 0) {
            float progress = static_cast<float>(cur) / static_cast<float>(tot);
            ImGui::ProgressBar(progress, ImVec2(-1, 0),
                ("Beam " + std::to_string(cur) + " / " + std::to_string(tot)).c_str());
        }

    } else {
        if (layout::primaryButton("Run Leaf Sequencing", layout::fullWidthButtonSize("Run Leaf Sequencing", 30))) {
            if (m_thread.joinable()) m_thread.join();

            m_state.resetLeafSequence();
            m_isRunning = true;
            m_isDone = false;
            m_state.taskRunning = true;
            m_currentBeam = 0;
            m_totalBeams = 0;

            int numLevels = m_numLevels;
            float minMU = m_minSegmentMU;

            m_thread = std::thread([this, numLevels, minMU]() {
                try {
                    LeafSequencerOptions opts;
                    opts.numLevels = numLevels;
                    opts.minSegmentMU = static_cast<double>(minMU);

                    // Use leaf position resolution from machine geometry if available
                    if (m_state.plan) {
                        const auto& mlc = m_state.plan->getMachine().getGeometry();
                        if (mlc.leafPositionResolution > 0.0) {
                            opts.leafPositionResolution = mlc.leafPositionResolution;
                        }
                    }

                    m_pipelineResult = LeafSequencingPipeline::run(
                        m_state.optimizedWeights,
                        *m_state.stf,
                        *m_state.doseOp,
                        *m_state.plan,
                        *m_state.patientData,
                        *m_state.displayGrid,
                        opts,
                        [this](int cur, int tot) {
                            m_currentBeam.store(cur);
                            m_totalBeams.store(tot);
                        },
                        FinalDoseOptions{m_state.fluencePixelMm, m_state.computeBackend,
                                         m_state.gpuMemoryBudgetMiB});

                    m_statusMessage = std::to_string(m_pipelineResult.totalSegments) +
                        " segments | " + std::to_string(static_cast<int>(m_pipelineResult.totalMU)) +
                        " MU | fidelity " +
                        std::to_string(m_pipelineResult.meanFidelity).substr(0, 6);
                } catch (const std::exception& e) {
                    Logger::error("Leaf sequencing failed: " + std::string(e.what()));
                    m_statusMessage = "Error: " + std::string(e.what());
                }
                m_isDone = true;
            });
        }
    }

    // ── Results ──
    if (m_state.leafSequenceDone()) {
        ImGui::Spacing();
        ImGui::TextColored(getThemeColors().passText, "%s", m_statusMessage.c_str());

        if (layout::accentHeader("Per-Beam Results", ImGuiTreeNodeFlags_DefaultOpen)) {
            layout::pushDenseTable();
            if (ImGui::BeginTable("SeqTable", 4,
                    ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg | layout::contentTableFlags |
                    ImGuiTableFlags_ScrollY)) {
                ImGui::TableSetupScrollFreeze(0, 1);
                ImGui::TableSetupColumn("Beam");
                ImGui::TableSetupColumn("Segments");
                ImGui::TableSetupColumn("MU");
                ImGui::TableSetupColumn("Fidelity");
                ImGui::TableHeadersRow();

                for (size_t i = 0; i < m_state.leafSequences.size(); ++i) {
                    const auto& seq = m_state.leafSequences[i];
                    ImGui::TableNextRow();
                    ImGui::TableSetColumnIndex(0);
                    ImGui::Text("%zu", i);
                    ImGui::TableSetColumnIndex(1);
                    ImGui::Text("%zu", seq.segments.size());
                    ImGui::TableSetColumnIndex(2);
                    ImGui::Text("%.1f", seq.totalMU);
                    ImGui::TableSetColumnIndex(3);
                    ImGui::Text("%.4f", seq.fluenceFidelity);
                }

                ImGui::EndTable();
            }
            layout::popDenseTable();
        }
    }

    ImGui::End();
}

} // namespace optirad
