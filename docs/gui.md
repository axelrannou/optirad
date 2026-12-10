# GUI Module (`optirad_gui`)

The GUI module provides a modern Dear ImGui-based graphical interface for interactive treatment planning with 2D/3D visualization, async task execution, and a panel-based layout.

**Library:** `optirad_gui`  
**Dependencies:** `optirad_workflow`, `optirad_core`, `optirad_io`, `optirad_geometry`, `optirad_optimization`, `optirad_phsp`, `imgui`, OpenGL, GLFW, GLEW, glm  
**Optional:** OpenMP

## Files

### Application Layer

| File | Description |
|------|-------------|
| `Application.hpp/cpp` | Main application class |
| `Window.hpp/cpp` | GLFW window wrapper |
| `Renderer.hpp/cpp` | OpenGL frame management |
| `AppState.hpp` | Shared application state |

### Panels (`panels/`)

| File | Description |
|------|-------------|
| `IPanel.hpp` | Abstract panel interface |
| `PatientPanel.hpp/cpp` | DICOM import, patient info, structure list |
| `PlanningPanel.hpp/cpp` | Plan configuration, STF, matrix-free dose model |
| `StfPanel.hpp/cpp` | STF details, per-beam visibility |
| `PhaseSpacePanel.hpp/cpp` | Phase-space beam loading and statistics |
| `OptimizationPanel.hpp/cpp` | Objective config, optimizer settings |
| `DoseStatsPanel.hpp/cpp` | Plan analysis statistics table |
| `DVHPanel.hpp/cpp` | Dedicated DVH panel with comparison overlay |
| `LeafSequencingPanel.hpp/cpp` | Leaf sequencing controls and deliverable-dose results |
| `panels/ImportedPlanDoseView.hpp/cpp` | Imported RTPLAN summary, dose recomputation from its leaves, RTDOSE output calibration |
| `BeamPanel.hpp/cpp` | Beam information display |
| `LogPanel.hpp/cpp` | Log message viewer |

### Views (`views/`)

| File | Description |
|------|-------------|
| `IView.hpp` | Abstract view interface |
| `SliceView.hpp/cpp` | 2D slice rendering with dose overlay |
| `View3D.hpp/cpp` | 3D viewport with orbit camera |
| `DVHView.hpp/cpp` | DVH curve plotting |
| `BevView.hpp/cpp` | Beam's Eye View with fluence and aperture visualization |

### 3D Renderers (`views/renderers/`)

| File | Description |
|------|-------------|
| `VolumeRenderer.hpp/cpp` | GPU raycasting volume renderer |
| `StructureRenderer.hpp/cpp` | Marching cubes surface meshes |
| `BeamRenderer.hpp/cpp` | Beam ray visualization |
| `PhaseSpaceRenderer.hpp/cpp` | Phase-space particle rendering |
| `CubeRenderer.hpp/cpp` | Wireframe reference cube |
| `AxisLabels.hpp/cpp` | 3D axis labels |
| `MarchingCubesTables.hpp` | Lookup tables for marching cubes |

## Architecture

### Application

Main entry point. Initializes GLFW window, ImGui context, and runs the main loop.

```cpp
class Application {
    bool init();       // Create window, init OpenGL, setup ImGui
    void run();        // Main loop: poll events → begin frame → render panels/views → end frame
    void shutdown();   // Cleanup
};
```

Internally holds:
- `GuiAppState` — Shared state container
- 3× `SliceView` — Axial, Sagittal, Coronal
- `View3D` — 3D viewport
- `DVHView` and `BevView` — Specialized dose-analysis and beam-eye displays
- 10 Panels — Patient, Planning, STF, PhaseSpace, Optimization, DoseStats, DVH, LeafSequencing, Beam, Log

### GuiAppState

Central shared state container for the GUI. It builds on the shared workflow-state model and adds async task handling, multi-dose bookkeeping, and GUI refresh state.

```cpp
struct GuiAppState {
  // Core workflow state
  std::shared_ptr<PatientData> patientData;
  std::shared_ptr<Plan> plan;
  std::shared_ptr<StfProperties> stfProps;
  std::shared_ptr<Stf> stf;
  std::vector<std::shared_ptr<PhaseSpaceBeamSource>> phaseSpaceSources;
  std::shared_ptr<IDoseOperator> doseOp;   // matrix-free operator
  std::shared_ptr<Grid> doseGrid;
  std::shared_ptr<Grid> computeGrid;

  // Optimization and sequencing state
  std::vector<double> optimizedWeights;
  std::shared_ptr<DoseMatrix> doseResult;
  std::vector<LeafSequenceResult> leafSequences;
  std::vector<double> deliverableWeights;
  std::shared_ptr<DoseMatrix> deliverableDoseResult;
  std::vector<StructureDoseStats> deliverableStats;

  // Multi-dose management and caches
  DoseManager doseManager;
  std::unordered_map<int, std::vector<double>> optWeightsCache;
  std::unordered_map<int, LeafSeqCacheEntry> seqCache;

  // Async task management
  std::atomic<bool> cancelFlag{false};
  std::string taskStatus;
  float taskProgress = 0.f;
  bool taskRunning = false;
  std::atomic<bool> optimizationJustFinished{false};

  // Workflow queries and reset helpers
  bool dicomLoaded() const;
  bool planCreated() const;
  bool stfGenerated() const;
  bool phaseSpaceLoaded() const;
  bool doseOperatorReady() const;
  bool optimizationDone() const;
  bool leafSequenceDone() const;
  bool doseAvailable() const;
  bool isPhaseSpaceMachine() const;
  void syncSelectedDose();
  void resetPlan();
  void resetStf();
  void resetPhaseSpace();
  void resetDoseOperator();
  void resetLeafSequence();
  void resetOptimization();
  void resetAllDoses();
};
```

**Cascade resets:** When upstream data changes, downstream pipeline state is invalidated while the selected display dose can remain available through `DoseManager`.

**VMAT (DAO only):** a VMAT plan is always optimized by direct aperture optimization. The Planning panel's Dose Calculation section is replaced by a few dose settings (grid, backend, threads); no fluence-model build, fluence optimization or sequencing step is needed. The Optimization panel holds the objectives, the NTO, the DAO settings, the *Run DAO* button and the live DAO progress; the Leaf Sequencing panel only shows the resulting apertures and control points.

**Multi-dose support:** The GUI can keep multiple dose maps alive at once, including imported dose, optimization results, and deliverable dose after leaf sequencing. Panels use `DoseManager` versioning and cached per-dose statistics so switching views does not force recomputation every time.

## Panels

Panels and nested lists provide scrolling when their contents exceed the available
space. DVH structure toggles wrap onto additional rows, so structures remain
selectable without widening the panel. Tables fit their columns to the full header
and cell contents (including combo-box previews) and scroll horizontally rather than
squeezing or truncating text. Column widths update as the displayed data changes.

### IPanel Interface

```cpp
class IPanel {
    virtual ~IPanel() = default;
  virtual std::string getName() const = 0;
  virtual void update() = 0;
  virtual void render() = 0;

  void setVisible(bool visible);
  bool isVisible() const;
};
```

### PatientPanel

- File browser dialog for DICOM directory selection
- DICOM import trigger (`DicomImporter::importAll()`)
- Imported RT Dose is selected and available to DVH and Dose Statistics immediately
  when CT and structures are present; no plan or optimization is required.
- A successful patient import replaces the previous patient's plan, doses, and
  analysis caches. A failed import preserves the current patient.
- Patient demographics display (name, ID)
- CT volume information (dimensions, spacing, origin, HU range)
- Structure list with:
  - Eye buttons to show or hide individual structures
  - An eye button in the header to show/hide all; when visibility is mixed, it shows all structures
  - Color indicators
  - Type labels (TARGET/OAR/EXTERNAL)
  - Contour/voxel counts

### ImportedPlanDoseView

Shown in the Planning panel when an RTPLAN was imported with the patient.

- **"Compute dose from RTPLAN leaves"** builds the delivered dose of the imported plan's own
  leaf positions and MU (no optimization) on the RTDOSE grid (or the DAO dose settings' grid) and
  installs it as a selectable dose named `RTPLAN <label> (recomputed)`. When the dose worker
  finishes (here and in the DAO view), it calls glibc `malloc_trim(0)` so the multi-GB of freed
  heap from the OpenMP dose build is returned to the OS instead of sitting in malloc arenas;
  setting `MALLOC_ARENA_MAX` in a launch script can further reduce arena growth but is a
  deployment choice, not an app setting.
- **Effective output calibration (from RTDOSE).** When the recomputation finishes and an imported
  RTDOSE is available, the panel shows a diagnostic estimate of the effective output calibration:
  the median of the vendor/OptiRad dose ratios over the high-dose, low-gradient voxels of the vendor
  grid (`EffectiveOutputCalibration`, `src/validation/`), with the number of voxels used and the fit
  quality (MAD and IQR). It is *diagnostic only* — OptiRad's dose is unchanged — unless the
  **"Apply RTDOSE-derived scaling to this session"** checkbox is on, in which case **both** doses are
  installed: the unscaled `RTPLAN <label> (recomputed)` and a `... scaled x0.8909` copy, so the
  original stays selectable for views, gamma and DVH without recomputing. Toggling the checkbox on
  *after* a computation scales the installed cube on the spot (deep copy × factor, stats recomputed,
  no GPU work); toggling it off leaves the installed scaled entry in place — dose entries are
  immutable once installed. The machine definition is never written to. Applying it is warned
  about in the panel: absolute dose is then calibrated against that RTDOSE, so comparisons against
  it validate shape only, not absolute output.
- **Fit-quality gate.** A well-determined calibration is a *constant* ratio, so the spread of the
  surviving ratios is small (MAD at the 0.5 % level on a matched pair). When MAD > 2.5 % or IQR > 5 %
  of the factor, the estimate is shown in amber with "poor fit quality — inspect before applying":
  a structurally mismatched pair (a partial or boost-only RTDOSE grid, a different plan, a wrong
  machine model) still yields a median, but one that averages over a distribution with no single
  scale — applying it measurably *degrades* the agreement. The checkbox remains user-selectable; the
  number is simply not presented as trustworthy.
- **Integrity gate.** Before estimating anything, the RTDOSE is checked in two arms. The attribute
  arm covers the DICOM metadata (PHYSICAL dose type, GY dose units, PLAN summation, present and
  finite `DoseGridScaling`, `ReferencedRTPlanSequence` matching the imported RTPLAN's SOPInstanceUID,
  consistent FrameOfReferenceUID). The prescription-sanity arm compares the loaded dose grid itself:
  a whole-course PLAN summation must reach at least the prescription, so an RTDOSE whose maximum is
  below 90 % of `ImportedPlan::prescribedDose` is refused as a partial or boost-only grid (the
  Burdenko-029 class: a 10.5 Gy max against a 64 Gy prescription that was internally consistent
  enough to pass the fit-quality gate with MAD 2.35 %). The check is one-sided — boost and
  multi-course plans legitimately exceed the prescription — and is skipped when the plan carries no
  prescription. A refusal is shown with its
  reason — an RTDOSE referencing another plan (e.g. a MIM subtraction file) is not this plan's dose,
  and a ratio against it would be meaningless, not merely inaccurate. The calibration state is
  patient-scoped: loading another patient clears it, so a factor from one patient can never be shown
  or applied against another's RTDOSE.
- **Provenance.** Every estimate is logged with the factor, its source (RTDOSE SOPInstanceUID and
  RTPLAN UID), whether it was applied, the fit-quality verdict, and the selection rule, so a run log
  answers "was this dose calibrated against the same file it is later compared to?".
- **What the number means on real data.** It is *metric-dependent*, and the spread is information:
  on Burdenko-001 the median-ratio fit over the high-dose region gives **≈0.891** on the current
  tree, the iso-point ratio gives **0.880**, and both lie inside the fitted IQR (per-slice medians
  range 0.884–0.904). Expect **≈0.88–0.89** for that pair depending on the metric quoted — 0.876
  (an independent audit's inference) is not the target of this estimator.

### PlanningPanel

- Radiation mode selector (photons)
- Machine selector (Generic, TrueBeamSTx_6X, TrueBeamSTx_6X_2004, TrueBeamSTx_6FFF, Varian_TrueBeam6MV; default TrueBeamSTx_6X). "Apply RTPLAN settings" selects TrueBeamSTx_6X or TrueBeamSTx_6FFF from the plan's beam mode.
  TrueBeamSTx_6X_2004 is the 6X beam carried at the cohort-estimated output calibration 0.900 cGy/MU (see [I/O Module](io.md#absolute-output-calibration-output_cgy_per_mu)); it is an estimate, not a commissioning measurement, and selecting it shows an amber warning under the combo.
- Delivery defaults to VMAT with a clockwise 0 to 360 degree arc and 2 degree
  control point spacing (also the CLI planning defaults). The optimization beam
  (arc sector) width is derived from the control point spacing (~10 deg).
- SMLC uses the configured gantry range (start, step, stop-exclusive) or explicit
  list, with one beam per gantry entry.
- Bixel width slider
- Number of fractions input
- **Create Plan** button → creates `Plan` with `StfProperties`
- **Generate STF** button → runs `PhotonIMRTStfGenerator::generateStf()` (async)
- **Build matrix-free model** button → runs `DoseCalculationPipeline::run()` (async with per-beam progress)
- Dose resolution input
- Advanced (memory / speed): compute backend, GPU budget, fluence pixel size, external-voxel skip, thread count

### StfPanel

- Beam count and total ray/bixel counts
- Per-beam summary table (gantry angle, ray count)
- Per-beam visibility toggles (for 3D view)
- Generation progress indicator
- VMAT: shows the beams of the running DAO resolution (one per control point, rebuilt at every
  resolution), then the control point beams of the selected DAO result; before the DAO only the
  arc seed geometry exists (`GuiAppState::displayStf`). The Planning panel reports control points only;
  the Optimization panel's DAO settings list the spacing and control point count of every resolution.

### PhaseSpacePanel

- Phase-space beam loading interface
- Collimator/couch angle inputs
- Max particles and visualization sample size
- Per-beam visibility toggles
- Particle count statistics (photons, electrons, positrons)
- Energy histogram display

### OptimizationPanel

- Per-structure objective configuration:
  - Objective type selector (SquaredDeviation, SquaredOverdose, SquaredUnderdose, DVH MIN, DVH MAX)
  - Dose/volume parameters
  - Weight sliders (volume-normalized priorities: ~100 for targets and the NTO is a good start)
- **Prescription (Gy)** field, with the template Rx and its source shown next to it ("Prescription
  field" or "plan prescription"); 0 = use the plan prescription
- **Recommended** button: replaces the objectives and NTO by the tested template (per PTV Lower
  D98% ≥ Rx, Upper 0% ≤ 105% Rx, Squared Deviation Rx, priority 100; OAR protocol; NTO 100).
  Disabled, and the template is not loaded for a new patient, until a prescription is known
  (no dose is assumed); *Run* is disabled without a prescription
- Default OAR objectives (also restored by **Recommended**, matched by exact structure name):

  | Structure | Objective | Dose (Gy) | Volume (%) | Weight |
  |-----------|-----------|-----------|------------|--------|
  | Canal_Medullaire | MaxDVH | 45 | 0 | 150 |
  | Poumon_D, Poumon_G (each) | MaxDVH | 20 | 30 | 150 |
  | Coeur | MaxDVH | 40 | 30 | 50 |
  | Oesophage | MaxDVH | 50 | 30 | 50 |

  These are soft optimization penalties, not guaranteed hard constraints. Lung mean dose
  <= 20 Gy remains a separate plan-evaluation criterion; the V20 objective does not enforce it.
  Evaluate the requested strict V20/V40/V50 < 30% criteria after optimization: MaxDVH targets
  an allowed 30% volume, rather than a strict inequality. Per-lung objectives do not replace
  evaluating a combined-lung volume when required by the protocol. Cord and lung limits take
  precedence over heart/oesophagus goals during plan review; weights alone do not guarantee
  this hierarchy. These curated GUI OAR presets do not change the CLI's objective selection.
- Optimizer settings:
  - Max iterations
  - Convergence tolerance
  - Max fluence
  - Memory size (L-BFGS)
- Normal Tissue Objective (Eclipse-style, one for IMRT and VMAT): Use NTO, the Rx it uses (Prescription
  field, else the highest lower target objective), priority, distance from target border (mm, default 1),
  start dose (% Rx), end dose (% Rx), fall-off (/mm), and a preview of the limit curve (0–50 mm)
- VMAT plans: Direct Aperture Optimization settings (iterations per resolution, first control
  point spacing, MU penalty, relative MU smoothing (default 0.2), integrate leaf motion), **Run DAO** button, status and
  the live DAO Progress charts/bars (`DaoOptimizationView`). During a stage's dose-model build, the
  stage text also shows the per-beam preparation progress (`dose model: Beams N/M`)
- IMRT plans: **Optimize** button → runs `LBFGSOptimizer::optimize()` (async), progress bar

### DoseStatsPanel

- Per-structure statistics table:
  - Min/Max/Mean/Std dose
  - D2, D5, D50, D95, D98
  - V20, V40, V50, V60
  - CI, HI (for targets)
  - Included CT voxel count, total structure voxel count, and coverage percentage

The Dose Statistics panel, DVH panel, and both CSV exports use the **same CT
structure voxel centres inside every loaded dose grid**. Dose values are
trilinearly interpolated at these centres; native dose-grid resolutions may
differ. The existing half-voxel boundary support is retained. Outside-grid dose
is unknown, not zero-filled. Genuine zero-dose samples inside the common region
remain included.

Coverage below 100% means all reported metrics describe only the common part of
the organ, not the whole organ. Structures with no common samples are omitted
with a log warning. Adding or removing a dose map invalidates the statistics
cache and changes the common region for every loaded map, even if it is not
selected for the comparison overlay.

CSV `NumVoxels` is the included CT sample count. `TotalStructureVoxels` and
`Coverage(%)` are appended to report the full mask size and included percentage.
Existing CSVs must be regenerated from the dose maps; their aggregate statistics
cannot be corrected by editing voxel counts. Standalone pipeline/CLI analysis
retains its single-dose coverage unless comparison grids are supplied explicitly.

### DVHPanel

- Displays DVH curves for the selected dose map
- Supports an optional comparison dose overlay
- Tracks dose-version changes and recomputes only when needed
- Uses per-structure visibility toggles and configurable maximum dose range

### LeafSequencingPanel

- IMRT: activates after optimization completes, configures intensity levels and minimum segment
  MU, runs `LeafSequencingPipeline` asynchronously and displays per-beam segments
- VMAT: results only (summary, DAO accepted steps and objective, speeds, control point table);
  DAO is configured and run from the Optimization panel
- Integrates with `DoseManager` so deliverable dose becomes selectable like any other dose map

### BeamPanel

- Beam information display
- Summary of beam geometry

### LogPanel

- Scrolling log message viewer
- Severity-colored messages (info, warn, error, debug)

## Views

### SliceView

2D slice rendering with three orthogonal orientations.

**Features:**
- CT image display as OpenGL texture (grayscale)
- Window/level control (window width + center)
- Presets: Soft Tissue (W=400, L=40), Lung (W=1500, L=-600), Bone (W=1800, L=400)
- Slice navigation slider
- Structure contour overlay (colored lines)
- Dose overlay with jet colormap and adjustable opacity
- Coordinated crosshairs across views
- Yellow delivery projections shared with the Delivery panel; the view fits the
  complete trajectory without following the moving aperture

**Orientations:**
| View | Plane | Axes |
|------|-------|------|
| Axial | X-Y | Left-Right × Anterior-Posterior |
| Sagittal | Y-Z | Anterior-Posterior × Superior-Inferior |
| Coronal | X-Z | Left-Right × Superior-Inferior |

### View3D

3D viewport with interactive orbit camera.

**Features:**
- Orbit camera (left-drag to rotate, scroll to zoom, middle-drag to pan)
- Multiple 3D renderers composited in a single viewport
- PIMPL idiom hides OpenGL implementation
- Yellow delivery arcs, direction arrows, physical MLC leaf outlines, and
  divergent aiming lines synchronized with the slice views and BEV

**Uses renderers:**
- `VolumeRenderer` — CT volume raycasting
- `StructureRenderer` — Structure surface meshes
- `BeamRenderer` — Beam ray visualization
- `PhaseSpaceRenderer` — Phase-space particle scatter plot
- `CubeRenderer` — Reference wireframe cube
- `AxisLabels` — L/R, A/P, S/I orientation labels

### DVHView

Dose-volume histogram plot using ImGui drawing primitives.

- Per-structure DVH curves with structure colors
- Per-structure visibility toggles
- Dose axis (Gy) × Volume axis (%)

### BevView

Beam's Eye View for SMLC segments and VMAT control-point playback.

- Defaults to translucent anatomy surfaces using the same structure renderer,
  colors, and visibility as `View3D`, instead of projected contour lines
- Source-aligned perspective with MLC leaves at the beam's source-to-collimator
  distance (SCD); isocenter leaf positions and widths are scaled by SCD/SAD
- Translucent leaf banks keep the anatomy visible, with highlighted leaf tips
- SMLC segment selection shows individual leaves; "All" shows aperture outlines
  rather than superimposing incompatible physical leaf positions
- VMAT playback interpolates anatomy viewing angle and leaf motion together
- Gantry angle is interpolated linearly between control points; delivery speed
  can vary with leaf travel and dose-rate limits. The current planned gantry
  speed is shown in degrees/second, separately from the **Playback** multiplier
- Scroll to zoom; **Reset zoom** restores magnification. Pan and manual orbit
  are disabled so the view always stays aligned with the beam source
- Disable **3D anatomy** to retain the fluence heatmap / 2D aperture display
- Refreshes automatically when dose or sequencing selection changes
- Play/pause, rewind, time, and playback multiplier share the Delivery panel's
  whole-plan clock; either set of controls updates all views

### Delivery panel

The **Delivery** panel is docked under STF Generation (half of that column) and can be reopened from
**View > Delivery Panel**. Use **View > Reset Layout** to restore its default dock.

- Play/pause, rewind, and scrub the entire plan, automatically advancing through
  every arc or SMLC beam; select an individual arc/beam with its slider
- **Show delivery overlays** hides or shows the yellow geometry in all four
  patient views without hiding BEV's ordinary aperture/anatomy display
- Axial displays the projected arc, a tick per VMAT control point, and the direction arrow; coronal and sagittal
  display projected MLC outlines and aiming lines. These are labeled
  **Delivery projection**: they are projections, not intersections with the
  currently selected CT slice
- 3D displays each arc around the patient and the moving MLC at the physical
  source-to-collimator distance, with rays aimed through the aperture
- VMAT uses selected-dose control-point timing. Gantry motion is linear within
  each angular slice, but speed can change between slices; the current speed
  is displayed separately from the playback multiplier
- SMLC timing is estimated from calibrated MU rates, leaf travel, and gantry
  speed limits, with beam-off transitions. Couch motion is not timed. The status
  line reads **Beam on: shooting** during segments and **Beam off: repositioning**
  between them
- Without MLC results, VMAT previews the field at the gantry speed limit and
  SMLC uses an explicitly illustrative one-second dwell per beam

This is a planned-delivery visualization, not a reconstruction from treatment
machine logs. VMAT inter-arc repositioning is not modeled.

## 3D Renderers

### VolumeRenderer

GPU volume raycasting using OpenGL shaders.

**Algorithm:**
1. Upload CT volume as a 3D OpenGL texture (`GL_TEXTURE_3D`, `GL_R16I`)
2. Render a proxy cube (unit cube scaled to volume dimensions)
3. Fragment shader performs ray marching through the 3D texture
4. Apply transfer function (window/level) to map HU to opacity/color

### StructureRenderer

Structure surface mesh generation and rendering.

**Algorithm:**
1. For each visible structure, create a 3D binary mask from voxel indices
2. Run **marching cubes** algorithm on the mask to extract a triangulated isosurface
3. Upload vertex/index buffers to OpenGL
4. Render with structure color and basic lighting

The marching cubes lookup tables are in `MarchingCubesTables.hpp` (256 cases × 16 triangle indices).

### BeamRenderer

Beam geometry visualization.

- Source point → ray target lines (one per ray)
- Isocenter sphere marker
- Per-beam visibility control
- STF beams and their isocenter marker are hidden by default; enable individual
  beams in the STF controls when needed
- Color coding by beam index
- Shared yellow delivery overlays use a separate dynamic line buffer

### PhaseSpaceRenderer

Phase-space particle visualization as point clouds.

- Particle positions rendered as `GL_POINTS`
- Color mapping by energy or particle type
- Direction vectors (optional)
- Per-beam visibility control

### CubeRenderer

Wireframe reference cube showing the CT volume extent.

### AxisLabels

Text labels at the ends of coordinate axes (L/R, A/P, S/I) for patient orientation.

## Async Task Execution

Long-running computations (STF generation, dose calculation, optimization, leaf sequencing) run in background threads:

```cpp
// Example: async dose model build (PlanningPanel pattern)
m_isCalculatingDose = true;
m_state.taskRunning = true;
m_state.cancelFlag = false;

m_doseThread = std::thread([this]() {
    try {
        DoseCalcPipelineOptions opts;      // resolution, backend, fluence pixel, threads, ...
        auto result = DoseCalculationPipeline::run(
            *m_state.plan, *m_state.stf, *m_state.patientData, opts,
            [this](int current, int total) {   // per-beam progress
                m_doseCurrentBeam = current;
                m_doseTotalBeams = total;
            },
            &m_state.cancelFlag);

        m_state.computeGrid = result.doseGrid;
        m_state.doseOp = result.doseOp;
        m_doseStatusMessage = "Matrix-free model ready";
        m_state.doseModelJustComputed = true;
    } catch (const std::exception& e) {
        m_doseStatusMessage = "Error: " + std::string(e.what());
    }
    m_doseCalcDone = true;
});
```

The render thread polls `m_doseCalcDone`, joins `m_doseThread`, and clears `m_state.taskRunning`
when the worker finishes; results are only read on the render thread.

**Cancellation:** Panels check `state.taskRunning` to show progress and disable buttons. The cancel flag propagates to the pipeline and from there to the engine.

## Related Documentation

- [Architecture](architecture.md) — System overview and module dependencies
- [Core Module](core.md) — Data structures displayed and configured by panels
- [Dose Module](dose.md) — Dose calculation invoked from PlanningPanel
- [Optimization Module](optimization.md) — Optimization invoked from OptimizationPanel
- [Phase-Space Module](phsp.md) — Phase-space data rendered by PhaseSpaceRenderer
- [Sequencing Module](sequencing.md) — Leaf sequencing data shown in `LeafSequencingPanel` and `BevView`
