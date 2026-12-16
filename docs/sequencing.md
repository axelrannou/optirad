# Sequencing Module (`optirad_sequencing`)

The sequencing module converts optimized beamlet fluence into step-and-shoot MLC apertures and computes the associated deliverable dose.

**Library:** `optirad_sequencing`
**Dependencies:** `optirad_core`, `optirad_dose`

## Files

| File | Description |
|------|-------------|
| `LeafSequencer.hpp/cpp` | Step-and-shoot leaf sequencing from fluence maps |
| `DeliverableDoseCalculator.hpp/cpp` | Reconstruct deliverable weights and dose from sequenced apertures |

## Main Types

### Aperture and Sequencing Result

The sequencing module relies on the core types declared in `core/Aperture.hpp`.

- `Aperture` stores leaf bank positions and segment MU.
- `LeafSequenceResult` stores per-beam sequencing output, fidelity metrics, quantized fluence, and optional leaf-pair geometry.
- `LeafSequencerOptions` controls quantization levels, minimum segment MU, and leaf position snapping resolution.

## Classes

### LeafSequencer

Converts a 2D `FluenceMap` into a set of step-and-shoot apertures.

```cpp
class LeafSequencer {
public:
    static LeafSequenceResult sequenceBeam(
        const FluenceMap& fluence,
        const MachineGeometry& mlc,
        const LeafSequencerOptions& opts);
};
```

#### Sequencing Workflow

The implementation performs the following high-level steps:

1. Build leaf-pair boundaries from machine MLC geometry.
2. Determine which leaf pairs overlap the fluence extent.
3. Resample bixel-grid fluence onto the physical leaf-pair grid.
4. Quantize the fluence into a fixed number of intensity levels.
5. Back-project the quantized fluence to the bixel grid for later dose reconstruction.
6. Extract apertures level by level.
7. Snap leaf positions to the configured mechanical resolution.
8. Merge or remove segments below the minimum MU threshold when requested.
9. Compute sequencing quality metrics such as total MU and fluence fidelity.

The result stores both the deliverable aperture sequence and the quantized fluence representation needed for later dose evaluation and BEV visualization.

### DeliverableDoseCalculator

Computes effective bixel weights and dose from the sequenced representation.

```cpp
struct DeliverableDoseResult {
    std::vector<double> deliverableWeights;
    std::shared_ptr<DoseMatrix> dose;
};

class DeliverableDoseCalculator {
public:
    static DeliverableDoseResult compute(
        const std::vector<LeafSequenceResult>& beamSequences,
        const Stf& stf,
        const IDoseOperator& doseOp,
        const MachineGeometry& mlc,
        const Grid& doseGrid,
        double leafTransmission = 0.0,   // MachineGeometry::leafTransmission
        double outputCGyPerMU = 1.0);    // MachineData::outputCGyPerMU, logged only
};
```

`outputCGyPerMU` is reported in the provenance log line and never applied here: the absolute MU
calibration is materialized inside the dose engine (`doseOp`), so applying it in the calculator too
would double-count it. It is an explicit argument — same convention as `leafTransmission` — so the
caller states what it validated and the run log records the factor in force.

This allows comparison between:

- the ideal optimized fluence,
- the sequenced, machine-deliverable fluence,
- and the resulting deliverable dose distribution.

## Workflow Integration

The sequencing module is typically used after optimization:

```text
optimized weights -> FluenceMap -> LeafSequencer -> deliverable weights -> dose recomputation
```

That workflow is orchestrated in the shared pipeline layer by `core/workflow/LeafSequencingPipeline`.

## Notes

- The module currently targets step-and-shoot IMRT delivery.
- The deliverable dose of `LeafSequencingPipeline` follows the operator's backend; when the fluence
  model does not cover every voxel, the final dose is a device-side gather over a domain-covered
  model (the external body) rather than a direct ray re-trace — see
  [Dose Module](dose.md#matrix-free-fluence-dose).
- Mixed-width MLCs are supported through the machine geometry leaf-width description.
- Sequencing quality is reported using fluence fidelity metrics to help compare the deliverable result against the optimized fluence.
- Several sequencing conventions were chosen to align comparisons with matRad-style workflows. See `docs/acknowledgments.md`.

## VMAT: direct aperture optimization (DAO)

Delivery mode is chosen at planning time (`SMLC` or `VMAT`, `Plan::setDeliveryMode`). For VMAT the arc is defined by start angle, stop angle, direction and couch angle (`ArcSpec`), plus a control-point spacing (`VmatSettings`). The GUI exposes only the control-point spacing; the arc sector width (`optimizationSpacingDeg`, one STF beam per sector, used for geometry only) is derived from it as the smallest multiple of the control-point spacing at or near 10 degrees (`VmatSettings::deriveOptimizationSpacingDeg`), and can still be set explicitly via the CLI `--opt-spacing`.

VMAT plans are always optimized with progressive-resolution DAO, the approach of Eclipse's VMAT optimizer (progressive resolution sampling, Otto 2008). No fluence model build and no fluence optimization are needed: DAO runs straight after planning.

1. **Conformal seed** (`ArcSequencer::conformalSeed`): every leaf pair is opened over the target projection at widely spaced control points (`coarsestSpacingDeg`, default 16 deg) with 1 MU each; the MU scale is then calibrated against the objectives.
2. **Leaf positions and MU are optimized directly** against the dose objectives and the NTO with a bounded L-BFGS (`refineLeaves`), using an exact-gradient matrix-free dose model with integrated leaf motion (`integrateLeafMotion`, `--no-icm` to disable).
3. **Control points are inserted by interpolation** (`ArcSequencer::resample`: tips linear in the arc angle, MU per degree linear) and the optimization continues. Spacings halve until the plan's control point spacing (e.g. 16, 8, 4, 2 deg). Coarse levels allow large coordinated leaf moves; the finest level (twice the iterations) polishes.
4. `ArcSequencer::computeTiming` derives gantry speed, dose rate and leaf speed from the machine constraints and reports slowed control points.

<a id="leaf-transmission--opt-in-model-for-both-delivery-modes"></a>
**Leaf transmission — opt-in model for both delivery modes.** Both paths *can* attenuate the primary
fluence through closed leaf material with T (loaded from the machine JSON key `MLC.leaf_transmission`,
validated finite and in [0, 1) at load by `MachineLoader` and again where it is used), but the model is
**opt-in**: it is applied only when the machine file also sets `"apply_leaf_transmission": true`. The
engines read `MachineGeometry::effectiveLeafTransmission()`, which returns `leafTransmission` when the
switch is on and **0 otherwise**, so the physical value can stay in the file as machine data without
changing any result. The shipped `Generic` and `TrueBeamSTx_6X` files do exactly that — `0.018` with
the switch off.

The default is opt-out because the model adds a low-dose pedestal everywhere the leaves block the
beam, and that pedestal is not clinically validated. The evidence is **mixed by delivery style**, and
the opt-out rests on the heavily-shielded-SRT case:

* **Burdenko-001 (brain SRT, 47.9 % of leaf pairs closed at every control point) — the model on
  over-models the low-dose floor.** Against the vendor RTDOSE, post-RED measurements on the current
  tree: default (T = 0) **gamma(3 %/3 mm) = 84.649 %**, integral dose **+13.18 %** versus vendor;
  opted in (T = 0.018) **54.875 %** and **+23.73 %** — a **−29.8 pp** gamma and **+10.5 pp** integral
  dose penalty. The GUI DVH of small distant OARs (Lens, Eye) showed +46–50 % mean dose versus vendor,
  dominated by this pedestal.
* **JOHN_DOE (control, 9 beams SMLC) — the model on slightly *improves* agreement:** gamma
  98.498 % with T = 0.018 versus 97.413 % with T = 0, and the integral-dose offset −0.06 % versus
  −1.37 %. At low shielding the pedestal is small and the leakage term is the physically right
  correction.

So this is not a settled physics question: a conventional, lightly-shielded plan mildly prefers the
model on, a heavily-shielded SRT plan strongly prefers it off, and **physics sign-off decides
per-site**. What was not acceptable as a *shipped default* is a term that enlarges the low-dose bath
by up to +10 pp of integral dose in the SRT regime with no validation behind it, so a machine must ask
for it. (Earlier drafts of this document quoted pre-RED-era numbers for the Burdenko pair — 61.92 →
85.79 % gamma and +22.18 → +11.79 % integral dose; the direction and magnitude are the same, the
post-RED values above are the validated ones.)

A machine JSON without the key, with the switch off, or with T = 0 reproduces the pre-transmission
results **bitwise** in both modes. Interleaf leakage and tongue-and-groove shielding are **not**
modelled in either mode.

*VMAT.* The deliverable open fraction of a bixel with geometric open fraction f in [0, 1] becomes
`T + f (1 - T)` — a fully closed bixel passes exactly T, a fully open one passes 1, linear in between
(the standard primary-transmission model; `ApertureFluence::bixelOpenFractions` /
`integratedOpenFractions`). The integrated path applies it to the time-averaged geometric fraction, and
both tip-gradient paths scale by `d(T + f(1-T))/d(tip) = (1-T)·df/d(tip)`, so DAO gradients stay
consistent with the forward model. Because DAO optimizes against this model, a nonzero T changes
optimization results (the optimizer knows blocking leaks); plans from machines with a nonzero T are
numerically different from pre-transmission builds and require clinical validation before use.

*SMLC / step-and-shoot.* `DeliverableDoseCalculator` reconstructs the deliverable weight `w_del` from the
quantized fluence (matRad: `w_del = D0 / numLevels × calFac`), which already encodes the aperture-**open**
part of the fluence; no per-bixel open fraction exists on this path. Summing the VMAT model over the
beam's segments instead (f is 0 or 1 per segment, `mu_j` the segment MU) gives

```text
w_eff = T · MU_beam + (1 − T) · w_del        with  MU_beam = Σ_j mu_j  of that beam
```

which is `T + f (1 − T)` multiplied by the fluence incident on the MLC. That incident fluence is the
**beam's total MU at every bixel** — the beam sweeps the whole grid and the leaves block it — *not* the
per-bixel optimized weight; using the optimized weight here would miss the leakage almost entirely
(a shielded bixel has `w_del ≈ 0` *and* a small optimized weight, so the blocked fluence would look
nearly zero). `MU_beam` is summed from the sequenced segments inside the calculator, not taken from
`LeafSequenceResult::totalMU`, so a stale total cannot invent a floor; a beam with quantized fluence but
no segment MU is left unattenuated with a warning rather than scaled down. Endpoints match the VMAT path:
a fully shielded bixel (`w_del = 0`) gets the floor `T · MU_beam`, a bixel open in every segment
(`w_del = MU_beam`) is unchanged, and because `w_del ≤ MU_beam` holds for sequencer output (the quantized
fluence sums the level weights of the segments open at that bixel, a subset of the segments' total),
transmission only ever *raises* the deliverable dose. A hand-built input that violates `w_del ≤ MU_beam`
would make the model lower that bixel, so the calculator keeps `max(model, w_del)` and warns once per beam
rather than silently reduce a deliverable dose. `compute`
throws if T is not finite and in [0, 1), and logs the active T (as the VMAT path does, including T = 0).
Nothing differentiates this dose (step-and-shoot sequencing is not part of a gradient — see below), so no
`(1 − T)` gradient term is needed; a future gradient consumer must scale the `w_del` term by `(1 − T)`
and the `T · MU_beam` term by its own derivative. The sequencer and the optimizer are unchanged, so the
SMLC *objective* value is untouched: only the reported deliverable dose (and its DVH statistics) rises —
by `T · (MU_beam − w_del)` per bixel, i.e. up to `T · MU_beam` where the beam is fully shielded, which is
a *relative* increase well above T for low-dose structures.

Measured on JOHN_DOE SMLC (9 beams, 135 segments, 121.1 MU, `--threads 1`) — *attributed, not
reproducible by a single in-repo command*: regenerate by running `leafSeq` on that plan twice, once
with `apply_leaf_transmission: true` in the machine file and once with it off, and comparing the
reported deliverable-dose statistics. With the machine's
T = 0.018 and `apply_leaf_transmission: true`, versus the same machine file with the switch off — the
optimizer, the leaf sequence and the MU are **identical** in the two runs, so only the deliverable-dose
model differs. Two independent runs of that comparison agree on: final objective unchanged; deliverable
dose max up by
about **+1 %**; and across 51 structures **44 mean doses rise, 7 hold, 0 fall** — about +1 % in the PTV
and up to roughly +5 % mean in the low-dose OARs (Mandibule, ATM, cochlea: 0.1–15 Gy structures, where
shielding leakage dominates), exactly the expected direction. Several shielded structures also show a
**decrease in dose standard deviation** while their means hold or rise: the leakage floor lifts a
shielded structure's cold voxels proportionally more than its hot ones, flattening the distribution.
That is physics-correct, not a numerical artefact, but it does mean a transmission-aware deliverable dose
reports a slightly *more homogeneous* (and higher) shielded-structure dose than a T = 0 one. Because the
floor is only ever added, reported OAR/shielded-structure doses go **up**, never down: the change is
conservative for the deliverable-dose estimate and requires clinical validation before use.

**No gradient consumer on the SMLC path.** `DeliverableDoseCalculator::compute` is called once, from
`LeafSequencingPipeline`, after `LeafSequencer::sequenceBeam` produced the levels and segments; the
returned dose feeds `PlanAnalysis::computeStats`, the BEV/dose views and the export, and its weights are
never differentiated (`LeafSequencer` is a greedy level-extraction, and the fluence optimizer works on
the *optimized* fluence through the dose operator, not on the deliverable one). The `(1 − T)` gradient
scaling therefore applies to the VMAT/DAO tip gradients only.

**MU semantics are unchanged by transmission.** `LeafSequencer` sums the *segment* weights into
`totalMU` (and the pipeline into `result.totalMU`), which is the open-fluence MU the machine is asked to
deliver; the transmission floor is added to the deliverable **dose**, not to the MU, because the linac
delivers the same monitor units whether or not the leaves leak. Reported MU, delivery time and the
exported RT Plan are therefore identical with and without a nonzero T.

**MU units.** Control point `mu` is a bixel weight for the whole course (the objectives are in total course dose). The machine's dose-rate limits (MU/s per fraction) are converted with the matRad calibration of the photon base data, 1 weight unit per fraction = 100 MU × (SAD / 1000 mm)², i.e. `Plan::machineMuPerWeight()` (also `ArcPipeline::machineMuPerWeight(plan)`) = 100 (SAD/1 m)² / fractions (3.33 for 30 fractions at SAD 1000 mm), and `ArcPipeline::deliveryConstraints(plan)` holds the converted limits used by the DAO bounds and the timing. The pipeline logs the total as approximate machine MU per fraction. The upper MU bound of a control point lets the gantry slow down (to the machine minimum gantry speed, or 1/10 of the maximum when the minimum is 0); leaf travel limits keep the full-speed time. The absolute output calibration `data.output_cGy_per_MU` (`docs/io.md`) does **not** enter this conversion: it scales the Gy the dose engine produces from these weights (`docs/dose.md#absolute-mu-calibration`), while weights, reported MU, timing and exported meterset values stay machine MU.

The L-BFGS direction is computed on the projected gradient (variables on an active bound are excluded), and each resolution stops at its iteration budget or when the best cost improves less than 0.1 % over 40 accepted steps.

Leaf-speed and ordering limits are quadratic penalties during the iterations (box limits on tips and MU are clamped), and an exact projection repairs the result at the end of every resolution (projecting after each step turned descent directions into ascent directions). A scale-free MU smoothing between neighbouring control points (`muSmoothing`, default 0.2: cost = muSmoothing × objective at the second resolution × mean((ΔMU / mean MU)²), so it does not depend on the objective weights or the MU scale; it keeps the MU from piling up in a few control points, which shows as streaks in the dose) and an optional total-MU penalty (`muPenalty`, fraction of the initial objective, default 0) are added to the cost.

The selected compute backend also applies to the final delivered-dose calculation. CUDA is a hard runtime requirement (see `docs/dose.md`): `Auto` resolves to CUDA and `CUDA` requires it, and there is no CPU compute fallback to warn about — `--backend cpu` is rejected by the CLI and the GUI offers only Auto/CUDA.

Hot spots: there is no global hot-spot penalty. As in Eclipse, control target hot spots with Upper / Max DVH objectives on the PTV and the dose fall-off outside the target with the normal tissue objective (see `docs/optimization.md`).

With one opening per leaf pair, modulation comes from the angular dimension only: DAO gives the clinical look (open aperture around the target, small leaf motion, constant gantry speed, low MU) at the cost of some target homogeneity compared with an ideal fluence plan.

Limits: the `leafSeq` CLI command refuses VMAT plans; use `arcSeq`. CLI: `plan --delivery vmat --arc <start> <stop> <cw|ccw> [couch] --opt-spacing <sector deg> --cp-spacing <deg>`, then `arcSeq [--dose-resolution <mm>] [--backend ...] [--dao-iter <n>] [--dao-coarsest <deg>] [--mu-penalty <f>] [--mu-smooth <w>] [--nto-* ...]`. The sequenced arc exports to DICOM RT Plan with `exportRTPlan` / the GUI export: one DYNAMIC beam per arc, normalized cumulative meterset weights and a control point layout selected by `DicomContext::vmatCentreAngleLayout` (CLI `exportRTPlan --layout pair-boundary|centre-angle`) — the default paired-boundary layout or the optional Eclipse-style centre-angle layout. `docs/io.md` is authoritative for both layouts and the aperture sampler. An exported plan re-imports within DICOM DS field rounding (≤ 0.005 mm on leaf positions, ~1e-6 weight units on MU). Re-importing an *Eclipse* plan through the same path does **not** re-slice it: the Voronoi sampler in `ImportedPlanConverter::toArcSequence` reconstructs the plan's own slices, each with its exact aperture, so leaf positions land on Eclipse's control-point centres — see `docs/io.md` for the sampler and the two layouts.
