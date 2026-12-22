# Dose Calculation Module (`optirad_dose`)

The dose module provides the matrix-free dose calculation engine, ray tracing algorithms, plan analysis, dose storage, multi-dose management, and supporting mathematical tools.

**Library:** `optirad_dose`  
**Dependencies:** `optirad_core`, `optirad_geometry`  
**Optional:** OpenMP (parallel dose calculation)

## Files

| File | Description |
|------|-------------|
| `IDoseEngine.hpp` | Abstract dose engine interface |
| `DoseEngineFactory.hpp/cpp` | Factory for creating engines |
| `engines/PencilBeamEngine.hpp/cpp` | Bortfeld SVD pencil beam engine |
| `FluenceDoseModel.hpp/cpp` | Matrix-free pencil beam model (per-beam voxel geometry, FFT dose) |
| `FluenceDoseOperator.hpp/cpp` | `IDoseOperator` adapter over a `FluenceDoseModel` |
| `IDoseOperator.hpp` | Linear weight→dose map interface |
| `DoseMatrix.hpp/cpp` | 3D dose result grid |
| `DoseManager.hpp` | Multi-dose selection, comparison, and stats cache |
| `SiddonRayTracer.hpp/cpp` | Siddon 1985 ray-voxel tracing |
| `CudaRayTracer.hpp/cu` | GPU Siddon radiological-depth trace (persistent per-thread buffers) |
| `CudaDeviceScheduling.hpp/cu/cpp` | Puts the CUDA primary context in blocking-sync scheduling mode (`.cpp` is the no-CUDA stub) |
| `SSDCalculator.hpp/cpp` | Source-to-surface distance |
| `RadDepthCalculator.hpp/cpp` | Radiological depth calculation |
| `PlanAnalysis.hpp/cpp` | DVH, statistics, quality indices |
| `DoseCalcOptions.hpp` | Dose calculation parameters |
| `FFT2D.hpp` | 2D FFT convolution (header-only) |
| `GridInterpolant2D.hpp` | 2D bilinear interpolation (header-only) |

## Interfaces

### IDoseEngine

Abstract interface for dose calculation engines.

```cpp
using DoseCalcProgressCallback = std::function<void(int, int, const std::string&)>;
// (currentBeam, totalBeams, message)

class IDoseEngine {
    virtual std::string getName() const = 0;

    virtual DoseMatrix calculateDoseDirect(
        const Plan& plan, const Stf& stf,
        const PatientData& patientData, const Grid& doseGrid,
        const std::vector<double>& weights);   // CUDA-only; throws without a device

    virtual FluenceDoseModel buildFluenceModel(
        const Plan& plan, const Stf& stf,
        const PatientData& patientData, const Grid& doseGrid,
        const FluenceModelOptions& options = {});  // throws if the engine has no matrix-free model

    void setProgressCallback(DoseCalcProgressCallback cb);
    void setCancelFlag(std::atomic<bool>* flag);
    void setOptions(const DoseCalcOptions& opts);
};
```

### DoseCalcOptions

```cpp
struct DoseCalcOptions {
    bool excludeExternal = true;        // no dose rows for body-only voxels (coarse lattice kept)
    int externalSampleStep = 3;         // keep every n-th body voxel per axis
    bool divergentBixels = true;        // required by the matrix-free model
    int numThreads = 0;                 // 0 = use all available threads
};
```

## Dose Engine

### PencilBeamEngine

Implements the Bortfeld (1993) SVD pencil beam algorithm with FFT-convolved lateral kernels.

**Inherits:** `IDoseEngine`

```cpp
class PencilBeamEngine : public IDoseEngine {
    std::string getName() const override;   // "PencilBeam"

    DoseMatrix calculateDoseDirect(
        const Plan& plan, const Stf& stf,
        const PatientData& patientData, const Grid& doseGrid,
        const std::vector<double>& weights) override;   // CUDA ray deposition

    FluenceDoseModel buildFluenceModel(
        const Plan& plan, const Stf& stf,
        const PatientData& patientData, const Grid& doseGrid,
        const FluenceModelOptions& options = {});
};
```

#### Algorithm Overview

The pencil beam algorithm decomposes dose into depth and lateral components:

$$D(x, y, z) = \sum_{i=1}^{3} w_i \cdot D_{\text{depth},i}(z) \cdot K_{\text{lateral},i}(x, y, z)$$

Where the three kernel components are:
1. **Primary** ($\beta_1$) — Direct photon interactions
2. **First scatter** ($\beta_2$) — Single-scattered photons
3. **Second scatter** ($\beta_3$) — Multiple-scattered photons

**Steps per beam:**

1. **Ray tracing** — Use `SiddonRayTracer` to find voxel intersections along each ray
2. **SSD computation** — Use `SSDCalculator` for source-to-surface distance per ray
3. **Radiological depth** — Use `RadDepthCalculator` to compute water-equivalent depths through electron density
4. **Depth dose** — Apply Bortfeld analytical depth-dose model with SVD decomposition
5. **Lateral convolution** — Convolve fluence with lateral spread kernels using `FFT2D`
6. **Assembly** — Emit per-beam voxel records for the `FluenceDoseModel` (or deposit directly for `calculateDoseDirect()`)

A patient with a CT but no electron-density volume is dosed as water: radiological depths are
geometric and the SSD is SAD, so there is no attenuation contrast anywhere. `PencilBeamEngine`
warns once per calculation from `initDoseCalc`, the single-threaded point every dose path passes
through. It warns rather than refusing; every shipped import path converts before dosing.

#### Machine Parameters Used

| Parameter | Source | Description |
|-----------|--------|-------------|
| `betas[3]` | `MachineData` | Lateral kernel widths (σ) |
| `m` | `MachineData` | Scatter-to-primary ratio |
| `primaryFluence` | `MachineData` | Off-axis fluence profile |
| `kernel[].kernelN` | `MachineData` | Depth-dependent kernel profiles |
| `penumbraFWHMatIso` | `MachineData` | Penumbra full width at half max |
| `outputCGyPerMU` | `MachineData` | Absolute machine output calibration (default 1.0) |
| `SAD`, `SCD` | `MachineMeta` | Source distances |

#### Absolute MU calibration

`MachineData::outputCGyPerMU` (machine JSON `data.output_cGy_per_MU`, see `docs/io.md`) is the only
absolute output term in the dose path. The kernels are unit-normalized physics and the weight→MU
convention (`Plan::machineMuPerWeight()`, 1 weight unit per fraction = 100 MU at SAD = 1000 mm) fixes
1 MU = 1 cGy at reference, so a beam commissioned to a different output needs this factor. The engine
applies it where Gy-per-MU is materialized, never inside the kernel model:

* `buildFluenceModel()` folds it into the per-voxel depth-dose factors `rec.d[k]` of the voxel
  records, so the CPU gather, the CUDA gather and the CUDA adjoint (which all multiply `d[k]` by the
  sampled fluence) scale dose **and** bixel gradients together — the DAO objectives, which run through
  the same operator, see the corrected absolute dose.
* `calculateDoseDirect()` multiplies the per-ray weights by it before handing them to
  `CudaDirectDose::accumulate`, so the direct-deposition path matches.

Both multiplications are by exactly 1.0 for every shipped machine except `TrueBeamSTx_6X_2004` (see
below; IEEE `x * 1.0 == x` and `x * 1.0f == x` are bit-exact), which is what keeps the golden PDD
anchors and the fluence-model `recordHash()` fingerprints unchanged. A non-default factor changes `rec.d` and therefore the record
bytes — the hash is expected to move. Reported MU, delivery timing and exported DICOM meterset values
are machine MU and are **not** scaled: the calibration is a dose property, not an MU property.

`output_cGy_per_MU` is machine-level and comes from commissioning. The one shipped machine file that
carries a non-default value is `machine_photons_TrueBeamSTx_6X_2004.json` (0.900, an `inherits` child of
`TrueBeamSTx_6X` overriding nothing else) — a cohort-estimated value, cross-checked against a 24-plan
vendor-RTDOSE cohort, not a commissioning measurement; see [I/O Module](io.md#absolute-output-calibration-output_cgy_per_mu)
for its provenance and caveats. A weaker, plan-level quantity — the
factor that would have made OptiRad reproduce a specific vendor RTDOSE — is estimated separately as the
*effective output calibration* (`EffectiveOutputCalibration`, `src/validation/`, shown in the imported
RTPLAN panel; see [GUI Module](gui.md#importedplandoseview)). It is never written into a machine file
and never applied by the engine: it is a property of the plan/vendor-dose pair, not of the machine.

### DoseEngineFactory

```cpp
class DoseEngineFactory {
    static std::unique_ptr<IDoseEngine> create(const std::string& engineName);
};
```

Currently supports: `"PencilBeam"`. Validation scorers are deliberately absent from it — see
[PhaseSpaceReferenceEngine](#phasespacereferenceengine).

## Matrix-free fluence dose

`PencilBeamEngine::buildFluenceModel()` returns a `FluenceDoseModel`: per-beam voxel geometry
(radiological depth and lateral isocenter-plane offsets) with no stored Dij. `FluenceDoseOperator`
adapts it to `IDoseOperator`, so the optimizers, sequencers and DAO use it exactly like a matrix.
Bixel weights are rasterized into fluence images and the dose is the FFT convolution — nothing
proportional to the number of Dij entries is stored. On CUDA the records and the convolution are
device-resident (`FluenceDoseModel: CUDA enabled, … geometry resident`); if the model exceeds the
residency budget it falls back to per-beam streaming, which is far slower.

**CUDA is a hard runtime requirement for dose calculation.** There is no CPU compute fallback:
`FluenceDoseModel::enableCuda()` throws (with the needed/free/budget memory figures) when the
device or the `--gpu-memory-mb` budget cannot hold the model, and `FluenceDoseOperator` refuses to
construct over a model without its CUDA backend. `--backend cpu` is accepted by the CLI parser and
errors politely; the GUI offers only Auto/CUDA. A build without `OPTIRAD_ENABLE_CUDA=ON` still
compiles (CI, GPU-less dev boxes) but dose calculation throws at runtime. The CPU rasterize/gather/
FFT paths stay compiled as the reference implementation for the CPU-vs-CUDA comparison tests, which
opt in explicitly twice: `FluenceModelOptions::allowCpuModelForTests` to build the host-only model
and `FluenceDoseOperator::RequireCuda::No` to wrap it in an operator; production callers never pass
either. `computeDomainCoveredFinalDose()` additionally maps a `DoseComputeBackend::CPU` request to
Auto, so the test-only reference backend can never reach a production final dose.
`calculateDoseDirect()` is CUDA-only as well (it forces GPU radiological-depth tracing internally
and restores the caller's options afterwards).

Two memory wins keep the delivered-dose path lean (`test_fluence_dose_model`,
`CudaFluenceTest.ForwardOnlyBackendIsBitwiseIdenticalAndRejectsGradients` and
`CudaFluenceTest.EnablingCudaReleasesHostSpectra`):

- **Forward-only backend** (`FluenceModelOptions::forwardOnly`, set by `FinalDoseOptions::forwardOnly`,
  default true in `computeDomainCoveredFinalDose`): the delivered dose is a single forward gather and
  never asks for a gradient, so the adjoint-only structures are dead weight. `FinalDoseOptions` is
  default-constructed by most workflow callers, so *future* final-dose call sites inherit
  forward-only automatically; a caller that needs gradients from a final-dose model must set
  `forwardOnly = false` explicitly. The device scatter CSR
  (~16 B per record, ~40 MiB per beam at patient scale — this OOM'd a 374-beam case) is not built, and
  in streamed mode the voxel-ordered records are *shared* with the model (`BeamRecords::records` is a
  `shared_ptr<const vector<VoxelRecord>>`) instead of being retained twice on the host. Any gradient
  entry point on such a model throws `std::logic_error` rather than reading an absent CSR. The gather
  is bitwise identical to the full backend (resident and streamed), so the flag changes memory, not
  math; the DAO/optimize-loop path keeps the default `false`.
- **Host spectra released after upload**: the kernel spectra (6 · n² doubles per distinct kernel) are
  uploaded once at `enableCuda()` and only the CPU reference paths read them afterwards, so a model
  with a live CUDA backend swap-clears them and sets `hostSpectraReleased()`. The CPU reference paths
  on that model then throw `std::logic_error` and CUDA cannot be re-enabled on it (it would need the
  spectra to rebuild); the CPU-vs-CUDA tests keep their reference in a model copy taken *before*
  `enableCuda()`, which is unaffected.

The voxel records themselves are built on the host: per-beam preparation (BEV geometry,
radiological-depth trace via `CudaRayTracer`, record math) is embarrassingly parallel and runs
under `#pragma omp parallel for schedule(dynamic, 1)` (honoring `DoseCalcOptions::numThreads`);
a serial assembly phase then adds the kernel tables in first-seen beam order and calls `addBeam`
beam-major, so the record arrays are bitwise identical to a serial build regardless of thread
count. `FluenceDoseModel::recordHash()` (FNV-1a over kernel slots and record bytes, in beam order)
fingerprints this and is asserted stable across calls and thread counts in
`test_fluence_dose_model` (`RecordBuildDeterminism`). Records are uploaded to the device once, at
`enableCuda()`; the build phase stays on the host. One exception: a forward-only *streamed* model
shares the backend's voxel-ordered records (see below), which permutes that model's `recordHash()`
after `enableCuda()` — the gather order, and therefore the dose bits, are unchanged.

`CudaRayTracer::depths()` is thread-safe and allocation-free in steady state: each calling thread
gets a private slot (created lazily under a mutex that is never held across a kernel launch) with
grow-only device buffers for the targets and depths, pinned host staging for the async copies, and
its own non-blocking stream. The former per-call `cudaMalloc`/`cudaFree` serialised the concurrent
per-beam traces because `cudaFree` synchronises the whole device, and the legacy default stream
would still have serialised them; the slot design removes both. Capacities double from 1024 entries
and never shrink, so the footprint is bounded by (number of build threads) x (largest beam);
`capacityBytes()` reports the total. Concurrent and sequential calls are bitwise identical
(`CudaRayTracerTest.ConcurrentDepthCallsAreBitwiseIdenticalToSequential`).

The `traceDepths` kernel walks the CT grid with an **incremental** DDA: each axis crossing advances
`next += spacing / |direction|`, one division per axis up front, instead of recomputing
`(plane - source) / direction` — three double divisions — at every one of the ~200-1200 steps a
clinical ray takes. Only the *advance* is incremental; the first crossing of each axis is still the
division form, so the entry point stays exact and drift is confined to the recurrence. The CPU
`SiddonRayTracer` reference is *not* incremental in this sense: `SiddonRayTracer::trace` collects
every crossing with the division form and keeps no per-axis advance, so the
kernel and the reference now agree by accuracy rather than by construction — which is exactly why
`ForwardAndAdjointMatchCpuWithAsymmetricKernels` is the test that would notice a bad recurrence.
Measured on the TITAN RTX over a full Burdenko-001 delivered-dose run — *attributed, not reproducible
by a single in-repo command* (the kernel figure needs a CUDA profiler over the run): 316.6 s ->
211.6 s of
`traceDepths` kernel time (**1.50x**), end-to-end 193.2 s -> 142.1 s (**1.36x**). Those totals are
from the A/B harness, which traces the arc twice per run to prove run-to-run determinism: **392
launches carrying 1.232 G rays**. The production workflow traces once per control point, so it is
**196 launches / 616 M rays** and about half the kernel time (~158 s -> ~106 s); the multiplier is
unaffected.

**Numerical consequence.** The recurrence rounds differently from the division form, so the
radiological depths are *not* bitwise identical: on the clinical grid 0.51 % of depths match exactly,
with max relative deviation 5.6e-10 (RMS 7.4e-13) — the profiler's synthetic 3.14 M-ray beam, whose
rays are ~3x shorter, measured 7.4e-13. This is far below the `float` resolution of
`FluenceDoseModel::VoxelRecord::d[3]`: only 255 of 86.7 M traced rays (0.0003 %) flip the rounding,
by exactly 1 float ULP. Downstream, the delivered dose grid of Burdenko-001 is 99.9995 % bitwise
identical (142 of 28.9 M voxels differ, max 6.0e-8 Gy = 7.5e-8 % of max dose); gamma vs the vendor
RTDOSE is unchanged to the last reported digit on Burdenko-001/002/003 (76.0717 % / 85.2228 % /
85.7208 % at 3 %/2 mm, identical before and after), and mod-vs-base gamma peaks at 2.5e-8. The
water-phantom dose cube is bitwise identical. `recordHash()` **does** change, since it hashes the
record bytes and a few depths round differently — any stored fingerprint must be regenerated.

`FluenceModelOptions::coverFullDomain` selects the voxel set:

- **false (default, optimize loop):** the structures plus a coarse lattice of body voxels
  (`externalSampleStep`), matching the direct-dose voxel selection. The model reports `hasAllRows() == false`;
  the normal tissue objective still reads `isRowComputed()` and sees the same voxels.
- **true (final dose):** every voxel of the external body — the exact domain `calculateDoseDirect()`
  deposits into — so `hasAllRows() == true`. The pipelines use such a model to produce the plan's
  final dose as a single device-side gather instead of a full ray re-trace of the dose cube. The
  optimize-loop model is never domain-covered, so optimization results are unchanged.

The final-dose gather replaces the former `calculateDoseDirect()` re-trace at the three workflow
call sites (`OptimizationPipeline`, `LeafSequencingPipeline`, `ArcPipeline::computeDeliveredDose`),
all routed through `computeDomainCoveredFinalDose()` in `core/workflow/FinalDose.cpp` with the
fluence pixel size, backend and GPU budget of the workflow options. It is the same engine math;
the residual against a direct calculation is the fluence pixel discretisation, validated in
`test_fluence_dose_model` (`GatherFinalDoseMatchesDirectOnJohnDoe`, guarded on the JOHN_DOE data):
the test asserts a 100 % pass rate at 3 %/2 mm global gamma on a 4-field patient plan, with the
maximum deviation of the order of 2 % of peak dose (machine-dependent).

### Deterministic CUDA accumulation (CSR)

The CUDA forward and adjoint passes are bitwise reproducible run to run: the same model and the
same fluence produce identical dose, gradient and objective bits on every evaluation. (The GPU path
is thread-count independent by construction, so the objective is identical at every
`OMP_NUM_THREADS` — verified, not enforced.) The former `atomicAdd` accumulation had no ordering
guarantee, so the objective jittered in the last digits every run (and, over a long DAO run, enough
to change the accepted-step history and the final objective in its 4th digit). The summation order
is now fixed by construction:

- **Gather (forward):** at upload each beam's records are stored in voxel order by a stable host
  counting sort (ties keep the build order), so each voxel's records form one contiguous group.
  `gatherDose` launches one thread per record; the first thread of each group sums the group in
  stored order and writes the voxel once. No offsets array is stored — the group boundaries are
  implicit in the sorted records — so the CSR costs no extra device memory, only a few ms of host
  sort per model (logged at upload). The per-beam loop is parallelised over beams with OpenMP
  (`schedule(dynamic,1)`, thread count = `DoseCalcOptions::numThreads` via `omp_set_num_threads`,
  capped by host memory: `min(cores, beams, MemAvailable/2 ÷ per-thread working set, 16)` — the
  per-thread set is ~8 B/voxel + 24 B/record, grid-dominated, so a 96-core host does not ask for
  tens of GB and get OOM-killed; scaling is only ~4.7x at 8 threads anyway): the beam offsets are a
  serial prefix sum computed before the region, each
  iteration writes only its own `BeamInfo` slot and its own slice of the record array, and the
  device section of the adjoint CSR (free-memory check + `cudaMalloc` + upload) is serialised under
  a mutex. Sorting is per beam and the sort is stable, so the record bytes are **bitwise identical
  to a serial build at any thread count** — asserted at 1/2/4/8 threads by
  `test_cuda_gather_csr` (`CudaGatherCsrBuild.*`) on both the resident and the streamed
  forward-only paths, and on Burdenko-001 (196 beams, 616 M records) where the build drops from
  ~27 s to ~6 s. Out-of-range voxel records are still rejected with the same
  `std::invalid_argument` message: the throw is captured per iteration and rethrown serially after
  the region (throwing out of an OpenMP region would abort). The cost is host memory: each in-flight
  beam holds its permuted copy (~72 MiB per 3.1 M records) plus the counting-sort histogram and
  cursor, which are sized by the voxel grid (~110 MiB each on the 28.9 M-voxel clinical grid) —
  ~300 MiB per thread. Measured peak RSS on Burdenko-001 at matched 8 threads — *attributed, not
  reproducible by a single in-repo command* (regenerate by running the CLI on that plan and sampling
  `VmHWM` from `/proc/<pid>/status`): 17.70 GiB (serial
  build) vs 18.66 GiB (parallel), +0.96 GiB; at 1 thread both builds peak at 15.62 GiB, and the
  parallel build alone rises to 18.66 GiB (+3.04 GiB) as the region's working set and the per-thread
  arenas appear. Lower `DoseCalcOptions::numThreads` if a host cannot carry it.
- **Scatter (adjoint):** in the constructor, per beam, `buildScatterCsr` expands the (voxel-ordered)
  records into their four bilinear corner contributions and groups them by fluence pixel with a
  counting sort (`rowOffsets[pixels+1]` + `rowIndices[4 * count]`, ~16 B per record). It is built
  eagerly — not lazily at first gradient use — so an allocation failure lands inside
  `enableCuda()`, where it throws with the memory numbers instead of aborting an optimization
  mid-run; the
  cost (a few hundred ms on a 36-beam arc stage) is logged and gated on actual free device memory.
  A forward-only backend (`FluenceModelOptions::forwardOnly`, see above) skips it entirely.
  `scatterGradient` reduces one pixel per warp: lanes take the row's entries in a fixed
  strided order and a fixed 5-step shuffle butterfly folds the three component partials, writing
  each pixel of all three planes in one launch (the atomic version launched one kernel per
  component). Pixels with no records take a fast path that just writes zeros.
- **Objectives:** the objective value is reduced with per-block partials into a scratch array and
  summed by a single fixed-order block (`reduceValue`) instead of `atomicAdd`. The voxel-gradient
  `atomicAdd`s are already deterministic — each objective's voxel indices are uniqueness-checked at
  layout setup, so distinct threads touch distinct slots.

This changes consumption only: the records, `recordHash()`, the kernel math and `--fmad=false` are
untouched. Where the old order summed the same terms, results are bitwise identical (measured: the
JOHN_DOE 4-field dose dump matched to the bit); where the transpose re-groups terms, the difference
is last-bit only (~1e-13 relative on the fluence-image adjoint). Measured on the TITAN RTX —
*attributed, not reproducible by a single in-repo command* (regenerate by timing the adjoint phase of
`optimize` / `arcSeq --dao-iter` on those plans): the
4-field IMRT optimize loop is at parity; the deterministic transpose costs ~5 % on the IMRT adjoint
phase and ~6 % on a 36-beam arc stage's adjoint phase (gather cost unchanged), which shows up as
~+8-10 % on a full DAO run — the price of reproducibility on the primary GPU path.
`test_fluence_dose_model` (`CudaFluenceTest.RepeatedEvaluationIsBitwiseIdentical`) asserts repeated
`computeDose`/`computeGradient` calls return identical bits.

### Blocking-sync device scheduling

`CudaRayTracer::depths()` blocks once per beam on its own stream, from every OpenMP worker of the
record build. CUDA's default `cudaDeviceScheduleAuto` resolves to *spin* whenever the number of
contexts does not exceed the logical CPU count, so on an 8-core host those waits busy-polled the
GPU: a Burdenko-001 delivered-dose run measured **662 % CPU (user time 957 s against 150 s of
wall)** while the device was the bottleneck (*attributed*; the same run is quantified under
"Measured" further down this section, which carries the regeneration route), which starves the serial phases of the same run and is
why the GUI pegs every core during "Compute dose from RTPLAN leaves".

`configureCudaDeviceScheduling()` (`dose/CudaDeviceScheduling.hpp`) switches the device to
`cudaDeviceScheduleBlockingSync`, so those waits park on a futex. Both application entry points call
it in `main()` right after `Logger::init()` (currently a placeholder, so the ordering only matters
for the day it is not) — `apps/optirad_cli` and `apps/optirad_gui` — and that placement is what keeps
the primary context lazy: a call from the GUI worker threads that run dose would still work, but only
after something had already created the context. It is thread-safe
and idempotent once confirmed, returns whether blocking sync is in effect, and logs the proof:

```
CUDA scheduling: primary context of device 0 (not yet created): cudaDeviceScheduleAuto (0x0)
  -> cudaDeviceScheduleBlockingSync (0x4), runtime reports cudaDeviceScheduleAuto (0x8) +mapHost
  -> cudaDeviceScheduleBlockingSync (0xc) +mapHost => blocking sync enabled
```

The driver route is tried at most four times (`kMaxAttempts`) rather than latched by a
`std::call_once`: `cudaSetDeviceFlags` can fail transiently, and the dose funnels call the
configurator again per model build, so a single failure must not strand the process in spin mode for
its whole life. Success is sticky (later calls are one atomic load); failure is retried up to the
bound, which keeps a permanently broken driver to four log lines instead of one per beam.

The implementation goes through the **driver** API (`cuInit` + `cuDevicePrimaryCtxSetFlags`) rather
than `cudaSetDeviceFlags`, because the runtime call *creates* the primary context when it is called
first (verified), while the driver call records the flags for a context that does not exist yet and
applies them when the runtime creates it — keeping the context lazy. (The driver call also still
applies to an already-active context, so a late call is not lost; early is simply cleaner.)
`SetFlags` replaces the whole flag word, so the non-schedule bits (mapHost, syncMemOps) are carried
over — but `CU_CTX_SCHED_*` is a mutually exclusive 3-bit **enum**, not a mask: the schedule field
must be *cleared and set*, never OR-ed. OR-ing `0x4` onto a pre-existing `SPIN`/`YIELD` asks for
`0x5`/`0x6`, which the driver rejects with `CUDA_ERROR_INVALID_VALUE`; the driver route would then
fail and fall through to `cudaSetDeviceFlags`, which succeeds but creates the context early —
destroying the very laziness the driver route buys. `cudaGetDeviceFlags` is checked as the authority
(`cudaDeviceScheduleFlags()` exposes it; it is a pure observer and does not create the context), and
`CU_CTX_MAP_HOST` is left as the runtime sets it implicitly — blocking sync was the ask. If the
driver route fails, the code falls back to `cudaSetDeviceFlags` and re-verifies. A build without
`OPTIRAD_ENABLE_CUDA` links a stub that returns false and never touches CUDA, so callers need no
`#ifdef`. Only the **current device** is configured; OptiRad never enumerates devices and has no
`--device` option, so that is device 0 — a future multi-GPU path must repeat this per device.

Because `optirad_dose` is a library and the flag is process-wide state, the guarantee lives in two
places: the `main()` of both applications (early, before any CUDA work) **and** the top of the three
CUDA funnels of the dose path — `PencilBeamEngine::buildFluenceModel()`,
`PencilBeamEngine::calculateDoseDirect()`, and `FluenceDoseModel::enableCuda()` (the earliest device
touch, and the only one reachable without the engine: `test_cuda_gather_csr` and any library
consumer call it directly). The funnel calls are no-ops when `main()` already ran, and are what
covers entry points that do not call it themselves (`optirad_phantom`, `optirad_convergence`, test
binaries, any future front-end). `apps/optirad_validate` needs neither — it only compares dose files
and never touches CUDA.

**Deployment consequence:** `CudaDeviceScheduling.cu` uses the driver API, so `optirad_dose` now
links `CUDA::cuda_driver` and `libcuda.so.1` appears in `DT_NEEDED` of the CLI and GUI binaries
(`readelf -d`), where the baseline had none. The practical difference is that on a machine with no
NVIDIA driver installed the binaries now **fail to start** (loader error) instead of starting and
failing later with a CUDA error at the first dose calculation. Dose calculation already required a
driver, so nothing that worked before stops working; only the failure moves earlier and becomes a
loader message.

**Measured** — attributed, not reproducible by a single in-repo command (it needs the TITAN RTX and
the Burdenko-001 delivered dose; regenerate by running the CLI on that plan while sampling process
CPU and `time`): TITAN RTX, Burdenko-001 delivered dose, 196 beams / 28.9 M voxels, identical
`--gpu-memory-mb 20000` on both sides, 3 interleaved repetitions of a binary that mirrors
`computeDomainCoveredFinalDose`: CPU **662-666 % -> 133-134 %**, user time
**957-960 s -> 161-162 s**, system time unchanged (~40 s), wall time **150.0 s -> 150.1 s**
(2:30.42/2:29.79/2:29.94 vs 2:30.25/2:30.04/2:30.02) — the wake latency of blocking sync is invisible
here because the waits are long (per-beam traces), not short. Sampled instantaneously over the run,
the process spends 90 % of its wall time under 200 % CPU after the change versus 11 % before; the
peaks (~780 %) are the CPU-bound record-assembly phases, which are identical on both sides.
`recordHash()` (`9658b52f93723204`) and the dose-grid bits are unchanged, as they must be — a
scheduling mode selects how a thread waits, not what the device computes — verified bitwise identical
on this configuration at 1/4/8 build threads and across repeated runs. That hash is one of the
attributed Burdenko cross-checks labelled as such under "Regression anchors and how a dose sum is
quoted"; the in-repo gate a change like this clears is the phantom PDD suite named there.

Asserted by `test_cuda_device_scheduling` (`CudaDeviceScheduling.*`), which checks the flag through
`cudaGetDeviceFlags`, re-checks it after a CUDA backend has created the context
(`FlagSurvivesDeviceWork`), proves the apply leaves the primary context uncreated
(`ApplyDoesNotCreateThePrimaryContext`, via `cuDevicePrimaryCtxGetState`), and guards the wiring in
both `main()`s and all three funnels (`CudaDeviceSchedulingWiring.DoseFunnelsConfigureBeforeDeviceWork`
— `PencilBeamEngine::buildFluenceModel`, `PencilBeamEngine::calculateDoseDirect` and
`FluenceDoseModel::enableCuda`). `test_cuda_device_scheduling_flags` pins the schedule-field masking;
the apply is one-shot, so CTest registers that binary **three** times — with a pre-existing `YIELD`,
with a pre-existing `SPIN`, and pristine for the concurrent-first-call race.

### DoseMatrix

3D dose result on a grid.

```cpp
class DoseMatrix {
    void setGrid(const Grid& grid);
    void allocate();
    double& at(size_t i, size_t j, size_t k);
    double getMax() const;
    double getMean() const;
    double* data();
    size_t size() const;
};
```

### DoseManager

`DoseManager` tracks multiple dose maps in the GUI, including imported dose, optimization results, and deliverable dose after leaf sequencing.

```cpp
struct DoseEntry {
    int id = 0;
    std::string name;
    std::shared_ptr<DoseMatrix> dose;
    std::shared_ptr<Grid> grid;
};

class DoseManager {
public:
    int addDose(const std::string& name,
                std::shared_ptr<DoseMatrix> dose,
                std::shared_ptr<Grid> grid);
    void removeDose(int idx);
    const DoseEntry* getSelected() const;
    const DoseEntry* getCompare() const;
    void setSelected(int idx);
    void setCompare(int idx);
    int count() const;
    int version() const;
    const std::vector<DoseEntry>& getEntries() const;
    void clear();
    void renameDose(int idx, const std::string& newName);

    const std::vector<StructureDoseStats>& getOrComputeStats(
        int entryIdx,
        const PatientData& patient,
        double prescribedDose = 60.0);

    void invalidateStatsCache(int entryId);
    void clearStatsCache();
    int nextOptimizationNumber() const;
    void incrementOptimizationCount();
    int nextLeafSeqNumber() const;
    void incrementLeafSeqCount();
};
```

Key responsibilities:

- hold multiple named dose maps,
- manage current selection and optional comparison selection,
- cache per-dose `PlanAnalysis` statistics,
- expose a monotonically increasing `version()` so GUI panels know when to refresh,
- and provide stable IDs so optimization and sequencing caches can be linked to specific dose entries.

## Ray Tracing

### SiddonRayTracer

Implementation of the Siddon (1985) parametric ray-voxel intersection algorithm.

```cpp
struct RayTraceResult {
    std::vector<size_t> voxelIndices;
    std::vector<double> intersectionLengths;   // mm
    std::vector<double> densities;
    double totalDistance = 0.0;                 // mm
};

class SiddonRayTracer {
    static RayTraceResult trace(
        const Vec3& source, const Vec3& target,
        const Grid& grid, const double* densityData = nullptr);

    static std::vector<std::pair<size_t, double>> traceRadDepth(
        const Vec3& source, const Vec3& target,
        const Grid& grid, const double* densityData);
};
```

**Algorithm:**
1. Project the source and direction onto each index axis — axis 0 is `colDir`, axis 1 `rowDir`,
   axis 2 `sliceDir`, not LPS x/y/z — and compute the parametric intersections with that axis's
   planes between the entry and exit of the index box
2. Merge intersection parameters into sorted sequence
3. For each segment between consecutive intersections, compute the voxel index and intersection length
4. Optionally accumulate radiological depth (length × density)

`voxelIndices` and the slot `densityData` is read from are in DICOM storage order,
`row * Cols + column + slice * Rows * Cols` — see the blockquote "The CT/ED volume index convention
is a trap for future phantoms" under "Regression anchors and how a dose sum is quoted".

### SSDCalculator

Source-to-surface distance computation.

```cpp
class SSDCalculator {
    static double computeSSD(
        const Vec3& source, const Vec3& target,
        const Grid& grid, const double* densityData,
        double densityThreshold = 0.05);

    static std::vector<double> computeBeamSSDs(
        const Vec3& sourcePoint,
        const std::vector<Vec3>& rayTargets,
        const Grid& grid, const double* densityData,
        double densityThreshold = 0.05);
};
```

The SSD is the distance from the source to the first voxel where electron density exceeds the threshold (patient surface entry point).

### RadDepthCalculator

Radiological depth (water-equivalent path length) computation.

```cpp
class RadDepthCalculator {
    static std::unordered_map<size_t, double> computeRadDepths(
        const Vec3& sourcePoint, const Grid& grid,
        const double* densityData,
        const std::vector<size_t>& voxelIndices);

    static std::vector<std::pair<size_t, double>> computeRayRadDepths(
        const Vec3& sourcePoint, const Vec3& targetPoint,
        const Grid& grid, const double* densityData);
};
```

**Radiological depth** at a voxel is the integral of electron density along the ray from the surface to that voxel:

$$z_{\text{rad}} = \int_{\text{surface}}^{z} \rho_e(s) \, ds$$

## Plan Analysis

### PlanAnalysis

Per-structure dose statistics and DVH computation.

```cpp
struct StructureDoseStats {
    std::string name, type;
    size_t numVoxels;
    double minDose, maxDose, meanDose, stdDose;
    double d2, d5, d50, d95, d98;          // Dx% (Gy)
    double v20, v40, v50, v60;             // VxGy (%)
    double conformityIndex, homogeneityIndex;
    std::vector<double> sortedDoses;
};

struct DVHCurveData {
    std::string structureName;
    std::vector<float> doses;              // Gy
    std::vector<float> volumes;            // %
};

class PlanAnalysis {
    static std::vector<StructureDoseStats> computeStats(
        const DoseMatrix& dose, const PatientData& patient,
        const Grid& doseGrid, double prescribedDose = 60.0);

    static std::vector<DVHCurveData> computeDVHCurves(
        const std::vector<StructureDoseStats>& stats,
        double maxDose, int numBins = 200);

    static void print(const std::vector<StructureDoseStats>& stats,
                      std::ostream& os = std::cout);

    static double computeDx(const std::vector<double>& sortedDoses, double percentile);
    static double computeVx(const std::vector<double>& sortedDoses, double doseThreshold);
};
```

> **`minDose` is clamped at 0.** The CUDA dose path stores the fluence images and the sampled kernel
> in `float32`, so a physically zeroed region can come back as a tiny negative (a few parts in 10¹⁶
> Gy) after trilinear interpolation. Dose cannot be negative, so `computeStats` reports
> `minDose = max(0, min sampled)`; the raw samples stay in `sortedDoses` and every other metric
> (`maxDose`, `meanDose`, `stdDose`, Dx%, VxGy) uses them unmodified. Without the clamp the GUI
> DoseStats CSV exported e.g. `Min(Gy) = -7.23369e-16` for BODY.

#### Quality Indices

| Metric | Definition | Description |
|--------|-----------|-------------|
| **Dx%** | Minimum dose to x% of the volume | D95 = dose received by 95% of the volume |
| **VxGy** | Percentage of volume receiving ≥ x Gy | V20 = % receiving ≥ 20 Gy |
| **CI** | $\frac{V_{\text{target receiving } \geq \text{Rx}}}{V_{\text{target}}}$ | Conformity Index (ideal = 1.0) |
| **HI** | $\frac{D_2 - D_{98}}{D_{50}}$ | Homogeneity Index (ideal = 0.0) |

> **CI is sensitive to the dose algorithm.** CI counts voxels at or above the prescription
> isodose, so it is a hard threshold on a quantity that carries discretisation error. Switching
> the final/deliverable dose from a direct ray re-trace to the matrix-free gather (see
> [Matrix-free fluence dose](#matrix-free-fluence-dose)) shifted CI by ~0.06 on a 4-field
> JOHN_DOE plan (PTV 0.673 → 0.615) while the dose itself agreed to 100 % at 3 %/2 mm gamma:
> the gather's small high-dose bias (≈ −0.09 % of peak) moves borderline voxels below the
> prescription line. This is inherent to a threshold metric, not a defect.
>
> **Decision:** the matrix-free gather dose is the single canonical dose for all reported
> indices — there is no second algorithm to compare against, and CI/HI are reported as-is.
> Compare CI only between plans evaluated on the same dose path, and prefer DVH metrics
> (D95/D2, VxGy), which are quantile-based and far less threshold-sensitive, when judging
> plans across algorithm or fluence-pixel-resolution changes. Reducing the fluence pixel size
> (`fluencePixelMm`, default 1.5 mm) shrinks the effect.

## Validation & Characterisation Harnesses

The harnesses below live in `src/validation/` and are built into `optirad_validation`. They measure the
dose model and the plans it produces; none of them changes either. Everything below runs on
**estimated, not commissioned** beam data —
`data/machines/machine_photons_TrueBeamSTx_6FFF.json` says so in its own `description` field
— so no number produced here is a clinical probability or a validation of clinical accuracy.

### PhaseSpaceReferenceEngine

`PhaseSpaceReferenceEngine` (`src/validation/`, `getName() == "PhaseSpaceReference"`) scores an IAEA
phase space straight into a `DoseMatrix`. It exists to put a Monte Carlo source term in the same
place the pencil beam source term sits, so the two can be compared. It is a yardstick, not a
treatment engine.

```cpp
PhaseSpaceReferenceEngine engine;
engine.setBeamSources(PhaseSpaceBuilder::build(*plan, psfOpts));   // one source per beam
engine.setReferenceOptions({.attenuationPerMm = -1.0, .conversionToMatrixUnits = 1.0});
DoseMatrix scored = engine.calculateDoseDirect(*plan, Stf{}, *patientData, doseGrid, {});
```

What it does:

* Scores the photon records only (the TrueBeam files also carry electrons and positrons, which it
  cannot score; `phsp-info` reports the per-type counts). The jaw aperture filter has already been
  applied by `PhaseSpaceBeamSource::build()` via `PhaseSpaceData::filterByJaws`.
* Scores each photon along its own straight line from its recorded position, clipped to the dose
  grid by `SiddonRayTracer::trace`, with a track-length estimator: a crossing of length `dl` through
  a voxel of volume `V` contributes `w * E * exp(-mu * d_rad) * dl / V`.
* Accumulates into per-block private dose buffers merged in fixed voxel order, so the result is
  bit-identical across thread counts and between runs. A shared buffer with `omp atomic` would make
  the addition order depend on scheduling; for a tool whose purpose is to anchor a regression,
  reproducibility outranks the memory those buffers cost. `kMaxScoringBuffers` and
  `kScoringBufferBudgetBytes` bound the *number* of buffers, not the memory: a grid whose single
  buffer already exceeds the budget still gets one, so peak memory is `numBuffers` private buffers
  plus the output matrix and the resampled density, and a very fine `--resolution` can exhaust RAM.
  `phspDose` therefore refuses a grid above `kMaxBudgetedScoringVoxels` before allocating and
  suggests a coarser resolution.
* `d_rad` is the water-equivalent path length measured **from the particle's recorded position**,
  evaluated at each segment midpoint, using the CT electron density resampled onto the dose grid
  (1.0 = water when the patient has no ED volume).
* Beam `i` is scored with `weights[i]`; an empty weight vector means unit weights. A negative or
  non-finite weight throws, a zero-weight beam is logged and skipped, and a missing source object is
  logged rather than dropped silently. The `Stf` is unused — a phase-space machine has no rays, the
  beam geometry lives in the sources.
* `buildFluenceModel()` is left at the base-class `throw`, and the engine is **not** registered in
  `DoseEngineFactory`. It cannot serve an `IDoseOperator`, cannot reach an optimizer, sequencer or
  DAO, and cannot be selected by an engine-name string.

**What it does not model, and what its numbers therefore are.** Primary photons only. No particle
transport, no secondary-particle production, no scatter of any kind, no MLC (the phase space is
recorded *above* the movable upper jaws, so the jaws are the only collimation it can represent),
and no attenuation build-up or penumbra beyond the single exponential. With the default
`conversionToMatrixUnits = 1.0` the matrix holds the **track-length energy fluence in MeV/mm^2,
which is not dose**. OptiRad ships no fluence-to-dose coefficient table and this engine does not
invent one; `conversionToMatrixUnits` is not a calibration factor, there is no in-repo basis for
choosing it.

`attenuationPerMm` is the other honest knob. Negative (the default) uses
`kGenericSixMvAttenuationPerMm`, a generic narrow-beam attenuation coefficient for a 6 MV spectrum
in water. It is **not this machine's** attenuation and is not read from the machine file — a
phase-space machine file carries no pencil-beam parameters at all. The engine logs the value it used
and where it came from on every run.

**Index axes and dose grids.** `Grid::patientToVoxel` advances index 0 along `colDir`, index 1 along
`rowDir` and index 2 along `sliceDir` — the **columns** of `Grid`'s direction matrix, not the LPS
axes. This is the canonical statement of that convention; the tracers and the oracle cross-reference
it rather than restating it. With the default image orientation it makes index 0 LPS y, index 1 LPS x
and index 2 LPS z. Columns rather than rows because `patientToVoxel` inverts the matrix by
transposing it, so `ijk[a] = dot(column_a, p - origin) / spacing[a]`; the two readings agree exactly
when the matrix is symmetric, which every signed-permutation orientation is, and disagree otherwise.
`SiddonRayTracer::trace` and `CudaRayTracer::depths` clip and enumerate planes against those index
axes, projecting the source and direction onto each one. `DicomImporter` hands the tracer
`dims = (Rows, Cols, Slices)` and `spacing = (PixelSpacing[0], PixelSpacing[1], spacingZ)`, which are
index-order quantities.

This holds for **orthonormal** direction cosines, which is what a conformant DICOM carries.
`DicomImporter` reads `ImageOrientationPatient` verbatim and `Grid::updateMatricesIfNeeded` never
normalizes, so non-unit cosines make the transpose the wrong inverse and the tracer silently scores
almost nothing — no throw.

The tracers are more orientation-general than the code around them, so a rotated grid is not
correctly handled end to end. `PlanAnalysis`'s mask resample detects a non-axis-aligned pair of
grids and takes an exact-but-slower scan; `Structure::rasterizeContourOnSlice` does not — it reads
`Grid::getXCoordinates()`/`getYCoordinates()`, which are per-axis LPS arrays only for an
axis-aligned grid, and scanline-fills in LPS x/y.

The clip and the plane enumeration are separate decisions: a segment can be inside the index box
while crossing none of its interior planes, because it lies in one voxel throughout. Both tracers
score that crossing rather than returning nothing;
`RayTracerOracleTest.SegmentCrossingNoInteriorPlaneIsStillScored` pins it on both paths.

**Which dose numbers this moves.** Two distinct classes of grid are affected, and they fail
differently:

* `dims[0] * spacing[0] != dims[1] * spacing[1]` — the clip box is transposed against the bounds
  check it feeds, so the ray is cut short or extended *inside* the volume and the total path is
  wrong.
* equal in-plane extents with `spacing[0] != spacing[1]` — the clip box cannot notice anything, the
  total chord is exactly right, and the plane enumeration attributes it to the wrong voxels.

A grid whose two in-plane index axes are interchangeable — `dims[0] == dims[1]` and
`spacing[0] == spacing[1]` — traces as before for every ray that crosses at least one interior
plane, whatever its z extent and z spacing: index 2 runs along `sliceDir`, so z is not involved. On
such a grid the only rays whose numbers move are the no-interior-plane segments above, which score
nothing at all.

Every CT series under `data/dicom/` is 512x512 with square pixels and the identity orientation, so
none of them is in the first two classes; regenerate that count with:

```sh
python3 - <<'PY'
import glob, collections
from pydicom import dcmread
series = collections.defaultdict(set)
for f in glob.glob('data/dicom/**/*.dcm', recursive=True):
    try: ds = dcmread(f, stop_before_pixels=True, force=True)
    except Exception: continue
    if ds.get('Modality') != 'CT' or 'Rows' not in ds: continue
    series[f.rsplit('/', 1)[0]].add((int(ds.Rows), int(ds.Columns),
        tuple(float(x) for x in ds.get('PixelSpacing', [0, 0])),
        tuple(float(x) for x in ds.get('ImageOrientationPatient', [1,0,0,0,1,0]))))
bad = [k for k, v in series.items()
       if any(r != c or ps[0] != ps[1] or iop != (1,0,0,0,1,0) for r,c,ps,iop in v)]
print('CT series:', len(series), '| in-plane anisotropic:', len(bad))
PY
```

Square shape alone does not make a series untouched, because the no-interior-plane case depends on
the ray geometry and on an origin that is not symmetric about the box — and every shipped series has
a real, asymmetric `ImagePositionPatient`. Measured over all 76 series: the double-precision
radiological depths differ on 8,195 of 4,584,984 rays. 6,485 of those are last-bit reassociation:
rounding the radiological depth to `float` leaves every one of them unchanged, and the depth reaches
a dose number only through the `float` depth-dose factors `PencilBeamEngine` stores in
`FluenceDoseModel::VoxelRecord::d`. The remaining 1,710 rays in 30 series are ones the sweep scored
as zero before the change and as a real path after it, each carrying at most 0.376 mm of
water-equivalent depth and under 0.38% of any series' sampled rays. Those rays are a property of the
sweep's ray set: it drove the CPU tracer with a synthetic geometry (36 beams at 0:10:350, a 5 mm
dose grid, stride-97 targets). Under production geometry — CUDA tracer, beams at 5:10:355, a 2.5 mm
dose grid, the RTPLAN isocenter — five shipped patients have been run end to end. `patient32`,
`patient16` and `Burdenko-020` reach a bitwise identical final objective; `Burdenko-002` and
`patient1` differ by 4.3e-12 and 2.5e-7 relative. Every reported plan-analysis statistic is
byte-identical in all five. That is established for those five patients and bounded elsewhere; it is
not a corpus-wide theorem. **Attributed — not reproducible in-repo:** these figures came from
throwaway corpus-sweep and HEAD-versus-fixed plan-comparison harnesses that are not committed. What
a committed test pins is the behaviour, not the count: `RayTracerOracleTest` and
`PhaseSpaceReferenceAnisotropicGrid`.

An anisotropic *dose resolution* reaches the tracers only through `PhaseSpaceReferenceEngine`, which
is the one caller that passes a `Grid::createDoseGrid` output to `SiddonRayTracer::trace`;
`PencilBeamEngine` traces the patient's own CT grid. `phspDose` takes a single isotropic
`--resolution`, so its grids are square in plane by construction.

The dose-grid shapes the scorer is pinned on are asserted in `PhaseSpaceReferenceAnisotropicGrid`
(`ctest -R PhaseSpaceReferenceEngineTest`), which checks the traced path against an independent
clipper rather than against the tracer itself: a 5x7x5 grid at 2/3/4 mm must score the 10 mm chord
in 5 slabs, a 5x10x5 grid at 10/5 mm — equal 50x50 mm physical extents, so the clip box alone would
not notice — must still split it into 5 planes of 10 mm, and a 20-degree couch tilt must score the
oracle's chord. `tests/RayTracerOracle.hpp` is the same kind of yardstick for both tracers and
derives everything from `Grid::voxelToPatient`; `RayTracerOracleTest` is the test to run if either
tracer changes, including its non-symmetric-orientation cases, which are the only ones that tell the
columns of the direction matrix from its rows. The flat index the tracers emit is DICOM storage
order — see the blockquote "The CT/ED volume index convention is a trap for future phantoms" under
"Regression anchors and how a dose sum is quoted".

Its one advantage over `PencilBeamEngine` is that the source term is Monte Carlo truth rather than
a parametric fit. It is not "more accurate" — it models strictly less physics. The phase space it
runs on is the public TrueBeam dataset described in [Phase-Space Module](phsp.md); the provenance
recorded in the IAEA headers themselves is `$PUBLISHED_REFERENCE: Phys. Med. Biol. 55, N211-N220
(2010)` (`data/machines/Varian_TrueBeam6MV/*.IAEAheader`). Nothing here has been commissioned
against a measurement.

CLI: `phspDose` (usage text in `optirad_cli help`). It is an interactive-mode command, not a
`main()` branch: the whole sequence below runs inside `optirad_cli interactive`. It prints max and
mean of the scored quantity and deliberately does not store the result in the `DoseStore`, because
the store's fields are named `maxDoseGy` and its contents feed DVH, gamma and RTDOSE export.

Tests: `tests/validation/test_phase_space_reference_engine.cpp` — analytic track-length checks
against a synthetic phase space written to a temp directory, the anisotropic-in-plane dose-grid
checks described above (including a realistic 256x256x101 grid), a density-path test
that pins the resample's edge clamp, a bitwise-invariance-across-thread-counts test, and a guarded
real-data conservation test (`sum fluence * V == sum w * E * chord`) that `GTEST_SKIP()`s when the
gitignored dataset is absent.

### GammaAnalysis

3D gamma index (Low et al. 1998) of one dose grid against another, on possibly different grids
(`evaluated` is trilinearly interpolated at reference positions).

```cpp
struct GammaOptions {
    double doseDifferencePercent = 3.0;   // dose criterion [%]
    double distanceToAgreementMm = 2.0;   // DTA criterion [mm]
    bool   globalNormalization   = true;  // global: % of reference max; local: % of local dose
    double lowDoseCutoffPercent  = 10.0;  // reference voxels below this % of max are excluded
    double searchRadiusFactor    = 2.0;   // search radius = factor * DTA
    double searchStepFraction    = 0.1;   // search step = fraction * DTA
};
struct GammaResult { std::vector<double> gamma; size_t numEvaluated, numPassed;
                     double passRate, meanGamma, maxGamma, gamma95; };
class GammaAnalysis { static GammaResult compute(const DoseMatrix& reference,
                                                 const DoseMatrix& evaluated,
                                                 const GammaOptions& = {}); };
```

A gamma pass rate says two distributions are similar. It does **not** say whether the difference
would change anything a user acts on, which is why the metrics below exist.

### DoseDecisionMetrics

The interpretable replacement for a bare gamma number: per-structure DVH deltas, and how large a
dose error would have to be to move an endpoint.

```cpp
// Per-structure deltas of every endpoint PlanAnalysis produces.
struct DvhEndpointDelta { std::string label; double reference, evaluated, absolute, relative; };
struct StructureDvhDelta { std::string name; size_t numVoxels;
                           std::vector<DvhEndpointDelta> endpoints;  // min,max,mean,D2,D5,D50,D95,D98,V20..V60
                           std::vector<DvhEndpointDelta> indices;    // CI, HI (targets only)
                           const DvhEndpointDelta* find(const std::string&) const; };
struct DvhDeltaReport { std::vector<StructureDvhDelta> structures;
                        double maxAbsRelativeDoseDeltaPercent, maxAbsVolumeDeltaPercent; };
DvhDeltaReport computeDvhDeltas(const DoseMatrix& reference, const DoseMatrix& evaluated,
                                const PatientData&, const Grid& doseGrid, double prescribedDose = 60.0);

// Dose-error sensitivity: the uniform offset that moves an endpoint by a stated amount.
using DoseResponseFn = std::function<double(double doseGy)>;
DoseResponseFn poissonTcp(double numClonogens, double gammaPerGy);   // illustrative shape only
DoseResponseFn lkbNtcp(double d50Gy, double gamma50Percent);          // illustrative shape only
struct EndpointSensitivity { std::string structure, endpoint;
    double referenceValue, targetDelta, requiredDoseOffsetGy, slopePerGy;
    bool monotoneIncreasing; };
inline constexpr double kNoDecisionThreshold = NaN;   // default: compute no flip offsets
struct DecisionFlipOffset { std::string structure; double meanDoseGy, offsetGy; };
struct DecisionMetricReport { std::vector<EndpointSensitivity> sensitivities;
                              std::vector<DecisionFlipOffset> decisionFlipOffsets; };
DecisionMetricReport computeDoseErrorSensitivity(const DoseMatrix& reference, const PatientData&,
        const Grid& doseGrid, const std::vector<std::string>& endpoints, double targetDelta,
        const DoseResponseFn& response = nullptr,
        double decisionThreshold = kNoDecisionThreshold, double prescribedDose = 60.0);
```

`computeDvhDeltas` calls `PlanAnalysis::computeStats` twice on the same structure voxels, so a
delta of 0 means the two plans are equivalent for that endpoint and the numbers are exactly the ones
the rest of the application reports.

`decisionThreshold` deliberately defaults to a NaN sentinel rather than a plausible-looking clinical
level: a caller who wants response-flip offsets must name their own threshold. `decisionFlipOffsets`
is keyed by structure name (it is *not* a parallel array to `sensitivities`, which is per
structure-endpoint pair). `monotoneIncreasing` is inferred from a ±1 Gy central difference, and the
bisection then assumes monotonicity over the whole bracket — reliable for `Dx`/`Vx`, but CI and HI
are not monotone in a dose offset, so treat their offsets as an estimate.

**Why this is "dose-error sensitivity" and not DDG.** The metric this replaces in the literature is
*dose-difference-to-decision*: convert a dose error into a change in complication probability
through a dose-response model, then report the error large enough to flip a decision. That requires
a **commissioned** dose-response function. OptiRad ships none, and its beam data is estimated, so a
DDG number produced here could only be an invented clinical probability. What is implemented instead
is the honest weaker form — the dose offset required to move a chosen DVH endpoint by a stated
amount — with the response model supplied by the caller. `poissonTcp` and `lkbNtcp` are provided as
*shapes* so the API can be exercised; their parameters are illustrative, not fitted, and nothing
derived from them may be presented as a clinical probability.

Cost: every distinct dose offset needs one offset grid plus one `computeStats` pass, and on a 500³
clinical cube one offset grid is ~1 GB. Offset evaluations are therefore memoised by offset value, so
a single pass serves every structure and every requested endpoint; the worst case is ~34 passes total
(bisection depth plus the two direction probes), not 34 × structures × endpoints.

Determinism: the offset search is a fixed-bracket, fixed-iteration bisection evaluated sequentially,
and `offsetDose` is a sequential copy. No OpenMP reduction is involved, so results are
bit-reproducible (asserted by `DoseDecisionMetricsTest.ResultsAreBitReproducible`).

### WaterPhantom and SlabPhantom

`WaterPhantom` builds a homogeneous water cube with one open square field from gantry 0 and runs the
production matrix-free pipeline over it; `sampleDepthDose()` / `sampleProfileX()` return central-axis
and lateral curves. Its golden PDD anchors are in `tests/validation/test_water_phantom.cpp`.

`SlabPhantom` is the same geometry with a layered CT, for heterogeneity characterisation:

```cpp
struct SlabLayer { double thicknessMm; int hu;
                   double xMinMm = -inf, xMaxMm = +inf; };  // lateral extent [mm, patient x]
struct SlabPhantomConfig { double resolutionMm = 2.5, fieldSizeMm = 100.0, bixelWidthMm = 5.0,
    double isocenterDepthMm = 100.0, lateralHalfSizeMm = 200.0, depthMm = 400.0, fluencePixelMm = 1.5;
    std::string machineName = "Generic"; std::vector<SlabLayer> layers; };  // empty = homogeneous
class SlabPhantom {
    static constexpr int kHuWater = 0, kHuLung = -700, kHuBone = 1000;  // HU->RED knots
    static double redOfHu(int hu);            // pass-through to PatientData::relativeElectronDensity
    static SlabPhantomResult compute(const SlabPhantomConfig& = {});
    // Vertical-line WEL at lateral position xMm; does NOT model diverging-ray path length.
    // Integrates the VOXEL-QUANTISED layer thickness; resolutionMm <= 0 selects nominal thicknesses.
    static double waterEquivalentDepth(const std::vector<SlabLayer>&, double depthMm,
                                       double xMm = 0.0, double resolutionMm = 2.5);
    // Thickness layer `index` actually occupies after the voxel grid quantises it.
    static double quantisedLayerThickness(const std::vector<SlabLayer>&, size_t index,
                                          double resolutionMm = 2.5);
};
SlabComparison compareSlabAgainstWater(const SlabPhantomResult& slab, const SlabPhantomResult& water,
        double normalizeDepthMm = 30.0, double sampleStepMm = 1.0,
        double lowDoseFraction = 0.10, double sadMm = 1000.0);
```

`SlabLayer::xMinMm/xMaxMm` make a layer laterally local (half-open `[xMin, xMax)`, pinned by
`SlabPhantomTest.LateralExtentIsHalfOpen`), which is what the lateral cases below are built from.
`compareSlabAgainstWater` fits a rigid depth shift over the
distal window and reports `bestShiftMm` against `expectedWelShiftMm`; the shift-search bracket is
derived from the geometry (`|expectedWelShiftMm| + 20 mm`), not hard-coded, so a thicker slab cannot
silently clamp it.

`waterEquivalentDepth` integrates the thickness the engine actually sees, not the nominal layer
thickness. The CT fill assigns each voxel the material of the layer containing its depth **start**, so
a layer whose boundaries leave the voxel grid is quantised to it; predicting with nominal thicknesses
describes a phantom the engine never built and makes the 1e-4 scatter-free tripwire fire as a false
positive. The two agree exactly when every quotient `boundary / resolutionMm` is exact in double
arithmetic — a condition on the **binary representability of `resolutionMm`**, not on whether the
boundaries are multiples of it. A dyadic resolution (2.5, the shipped value) makes every grid multiple
exact; a non-representable one such as 0.7 does not, and there the harness can differ from the fill by
one voxel per boundary. `SlabPhantomConfig::resolutionMm` is public, so this is reachable by
configuration. The exact condition is stated once at `snapUp` in `SlabPhantom.cpp`; the measured bound
is `SlabPhantomTest.NonRepresentableResolutionDivergesByOneVoxelPerBoundary`. Bit equality on the shipped
grid is why `SlabPhantomTest.GridAlignedStacksAreUnaffectedByQuantisation` demands it. The
quantised path is pinned by
`SlabPhantomTest.NonAlignedLayerIsQuantisedToTheVoxelGrid` and, end to end, by
`SlabBenchmark.NonAlignedSlabStaysWithinTheScatterFreeGate`: on a 51.25 mm lung slab at 75 mm the
scatter-free deviation is 3.43e-3 with nominal WEL (34× over the gate) and 2.06e-5 with the quantised
one. Regenerate with `ctest -R SlabPhantomBenchmark -V`, which prints both.

`SlabLayer::hu` is any int16 value, not only a knot: the density comes from
`PatientData::relativeElectronDensity`, the same curve the engine applies to the CT, so a layer can
be specified the way real CT reports it (status of that curve: `docs/core.md`, *HU → Electron Density
Conversion*). `SlabPhantomTest.DensityKnotsMatchTheEngineHlut`
pins the knots as literal numbers and `SlabPhantomTest.HarnessDensityMatchesASecondImplementation`
compares the harness query against a second implementation of the same five knots — a drift guard on
the knots, not evidence that the curve is right, since both carry the same five knots.

**Where the anatomy HU come from.** `SlabBenchmark.AnatomySlab*` uses HU −812, 243 and 909 — lung,
rib and dense-bone values — because they are what CT reports, not knots of the curve. None of the
three is a knot, and none is a *measurement of a specific structure* used as a phantom input; each is
a value that occurs in the cohort under `data/dicom/`. The figures below were measured against that
cohort read-only (76 patients, 76 RTSTRUCT files, 213 distinct ROI names; ROI statistics are
voxel-centre polygon interiors). They are **attributed — not reproducible by a single in-repo
command**: `data/dicom/` is gitignored and no HU-statistics script ships with it, so the scope of each
number has to be stated rather than regenerated.

- **−812** is the measured median of a lung ROI: it is exactly the `Poumon_D` median of `patient22` and
  the `Poumon_G` median of `patient36`. Across the 44 patients carrying those ROIs, lung-ROI medians
  span −955…−646. Whole-CT HU-band medians are lower and narrower: the −950…−500 band gives −919…−796 over
  all 76 patients (−906…−892 for the four `4D_LUNG` patients alone), and −900…−500 gives −863…−771
  (−863…−828 for `4D_LUNG`). So −812 is a real lung-ROI median, not a band median.
- **243** is inside the rib ROI range: `Cotes_D`/`Cotes_G` medians are 109…291 over the four patients
  that carry them. Whole-CT bone-band medians over HU 100…1500 span 188…819 across all 76 (194…252 for
  `4D_LUNG`), with band p10 of 108…151 (113…117 for `4D_LUNG`). 243 is therefore representative of
  cancellous/rib bone in this cohort, not of a single delineated structure.
- **909** is *not* the mandible median. The cohort does carry a `Mandibule` ROI, in `JOHN_DOE`, and its
  measured median is 994 HU (p10 122, p90 1659 over 22,951 voxels); clipping the ROI to the diagnostic
  HU range −1024…3071 moves it to 990, so read it as ≈990 HU. 909 lies inside that ROI's interdecile
  range and inside the HU 100…1500 band, so it is a plausible dense-bone value — but it is not that
  ROI's median and must not be quoted as one.

None of this says the densities those HU produce are correct; what the curve is and what it is not:
`docs/core.md`, *HU → Electron Density Conversion*.

#### Slab heterogeneity characterisation

**This is characterisation, not validation, and it is not a comparison against Monte Carlo.** A slab
benchmark needs an independent reference to be a validation. None is available to this repository
offline: published photon-beam benchmark data exists, but the tabulated lung/bone slab depth-dose
arrays sit behind paywalls and are not redistributable here, and nothing equivalent was reachable.
Deliberately **no specific paper is cited as the source of that data** — an earlier revision of this
section did, and the citations did not verify (one had the wrong journal and locator, the other did
not resolve at all). They were the stated evidence for substituting a weaker reference, and a
fabricated citation supporting a true conclusion is still a fabricated citation. The claim above is
about what this repository could obtain and needs no locator to stand. If real reference data is ever
added, cite it with the locator verified against the publisher, not against a search snippet. Adding
fabricated "MC reference" numbers would be worse than having none.

What the harness *can* compare against offline is the homogeneous-water curve of the same geometry.
The type-1 pencil beam scores dose as a function of radiological (water-equivalent) depth only, so
`water(WEL(d))` is an exact fixed point of the model, and the deviation from it is a real number
describing the part of the interface response the model cannot represent at all.

**Before quoting any number below, note what is and is not a measurement.** For a *laterally uniform*
slab the central-axis dose separates exactly (`PencilBeamEngine::buildFluenceModel`):
`dose(d) = f(WEL(d)) · g(d)`, because at a fixed geometric depth every voxel shares the same
inverse-square factor and the same lateral kernel coordinates and only the radiological depth
differs. Two of the columns in the table follow from that algebra alone:

* `max |slab/water − 1|` is `g(d)/g(WEL)`, pure geometry. At d = 130 mm, WEL = 95 mm, SSD = 900 mm,
  `((SSD+WEL)/(SSD+d))² − 1` = 6.681 % against a measured 6.68065 %. It is an inverse-square
  bookkeeping factor, **not** a physics error magnitude.
* `scatter-free deviation` divides that factor out, leaving `f(WEL)/f(WEL) ≡ 1` for *any* depth-only
  model on *any* laterally uniform slab. The ~7e-7 residual is the float32 noise floor of
  `VoxelRecord::d[]` (ε = 1.19e-7). It is kept as a **tripwire** — a collapsed-cone engine would
  break it, and precision or interpolation changes can only shrink it — not as evidence.

**Measured** (TITAN RTX, 100 mm square field, SSD 90 cm, 2.5 mm dose grid, 1.5 mm fluence pixel,
50 mm slab spanning 75–125 mm depth, normalised at 30 mm, fit window distal to the slab). Regenerate
with `ctest -R SlabPhantomBenchmark -V` — `SlabBenchmark`'s `printComparison` prints, per case, the
fit window, the WEL shift, the best rigid shift, the fit residual, `max |ratio−1|` and the
scatter-free deviation, followed by a per-depth table. The **gap** column below is not printed: it is
the WEL shift minus the best rigid shift, derived here from the two printed columns. The gap and the
*residual after shift* are properties of that **fit**, not of the engine — read them as such.

| case | WEL shift | fitted rigid shift | **gap** *(fit artifact)* | residual after shift | max \|slab/water − 1\| | scatter-free (tripwire) |
|------|-----------|--------------------|--------------------------|----------------------|------------------------|-------------------------|
| water–lung–water | −35 mm | −23.2 mm | **11.8 mm** | 0.33 % | 6.7 % *(analytic)* | ≤ 7.2e-7 *(identity)* |
| water–bone–water | +20 mm | +13.45 mm | **6.6 mm** | 0.15 % | 3.9 % *(analytic)* | ≤ 4.0e-7 *(identity)* |

The **gap** column is not a finding, and it is not evidence that the model's WEL handling and its
inverse-square handling disagree. `compareSlabAgainstWater` aligns the normalised slab curve to
`waterN(d + shift)` using a **shift** only, while the two curves differ by a slowly-varying
**multiplicative** factor: the engine's `(SAD/geoDist)²` is carried on geometric depth in the slab
curve and on `d + shift` in the reference. A shift cannot absorb a multiplicative mismatch, so the fit
settles at a compromise position and leaves a residual behind. The 0.33 % and 0.15 % residuals are
what survives that compromise — they do not separate a genuine internal inconsistency from noise, and
the 11.8 mm / 6.6 mm gaps are the coordinates of that compromise, not measured physics errors. The
canonical statement of this, including the scatter-free refit that removes the gaps, is requirement 3
of *Requirements carried into the collapsed-cone work (R5)* below; it is not restated here.

What the harness establishes is mostly negative, and that is its purpose: a laterally uniform slab
cannot say anything about interface physics — every deviation it produces is either analytic
(`max |slab/water − 1|`) or an identity (`scatter-free`). Its value is the tripwires listed at the end
of this section, which fire when an engine *acquires* interface or lateral physics.

Separately, versus homogeneous water at the *same geometric depth*, distal dose at 200 mm
(normalised at 30 mm) is water 0.395, lung 0.450 (+14 %), bone 0.366 (−7 %) — the correct physical
direction, and a check a tolerance on the numbers above would miss if the sign flipped. Printed by
`SlabBenchmark.DistalDoseMovesInThePhysicallyCorrectDirection`.

**Lateral density response — also an identity, and an earlier revision wrongly called it a
measurement.** The uniform-slab geometry cannot say anything about lateral scatter: at fixed depth
the radiological depth is the same at every x, so the profile shape is `f(WEL) · kernel` and the edge
position cannot depend on density by construction (the 50 % field edge at 200 mm is 63.25 mm for
water, lung and bone alike — that equality proves nothing; printed by
`SlabBenchmark.LateralEdgeAtSlabDepthIsCharacterised`). Giving `SlabLayer` a lateral extent and
putting a lung column at x ∈ [0, 30) mm looks like it breaks that symmetry, and the measured profile
(the figures below are printed by `SlabBenchmark.LateralDensityResponseIsRayPathOnly`; regenerate with
`ctest -R SlabPhantomBenchmark -V`)
is striking — the ratio column/water is **exactly 1.0 to the last bit** outside the column
(max |ratio−1| = 0.000e+00), 1.1396 → 1.1421 inside, transitioning in **two 2.5 mm cells — one at
each edge** (`transitionCells == 2`) with
no penumbra tail. But it is still algebra: in the matrix-free model `dose(v) = Σ_b K(v,b)·d_v`, and
`K` and the fluence are identical between the two phantoms (both have ED > 0.05 at the surface along
every ray, so the SSD calculator returns the same mean SSD and hence the same kernel index; `fx`/`fz`
are pure geometry). `d_v` is constant over `b` for a fixed voxel, so the kernel sum cancels and
`ratio = f(WEL(v)) / f(WEL_water(v))` — off-column the WEL is equal by construction.

The proof that this is the *same* identity as the central-axis one, and not a lateral measurement, is
`SlabBenchmark.LateralWelNeutralColumnIsInvisible`: a column of lung 20 mm + bone 35 mm whose
water-equivalent depth is **exactly** water's (6.0 + 49.0 = 55.0 mm over a 55 mm path, both
interfaces on the 2.5 mm grid). Inside that column — where two real density interfaces and a lateral
boundary sit in the path — the ratio is **0.00000000000e+00** at 150, 200 and 250 mm depth, and
lung-then-bone is bit-identical to bone-then-lung. The engine is WEL-only **and order-blind**.

So every lateral comparison here is the *same* identity, tested in geometries that look like they
break the symmetry but do not. None of them is a measurement of interface physics and none should be
quoted as one.

The WEL-neutral case is still the sharpest heterogeneity **tripwire** in the item, for a reason that
is easy to state wrongly: it is not exempt from the algebra — equal WEL forces ratio 1 for any
depth-only model, there too. Its value is *where* the identity is tested. Inside the column sit two
real density interfaces and a lateral boundary, with the WEL bookkeeping arranged to cancel exactly,
so nothing but the model's depth-only order-blind structure holds the answer at 1. An engine with
interface physics or order-dependent transport breaks it while its WEL arithmetic stays correct, and
no transport engine (collapsed cone, R5, or Monte Carlo) can reproduce it: reversed layer order
changes electron transport, and a lung/bone interface produces a lateral fluence imbalance. The
reversed-stack check is the sharper half — below the stack the two orders have identical WEL by
construction, so any engine that cares about layer order at all must separate them somewhere distal.
The off-column equality in the lung-column test is a weaker tripwire, firing only on lateral leakage
or density-dependent kernel selection.

Cells adjacent to the column boundary deviate, and **the pattern is not explained**. An earlier
revision attributed it to diverging rays clipping the column; that is contradicted by the mirrored
column. For a lung column on +x (x ∈ [0, 30)) the last deviating cell is x = 30 at 150 and 200 mm and
x = 32.5 at 250 mm, while the mirrored column on −x (x ∈ [−30, 0)) deviates at *both* x = −32.5 and
x = −35 at 200 mm. A single-cell geometric clip cannot be two cells wide on one side and one on the
other, and x = +32.5 at 200 mm — whose ray is inside the column for most of the slab — reads exactly
1.0. The mechanism is left unattributed; the tests exclude boundary-adjacent cells rather than rely
on an explanation for them.

**How far the engine is from reality at an interface is not measured here and is not known** — it
requires the reference data this repository does not have.

The tests in `tests/validation/test_slab_phantom.cpp` split three ways:

* **Gates (tight, and about the harness or the sign of the physics):** the WEL arithmetic, the
  half-open lateral extent `[xMin, xMax)` and the HU→RED knots are exact; with no layers the harness
  must reproduce the `PDD_GOLDEN_FINE_*` water anchors at 1e-4 relative (a structural identity check
  on the harness, re-baseline only together with `test_water_phantom.cpp`); the distal dose must move
  in the physically correct direction (up for lung, down for bone) while the proximal curve stays
  bit-identical; and the slab must actually reach the dose grid.
* **Tripwires (tight, but identities today — they certify nothing about accuracy):** the scatter-free
  deviation below 1e-4, the off-column lateral dose bit-identical to water, and the WEL-neutral
  column being exactly invisible. Each fires on a specific future engine change: kernel-selection
  drift or interface physics for the first two, interface or order-dependent transport for the third,
  which is the sharpest because WEL bookkeeping is the only thing holding its answer at 1. None can
  pass by reporting zero — the scatter-free bound has an explicit positive control (recomputed with a
  deliberately wrong SAD, which must inflate it), and the lateral bounds are guarded inside the same
  tests by an in-column ratio materially different from 1.
* **Characterisation (loose, deliberately):** the fitted shift, the residual and the max ratio. The
  tolerances are the measured values plus headroom. They exist to catch the engine getting *worse*,
  not to certify it, and each carries a comment naming the deviation as a known type-1 pencil-beam
  limitation.

**When a better engine lands (item R5, collapsed cone), the scatter-free and lateral gates are
expected to break.** That is their purpose: they are the tripwires for "this engine now has interface
and lateral physics". Re-baseline them only with real reference data and physics sign-off — do not
widen them to make a build pass.

#### Requirements carried into the collapsed-cone work (R5)

Three things established while pinning this harness that R5's specification must not lose. They are
recorded here rather than in code comments because they constrain a future design, not this one.

1. **The density curve defines the patient surface, so it is not a free input.**
   `SSDCalculator::computeSSD` takes the first voxel with `density > densityThreshold`, threshold 0.05.
   Under the current HU→RED curve that is the first voxel with **HU ≥ −950** (RED 0.05083); HU −951
   gives 0.04984 and is still air. Pin the boundary that way — one HU *above* the crossing value, not
   "HU ≈ −951". Changing the low-HU end of the curve moves that boundary **discontinuously**, which
   changes the mean per-ray SSD and moves the kernel entry `PencilBeamEngine` selects by nearest SSD.
   The `Generic` machine carries **501 kernel entries at SSD 500…1000 in 1 mm steps**
   (`data/machines/machine_photons_Generic.json`), so at 1 mm granularity a sub-millimetre surface
   shift changes the selected entry routinely — that is the *expected* behaviour, not a rare hazard.
   R5's tests must therefore **pin the selected kernel index**, not infer it from geometry.
2. **Radiological depth and local density scaling must be separate named quantities.** R5 will scale
   kernel width and scatter strength by density as well as attenuating along WEL. If both consume one
   shared "density" input, a perturbation cannot be applied to one and not the other, and no test can
   attribute a deviation to either. Name them distinctly in the interface.
3. **R5's acceptance criteria must not be built on the 11.8 mm / 6.6 mm gap above.** That gap is an
   artifact of the comparison statistic, not a measured physics error: refitting the same curves after
   dividing the inverse-square factor out of *both* of them puts the fitted shift on the WEL shift to
   within the resolution of the fit — gap 0.00 mm for lung and 0.00 mm for bone, where the rigid-shift
   scan steps by 0.05 mm (`kShiftStepMm` in `compareSlabAgainstWater`), so "0.00" means *within one
   0.05 mm step*, not exact. *Attributed, not reproducible by a single in-repo command*:
   `printComparison` prints `expectedWelShiftMm` and `bestShiftMm` for lung and bone, so the gap of the
   *un*fitted comparison is available (the table above derives it from those two columns), but the
   scatter-free refit variant is printed nowhere. A regeneration command for these two numbers is
   needed before they can be quoted as reproducible.

### Regression anchors and how a dose sum is quoted

**The in-repo regression gate is the phantom suite, not the patient numbers.** Two sets of
compile-time constants in `tests/`, asserted in three places, are what a dose-affecting change is
actually checked against:

| gate | constants | asserted by |
|---|---|---|
| CUDA direct central-axis PDD | `PDD_GOLDEN_50/100/150/200/300` = 83.5772 / 63.8177 / 48.4354 / 36.6492 / 20.9101 (`tests/validation/test_water_phantom.cpp:12-16`) | `WaterPhantomBenchmark.DirectDoseCentralAxisPddGoldenAnchor`, 1e-4 relative |
| matrix-free gather PDD at the 0.5 mm fluence pixel | `PDD_GOLDEN_FINE_50/100/150/200/300` = 83.588702 / 63.837257 / 48.457485 / 36.670764 / 20.927185 (`test_water_phantom.cpp:100-104`) | `WaterPhantomFinePixel.CentralAxisPddGoldenAnchor`, 1e-4 relative, plus a 1e-2 cross-check against the coarse set in the same test |
| slab harness reducing to water | the same `PDD_GOLDEN_FINE_*` values, duplicated at `tests/validation/test_slab_phantom.cpp:310` | `SlabPhantomHomogeneousReduction.MatchesWaterPhantomPddAnchors`, 1e-4 relative |

They are self-contained: both phantoms build their own water cube and layered CT in code, so no
patient data and no `data/dicom/` input is involved and `ctest` reaches them on any machine. The
honest caveat is that they *assert* only in a CUDA-enabled build — every case carrying one of these
anchors opens with `#ifndef OPTIRAD_HAS_CUDA GTEST_SKIP()` (all seven in `test_water_phantom.cpp`,
and the anchor-bearing cases in `test_slab_phantom.cpp`; the three slab cases that check WEL
arithmetic, lateral extent and the HU→RED knots need no backend and always run), because the
harnesses run the production matrix-free pipeline. A build without `OPTIRAD_ENABLE_CUDA` passes the
PDD anchors by skipping, so that part of the gate is live only where the backend is compiled in. By
contrast `test_fluence_dose_model`'s JOHN_DOE case and `DicomImporterTest` do read `data/dicom/` (the
former skips when it is absent, the latter fails), so neither belongs to the always-on gate.

**The Burdenko-001 figures below are attributed measurements, not that gate.** `data/dicom/` is
private and gitignored, and nothing in `src/`, `apps/`, `tests/` or `scripts/` computes these three
values — an out-of-tree probe produced them. The whole-grid sum is never taken anywhere in the tree,
and the whole-grid maxima the tree does print (`LeafSequencingPipeline` and `DicomImporter` log
`std::to_string(getMax())`, 6 decimals) are too coarse to reproduce the digits quoted here. They are
a useful cross-check when that dataset is present on the machine that holds it, and a record of what
shipped; they cannot be regenerated by CI, and a change that moves them is not thereby broken unless
the phantom gate above says so. They are
`recordHash 9658b52f93723204`, `maxDose 79.0529447896` and `sumDose 39129085.346989237` over
28892952 voxels. The last of those needs a note, because two different correct numbers circulate for
it and the difference is *not* a dose change:

| value | how it is obtained | use it as |
|---|---|---|
| `39129085.346989237` | naive `std::accumulate(dose.begin(), dose.end(), 0.0)` over the whole delivered grid — the repo's canonical accumulation *form* (`PlanAnalysis::computeStats` uses it for `meanDose`, which the CLI prints); the whole-grid sum itself is taken by the out-of-tree probe | **attributed cross-check**: matches the toolchain that produced it; regenerable only with the private dataset and that probe |
| `39129085.346987143` | `long double` accumulation (a Kahan compensated sum agrees with it) | **physical total dose** |

The 2.1e-6 gap is pure floating-point accumulation error over 29M values of order 1 Gy — about 4 % of
the `sqrt(N)·eps·sum` noise estimate, entirely expected. Quote the first when checking on the machine
that holds the dataset that a change did not move *that plan's* dose; quote the second when stating
how much dose was delivered. Do not "fix" one to match the other.

> **The CT/ED volume index convention is a trap for future phantoms.** The CT/electron-density volume
> is stored DICOM row-major — `flat = ix·ny + iy + iz·nx·ny` (second component fastest) — which is
> what `DicomImporter::importCTVolume` writes (a straight copy of the DICOM pixel order) and what
> both ray tracers read (`SiddonRayTracer::trace`, `traceDepths` in `CudaRayTracer.cu`). A *layered*
> phantom filled in any other order is read as lateral bands:
> the failure is silent and produces exactly zero heterogeneity on the central axis. `WaterPhantom`
> fills its CT in dose-grid order and is harmless **only** because its fill is a uniform
> `data()[i] = 0` (`WaterPhantom::compute`) — read back in either order it is still all water, so its
> PDD anchors are unaffected. `SlabPhantom` fills its CT the way `DicomImporter` does, and
> `SlabBenchmark.SlabGeometryReachesTheDoseGrid` guards it (mutation-verified: filling in dose-grid
> order is caught). Any new inhomogeneous phantom must do the same.
>
> Structures and dose use a different flat order — first component fastest (`idx = ijk[0] +
> ijk[1]·dims[0] + …`, `Structure::rasterizeContourOnSlice`, `DoseMatrix::at`, decoded in the
> sampling loop of `PlanAnalysis::computeStats`). That second difference is **not** a live bug and should not be hunted
> as one: the two conventions coincide for isotropic grid spacing and a permutation-symmetric target,
> which is why this has never bitten. Verified point-by-point over all 8405 PTV voxels of the water
> phantom — intended vs `PlanAnalysis`-resolved patient position gave 0 mismatches and 0 mm error,
> including on non-cubic grids. `test_water_phantom.cpp` never calls `PlanAnalysis` at all; its
> anchors are pure `sampleDepthDose` PDDs. Only the CT/ED convention above is load-bearing.

## Mathematical Tools

### FFT2D

Cooley-Tukey 2D FFT for lateral kernel convolution.

```cpp
class FFT2D {
    using Complex = std::complex<double>;

    static void fft2(std::vector<Complex>& data, size_t rows, size_t cols, bool inverse = false);

    static std::vector<double> convolve2D(
        const std::vector<double>& a, size_t aRows, size_t aCols,
        const std::vector<double>& b, size_t bRows, size_t bCols);

    static std::vector<double> convolve2DSame(
        const std::vector<double>& a, size_t aRows, size_t aCols,
        const std::vector<double>& b, size_t bRows, size_t bCols);

    static size_t nextPow2(size_t n);
};
```

`convolve2DSame()` returns a result with the same dimensions as input `a` (centered crop of the full convolution).

### GridInterpolant2D

Bilinear interpolation on a regular 2D grid.

```cpp
class GridInterpolant2D {
    GridInterpolant2D(double xMin, double xMax, size_t nx,
                      double yMin, double yMax, size_t ny,
                      const std::vector<double>& data);

    double operator()(double x, double y) const;   // Returns 0 outside bounds

    std::vector<double> evaluate(const std::vector<double>& xs,
                                  const std::vector<double>& ys) const;
    bool isValid() const;
};
```

Used by the pencil beam engine for interpolating depth-dependent kernel values at arbitrary positions.

## Usage Example

```cpp
// Build the matrix-free dose operator (CUDA required)
auto engine = DoseEngineFactory::create("PencilBeam");
engine->setOptions({.excludeExternal = true});
engine->setProgressCallback([](int beam, int total, const std::string& msg) {
    std::cout << "Beam " << beam << "/" << total << ": " << msg << "\n";
});

auto doseGrid = Grid::createDoseGrid(patientData->getGrid(), {2.5, 2.5, 2.5});
auto model = std::make_shared<FluenceDoseModel>(
    engine->buildFluenceModel(*plan, *stf, *patientData, doseGrid));
FluenceDoseOperator op(model, stf);

// Compute dose from optimized weights
std::vector<double> dose = op.computeDose(weights);

// Analyze
auto stats = PlanAnalysis::computeStats(doseMatrix, *patientData, doseGrid, 60.0);
PlanAnalysis::print(stats);
auto dvhCurves = PlanAnalysis::computeDVHCurves(stats, doseMatrix.getMax());
```

## Related Documentation

- [Architecture](architecture.md) — Pipeline overview and module dependencies
- [Optimization Module](optimization.md) — Uses the dose operator for fluence optimization
- [Geometry Module](geometry.md) — Grid and Volume used for dose calculation
