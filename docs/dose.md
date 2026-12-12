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

Currently supports: `"PencilBeam"`.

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
`SiddonRayTracer` reference is *not* incremental in this sense: it collects every crossing with the
division form (its `step = sp / |d|` at `SiddonRayTracer.cpp:74` is computed and never used), so the
kernel and the reference now agree by accuracy rather than by construction — which is exactly why
`ForwardAndAdjointMatchCpuWithAsymmetricKernels` is the test that would notice a bad recurrence.
Measured on the TITAN RTX over a full Burdenko-001 delivered-dose run: 316.6 s -> 211.6 s of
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
  ~300 MiB per thread. Measured peak RSS on Burdenko-001 at matched 8 threads: 17.70 GiB (serial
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
is last-bit only (~1e-13 relative on the fluence-image adjoint). Measured on the TITAN RTX: the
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
wall)** while the device was the bottleneck, which starves the serial phases of the same run and is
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

**Measured** (TITAN RTX, Burdenko-001 delivered dose, 196 beams / 28.9 M voxels, identical
`--gpu-memory-mb 20000` on both sides, 3 interleaved repetitions of a binary that mirrors
`computeDomainCoveredFinalDose`): CPU **662-666 % -> 133-134 %**, user time **957-960 s ->
161-162 s**, system time unchanged (~40 s), wall time **150.0 s -> 150.1 s** (2:30.42/2:29.79/2:29.94
vs 2:30.25/2:30.04/2:30.02) — the wake latency of blocking sync is invisible here because the waits
are long (per-beam traces), not short. Sampled instantaneously over the run, the process spends 90 %
of its wall time under 200 % CPU after the change versus 11 % before; the peaks (~780 %) are the
CPU-bound record-assembly phases, which are identical on both sides. `recordHash()`
(`9658b52f93723204`) and the dose-grid bits are unchanged, as they must be — a scheduling mode
selects how a thread waits, not what the device computes — verified bitwise identical on this
configuration at 1/4/8 build threads and across repeated runs. Asserted by
`test_cuda_device_scheduling` (`CudaDeviceScheduling.*`), which checks the flag through
`cudaGetDeviceFlags`, proves the apply leaves the primary context uncreated, and guards the wiring in
both `main()`s and all three funnels; `test_cuda_device_scheduling_flags` (registered twice, with a
pre-existing `YIELD` and `SPIN`) pins the schedule-field masking.

**Measured** (TITAN RTX, Burdenko-001 delivered dose, 196 beams / 28.9 M voxels, identical
`--gpu-memory-mb 20000` on both sides, 3 interleaved repetitions of a binary that mirrors
`computeDomainCoveredFinalDose`): CPU **662-666 % -> 133-134 %**, user time **957-960 s ->
161-162 s**, system time unchanged (~40 s), wall time **150.0 s -> 150.1 s** (2:30.42/2:29.79/2:29.94
vs 2:30.25/2:30.04/2:30.02) — the wake latency of blocking sync is invisible here because the waits
are long (per-beam traces), not short. Sampled instantaneously over the run, the process spends 90 %
of its wall time under 200 % CPU after the change versus 11 % before; the peaks (~780 %) are the
CPU-bound record-assembly phases, which are identical on both sides. `recordHash()`
(`9658b52f93723204`) and the dose-grid bits are unchanged, as they must be — a scheduling mode
selects how a thread waits, not what the device computes — verified bitwise identical on this
configuration at 1/4/8 build threads and across repeated runs. Asserted by
`test_cuda_device_scheduling` (`CudaDeviceScheduling.*`), which checks the flag through
`cudaGetDeviceFlags`, re-checks it after a CUDA backend has created the context, and guards the
wiring in both `main()`s and both engine funnels.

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
1. Compute parametric intersections of the ray with all grid planes (X, Y, Z)
2. Merge intersection parameters into sorted sequence
3. For each segment between consecutive intersections, compute the voxel index and intersection length
4. Optionally accumulate radiological depth (length × density)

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
