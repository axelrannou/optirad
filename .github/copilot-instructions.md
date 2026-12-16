# OptiRad Coding Policy

Standing decisions for how OptiRad code is written. Applies to every agent and every change.
Mechanically checkable items are enforced by `optirad-reviewer` and `optirad-cleanliness`;
judgement items are enforced by review, not by scripts.

## Hardware and compute path

GPU-first, matrix-free only. The user always runs CUDA (TITAN RTX 24 GB).

- The stored-Dij path is deprecated: changes touching it are acceptable only as deletions or migrations.
- No new CPU compute fallbacks. New GPU-path code may assume CUDA and fail loudly without it;
  CUDA-required failure is intended behaviour, not a defect.
- Validate performance on the default `auto` → CUDA path, never on `--backend cpu` or `--engine dij`.
- Queue and prioritise work that affects the default GPU path. CPU-only concerns are low priority.
- Legitimate CPU remnants, not to be flagged as violations or optimised: DICOM parsing, voxel
  collection, the once-per-plan kernel FFT, leaf sequencing, and `PlanAnalysis`.

## Comments

A comment earns its space only if deleting it would cause a future reader to reintroduce a bug.
Anything else is cost, not documentation.

**Write:**
- Invariants that are invisible in the types — a cache that must be warmed before concurrent use,
  a buffer whose ownership outlives the call.
- Constraints the compiler cannot check — a font that lacks a codepoint, a lattice that three
  volumes must share for a bound to hold.
- A bound that holds by construction, and why.
- A refuted premise: "do not 'fix' this, it is accumulation error, not a bug."
- A choice between genuinely close alternatives, in one or two lines.

**Do not write:**
- Provenance or audit trail: what a reviewer measured, what claim was struck, what bugs were
  found and fixed before shipping. That belongs in the report to the team lead.
- The diff. "Previously this did X, now it does Y" is git log's job.
- Defensive essays pre-empting objections nobody raised.
- Restatements of the same constraint in several files. One canonical site; elsewhere a
  cross-reference.
- Speculative generality, or promises about capability that does not exist.

When a comment is cut, **do not add a comment explaining that it was cut.**

## Numbers and evidence

- Evidence for a change goes in the implementer's report, not in the source tree.
- A measurement lives in `docs/`, never in `src/`. Code states the constraint and, if needed,
  points at the doc section.
- A number in `docs/` must either carry a command that regenerates it, or be labelled
  *attributed — not reproducible in-repo*. An unlabelled number that silently goes stale is
  worse than no number: the reader cannot tell which they have.
- A number in `src/` is permitted only if it is a physical constant, a compile-time fact, or
  derivable from the code beside it.

## References

Cite `Class::method`, never `file.cpp:NNN` — **in anything that gets committed**: code comments,
docs, test names. Line anchors drift and are wrong more often than they are right; they have
drifted wrong three times in one session. A line anchor is acceptable in a committed file only
for a region with no name, and should be rare.

This does not apply to ephemeral output — review findings, audit reports, agent messages. There,
`file:line` is the most precise navigation aid available and should be used freely.

## Data and formatting

- `data/dicom/` is gitignored and irreplaceable. Read-only. Never write, move, or delete under it.
- `--fmad=false` in `src/dose/CMakeLists.txt` is load-bearing for bitwise reproducibility.
- Strings rendered by the GUI must be ASCII. The app's only font is ProggyClean, which lacks
  U+2014 and anything above U+00FF; a non-ASCII character renders as `?`. Strings to `std::cout`
  are unconstrained.
- Fixed-width CSV rows are derived from the header, never hand-counted.

## Scope of work

- Surgical: change what the task requires and nothing adjacent. Do not fix unrelated defects;
  report them.
- Do not add a public member, a new module, or a new abstraction to satisfy a test if a smaller
  seam exists.
- Prefer deleting to adding. Prefer reusing an existing helper to writing a parallel one.
- No new dependency without asking.

## Clinical honesty

OptiRad runs on **estimated, not commissioned** beam data. No commissioned response model ships
with this repository.

- Nothing in code, docs, GUI, or logs may imply clinical validity, commissioned accuracy, or
  acceptance criteria.
- Reporting metrics are geometric descriptors. Heuristics that select a target are labelled as
  heuristics, not thresholds.
- A change that moves a reported dose number needs the user's explicit sign-off before it ships,
  and must say so in the docs.
- Never cite a reference that has not been checked against a local file. Label it *locator
  unverified* or omit it. A fabricated citation supporting a true conclusion is still fabricated.
