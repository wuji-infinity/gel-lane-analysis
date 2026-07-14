---
name: gel-lane-analysis
description: Analyze, design, implement, review, and validate one-dimensional gel electrophoresis and Western blot lane workflows with AI recognition plus deterministic quantification. Use for 8/16-bit gel or blot images, straight or curved lane and band detection/editing, Lane Profile, background subtraction, IOD/band volume, Rf, protein MW or DNA/RNA size calibration, cross-lane alignment, loading-control or total-protein normalization, QC overlays, synthetic validation data, and related C++/Python/C#/Java image-analysis code. Do not use for road lane detection, 2D gel spot analysis, capillary electropherogram processing, or clinical diagnosis.
---

# Gel Lane Analysis

Use AI to propose geometry; use deterministic algorithms on the original quantitative pixels to calculate scientific results. Keep every result reproducible, reviewable, and explicit about uncertainty.

## Route The Task

Classify the request before acting:

- **Analyze an image**: execute the image protocol and return computed results plus QC.
- **Implement or change code**: execute the implementation protocol and verify with deterministic fixtures.
- **Review code or an algorithm**: execute the review protocol; prioritize numerical and scientific validity.
- **Design an API or data model**: follow `references/analysis-contract.md`.
- **Build or evaluate a model**: follow `references/validation.md` and separate recognition metrics from quantification error.
- **Explain the domain or choose a method**: read `references/domain-map.md` and the relevant part of `references/algorithms.md`.

Treat protein gels and Western blots as the primary workflow. Apply DNA/RNA size calibration only when the assay and ladder values are explicit.

## Load References Selectively

- Read `references/domain-map.md` for scope, assay routing, ownership boundaries, QC classes, and evidence priority.
- Read `references/algorithms.md` before implementing or calculating lane geometry, profiles, backgrounds, peaks, volumes, alignment, Rf, MW/bp, or normalization.
- Read `references/analysis-contract.md` before defining APIs, JSON, storage, edit history, error codes, or cross-language structures.
- Read `references/validation.md` before claiming accuracy, choosing metrics, preparing datasets, or accepting a release.

Search long references by section heading. Keep references one level from this file.

## Run Bundled Tools

Treat this folder as the complete transferable package. Require Python 3 plus the versions in `scripts/requirements.txt`; install them according to the host environment's dependency policy. Verify a new environment before analysis:

```powershell
python scripts/self_test.py
```

Use the bundled deterministic analyzer for 8/16-bit grayscale images with straight, approximately vertical lanes. Supply the lane count from AI review, experiment metadata, or the user:

```powershell
python scripts/analyze_image.py --input image.tif --output result --expected-lanes 8 --workflow-mode discovery --polarity auto
```

Use `target-track` only when homologous target/reference bands are expected. Provide a device/assay-validated signal floor explicitly:

```powershell
python scripts/analyze_image.py --input gapdh.tif --output result --expected-lanes 8 --workflow-mode target-track --assay-kind western-blot --min-track-relative-volume 0.02 --polarity auto
```

Run `python scripts/analyze_image.py --help` for all geometry, peak, background, and track parameters. Consume `result.json`, `bands.csv`, masks, and overlays from the output folder. Keep `discovery` as the safe default because it preserves accepted lane-specific candidates that do not form cross-lane tracks.

Do not force the bundled straight-lane analyzer onto curved/smile lanes, unknown color conversions, multichannel normalization, ladder calibration, or model-based masks. Follow the full protocol and references for those cases, or implement the required adapter while preserving the same result contract.

## Enforce Core Invariants

1. Preserve the original bit depth and immutable source reference.
2. Create separate recognition and quantification image branches.
3. Map every AI mask back to original coordinates before integrating pixels.
4. Resolve bright-band versus dark-band polarity explicitly; do not silently rely on whole-image mean.
5. Calculate volume, IOD, Rf, MW/bp, and normalized values with deterministic code, never by visual estimation or language-model judgment.
6. Apply background correction before final quantification; name the actual method and parameters.
7. Use `max(0, signal-background)` for corrected quantitative signal unless a diagnostic explicitly requests signed residuals.
8. Use floating-point or sufficiently wide accumulators; do not truncate each sample into a 32-bit integer.
9. Represent missing data as `null` or absence, not a synthetic band with `-1` coordinates.
10. Require valid ladder points before MW/bp calculation and valid reference signals before Western normalization.
11. Record model version, configuration, coordinates, thresholds, manual edits, warnings, and fallback paths.
12. Do not present semi-quantitative image analysis as a clinical diagnosis.

## Analyze Images

### 1. Establish The Input Contract

Determine or request only missing information that changes the analysis:

- assay type: protein gel, Western blot, DNA gel, or RNA gel;
- original image and bit depth;
- signal polarity if uncertain;
- AOI and migration start/end if automatic bounds are unreliable;
- expected lane count when known;
- ladder lane and marker values for MW/bp;
- target/reference sample mapping for Western normalization.

Never invent absent marker values, sample mappings, exposures, or biological replicates.

### 2. Inspect Image Quality

Check dtype, dimensions, channel conversion, dynamic range, saturation, lossy compression, clipping, and artifacts. Stop or downgrade unreliable steps instead of forcing a complete-looking result.

### 3. Recognize Lanes

Prefer AI lane geometry when a validated model is available. Cross-check with signal projection or edge evidence. Fall back in this order:

```text
AI lanes -> classical proposal -> user-provided lanes
```

Validate lane count, ordering, width, migration range, centerline monotonicity, bounds, and crossings. Recompute a spline after every control-point or endpoint change.

For straight, non-overlapping lanes, prefer adjacent signal minima or center midpoints as boundaries so the lane partition has no silent gaps. Use a fixed width only when the request or validated device configuration defines one; report the actual sampled width for every lane.

### 4. Recognize Bands

Prefer instance masks for irregular bands. Build a Lane Profile for cross-checking and fallback. Detect peaks on a smoothed, background-corrected detection copy while preserving unsmoothed data for quantification.

When the assay expects a homologous target/reference band across lanes, favor high-recall candidates and then group them into one-band-per-lane tracks. Score each track by lane support, position residual, profile evidence, and background-corrected signal. Keep candidate, accepted, and rejected states separate; retain rejected geometry and reasons in provenance.

Apply a configurable relative-signal floor only to a declared target/reference-track workflow. Calibrate it on the device and assay; never use one image's threshold as a universal default or suppress potentially real lane-specific bands in discovery-style analysis.

Flag:

- AI masks without profile support;
- significant profile peaks without masks;
- split, merge, overlap, smear, edge, saturation, and low-confidence cases.

Allow manual mask or boundary edits and raise the analysis revision.

### 5. Estimate Background

Choose a method by image conditions:

- uniform background: robust global region;
- isolated bands: local outer ring;
- spatially varying background: verified 2D rolling ball/paraboloid;
- Lane Profile workflow: 1D rolling-disc approximation or control-point polyline.

Do not call Gaussian blur a rolling-ball algorithm. Keep background parameters consistent across compared samples unless the report explains a deviation.

For a local outer ring, shape it from the band mask, constrain it to the owning lane, exclude other band masks, and require enough valid ring pixels. Preserve the preliminary background and emit QC if the final ring is invalid.

### 6. Quantify On Original Pixels

Calculate raw volume, background volume, corrected volume, pixel count, maximum corrected intensity, mean corrected intensity, lane-relative percentage, and lane-total percentage where meaningful.

Use mask integration for AI instances. Use profile integration only with an explicit sampling width and background definition. Keep `lane_relative_percent` and `lane_total_percent` separate.

### 7. Align And Calibrate

Calculate Rf from the defined migration range or centerline arc length. Constrain alignment to at most one band per lane in each group.

- Use Rf clustering for straight gels.
- Use an Rf grid, iso-size curves, or per-lane calibration for smile distortion.
- Fit protein `log10(MW)` versus migration distance/Rf with positive, finite marker values.
- Select and report an explicit model for DNA/RNA size; do not assume global linear bp interpolation across an unvalidated range.
- Reject extrapolation by default; otherwise mark it.

### 8. Normalize Western Blots

Verify target and reference signals are unsaturated and within the linear range. Pair signals by explicit `sample_id`, including when they come from separate images or channels.

Normalize within each biological replicate first. Then compute fold change relative to the within-replicate reference condition and aggregate replicates. Do not assume a housekeeping protein is stable without experiment metadata.

### 9. Report Results

Return, at minimum:

```markdown
## Analysis configuration
- assay, source bit depth, polarity, AOI, lane/band method
- background method and parameters
- calibration and normalization definitions

## Lane and band results
| Lane | Band | Peak/centroid | Bounds/mask | Corrected volume | Relative % | Rf | MW/bp | QC |

## Quality control
- image, lane, band, calibration, and normalization warnings
- automatic fallbacks and manual edits
- candidate/accepted/rejected tracks, rejection reasons, and user confirmations

## Artifacts
- source overlay, masks, profiles, calibration plot, structured result
```

Use `null` for unavailable results. State the minimum user input required to continue a paused stage.

## Implement Or Change Code

### 1. Inspect Existing Boundaries

Read image loading, public wrappers, data structures, lane/band functions, UI editing flows, and tests before editing. Trace actual call order; do not infer contracts from function names alone.

### 2. Preserve Layering

Separate components:

```text
image I/O and QC
recognition adapters
lane geometry and rectification
profile and background algorithms
band quantification
alignment and calibration
normalization
result/QC serialization
manual edit dependency graph
```

Allow AI models to be replaced without changing deterministic measurement semantics.

### 3. Make Parameters Explicit

Replace hidden constants with versioned configuration where they affect results: polarity, smoothing windows, thresholds, lane boundary method/width, rolling radius, local-ring radii, peak prominence/distance, track support/residual/signal floors, alignment tolerance, calibration model, and saturation limits.

### 4. Add Focused Tests

Run the bundled generator before or alongside implementation tests:

```powershell
python scripts/generate_tier_a.py --output validation-data
```

Require Python 3 with NumPy and Pillow for this script. Resolve missing packages according to the host project's dependency policy; do not silently replace 16-bit TIFF output with an 8-bit format.

Use generated 16-bit images, masks, background truth, volumes, QC expectations, and MW fit parameters. Keep generated artifacts outside the skill folder unless a test runner requires a temporary directory.

Add tests for every fixed failure mode. Verify unaffected lanes remain bit-for-bit stable after a local edit.

### 5. Verify Numerically And Visually

Verify:

- source image dtype and coordinate mapping;
- mask/profile overlays;
- exact synthetic volumes and polarity invariance;
- boundary and invalid-input behavior;
- alignment one-band-per-lane constraint;
- calibration residuals and extrapolation flags;
- deterministic reruns with the same model/config/seed.

Do not accept screenshots alone as numerical validation or aggregate metrics alone as instance validation.

## Review Code Or Algorithms

Lead with concrete findings and line references. Check, in severity order:

1. out-of-bounds access, empty inputs, stale spline coefficients, division by zero, and incorrect sample counts for odd lane widths;
2. altered bit depth, wrong polarity, model preprocessing reused for quantification;
3. background and corrected-volume definitions;
4. integer truncation, overflow, signed/unsigned conversion;
5. Rf denominator, missing-value placeholders, duplicate alignment members;
6. invalid marker values, unmarked extrapolation, poor-fit handling;
7. target/reference pairing and saturation checks;
8. missing synthetic, real-image, QC, and edit-regression tests.

Compare behavior against `references/algorithms.md` and the versioned contract, not against legacy behavior alone.

## Validate Models And Releases

Separate three errors:

```text
deterministic algorithm error with ground-truth mask
recognition error from predicted mask versus ground-truth mask
end-to-end biological measurement error
```

Split data by original gel/experiment, never by patches from the same gel. Report lane, instance, mask, quantification, QC, and calibration metrics by stain, device, geometry, image quality, and band type.

Pass all P0 safety/contract gates in `references/validation.md` before discussing model accuracy. Treat its P1-P3 thresholds as provisional until internal real-image data is labeled and reviewed.

## Completion Gate

Finish only when the task-appropriate items are satisfied:

- preserve original quantitative pixels;
- emit valid geometry and structured QC;
- produce deterministic measurements or explicitly pause them;
- report all analysis parameters and provenance;
- verify relevant Tier A fixtures and focused tests;
- state unsupported scenarios and remaining real-data gaps.
