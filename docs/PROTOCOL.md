# Analysis protocol

The operational version of the concept note: every rule below is implemented, and every number is a named setting in [config.py](../src/m3miac/config.py). Reasons for departures from the note are in [PROTOCOL_REVIEW.md](PROTOCOL_REVIEW.md). Algorithms are in [METHODS.md](METHODS.md).

**Status: draft.** Freeze it, with the open decisions settled, before the expert masks are measured. A run records its full configuration and code commit in `manifest.json`.

## Question

In CBCT volumes with public reference masks, how far is the mandibular third molar from the inferior alveolar canal, and how much does the share of sites called "contact" depend on the distance threshold, the distance estimator and the position of the canal wall?

Design: cross-sectional, computational, descriptive. No model is trained and no outcome is predicted.

## Sites

**Source.** ToothFairy3 v02, 527 volumes, reference masks only.

**Unit.** One third molar (38 or 48) with its ipsilateral canal. The volume is the cluster.

**Screening.** Every labelled third molar gets a row. Exclusions are applied in this order, and the first that applies is recorded. All flags are kept, so other rules can be tried without measuring again.

| Order | Reason | Rule |
|---|---|---|
| 1 | `tooth_fragment` | Tooth under 150 mm³, or over 5 % of it outside its largest component |
| 2 | `root_truncated` | A root voxel lies on the edge of the volume |
| 3 | `canal_missing` | Canal under 50 mm³ |
| 4 | `canal_truncated_near_tooth` | The canal leaves the volume closer to the tooth than min(d, 2.0 mm), so a contact label could change |
| 5 | `immature_root` | Root/crown length ratio under 1, or pulp section over 3 mm² at 2 mm from the apex |
| 6 | `hardware_at_site` | Crown, bridge or implant label within 5 mm of the closest approach |

A cut-off crown is recorded (`crown_truncated`) but does not exclude, since it does not affect the root–canal distance.

## Measurements

**Primary.** Minimum Euclidean distance between the root surface and the canal surface, in mm (`d_root_mm`), with the anti-aliased estimate (`d_root_smooth_mm`) as proposed co-primary.

**Secondary.**

| Measure | Definition |
|---|---|
| Canal course | Buccal, lingual, inferior or inter-radicular, by the direction from the nearest patch of root to the canal centre; inferior is ± 45° around straight down |
| Apposition length | Canal centreline whose wall lies within 0.3, 0.5, 1.0 or 2.0 mm of the root |
| Root count | Roots that stay separate for at least 1.5 mm |
| Closest-approach vector | Buccal, mesial and superior components; horizontal length |
| Crown, apex and whole-tooth distance | Minimum distance from each to the canal |

All columns: [DATA_DICTIONARY.md](DATA_DICTIONARY.md).

## Analyses

| # | Analysis | Output table |
|---|---|---|
| A1 | Inclusion flow | `flow.csv` |
| A2 | Distances: median, quartiles, range, 95 % interval of the median | `continuous.csv` |
| A3 | **Principal.** Share of sites in contact at 0–2.0 mm in 0.1 mm steps, with 95 % intervals | `prevalence_curve.csv`, `prevalence_curve_smooth.csv` |
| A4 | Disagreement between published conventions (0, 0.3, 0.5, 1.0, 2.0 mm) and Cohen's κ | `conventions.csv` |
| A5 | Canal course, and its dependence on rule and sector width | `course.csv`, `course_rules.csv` |
| A6 | Contact share by distance estimator | `estimators.csv` |
| A7 | Canal and tooth walls moved by −3 to +3 voxels | `uniform_shift.csv` |
| A8 | Random canal-wall displacement, SD 0.1, 0.2 and 0.3 mm, correlation length 2 mm, 40 draws per site | `random_noise.csv` |
| A9 | Left against right; distance by course; distance by acquisition set | `summary.json` |
| A10 | The main results under other inclusion rules | `eligibility_sensitivity.csv` |
| A11 | Network masks against expert masks on the same scans, never pooled | `m3miac compare` |

**Contact** means d ≤ threshold, with a tolerance of 10⁻⁶ mm so that exactly one voxel satisfies "≤ 0.3 mm".

**Intervals.** Percentile bootstrap, 2000 resamples of whole volumes.

**Tests.** Side: sign-flip permutation of paired differences in bilateral volumes (5000). Course and set: generalised estimating equations on ranks, exchangeable within volume, Wald test. Three tests are planned; report all three and treat them as descriptive.

**Precision.** With about 500 eligible molars in about 330 volumes, the 95 % interval of a 50 % prevalence is about ± 5 percentage points. The sample is fixed, so no power calculation applies.

## Quality control

- [ ] Automated tests pass (phantoms with known geometry).
- [ ] `audit.csv` shows consistent orientation in all volumes.
- [ ] `m3miac qc --n 60` sheets read by a clinician, with `reading_form.csv` completed and reported.
- [ ] If over 5 % of the read sites have a wrong root cut or eligibility decision, fix the rule, record the change and read a new sample.

## Decisions to freeze

| Decision | Default in the code | Recommendation |
|---|---|---|
| Primary distance | Binary and anti-aliased both reported | Co-primary |
| Course rule | Nearest patch to canal centre, ± 45° | Keep |
| Truncation | Keep a site when no contact label can change | Keep; align the abstract |
| Confirmatory claim | "Several-fold" in the abstract | Drop it; report estimates with intervals ([review](PROTOCOL_REVIEW.md#5-the-conclusions-are-written-before-the-results)) |
| Immature-root cut-offs | Ratio 1; 3 mm² | Confirm on the QC sheets |

## Change log

| Date | Change |
|---|---|
| 2026-12-20 | First operational version. Rules were tuned on phantoms and network masks only; no expert mask had been opened. |
