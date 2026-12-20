# Pilot on network masks

**These are not study results.** The pilot measured published nnU-Net predictions for the ToothFairy3 scans, not the expert annotation. It exists to test the pipeline on real anatomy, to see which choices move the numbers, and to measure how much two delineations of the same scan disagree. Use it to design the primary analysis, not to cite prevalence.

Run on 20 December 2026, code at the commit recorded in each `manifest.json`. The 527 volumes of the v02 case list, three networks (ResEnc-L, ResEnc-M, U-Net), each predicting scans it was not trained on. Numbers are for ResEnc-L unless stated; all tables are in [results/pilot](../results/pilot).

## Summary

| Question | Pilot answer |
|---|---|
| Does the pipeline run on real anatomy? | Yes: 3 × 527 volumes, no failures, about 12 minutes per network with 6 workers |
| How many molars qualify? | 457 of 604 labelled, in 283 volumes |
| Typical distance | Median 1.06 mm (IQR 0–2.78) |
| Prevalence from 0.3 to 2.0 mm | 34 % → 65 %, **a ratio of 1.9** (1.9–2.1 over three networks), not "several-fold" |
| Labels changed by the choice of convention | 31 % of sites between 0.3 and 2.0 mm (κ 0.43) |
| Effect of the distance estimator at 0 mm | 25 % (binary surfaces) against 2 % (anti-aliased) |
| Effect of moving the canal wall by ± 1 voxel | 15 percentage points at 0.3 mm (15–24 over three networks) |
| Effect of the course definition | 14 % to 95 % of sites called "inferior" |
| Two networks, same scans | Median difference 0.08–0.10 mm; labels differ at 2–5 % of sites from 0.3 mm upwards but at 10–12 % at 0 mm |

## Sample

| Step | Sites | Volumes |
|---|---|---|
| Third molars labelled | 604 | 364 |
| Excluded: tooth fragment | 38 | 37 |
| Excluded: root cut by the field of view | 5 | 4 |
| Excluded: canal leaves the volume too close to the tooth | 47 | 36 |
| Excluded: immature root | 57 | 39 |
| Eligible | **457** | **283** |

The networks label more third molars than the reference does (579 in 354 volumes, [census](DATASET.md#census-of-third-molars)). Some extra detections are fragments, which the first rule removes. No eligible site had a crown, bridge or implant within 5 mm.

Four random sites as `m3miac qc` draws them for the clinical reading: a buccolingual and a mesiodistal section through the closest approach (+). The third row is excluded because the canal leaves the scan beside the tooth, the fourth because the root is still forming.

<img src="figures/qc_example.png" alt="Contact sheet of four random sites" width="520">

The cervix came from the pulp in 453 of 457 teeth. Root counts: one 138, two 299, three 19, four 1. The root was the nearest part of the tooth in 98 % of sites, so the crown–root cut rarely decides the distance.

## Distances

| Measure (mm) | Median | IQR | 95 % interval of the median |
|---|---|---|---|
| Root to canal | 1.06 | 0–2.78 | 0.72–1.27 |
| Root to canal, anti-aliased | 1.17 | 0.21–2.92 | 0.87–1.44 |
| Nearest apex to canal | 2.26 | 1.28–3.99 | 2.01–2.58 |
| Crown to canal | 7.70 | 5.32–10.43 | 7.12–8.22 |
| Tooth length | 18.5 | 17.5–19.6 | 18.3–18.7 |

![Distribution of the root–canal distance](../results/pilot/resenc_l/figures/distance_distribution.png)

A quarter of sites have the two masks touching. The closest point lies near the apex: at 92 % of the root length in sites without contact and 81 % in sites with contact (medians).

## Prevalence against threshold

| Threshold | Binary surfaces | Anti-aliased surfaces |
|---|---|---|
| 0 mm | 25.4 % (20.9–30.2) | 1.8 % (0.7–3.1) |
| 0.3 mm | 34.4 % (29.1–39.7) | 29.8 % (24.9–35.1) |
| 0.5 mm | 38.3 % (32.8–43.7) | 35.7 % (30.5–41.0) |
| 1.0 mm | 49.7 % (44.5–55.1) | 47.0 % (41.8–52.4) |
| 2.0 mm | 65.4 % (60.2–70.6) | 64.1 % (59.1–69.4) |

95 % intervals from 2000 resamples of volumes.

![Prevalence against threshold](../results/pilot/resenc_l/figures/prevalence_curve.png)

- On binary masks, 0 and 0.1 mm give the same answer, as the grid predicts.
- "Touching" means something different for the two estimators. Binary masks touch whenever no background voxel separates them; anti-aliased surfaces almost never do.
- Above 0.3 mm the two estimators differ by 1–5 points.

**Conventions compared on the same sites**

| Pair | Sites relabelled | κ |
|---|---|---|
| 0.3 vs 0.5 mm | 3.9 % | 0.91 |
| 0.5 vs 1.0 mm | 11.4 % | 0.77 |
| 0.3 vs 1.0 mm | 15.3 % | 0.69 |
| 0.3 vs 2.0 mm | 31.1 % | 0.43 |
| 0 vs 2.0 mm | 40.0 % | 0.30 |

## Uncertainty of the canal wall

**Uniform shift.** Moving the whole canal wall changes prevalence:

| Threshold | Eroded 1 voxel | As labelled | Dilated 1 voxel | Swing |
|---|---|---|---|---|
| 0 mm | 0.2 % | 25.4 % | 34.4 % | 34.1 points |
| 0.3 mm | 25.2 % | 34.4 % | 40.7 % | 15.5 points |
| 0.5 mm | 30.9 % | 38.3 % | 44.2 % | 13.3 points |
| 1.0 mm | 45.3 % | 49.7 % | 55.4 % | 10.1 points |
| 2.0 mm | 63.2 % | 65.4 % | 69.1 % | 5.9 points |

![Prevalence after moving the canal wall](../results/pilot/resenc_l/figures/uniform_shift.png)

Dilating by k voxels gives what the original masks give at a threshold raised by 0.3k mm, up to the grid. At 0 mm, dilation by one voxel gives 34.4 %, exactly the 0.3 mm value. Erosion by three voxels removed no canal. Moving the tooth instead of the canal gives practically the same numbers.

**Random displacement.** Moving each part of the wall independently, with a correlation length of 2 mm:

| SD of the wall | Sites with uncertain label at 0.3 mm (5–95 %) | Expected share relabelled |
|---|---|---|
| 0.1 mm | 6.6 % | 2.2 % |
| 0.2 mm | 12.9 % | 3.6 % |
| 0.3 mm | 17.7 % | 4.9 % |

Random scatter relabels far fewer sites than a systematic shift of the same size, because errors on either side of the threshold partly cancel. The two models bracket the plausible effect. Which applies to this dataset can be judged only by comparing delineations, as below.

## Agreement between networks

The three networks were trained on the same annotation and differ in architecture. Their disagreement is a lower bound for the disagreement between a network and an expert, or between two experts.

**Headline numbers by network**

| | ResEnc-L | ResEnc-M | U-Net |
|---|---|---|---|
| Third molars labelled | 604 | 620 | 638 |
| Eligible sites (volumes) | 457 (283) | 456 (283) | 453 (285) |
| Median distance (mm) | 1.06 | 1.06 | 1.04 |
| Contact at 0 mm | 25.4 % | 19.7 % | 17.0 % |
| Contact at 0.3 mm | 34.4 % | 31.6 % | 32.5 % |
| Contact at 1.0 mm | 49.7 % | 49.1 % | 49.9 % |
| Contact at 2.0 mm | 65.4 % | 65.6 % | 65.3 % |
| Ratio 2.0 / 0.3 mm | 1.90 | 2.08 | 2.01 |
| Relabelled between 0.3 and 2.0 mm | 31.1 % | 34.0 % | 32.9 % |
| One-voxel swing at 0.3 mm (points) | 15.5 | 20.0 | 24.1 |
| Course inferior / buccal / lingual | 49 / 43 / 7 % | 51 / 43 / 5 % | 49 / 44 / 5 % |
| Left minus right, permutation p | 0.03 | 0.62 | 0.27 |

Above 0.3 mm the prevalence curve hardly depends on the network. At 0 mm it does, by 8 points: whether two masks touch depends on single boundary voxels. The left–right difference is significant for one network and not for the others, so it should not be read as anatomy.

**The same sites, two networks**

| Pair | Sites | Median absolute difference (mm) | Within one voxel | 95th percentile (mm) | Limits of agreement (mm) |
|---|---|---|---|---|---|
| ResEnc-L vs ResEnc-M | 446 | 0.08 (0.07–0.10) | 89.7 % | 0.52 | −1.76 to 1.72 |
| ResEnc-L vs U-Net | 437 | 0.10 (0.09–0.12) | 89.5 % | 0.47 | −1.28 to 1.17 |
| ResEnc-M vs U-Net | 438 | 0.10 (0.08–0.12) | 88.8 % | 0.62 | −1.66 to 1.57 |

Most differences are below a voxel, but a few sites differ by 1–2 mm and widen the limits of agreement; the median and percentiles describe the spread better.

![Bland–Altman plot of two networks](../results/pilot/agreement/figures/bland_altman_resenc_l_unet.png)

| Threshold | Sites relabelled between networks | κ |
|---|---|---|
| 0 mm | 10.1–11.9 % | 0.65–0.71 |
| 0.3 mm | 3.4–4.7 % | 0.89–0.92 |
| 1.0 mm | 1.6–3.0 % | 0.94–0.97 |
| 2.0 mm | 2.1–3.4 % | 0.92–0.95 |

![Share of sites relabelled between networks](../results/pilot/agreement/figures/label_flips.png)

Between networks, about 4 % of labels change at 0.3 mm. That is close to the random-displacement model with an SD of 0.1–0.2 mm (2–4 %) and far below a systematic one-voxel shift (15–24 points). Two networks trained on the same labels do not differ systematically. A reader who traces the canal wall differently from the annotators would, and the shift analysis gives the size of that effect.

## Canal course

| Course (primary rule, ± 45°) | Share | 95 % interval | Median distance (mm) |
|---|---|---|---|
| Inferior | 49.0 % | 44.1–53.8 | 0.52 |
| Buccal | 42.5 % | 37.6–47.4 | 1.85 |
| Lingual | 7.2 % | 4.8–9.9 | 0 |
| Inter-radicular | 1.3 % | 0.4–2.6 | 0 |

The same sites under each definition:

![Course shares under four definitions](../results/pilot/resenc_l/figures/course_rules.png)

- The share called inferior ranges from 14 % (closest-approach vector, ± 30°) to 95 % (section centroid, ± 60°).
- The concept note's vector is undefined at 24 % of sites, those in contact.
- Relative to the tooth's own axis, more canals are lingual (16 % against 7 %). The roots of these molars point buccally by a median of 18° (IQR 7–29°), so the tooth's "down" and the jaw's "down" differ.
- The section-centroid rule gives 79 % inferior, close to published series (71–79 %). That does not make it right; it shows why published shares may not be comparable.

Course and distance are strongly associated (GEE on ranks, χ² = 264, 3 df). Part of this is built in: a canal that lies inside the root hull or wraps the lingual surface is in contact almost by definition.

## Inclusion rules

| Rule | Sites | Median (mm) | Contact at 1.0 mm |
|---|---|---|---|
| Primary | 457 | 1.06 | 49.7 % |
| Immature roots kept | 514 | 1.06 | 49.4 % |
| Certified distances only | 444 | 0.94 | 51.1 % |
| Complete crowns only | 454 | 1.02 | 50.0 % |
| Every measured site | 571 | 1.24 | 45.4 % |

Excluding immature roots hardly matters. Requiring the canal to be fully visible near the tooth raises prevalence, as expected (see [review item 4](PROTOCOL_REVIEW.md#4-truncation)).

## Other analyses

- **Left against right:** 174 bilateral volumes. Tooth 38 was 0.33 mm closer on average; the median difference was 0 (sign-flip permutation p = 0.03). The two sides correlate moderately (ICC 0.45). Side means side as labelled ([DATASET](DATASET.md#orientation-and-side)).
- **Acquisition set:** no difference in distance between sets A, B and C (p = 0.37).
- **Precision:** with this sample the 95 % interval of a 50 % prevalence is about ± 5 points.
- **Field of view:** the minimum is certified, not just an upper bound, in 97 % of eligible sites.

## Orientation audit

The anatomy contradicts the header's superior direction in 497 of the 498 volumes with evidence. The exception has no third molar; a tooth fragment that the network labelled as lower lies below the canal. In 29 volumes no cue was available, none of which has a third molar either. The canal labelled "left" lies on the header's right side in all 527. See [DATASET](DATASET.md#orientation-and-side).

## What the pilot changed

| Finding | Change made |
|---|---|
| The note's vector rule is undefined in contact | Primary course rule from the nearest root patch |
| Course shares depend on the frame | Tooth-axis rule and root tilt added |
| Fragments of maxilla or teeth could vote on orientation | Labels under 54 mm³ ignored; more anatomical cues |
| Near-edentulous jaws had no orientation cue | Third molar above canal, maxilla, sinuses, pharynx as cues |
| Several-fold change not seen at 0.3–2.0 mm | [Review item 5](PROTOCOL_REVIEW.md#5-the-conclusions-are-written-before-the-results) recommends estimation |

## What it cannot say

- How expert masks differ from network masks. The networks were trained on the same kind of annotation, so their errors and the experts' may be alike.
- Anything about one scan's true anatomy. There is no independent reference.
- Whether the crown–root cut, the immature-root rule or the course classes match a clinician's reading.
