# Review of the concept note

Findings from reading the December 2026 concept note against the dataset, the literature and 527 real label maps. Each item says what was found, the evidence, and what this repository does. Items marked **Decide** need an answer before the primary run, because choosing afterwards would be choosing on the result.

## Summary

| # | Finding | Consequence | Status |
|---|---|---|---|
| 1 | Distances between binary masks are biased by about −0.1 mm and take only certain values | 27 % of near-threshold sites are misclassified at 0.3 mm | **Decide** primary estimator |
| 2 | Dilating the canal repeats the threshold sweep | Half of the planned robustness analysis adds nothing | Replaced by added analyses |
| 3 | Closest-approach vector is undefined in contact | Course is missing exactly where it matters | New rule; **Decide** |
| 4 | The abstract and section 1.2 state different truncation rules | Different samples; the strict one biases towards contact | Section 1.2 rule; **Decide** |
| 5 | Conclusions are written before the results | "Several-fold" fails in the pilot (1.9×) | Report as estimation |
| 6 | Threshold dependence has partial prior art | Novelty claim too wide | Cite; narrow the claim |
| 7 | "Expert-annotated" overstates the labels | Reviewers of this dataset will know | Reword |
| 8 | Required citations and release are missing | Breaks the dataset's terms | Add |
| 9 | Root, artefact and immature roots have no labels | Criteria need operational proxies | Implemented; check by eye |
| 10 | NIfTI direction is wrong before v02 | Buccal/lingual could be mirrored | Handled |
| 11 | Reclassification rate equals the curve's increment | Reported twice | Kept as a column, not a finding |
| 12 | The ethics and licence wording needs two edits | Minor | Text below |

## 1. Binary masks limit the distance more than the threshold step does

The note measures the distance between marching-cubes vertices of two binary masks and sweeps the threshold in 0.1 mm steps. On a 0.3 mm grid the result can take only certain values: 0, 0.173, 0.212, 0.300, 0.346, 0.367, 0.424 mm and so on. Thresholds of 0 and 0.1 mm therefore give identical labels.

The phantom study voxelises a root and a canal with a known gap at random positions and angles (14 gaps × 100 replicates, [results](../results/phantom/discretisation_summary.csv)):

| Estimator | Bias (mm) | SD (mm) | Misclassified at ≤ 0.3 mm, true gap 0–0.6 mm |
|---|---|---|---|
| Vertex to vertex (concept note) | −0.093 | 0.066 | 26.8 % |
| Exact mesh distance, binary masks | −0.096 | 0.065 | 26.8 % |
| Exact mesh distance, anti-aliased masks | +0.014 | 0.038 | 1.3 % |
| Voxel centres minus one voxel | −0.145 | 0.063 | 30.0 % |

![Error of four distance estimators on phantoms](../results/phantom/discretisation.png)

Two masks can touch (d = 0) while the true surfaces are up to 0.2 mm apart. The phantom has smooth, perfectly segmented surfaces, so it isolates the grid error; it says nothing about annotation error.

**Implemented:** all four estimators for every site, and full prevalence curves for the binary and the anti-aliased one.
**Decide:** which is primary. Recommendation: name both co-primary. The binary one matches the note and [Lyu 2025](https://doi.org/10.1186/s12903-025-06539-5); the anti-aliased one is far less biased. If only one is allowed, take the anti-aliased one.

## 2. Dilation is a threshold shift in disguise

Dilating a mask by a ball of radius r changes every distance d to max(d − r, 0). Contact at threshold t after dilation by r is contact at threshold t + r before it. Section 1.5's "+1 to +3 voxels" therefore reproduces points already on the section 1.4 curve. Erosion is not an exact mirror image, and erosion by 3 voxels (0.9 mm) deletes every stretch of canal thinner than 1.8 mm.

A uniform shift also describes a *bias* (one reader tracing the cortex, another the lumen), not *scatter* between readers.

**Implemented:** the planned ±3 voxel shifts for canal and tooth, with the equivalent threshold beside each one and a count of vanished canals. Two additions:

- a random, spatially correlated displacement of the canal wall (SD 0.1, 0.2, 0.3 mm), which gives each site a probability of contact;
- empirical disagreement between independent delineations of the same scan, available now for three networks and for network against expert once v02 is in place.

The note says published inter-observer agreement corresponds to "one to several voxels". Support for that range needs a citation. [PMCanalSeg](https://doi.org/10.1038/s41597-026-06620-w) reports an inter-observer Dice of 0.98 on ten cases, and [Ni 2024](https://doi.org/10.1016/j.jdent.2024.104931) an average surface distance below 0.05 mm between network and reference. Both point to less than one voxel on average.

## 3. Canal course

Section 1.3 classifies the course from the vector between the closest points. In contact that vector has zero length, so the class is undefined for precisely the sites of clinical interest. In the pilot that was a quarter of eligible sites.

**Implemented:** the primary rule points from the patch of root nearest the canal to the canal's centre line. It is defined in contact and equals the note's rule elsewhere in intent. "Inter-radicular" requires at least two roots and 1.5 mm of canal inside their convex hull. The note's rule and a section-centroid rule are stored beside it.

Course shares move substantially with the rule, with the width of the "inferior" sector, and with whether "below" means below in the jaw or beyond the apex along the tooth. In the pilot the share called inferior ranged from about 14 % to 95 % ([pilot table](PILOT_REPORT.md#canal-course)). This is the paper's own argument applied to a second label, and worth a paragraph. The section-centroid rule happens to give shares close to published series (about 75–80 % inferior), which is a reason to report it but not to prefer it.
**Decide:** rule and sector half-angle (default 45°).

## 4. Truncation

The abstract requires the canal to be "fully contained within the field of view". Almost no canal is: it continues to the mandibular foramen. Section 1.2 requires only the roots and "the adjacent canal segment".

**Implemented:** section 1.2, made exact. When the canal leaves the volume through a face, the unseen part is at least as far from the tooth as that face. If this clearance exceeds min(d, 2.0 mm), no contact label in the sweep can change, and the site stays. Excluding every site whose *distance* is uncertified would mostly remove remote canals and so inflate contact prevalence. Sites kept with an uncertified distance are flagged in `distance_certified`.
**Decide:** accept this rule, and align the abstract with it.

## 5. The conclusions are written before the results

"Prevalence … varies several-fold" and "not a stable quantity" are hypotheses until the primary run. They also depend on the threshold pair: a ratio from 0 mm is unstable when few sites touch, and the ratio from 0.3 to 2.0 mm is bounded by 1 / prevalence at 0.3 mm.

The pilot on network masks does not support "several-fold" for the thresholds the abstract names: prevalence rose from 34 % at 0.3 mm to 65 % at 2.0 mm, a ratio of 1.9 (1.9–2.1 over three networks). The ratio exceeds 2.5 only when 0 mm is included, and at 0 mm the answer depends on the estimator (25 % with binary surfaces, 2 % with anti-aliased ones). The stronger and better-supported message is about *labels*: between 0.3 and 2.0 mm, 31 % of sites change label (κ = 0.43), and a one-voxel move of the canal wall shifts prevalence at 0.3 mm by 15–24 percentage points.

**Recommendation:** frame the study as estimation, as section 1.6 already does, and drop the confirmatory claim from the abstract. Report the reclassification between conventions and the one-voxel swing with intervals, and let the reader judge "stable". A threshold for "unstable" written now would not be blind: the network masks agree closely with the expert masks (median tooth Dice 0.98 in the MIC-DKFZ cross-validation), so the pilot already gives a good idea of the result. If a hypothesis is wanted anyway, say in the paper that it was set after the pilot.

The sentence about "heterogeneity in the reported accuracy" of risk models is not tested by this study. It belongs in the discussion as a possibility.

## 6. Prior art

- [Kazimierczak 2024](https://doi.org/10.3390/jcm13123605) evaluated a commercial tool at 0, 0.5 and 1.0 mm and concluded that its accuracy depends on the threshold. It must be cited. What remains new here: a continuous sweep, deterministic measurement, propagation of boundary uncertainty and public data.
- "The field's first open, re-runnable reference labels" should read "to our knowledge". The search behind it is described in [LITERATURE.md](LITERATURE.md).
- "Nearly every published series derives from a private archive" is supported by the 2026 systematic review by [Khalil et al.](https://doi.org/10.3389/froh.2026.1974347), which says the field "depends overwhelmingly on private datasets".
- "References 3 and 4 establish that automated 3D measurement of this relationship is solved" is too strong. Lyu 2025 validated distances on 40 cases with a mean error of 0.19 mm, about two thirds of a voxel here.

## 7. What the labels are

Use "clinician-refined, semi-automatic annotation". The masks began as nnU-Net output, were corrected by one clinician and validated by another, and were smoothed ([DATASET.md](DATASET.md#how-the-annotation-was-made)). No scan was annotated twice, so "the uncertainty of expert annotation" cannot be measured here. It can only be assumed (section 1.5) or approximated by model disagreement.

## 8. Citations and version

- The dataset page requires its own papers to be cited. Missing from the note: the ToothFairy3 dataset paper ([Lumetti et al., MICCAI 2026](https://doi.org/10.1007/978-3-032-38082-1_61)), [Bolelli et al., CVPR 2025](https://doi.org/10.1109/CVPR52734.2025.00494) and [Lumetti et al., IEEE Access 2024](https://doi.org/10.1109/ACCESS.2024.3408629).
- State the release (v02) and that five duplicates were removed.
- All five references in the note were checked in Crossref and are correct.

## 9. Criteria without labels

| Criterion | Proxy used | Weakness |
|---|---|---|
| Root | Tooth beyond the level of the largest pulp cross-section, the pulp chamber lying near the cemento-enamel junction ([Krasner 2004](https://doi.org/10.1097/00004770-200401000-00002), [Deutsch 2004](https://doi.org/10.1097/00004770-200406000-00003)) | Not validated against a reader yet |
| Incomplete root formation | Root shorter than crown, or pulp wider than 3 mm² at 2 mm from the apex | Thresholds are conventions |
| Metal artefact | Crown, bridge or implant label within 5 mm of the closest approach | Amalgam is not labelled; the images would be needed |

The root cut rarely matters for the main result: the nearest part of the tooth is the root in nearly all sites. `m3miac qc` draws random contact sheets with a reading form, which is the "visual inspection of a random subsample" the note promises. **This reading has to be done by a clinician.**

## 10. Orientation

Section 1.3 takes millimetre coordinates from the NIfTI affine. Before v02 its superior direction is reversed, and left/right names were corrected in v02. Distances survive this; buccal, lingual and inferior do not. Directions are derived from anatomy instead and checked by tests that flip and permute the arrays ([test_pipeline.py](../tests/test_pipeline.py)).

## 11. Reclassification rate

A site's label changes between adjacent thresholds only from "no contact" to "contact". The per-threshold reclassification rate is thus exactly the step of the prevalence curve. Pairwise disagreement between *conventions* (0, 0.3, 0.5, 1.0, 2.0 mm) is more informative and is tabulated with Cohen's κ.

## 12. Smaller edits

- *Anatomy.* "77 expert-annotated classes" and "incisive and lingual canals": the incisive and lingual canals may not be annotated in every set. In the MIC-DKFZ copy they occur only in Set C. They are not used here.
- *Licence.* ShareAlike applies to the derived table, so it must be CC BY-NC-SA 4.0. Code can be MIT. The note's "terms compatible with" can name the licence.
- *Statistics.* "Cluster-robust methods" is now specific: volume-clustered bootstrap, GEE on ranks, and a sign-flip permutation test for left against right.
- *Scanner and population.* One provider, one country, no per-scan demographics. State this as a limit on generalising any prevalence.
- *Sampling.* Scans were made for clinical reasons that are not recorded. Prevalence describes this dataset, not patients referred for third-molar removal.
